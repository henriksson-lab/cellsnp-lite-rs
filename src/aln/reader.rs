//! Format detection, headers and region queries.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::bad_data;
use super::bgzf::{BgzfReader, EOF_BLOCK};
use super::cram::{CramMeta, CramReader};
use super::index::Index;
use super::record::BamRec;
use super::sam::{parse_int, text_magic, SamText};

/// Uncompressed BGZF blocks kept by all files of a job together (2 MiB at most),
/// so that nearby SNPs do not decompress the same data again. Every file has two
/// at least, as reads of a region often continue in the next block.
pub(crate) const CACHED_BLOCKS: usize = 32;

/// `path` with `suffix` appended to its last component.
pub(crate) fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

/// The value of a field such as `SN:` in a header line.
pub(crate) fn header_field<'a>(line: &'a [u8], tag: &[u8]) -> Option<&'a [u8]> {
    line.split(|&b| b == b'\t')
        .find_map(|f| f.strip_prefix(tag))
}

/// Reference names and lengths.
#[derive(Default, Debug)]
pub(crate) struct Header {
    pub(crate) names: Vec<Vec<u8>>,
    pub(crate) lens: Vec<i64>,
    tids: HashMap<Vec<u8>, i32>,
}

impl Header {
    pub(crate) fn add(&mut self, name: Vec<u8>, len: i64) -> io::Result<()> {
        let tid = i32::try_from(self.names.len())
            .map_err(|_| bad_data("too many reference sequences"))?;
        if self.tids.insert(name.clone(), tid).is_some() {
            return Err(bad_data(format!(
                "duplicate reference name '{}' in the header",
                String::from_utf8_lossy(&name)
            )));
        }
        self.names.push(name);
        self.lens.push(len);
        Ok(())
    }

    /// Registers the alternative names (`AN`) of an `@SQ` line.
    pub(crate) fn add_alt_names(&mut self, sq_line: &[u8]) {
        let (Some(name), Some(alt)) =
            (header_field(sq_line, b"SN:"), header_field(sq_line, b"AN:"))
        else {
            return;
        };
        if let Some(tid) = self.tid(name) {
            for a in alt.split(|&b| b == b',') {
                self.tids.entry(a.to_vec()).or_insert(tid);
            }
        }
    }

    /// Adds the reference of an `@SQ` line, without its alternative names.
    pub(crate) fn add_sq_line(&mut self, line: &[u8]) -> io::Result<()> {
        let name = header_field(line, b"SN:").ok_or_else(|| bad_data("@SQ line without SN"))?;
        let len = header_field(line, b"LN:")
            .and_then(parse_int)
            .filter(|&n| n >= 0)
            .ok_or_else(|| {
                bad_data(format!(
                    "@SQ line without a valid length (LN) for '{}'",
                    String::from_utf8_lossy(name)
                ))
            })?;
        self.add(name.to_vec(), len)
    }

    pub(crate) fn tid(&self, name: &[u8]) -> Option<i32> {
        self.tids.get(name).copied()
    }

    /// Like `tid`, also trying the name with its `chr` prefix added or removed.
    pub(crate) fn tid_or_alias(&self, name: &[u8]) -> Option<i32> {
        self.tid(name).or_else(|| match name.strip_prefix(b"chr") {
            Some(rest) => self.tid(rest),
            None => self.tid(&[b"chr", name].concat()),
        })
    }
}

enum Format {
    Bam {
        data_start: u64,
        index: Option<Index>,
    },
    Sam,
    Cram(Arc<CramMeta>),
}

/// Everything about an input file that threads can share.
pub(crate) struct AlnMeta {
    path: PathBuf,
    pub(crate) header: Header,
    format: Format,
}

impl std::fmt::Debug for AlnMeta {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AlnMeta").field("path", &self.path).finish()
    }
}

fn read_bam_header(r: &mut BgzfReader) -> io::Result<Header> {
    let eof = || io::Error::from(io::ErrorKind::UnexpectedEof);
    let count = |v: Option<u32>| {
        v.ok_or_else(eof)
            .and_then(|v| usize::try_from(v as i32).map_err(|_| bad_data("invalid BAM header")))
    };
    let _magic = r.read_u32()?;
    let l_text = count(r.read_u32()?)?;
    let mut text = Vec::new();
    if r.read_append(&mut text, l_text)? != l_text {
        return Err(eof());
    }
    let mut header = Header::default();
    for _ in 0..count(r.read_u32()?)? {
        let l_name = count(r.read_u32()?)?;
        if l_name == 0 {
            return Err(bad_data("empty reference name in BAM header"));
        }
        let mut name = Vec::new();
        if r.read_append(&mut name, l_name)? != l_name {
            return Err(eof());
        }
        name.truncate(name.iter().position(|&b| b == 0).unwrap_or(name.len()));
        let len = i64::from(r.read_u32()?.ok_or_else(eof)?);
        header.add(name, len)?;
    }
    for line in text.split(|&b| b == b'\n') {
        if line.starts_with(b"@SQ\t") {
            header.add_alt_names(line.strip_suffix(b"\r").unwrap_or(line));
        }
    }
    Ok(header)
}

/// Warns if a BGZF file has no end marker.
fn warn_if_cut(path: &Path) -> io::Result<()> {
    if !BgzfReader::has_eof_marker(path)? {
        eprintln!(
            "[W::sam_open] EOF marker is absent in '{}'. The input is probably truncated",
            path.display()
        );
    }
    Ok(())
}

/// Looks for `<file>.csi`, `<stem>.csi`, `<file>.bai` and `<stem>.bai`.
fn load_bam_index(path: &Path, nref: usize) -> io::Result<Option<Index>> {
    for ext in ["csi", "bai"] {
        for p in [
            with_suffix(path, &format!(".{ext}")),
            path.with_extension(ext),
        ] {
            if p.exists() {
                return Index::load(&p, nref).map(Some).map_err(|e| {
                    // Keeps the error number, which `run` looks at.
                    if super::is_emfile(&e) {
                        return e;
                    }
                    io::Error::new(e.kind(), format!("{}: {e}", p.display()))
                });
            }
        }
    }
    Ok(None)
}

impl AlnMeta {
    pub(crate) fn load(path: &Path, refseq: Option<&Path>) -> io::Result<Self> {
        let mut magic = [0u8; 4];
        let mut file = File::open(path)?;
        let is_cram = file.read_exact(&mut magic).is_ok() && &magic == b"CRAM";
        drop(file);
        let mut header = Header::default();
        let format = if is_cram {
            Format::Cram(Arc::new(CramMeta::load(path, refseq, &mut header)?))
        } else if &text_magic(path)? == b"BAM\x01" {
            let mut r = BgzfReader::new(File::open(path)?, 1);
            header = read_bam_header(&mut r)?;
            warn_if_cut(path)?;
            let index = load_bam_index(path, header.names.len())?;
            if index.as_ref().is_some_and(|i| i.len() < header.names.len()) {
                eprintln!(
                    "[W::sam_open] the index of '{}' has fewer reference sequences than the file. It is probably outdated",
                    path.display()
                );
            }
            Format::Bam {
                data_start: r.tell(),
                index,
            }
        } else {
            SamText::open(path, Some(&mut header))?;
            let mut head = Vec::new();
            File::open(path)?.take(14).read_to_end(&mut head)?;
            if head.starts_with(&[0x1f, 0x8b, 8, 4]) && head.ends_with(b"BC") {
                warn_if_cut(path)?;
            }
            Format::Sam
        };
        Ok(Self {
            path: path.to_path_buf(),
            header,
            format,
        })
    }

    pub(crate) fn is_indexed(&self) -> bool {
        match &self.format {
            Format::Bam { index, .. } => index.is_some(),
            Format::Cram(meta) => meta.is_indexed(),
            Format::Sam => false,
        }
    }

    /// Adds the name of the file to an error.
    pub(crate) fn explain(&self, e: io::Error) -> io::Error {
        // `run` looks at the error number.
        if super::is_emfile(&e) {
            return e;
        }
        io::Error::new(e.kind(), format!("{}: {e}", self.path.display()))
    }

    pub(crate) fn is_sam(&self) -> bool {
        matches!(self.format, Format::Sam)
    }

    /// Fails if the index of a BAM file does not know the reference `tid`.
    pub(crate) fn check_index(&self, tid: i32) -> io::Result<()> {
        match &self.format {
            Format::Bam { index: Some(i), .. }
                if usize::try_from(tid).map_or(true, |t| t >= i.len()) =>
            {
                Err(bad_data(
                    "the index does not cover this reference sequence; is it outdated?",
                ))
            }
            _ => Ok(()),
        }
    }

    /// Whether the index lists reads for `tid`; `None` without a BAM index that
    /// covers it.
    pub(crate) fn has_data(&self, tid: i32) -> Option<bool> {
        match &self.format {
            Format::Bam { index: Some(i), .. } => usize::try_from(tid)
                .ok()
                .filter(|&t| t < i.len())
                .map(|t| i.has_data(t)),
            _ => None,
        }
    }
}

enum Source {
    Bam(Box<BgzfReader>),
    Sam(Option<Box<SamText>>),
    Cram(Box<CramReader>),
}

/// One open handle on an alignment file, iterating over one region at a time.
pub(crate) struct AlnReader {
    meta: Arc<AlnMeta>,
    src: Source,
    tid: i32,
    beg: i64,
    end: i64,
    chunks: Vec<(u64, u64)>,
    /// Number of chunks entered so far.
    chunk: usize,
    done: bool,
    /// Where a later region of the same reference may start reading.
    resume: Option<Resume>,
    /// Whether a read of the current region was found.
    found: bool,
}

/// No read of `tid` that is stored before `offset` ends after `beg`, except for
/// reads that an index query for a region at or after `beg` does not need.
struct Resume {
    tid: i32,
    beg: i64,
    offset: u64,
}

impl std::fmt::Debug for AlnReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AlnReader")
            .field("meta", &self.meta)
            .finish()
    }
}

impl AlnReader {
    /// Opens a file for reading; `cache` is the number of blocks to keep.
    pub(crate) fn open(meta: Arc<AlnMeta>, cache: usize) -> io::Result<Self> {
        let src = match &meta.format {
            Format::Bam { .. } => {
                Source::Bam(Box::new(BgzfReader::new(File::open(&meta.path)?, cache)))
            }
            Format::Sam => Source::Sam(None),
            Format::Cram(meta) => {
                Source::Cram(Box::new(CramReader::open(meta.clone(), 4 * cache)?))
            }
        };
        Ok(Self {
            meta,
            src,
            tid: -1,
            beg: 0,
            end: 0,
            chunks: Vec::new(),
            chunk: 0,
            done: true,
            resume: None,
            found: false,
        })
    }

    pub(crate) fn meta(&self) -> &Arc<AlnMeta> {
        &self.meta
    }

    /// Length of the reference of the current query, 0 if it is not known.
    pub(crate) fn ref_len(&self) -> i64 {
        usize::try_from(self.tid)
            .ok()
            .and_then(|t| self.meta.header.lens.get(t).copied())
            .unwrap_or(0)
    }

    /// Starts iterating over the records that overlap `[beg, end)`.
    pub(crate) fn query(&mut self, tid: i32, beg: i64, end: i64) -> io::Result<()> {
        (self.tid, self.beg, self.end) = (tid, beg, end);
        self.chunk = 0;
        self.done = tid < 0;
        if self.done {
            return Ok(());
        }
        match (&mut self.src, &self.meta.format) {
            (Source::Bam(r), Format::Bam { data_start, index }) => match index {
                Some(index) => {
                    index.query(tid as usize, beg, end, &mut self.chunks);
                    self.resume = self.resume.take().filter(|r| r.tid == tid && r.beg <= beg);
                    if let Some(r) = &self.resume {
                        self.chunks.retain(|c| c.1 > r.offset);
                        for c in &mut self.chunks {
                            c.0 = c.0.max(r.offset);
                        }
                    }
                    self.found = false;
                }
                None => r.seek_virtual(*data_start)?,
            },
            (Source::Cram(r), _) => r.query(tid, beg, end)?,
            (Source::Sam(r), _) => {
                *r = Some(Box::new(SamText::open(&self.meta.path, None)?));
            }
            _ => self.done = true,
        }
        Ok(())
    }

    /// Reads the next overlapping record into `rec`; `false` when done.
    pub(crate) fn next(&mut self, rec: &mut BamRec) -> io::Result<bool> {
        let indexed = self.meta.is_indexed();
        while !self.done {
            let mut at = None;
            let more = match &mut self.src {
                Source::Bam(r) => {
                    if indexed {
                        while self.chunk == 0
                            || self
                                .chunks
                                .get(self.chunk - 1)
                                .is_some_and(|c| r.tell() >= c.1)
                        {
                            let Some(next) = self.chunks.get(self.chunk) else {
                                self.done = true;
                                return Ok(false);
                            };
                            self.chunk += 1;
                            if r.tell() != next.0 {
                                r.seek_virtual(next.0)?;
                            }
                        }
                    }
                    at = Some(r.tell()).filter(|_| indexed && !self.found);
                    let more = read_bam(r, rec)?;
                    let end = self.chunks.get(self.chunk.wrapping_sub(1)).map(|c| c.1);
                    // The last chunk may end after the EOF marker, which some
                    // files lack; blocks with data are always longer.
                    let eof = r.tell().saturating_add((EOF_BLOCK.len() as u64) << 16);
                    if !more && indexed && end.is_some_and(|end| eof < end) {
                        // The index knows of data beyond the end of the file.
                        return Err(bad_data(
                            "the BAM file is truncated or its index is outdated",
                        ));
                    }
                    more
                }
                Source::Sam(Some(r)) => r.next(&self.meta.header, rec)?,
                Source::Sam(None) => false,
                Source::Cram(r) => match r.next()? {
                    Some(x) => {
                        // Cheap checks first: slices span far more than one SNP.
                        if x.tid != self.tid || x.pos >= self.end || x.end_pos() <= self.beg {
                            continue;
                        }
                        rec.clone_from(x);
                        true
                    }
                    None => false,
                },
            };
            if !more {
                break;
            }
            if rec.tid != self.tid || rec.pos >= self.end {
                if indexed {
                    break;
                }
            } else if rec.end_pos() > self.beg {
                if let Some(offset) = at {
                    // The first read of the region. Those before it end too early
                    // for this region, and so for any that starts later.
                    self.found = true;
                    let (tid, beg) = (self.tid, self.beg);
                    self.resume = Some(Resume { tid, beg, offset });
                }
                return Ok(true);
            }
        }
        self.done = true;
        Ok(false)
    }
}

fn read_bam(r: &mut BgzfReader, rec: &mut BamRec) -> io::Result<bool> {
    let Some(size) = r.read_u32()? else {
        return Ok(false);
    };
    let size = usize::try_from(size as i32).map_err(|_| bad_data("invalid BAM record size"))?;
    rec.data.clear();
    if r.read_append(&mut rec.data, size)? != size {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    rec.index_fields()?;
    Ok(true)
}

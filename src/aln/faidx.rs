//! Random access to (optionally BGZF compressed) FASTA files.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use super::bad_data;
use super::bgzf::BgzfReader;
use super::reader::with_suffix;

#[derive(Clone, Copy)]
struct Entry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

enum Src {
    Plain(BufReader<File>, u64),
    /// Reader and `(compressed, uncompressed)` block starts.
    Bgzf(Box<BgzfReader>, Vec<(u64, u64)>),
}

pub(crate) struct Faidx {
    entries: HashMap<Vec<u8>, Entry>,
    src: Src,
    /// Start of the line that `check_line` looked at last.
    checked: Option<u64>,
    /// Sequences that were asked for, but are not in the file.
    missing: HashSet<Vec<u8>>,
}

impl Faidx {
    /// Opens a FASTA file, creating the `.fai` index when there is none.
    pub(crate) fn open(path: &Path) -> io::Result<Self> {
        let mut magic = [0u8; 2];
        let gz = File::open(path)?.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b];
        let fai = with_suffix(path, ".fai");
        let entries = match File::open(&fai) {
            Ok(f) => parse_fai(BufReader::new(f))?,
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                let list = if gz {
                    let r = BgzfReader::new(File::open(path)?, 1);
                    build_fai(BufReader::new(r))?
                } else {
                    build_fai(BufReader::with_capacity(1 << 17, File::open(path)?))?
                };
                save_fai(&fai, &list);
                list.into_iter().rev().collect()
            }
            Err(e) => return Err(e),
        };
        let src = if gz {
            let mut r = BgzfReader::new(File::open(path)?, 4);
            let blocks = match File::open(with_suffix(path, ".gzi")) {
                Ok(f) => parse_gzi(BufReader::new(f)).map_err(|e| {
                    io::Error::new(e.kind(), format!("cannot read the .gzi index: {e}"))
                })?,
                Err(_) => r.scan_blocks()?,
            };
            Src::Bgzf(Box::new(r), blocks)
        } else {
            Src::Plain(BufReader::with_capacity(16 * 1024, File::open(path)?), 0)
        };
        Ok(Self {
            entries,
            src,
            checked: None,
            missing: HashSet::new(),
        })
    }

    /// The length of a sequence.
    pub(crate) fn len(&self, name: &[u8]) -> Option<u64> {
        self.entries.get(name).map(|e| e.len)
    }

    /// Prints a warning, once for each sequence and thread.
    pub(crate) fn warn_missing(&mut self, name: &[u8]) {
        if !self.missing.contains(name) {
            self.missing.insert(name.to_vec());
            eprintln!(
                "[W::faidx] sequence '{}' is not in the FASTA file; its SNPs without a given REF are left out",
                String::from_utf8_lossy(name)
            );
        }
    }

    pub(crate) fn contains(&self, name: &[u8]) -> bool {
        self.entries.contains_key(name)
    }

    /// The base at 0-based `pos`, `None` if the position does not exist.
    pub(crate) fn base(&mut self, name: &[u8], pos: i64) -> io::Result<Option<u8>> {
        let Some(&e) = self.entries.get(name) else {
            return Ok(None);
        };
        let Some(pos) = u64::try_from(pos).ok().filter(|&p| p < e.len) else {
            return Ok(None);
        };
        self.check_line(&e, pos)?;
        self.seek(e.file_offset(pos)?)?;
        let mut b = [0u8];
        self.read(&mut b)?;
        Ok(Some(b[0]).filter(u8::is_ascii_graphic))
    }

    /// Appends up to `len` bases from 0-based `beg` in upper case, stopping at
    /// the sequence end. `false` if there is no such sequence.
    pub(crate) fn fetch(
        &mut self,
        name: &[u8],
        beg: u64,
        len: usize,
        out: &mut Vec<u8>,
    ) -> io::Result<bool> {
        let Some(&e) = self.entries.get(name) else {
            return Ok(false);
        };
        let end = beg.saturating_add(len as u64).min(e.len);
        if beg >= end {
            return Ok(true);
        }
        // Between these two, whole lines are read.
        self.check_line(&e, beg)?;
        self.check_line(&e, end - 1)?;
        let had = out.len();
        let from = e.file_offset(beg)?;
        let mut left = e.file_offset(end - 1)? + 1 - from;
        self.seek(from)?;
        let mut buf = [0u8; 16 * 1024];
        while left > 0 {
            let k = left.min(buf.len() as u64) as usize;
            self.read(&mut buf[..k])?;
            // Whole lines at once: only line ends are not bases.
            for part in buf[..k].split(|b| !b.is_ascii_graphic()) {
                let at = out.len();
                out.extend_from_slice(part);
                out[at..].make_ascii_uppercase();
            }
            left -= k as u64;
        }
        if (out.len() - had) as u64 != end - beg {
            return Err(bad_data("FASTA index does not match the file"));
        }
        Ok(true)
    }

    /// Bases are found by their place in the line, so there must not be blanks
    /// between them. If there are, some of the bases of the line are after the
    /// place where they should end. Looks at the line with the base `pos`.
    fn check_line(&mut self, e: &Entry, pos: u64) -> io::Result<()> {
        let first = pos - pos % e.line_bases;
        let start = e.file_offset(first)?;
        if self.checked == Some(start) {
            return Ok(());
        }
        let bases = e.line_bases.min(e.len - first);
        let mut b = [0u8];
        // samtools 1.3 may take the end of a BGZF block for that of a line, and
        // the index may be older than the file.
        if start > 0 && (first == 0 || e.line_width > e.line_bases) {
            self.seek(start - 1)?;
            self.read(&mut b)?;
            if !matches!(b[0], b'\n' | b'\r') {
                return Err(bad_data(
                    "FASTA index does not match the file; delete the .fai file to make a new one",
                ));
            }
        }
        self.seek(start.saturating_add(bases))?;
        loop {
            match self.read(&mut b) {
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                got => got?,
            }
            if b[0].is_ascii_graphic() {
                // An index may also describe only the first part of a line.
                self.seek(start)?;
                let mut left = bases;
                let mut buf = [0u8; 4096];
                let mut clean = true;
                while left > 0 && clean {
                    let k = left.min(4096) as usize;
                    self.read(&mut buf[..k])?;
                    clean = buf[..k].iter().all(u8::is_ascii_graphic);
                    left -= k as u64;
                }
                if clean {
                    break;
                }
                return Err(bad_data("FASTA sequence contains blanks"));
            }
            if b[0] == b'\n' {
                break;
            }
        }
        self.checked = Some(start);
        Ok(())
    }

    fn seek(&mut self, to: u64) -> io::Result<()> {
        match &mut self.src {
            Src::Plain(r, at) => {
                match i64::try_from(i128::from(to) - i128::from(*at)) {
                    Ok(delta) => r.seek_relative(delta)?,
                    Err(_) => {
                        r.seek(SeekFrom::Start(to))?;
                    }
                }
                *at = to;
                Ok(())
            }
            Src::Bgzf(r, blocks) => {
                let i = blocks.partition_point(|b| b.1 <= to);
                let (c, u) = if i == 0 { (0, 0) } else { blocks[i - 1] };
                let mut left = to - u;
                // Up to two blocks: samtools 1.7 and 1.9 may list an empty block
                // in the place of the next one, and an offset can be at the end.
                if left > 0x20000 || c >= 1 << 48 {
                    return Err(bad_data("FASTA offset is outside of the .gzi index"));
                }
                r.seek_virtual(c << 16)?;
                // Remember where the data is, to skip empty blocks only once.
                if !r.fill()?.is_empty() && r.tell() >> 16 != c {
                    let real = (r.tell() >> 16, u);
                    match i.checked_sub(1) {
                        Some(i) => blocks[i] = real,
                        None => blocks.insert(0, real),
                    }
                }
                while left > 0 {
                    let n = r.fill()?.len().min(left as usize);
                    if n == 0 {
                        return Err(bad_data("FASTA offset is outside of the .gzi index"));
                    }
                    r.consume(n);
                    left -= n as u64;
                }
                Ok(())
            }
        }
    }

    fn read(&mut self, buf: &mut [u8]) -> io::Result<()> {
        self.read_raw(buf).map_err(|e| match e.kind() {
            // `check_line` needs the kind.
            kind @ io::ErrorKind::UnexpectedEof => {
                io::Error::new(kind, "the FASTA file ends before a position in its index")
            }
            _ => e,
        })
    }

    fn read_raw(&mut self, buf: &mut [u8]) -> io::Result<()> {
        match &mut self.src {
            Src::Plain(r, at) => {
                let got = r.read_exact(buf);
                // Also after an error, `at` has to be the real place.
                *at = match &got {
                    Ok(()) => *at + buf.len() as u64,
                    Err(_) => r.stream_position()?,
                };
                got
            }
            Src::Bgzf(r, _) => r.read_exact(buf),
        }
    }
}

impl Entry {
    fn file_offset(&self, pos: u64) -> io::Result<u64> {
        (pos / self.line_bases)
            .checked_mul(self.line_width)
            .and_then(|o| o.checked_add(self.offset))
            .and_then(|o| o.checked_add(pos % self.line_bases))
            .ok_or_else(|| bad_data("offset overflow in FASTA index"))
    }
}

fn parse_fai<R: BufRead>(mut src: R) -> io::Result<HashMap<Vec<u8>, Entry>> {
    let mut out = HashMap::new();
    let mut line = Vec::new();
    while super::sam::read_line(&mut src, &mut line)? {
        if line.is_empty() {
            continue;
        }
        // HTSlib takes any white space between the columns, but only tabs can
        // follow an empty name.
        let tabs = line.contains(&b'\t');
        let mut f = line
            .split(|b| {
                if tabs {
                    *b == b'\t'
                } else {
                    b.is_ascii_whitespace()
                }
            })
            .filter(|f| tabs || !f.is_empty());
        let name = f.next().unwrap_or_default().to_vec();
        let mut num = || {
            f.next()
                .and_then(|s| std::str::from_utf8(s).ok())
                .and_then(|s| s.trim().parse::<u64>().ok())
                .ok_or_else(|| bad_data("malformed FASTA index"))
        };
        let len = num()?;
        if len == 0 {
            // The rest has no meaning; samtools 1.3 and 1.7 write -1.
            out.entry(name).or_insert(Entry {
                len: 0,
                offset: 0,
                line_bases: 0,
                line_width: 0,
            });
            continue;
        }
        let e = Entry {
            len,
            offset: num()?,
            line_bases: num()?,
            line_width: num()?,
        };
        if e.len > 0 && (e.line_bases == 0 || e.line_width < e.line_bases) {
            return Err(bad_data("malformed FASTA index"));
        }
        out.entry(name).or_insert(e);
    }
    Ok(out)
}

/// What `build_fai` needs to know of a line.
#[derive(Default)]
struct Line {
    width: u64,
    /// Number of printable characters.
    bases: u64,
    /// The first word, if the line starts with `>`.
    name: Option<Vec<u8>>,
}

/// Looks at blocks first, for which the compiler can use SIMD.
fn find_newline(buf: &[u8]) -> Option<usize> {
    const N: usize = 64;
    let block = buf
        .chunks(N)
        .position(|c| c.iter().fold(false, |found, &b| found | (b == b'\n')))?;
    let i = buf[block * N..].iter().position(|&b| b == b'\n')?;
    Some(block * N + i)
}

/// Reads a line, which may be a whole chromosome, without keeping it.
fn read_line<R: BufRead>(src: &mut R) -> io::Result<Line> {
    let mut line = Line::default();
    let mut in_name = true;
    loop {
        let buf = match src.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            buf => buf?,
        };
        if buf.is_empty() {
            return Ok(line);
        }
        let end = find_newline(buf);
        let part = &buf[..end.map_or(buf.len(), |i| i + 1)];
        if line.width == 0 && part[0] == b'>' {
            line.name = Some(Vec::new());
        }
        if let Some(name) = &mut line.name {
            for &b in &part[usize::from(line.width == 0)..] {
                if !in_name {
                    break;
                }
                // Blanks may come before the name.
                if !b.is_ascii_whitespace() {
                    name.push(b);
                } else if !name.is_empty() || !matches!(b, b' ' | b'\t') {
                    in_name = false;
                }
            }
        }
        line.bases += part.iter().filter(|b| b.is_ascii_graphic()).count() as u64;
        line.width += part.len() as u64;
        let n = part.len();
        src.consume(n);
        if end.is_some() {
            return Ok(line);
        }
    }
}

fn build_fai<R: BufRead>(mut src: R) -> io::Result<Vec<(Vec<u8>, Entry)>> {
    let mut out: Vec<(Vec<u8>, Entry)> = Vec::new();
    let mut at = 0u64;
    // Set once a line shorter than the others was seen: it must be the last.
    let mut closed = false;
    loop {
        let Line { width, bases, name } = read_line(&mut src)?;
        if width == 0 {
            if out.iter().all(|(_, e)| e.len == 0) {
                return Err(bad_data("no sequences found in the FASTA file"));
            }
            return Ok(out);
        }
        at += width;
        if let Some(name) = name {
            out.push((
                name,
                Entry {
                    len: 0,
                    offset: at,
                    line_bases: 0,
                    line_width: 0,
                },
            ));
            closed = false;
            continue;
        }
        let Some((_, e)) = out.last_mut() else {
            if bases == 0 {
                continue;
            }
            return Err(bad_data("FASTA file does not start with '>'"));
        };
        if bases == 0 {
            closed = true;
            continue;
        }
        if closed {
            return Err(bad_data("FASTA sequence has lines of different length"));
        }
        if e.len == 0 {
            (e.line_bases, e.line_width) = (bases, width);
        } else if bases > e.line_bases {
            return Err(bad_data("FASTA sequence has lines of different length"));
        }
        closed = bases < e.line_bases || width != e.line_width;
        e.len += bases;
    }
}

/// Saves a new index next to the FASTA file. Failing to do so (for example in
/// a read-only directory) is harmless, as the index is already in memory.
fn save_fai(path: &PathBuf, list: &[(Vec<u8>, Entry)]) {
    let mut text = Vec::new();
    let mut seen = HashSet::new();
    for (name, e) in list {
        // As HTSlib does.
        if !seen.insert(name) {
            continue;
        }
        text.extend_from_slice(name);
        let _ = writeln!(
            text,
            "\t{}\t{}\t{}\t{}",
            e.len, e.offset, e.line_bases, e.line_width
        );
    }
    // Several threads may get here at once: publish a complete file atomically.
    let tmp = with_suffix(
        path,
        &format!(".{}.{:?}", std::process::id(), std::thread::current().id()),
    );
    if std::fs::write(&tmp, &text)
        .and_then(|()| std::fs::rename(&tmp, path))
        .is_err()
    {
        let _ = std::fs::remove_file(&tmp);
    }
}

fn parse_gzi<R: Read>(mut src: R) -> io::Result<Vec<(u64, u64)>> {
    let mut b = [0u8; 8];
    src.read_exact(&mut b)?;
    let n = u64::from_le_bytes(b);
    let mut out = Vec::new();
    let mut last = 0;
    for _ in 0..n {
        src.read_exact(&mut b)?;
        let c = u64::from_le_bytes(b);
        src.read_exact(&mut b)?;
        let u = u64::from_le_bytes(b);
        if u < last {
            return Err(bad_data("malformed .gzi index"));
        }
        last = u;
        out.push((c, u));
    }
    Ok(out)
}

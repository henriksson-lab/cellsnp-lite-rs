//! CRAM files: header, index and region queries.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::bad_data;
use super::cram_slice::{crc32, Compression, Cur, Slice, MULTI_REF};
use super::reader::{header_field, with_suffix, Header};
use super::record::BamRec;
use super::refseq::{RefFiles, RefInfo, RefWindow};
use super::sam::{open_text, read_line};
use crate::path_from_bytes;

/// Decoded slices kept for neighbouring queries.
const CACHED_SLICES: usize = 2;

/// The end marker is an empty container.
const EOF_MARKER: &[u8] = &[
    0x0f, 0, 0, 0, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0, 0, 0, 0, 1, 0, 0x05,
    0xbd, 0xd9, 0x4f, 0, 1, 0, 0x06, 0x06, 1, 0, 1, 0, 1, 0, 0xee, 0x63, 0x01, 0x4b,
];

/// Size of the file definition at the start.
const DEFINITION: u64 = 26;

/// One line of a `.crai` index.
struct IndexEntry {
    /// 1-based.
    start: i64,
    span: i64,
    offset: u64,
    /// Place of the slice in its container.
    landmark: i64,
}

impl IndexEntry {
    fn has_range(&self) -> bool {
        self.start > 0 && self.span > 0
    }

    /// 0-based, exclusive.
    fn end(&self) -> i64 {
        (self.start.saturating_sub(1)).saturating_add(self.span)
    }
}

/// The slices of one reference, by start and offset.
#[derive(Default)]
struct RefIndex {
    slices: Vec<IndexEntry>,
    /// For each slice, the last end of those up to it. Slices without a valid
    /// range count as endless.
    ends: Vec<i64>,
    /// The last end of all slices with a valid range. Those after the end of a
    /// FASTA sequence that is too short have none.
    last_end: Option<i64>,
    /// Offset of the last container.
    last_offset: u64,
}

impl RefIndex {
    fn finish(&mut self) {
        self.slices
            .sort_unstable_by_key(|e| (e.start, e.offset, e.landmark));
        let valid = self.slices.iter().filter(|e| e.has_range());
        self.last_end = valid.map(IndexEntry::end).max();
        self.last_offset = self.slices.iter().map(|e| e.offset).max().unwrap_or(0);
        let mut last = i64::MIN;
        self.ends.extend(self.slices.iter().map(|e| {
            last = last.max(if e.has_range() { e.end() } else { i64::MAX });
            last
        }));
    }

    /// The slices that overlap 0-based `[beg, end)`.
    fn hits(&self, beg: i64, end: i64, cut: Option<i64>) -> impl Iterator<Item = &IndexEntry> {
        // What ends at `cut` is of interest too; there is nothing after it.
        let min_end = cut.map_or(beg, |c| c.saturating_sub(1).min(beg));
        let from = self.ends.partition_point(|&e| e <= min_end);
        self.slices[from..]
            .iter()
            .take_while(move |e| !is_after(e.start, end))
            .filter(move |e| !is_before(e.start, e.span, beg, cut))
    }

    /// Offset of the first container to read for 0-based `[beg, end)`.
    fn first(&self, beg: i64, end: i64, cut: Option<i64>) -> Option<u64> {
        // samtools 1.3 may write spans that are too short, so begin with the
        // last slice that starts before the region, as HTSlib does.
        let n = self
            .slices
            .partition_point(|e| e.start <= beg.saturating_add(1));
        let last = n.checked_sub(1).map(|i| &self.slices[i]);
        let hits = self.hits(beg, end, cut);
        hits.chain(last).map(|e| e.offset).min()
    }

    /// Offsets of all containers to read for 0-based `[beg, end)`, the first one
    /// last.
    fn all(&self, beg: i64, end: i64, cut: Option<i64>) -> Vec<u64> {
        let mut out: Vec<u64> = self.hits(beg, end, cut).map(|e| e.offset).collect();
        out.extend(self.first(beg, end, cut));
        out.sort_unstable_by(|a, b| b.cmp(a));
        out.dedup();
        out
    }

    /// Whether a slice after that at `place` (offset, landmark) starts before
    /// 0-based `end`, if the starts do not decrease from slice to slice.
    fn has_later(&self, place: (u64, i64), end: i64) -> bool {
        let n = self.slices.partition_point(|e| !is_after(e.start, end));
        let last = n.checked_sub(1).map(|i| &self.slices[i]);
        last.is_some_and(|e| (e.offset, e.landmark) > place)
    }
}

struct CramIndex {
    refs: HashMap<i32, RefIndex>,
    /// Whether the slices are sorted by position. `samtools index` accepts files
    /// that are not, such as those joined with `samtools cat`.
    sorted: bool,
}

/// Whether slices, given by offset, landmark, reference and start, are sorted.
fn is_sorted(slices: &mut [(u64, i64, i32, i64)]) -> bool {
    // Reads without a place come last.
    let key =
        |&(_, _, tid, start): &(u64, i64, i32, i64)| (tid as u32, if tid < 0 { 0 } else { start });
    slices.sort_unstable_by_key(|s| (s.0, s.1, key(s)));
    let mut last = (0, 0);
    for slice in slices.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let (Some(first), Some(end)) = (slice.first(), slice.last()) else {
            continue;
        };
        let first = key(first);
        // The start may be missing.
        if first.0 < last.0 || (first.0 == last.0 && first.1 > 0 && first.1 < last.1) {
            return false;
        }
        last = last.max(key(end));
    }
    true
}

/// Loads the `.crai` index of a file if there is one.
fn load_index(path: &Path) -> io::Result<Option<CramIndex>> {
    for p in [with_suffix(path, ".crai"), path.with_extension("crai")] {
        if p.exists() {
            if p.metadata()?.len() == 0 {
                return Err(bad_data(format!("{}: the index is empty", p.display())));
            }
            let index = parse_index(&mut *open_text(&p)?)?;
            if index.is_none() {
                eprintln!(
                    "[W::load_index] {}: not used, as the reads are not sorted by position; please sort them",
                    p.display()
                );
            }
            return Ok(index);
        }
    }
    Ok(None)
}

/// Returns nothing if the reads inside a slice are shuffled. Then the index has a
/// line for each run of reads of one reference, with a wrong start, or samtools
/// has stopped there and the rest is missing.
fn parse_index(src: &mut dyn BufRead) -> io::Result<Option<CramIndex>> {
    let mut refs = HashMap::<i32, RefIndex>::new();
    let mut slices = Vec::new();
    let mut last: Option<(u64, i64, i32)> = None;
    let mut line = Vec::new();
    while read_line(src, &mut line)? {
        if line.is_empty() {
            continue;
        }
        let bad = || bad_data("malformed CRAM index");
        let mut f = [0i64; 6];
        let mut cols = line.split(|&b| b == b'\t');
        for v in &mut f {
            *v = cols
                .next()
                .and_then(|s| std::str::from_utf8(s).ok())
                .and_then(|s| s.trim().parse().ok())
                .ok_or_else(bad)?;
        }
        // -1 stands for reads without a place.
        let tid = i32::try_from(f[0]).ok().filter(|&t| t >= -1);
        let tid = tid.ok_or_else(bad)?;
        let offset = u64::try_from(f[3]).map_err(|_| bad())?;
        refs.entry(tid).or_default().slices.push(IndexEntry {
            start: f[1],
            span: f[2],
            offset,
            landmark: f[4],
        });
        if tid >= 0 {
            if last.is_some_and(|l| (l.0, l.1) == (offset, f[4]) && l.2 >= tid) {
                return Ok(None);
            }
            last = Some((offset, f[4], tid));
        }
        slices.push((offset, f[4], tid, f[1]));
    }
    refs.values_mut().for_each(RefIndex::finish);
    Ok(Some(CramIndex {
        refs,
        sorted: is_sorted(&mut slices),
    }))
}

/// Whether 1-based `start` and `span` are before, or after, 0-based `[beg, end)`.
/// If they end at `cut` or later, there may be reads that go on.
fn is_before(start: i64, span: i64, beg: i64, cut: Option<i64>) -> bool {
    let end = start.saturating_sub(1).saturating_add(span);
    start > 0 && span > 0 && end <= beg && cut.map_or(true, |c| end < c)
}
fn is_after(start: i64, end: i64) -> bool {
    start > end
}

struct ContainerHeader {
    offset: u64,
    tid: i32,
    start: i64,
    span: i64,
    landmarks: Vec<usize>,
    body: u64,
    size: u64,
}

impl ContainerHeader {
    fn read(file: &mut BufReader<File>, offset: u64, file_len: u64) -> io::Result<Self> {
        let raw = &mut Vec::new();
        file.seek(SeekFrom::Start(offset))?;
        let size = more(file, raw, 4)?;
        let size = i32::from_le_bytes([size[0], size[1], size[2], size[3]]);
        let size = u64::try_from(size).map_err(|_| bad_data("negative CRAM container size"))?;
        let tid = int(file, raw)?;
        let start = int(file, raw)?.into();
        let span = int(file, raw)?.into();
        int(file, raw)?;
        for _ in 0..2 {
            let first = more(file, raw, 1)?[0];
            more(file, raw, first.leading_ones() as usize)?;
        }
        int(file, raw)?;
        let mut landmarks = Vec::new();
        for _ in 0..int(file, raw)? {
            let at = usize::try_from(int(file, raw)?).ok();
            landmarks.push(
                at.filter(|&l| l as u64 <= size && landmarks.last().is_none_or(|&last| last < l))
                    .ok_or_else(|| bad_data("invalid CRAM landmarks"))?,
            );
        }
        let sum = crc32(raw).to_le_bytes();
        if more(file, raw, 4)? != sum {
            return Err(bad_data(
                "corrupt CRAM container header, or the index does not match the file",
            ));
        }
        let body = offset + raw.len() as u64;
        if size > file_len.saturating_sub(body) {
            return Err(bad_data("truncated CRAM container"));
        }
        Ok(Self {
            offset,
            tid,
            start,
            span,
            landmarks,
            body,
            size,
        })
    }

    fn read_body(&self, file: &mut BufReader<File>) -> io::Result<Vec<u8>> {
        file.seek(SeekFrom::Start(self.body))?;
        let mut out = Vec::with_capacity(self.size as usize);
        if file.take(self.size).read_to_end(&mut out)? as u64 != self.size {
            return Err(bad_data("truncated CRAM container"));
        }
        Ok(out)
    }

    fn next(&self) -> u64 {
        self.body + self.size
    }
}

/// Appends `n` bytes to `raw` and returns them.
fn more<'a>(file: &mut BufReader<File>, raw: &'a mut Vec<u8>, n: usize) -> io::Result<&'a [u8]> {
    let at = raw.len();
    raw.resize(at + n, 0);
    file.read_exact(&mut raw[at..])?;
    Ok(&raw[at..])
}

fn int(file: &mut BufReader<File>, raw: &mut Vec<u8>) -> io::Result<i32> {
    let at = raw.len();
    let first = more(file, raw, 1)?[0];
    more(file, raw, (first.leading_ones() as usize).min(4))?;
    Cur(&raw[at..]).itf8()
}

fn parse_md5(hex: &[u8]) -> Option<[u8; 16]> {
    let hex = std::str::from_utf8(hex).ok().filter(|h| h.len() == 32)?;
    u128::from_str_radix(hex, 16).ok().map(u128::to_be_bytes)
}

/// `samtools index` may leave a part of an index behind when it fails, so look
/// at the container that follows the last one of the index.
fn check_complete(
    index: &CramIndex,
    file: &mut BufReader<File>,
    data_start: u64,
    file_len: u64,
) -> io::Result<()> {
    let mut next = match index.refs.values().map(|r| r.last_offset).max() {
        // If it is damaged, this is reported when it is read.
        Some(last) => match ContainerHeader::read(file, last, file_len) {
            Ok(c) => c.next(),
            Err(_) => return Ok(()),
        },
        None => data_start,
    };
    while next < file_len {
        match ContainerHeader::read(file, next, file_len) {
            // An end marker, which can be in the middle.
            Ok(c) if c.landmarks.is_empty() => next = c.next(),
            Ok(c) if c.tid >= 0 || c.tid == MULTI_REF => {
                return Err(bad_data(
                    "the CRAM index lists only a part of the file; please make a new one",
                ))
            }
            _ => break,
        }
    }
    Ok(())
}

/// What the readers of a file share.
pub(crate) struct CramMeta {
    path: PathBuf,
    file_len: u64,
    /// Offset of the first container with reads.
    data_start: u64,
    index: Option<CramIndex>,
    read_groups: Vec<Vec<u8>>,
    refs: Arc<RefFiles>,
}

impl CramMeta {
    pub(crate) fn load(path: &Path, refseq: Option<&Path>, out: &mut Header) -> io::Result<Self> {
        let index = load_index(path)?;
        let mut file = BufReader::new(File::open(path)?);
        let file_len = file.get_ref().metadata()?.len();
        let mut refs = index.iter().flat_map(|i| i.refs.values());
        if refs.any(|r| r.last_offset >= file_len) {
            return Err(bad_data(
                "the CRAM file is truncated, or the index does not match it",
            ));
        }
        let mut definition = [0u8; 6];
        file.read_exact(&mut definition)?;
        if definition[4] != 3 {
            return Err(bad_data(format!(
                "CRAM version {}.{} is not supported, only 3.0 and 3.1; convert the file with samtools",
                definition[4], definition[5]
            )));
        }
        let first = ContainerHeader::read(&mut file, DEFINITION, file_len)?;
        let block = Cur(&first.read_body(&mut file)?).header_block(0)?;
        let mut text = Cur(&block);
        let n = text.take(4)?;
        let n = i32::from_le_bytes([n[0], n[1], n[2], n[3]]);
        let n = usize::try_from(n).map_err(|_| bad_data("invalid CRAM header"))?;
        let text = text.take(n)?;
        let lines = || {
            text.split(|&b| b == b'\n')
                .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        };
        let mut seqs = Vec::new();
        let mut read_groups = Vec::new();
        for line in lines() {
            if line.starts_with(b"@SQ\t") {
                out.add_sq_line(line)?;
                let local = header_field(line, b"UR:").and_then(|v| {
                    // As in HTSlib, `file://` is not special.
                    let v = path_from_bytes(v.strip_prefix(b"file:").unwrap_or(v));
                    Some(v).filter(|p| p.is_file())
                });
                if let (Some(name), Some(&len)) = (out.names.last(), out.lens.last()) {
                    let name = name.clone();
                    let md5 = header_field(line, b"M5:").and_then(parse_md5);
                    seqs.push(RefInfo {
                        name,
                        len,
                        md5,
                        local,
                    });
                }
            } else if line.starts_with(b"@RG\t") {
                read_groups.push(header_field(line, b"ID:").unwrap_or_default().to_vec());
            }
        }
        for line in lines().filter(|l| l.starts_with(b"@SQ\t")) {
            out.add_alt_names(line);
        }
        if let Some(index) = &index {
            check_complete(index, &mut file, first.next(), file_len)?;
            if !index.sorted {
                eprintln!(
                    "[W::sam_open] '{}' is not sorted by position; please sort it",
                    path.display()
                );
            }
        }
        let mut tail = Vec::new();
        file.seek(SeekFrom::Start(
            file_len.saturating_sub(EOF_MARKER.len() as u64),
        ))?;
        file.read_to_end(&mut tail)?;
        if tail != EOF_MARKER {
            eprintln!(
                "[W::sam_open] EOF marker is absent in '{}'. The input is probably truncated",
                path.display()
            );
        }
        Ok(Self {
            path: path.to_path_buf(),
            file_len,
            data_start: first.next(),
            refs: Arc::new(RefFiles::new(refseq, seqs)),
            index,
            read_groups,
        })
    }

    pub(crate) fn is_indexed(&self) -> bool {
        self.index.is_some()
    }

    /// Whether nothing of a region can follow after reads beyond it.
    fn is_sorted(&self) -> bool {
        self.index.as_ref().is_some_and(|i| i.sorted)
    }
}

/// A container whose data were read.
struct Loaded {
    offset: u64,
    body: Vec<u8>,
    compression: Compression,
}

type Records = Arc<Vec<BamRec>>;

/// One range for each reference, in the order of the first reads.
fn ranges(records: &[BamRec]) -> Vec<(i32, i64, i64)> {
    let mut out: Vec<(i32, i64, i64)> = Vec::new();
    let mut places = HashMap::new();
    let mut at = 0;
    for r in records {
        if out.get(at).map(|o| o.0) != Some(r.tid) {
            at = *places.entry(r.tid).or_insert(out.len());
        }
        match out.get_mut(at) {
            Some((_, beg, end)) => {
                *beg = r.pos.min(*beg);
                *end = r.end_pos().max(*end);
            }
            None => out.push((r.tid, r.pos, r.end_pos())),
        }
    }
    out
}

pub(crate) struct CramReader {
    meta: Arc<CramMeta>,
    file: BufReader<File>,
    refs: RefWindow,
    /// The region that is asked for.
    tid: i32,
    beg: i64,
    end: i64,
    /// See `find_cut`.
    cut: Option<i64>,
    /// A reference and its length in the FASTA file, if that is too short.
    short: Option<(i32, Option<i64>)>,
    /// Offset of the next container, `None` at the end.
    next: Option<u64>,
    /// If the index is not sorted, the offsets of the containers after that, the
    /// next one last.
    todo: Option<Vec<u64>>,
    /// The current container and the number of its next slice.
    container: Option<ContainerHeader>,
    slice: usize,
    loaded: Option<Loaded>,
    cache: VecDeque<((u64, usize), Records)>,
    /// What the slices with several references cover: reference, start, end.
    /// They are kept together, as many small allocations fragment the heap.
    ranges: HashMap<(u64, usize), std::ops::Range<usize>>,
    all_ranges: Vec<(i32, i64, i64)>,
    current: Records,
    at: usize,
}

impl CramReader {
    /// Opens a file; `pages` is the size of the reference cache.
    pub(crate) fn open(meta: Arc<CramMeta>, pages: usize) -> io::Result<Self> {
        Ok(Self {
            file: BufReader::new(File::open(&meta.path)?),
            refs: RefWindow::new(meta.refs.clone(), pages),
            meta,
            tid: -1,
            beg: 0,
            end: 0,
            cut: None,
            short: None,
            next: None,
            todo: None,
            container: None,
            slice: 0,
            loaded: None,
            cache: VecDeque::new(),
            ranges: HashMap::new(),
            all_ranges: Vec::new(),
            current: Records::default(),
            at: 0,
        })
    }

    /// As HTSlib does, uses the index only to find the first container.
    pub(crate) fn query(&mut self, tid: i32, beg: i64, end: i64) -> io::Result<()> {
        (self.tid, self.beg, self.end) = (tid, beg, end);
        self.current = Records::default();
        self.at = 0;
        self.slice = usize::MAX;
        self.cut = self.find_cut()?;
        let cut = self.cut;
        self.todo = None;
        self.next = match &self.meta.index {
            None => Some(self.meta.data_start),
            Some(index) => index.refs.get(&tid).and_then(|r| {
                if index.sorted {
                    return r.first(beg, end, cut);
                }
                let mut todo = r.all(beg, end, cut);
                let first = todo.pop();
                self.todo = Some(todo);
                first
            }),
        };
        Ok(())
    }

    /// samtools ends slices where the FASTA sequence ends, also if that is
    /// shorter than in the header and reads go on. So do not skip slices that end
    /// there or later, nor those with the last end, as the FASTA file may be
    /// another one now. Returns the first such end if it is before the region.
    fn find_cut(&mut self) -> io::Result<Option<i64>> {
        if self.tid < 0 || self.beg <= 0 {
            return Ok(None);
        }
        let short = match self.short {
            Some((tid, len)) if tid == self.tid => len,
            _ => self.meta.refs.short_len(self.tid)?,
        };
        self.short = Some((self.tid, short));
        let index = self.meta.index.as_ref();
        let last = index
            .and_then(|i| i.refs.get(&self.tid))
            .and_then(|r| r.last_end);
        let cut = short.into_iter().chain(last).min();
        Ok(cut.filter(|end| *end <= self.beg))
    }

    /// The next record of the slices that `query` selected; callers filter.
    pub(crate) fn next(&mut self) -> io::Result<Option<&BamRec>> {
        while self.at >= self.current.len() {
            self.at = 0;
            self.current = Records::default();
            let slices = self.container.as_ref().map_or(0, |c| c.landmarks.len());
            if self.slice < slices {
                self.slice += 1;
                self.current = self.read_slice(self.slice - 1)?;
                if self.is_done() {
                    self.slice = usize::MAX;
                    self.next = None;
                }
            } else if !self.next_container()? {
                return Ok(None);
            }
        }
        self.at += 1;
        Ok(self.current.get(self.at - 1))
    }

    /// Whether a sorted file has nothing of interest after the current slice.
    fn is_done(&self) -> bool {
        self.meta.is_sorted()
            && self.current.last().is_some_and(|r| {
                r.tid < 0 || r.tid > self.tid || (r.tid == self.tid && r.pos >= self.end)
            })
            && !self.has_later()
    }

    /// Whether the index has more of the region after the current container. This
    /// is so for some files that are not sorted, but look so in the index.
    fn has_later(&self) -> bool {
        let index = self.meta.index.as_ref();
        let slices = index.and_then(|i| i.refs.get(&self.tid));
        let at = self.container.as_ref().map_or((0, 0), |c| {
            let slice = self.slice.checked_sub(1).and_then(|i| c.landmarks.get(i));
            (c.offset, slice.map_or(0, |&l| l as i64))
        });
        slices.is_some_and(|s| s.has_later(at, self.end))
    }

    /// Goes to the next container that may have reads of the region.
    fn next_container(&mut self) -> io::Result<bool> {
        while let Some(offset) = self.next.filter(|&o| o != self.meta.file_len) {
            if offset > self.meta.file_len {
                return Err(bad_data("CRAM index points past the end of the file"));
            }
            if self.container.as_ref().map(|c| c.offset) != Some(offset) {
                self.container = None;
                let c = ContainerHeader::read(&mut self.file, offset, self.meta.file_len)?;
                self.container = Some(c);
            }
            let Some(c) = &self.container else { break };
            self.next = match &mut self.todo {
                None => Some(c.next()),
                // The next one can be far away.
                Some(todo) => todo.pop(),
            };
            self.slice = usize::MAX;
            if c.landmarks.is_empty() {
                // `samtools cat` can leave end markers in the middle.
                continue;
            }
            if c.tid == self.tid && c.landmarks.len() > 1 && !self.meta.is_sorted() {
                // In files that are not sorted, samtools writes the start of the
                // first slice, which need not be the lowest.
                self.slice = 0;
                return Ok(true);
            }
            if c.tid == self.tid || c.tid == MULTI_REF {
                if c.tid == self.tid && is_after(c.start, self.end) {
                    if self.meta.is_sorted() {
                        break;
                    }
                } else if c.tid == MULTI_REF || !is_before(c.start, c.span, self.beg, self.cut) {
                    self.slice = 0;
                    return Ok(true);
                }
            } else if self.meta.is_sorted() && (c.tid > self.tid || c.tid < 0) {
                break;
            }
        }
        self.next = None;
        Ok(false)
    }

    fn read_slice(&mut self, i: usize) -> io::Result<Records> {
        let Some(c) = &self.container else {
            return Ok(Records::default());
        };
        let key = (c.offset, i);
        if let Some(r) = self.ranges.get(&key) {
            let ranges = self.all_ranges.get(r.clone()).unwrap_or_default();
            // This slice was read before: skip it if it has nothing to offer.
            let hit = |&(tid, beg, end): &(i32, i64, i64)| {
                tid == self.tid && beg < self.end && end > self.beg
            };
            if !ranges.iter().any(hit) {
                let past = |&(tid, beg, _): &(i32, i64, i64)| {
                    tid < 0 || tid > self.tid || (tid == self.tid && beg >= self.end)
                };
                if self.meta.is_sorted() && ranges.last().is_some_and(past) && !self.has_later() {
                    self.slice = usize::MAX;
                    self.next = None;
                }
                return Ok(Records::default());
            }
        }
        if let Some((_, s)) = self.cache.iter().find(|(k, _)| *k == key) {
            return Ok(s.clone());
        }
        if self.loaded.as_ref().map(|l| l.offset) != Some(c.offset) {
            self.loaded = None;
            let body = c.read_body(&mut self.file)?;
            self.loaded = Some(Loaded {
                offset: c.offset,
                compression: Compression::parse(&body)?,
                body,
            });
        }
        let Some(l) = &mut self.loaded else {
            return Ok(Records::default());
        };
        let slice = Slice::parse(l.body.get(c.landmarks[i]..).unwrap_or_default())?;
        if slice.tid != MULTI_REF
            && (slice.tid != self.tid
                || is_before(slice.start, slice.span, self.beg, self.cut)
                || is_after(slice.start, self.end))
        {
            return Ok(Records::default());
        }
        if self.cache.len() >= CACHED_SLICES {
            // Make room first, to not hold more than needed.
            self.cache.pop_front();
        }
        let records = slice.decode(&mut l.compression, &mut self.refs, &self.meta.read_groups)?;
        if slice.tid == MULTI_REF {
            let from = self.all_ranges.len();
            self.all_ranges.extend(ranges(&records));
            self.ranges.insert(key, from..self.all_ranges.len());
        }
        let records = Arc::new(records);
        self.cache.push_back((key, records.clone()));
        Ok(records)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsorted_indexes_are_noticed() {
        let sorted = |s: &[(u64, i64, i32, i64)]| is_sorted(&mut s.to_vec());
        assert!(sorted(&[]));
        assert!(sorted(&[
            (9, 0, -1, 0),
            (5, 1, 1, 3),
            (5, 0, 1, 1),
            (5, 0, 0, 8)
        ]));
        assert!(sorted(&[(1, 0, 0, 7), (2, 0, 0, 0), (3, 0, 0, 7)]));
        assert!(sorted(&[(1, 0, 0, 7), (2, 0, -1, 9), (3, 0, -1, 2)]));
        assert!(!sorted(&[(1, 0, 0, 7), (2, 0, 0, 6)]));
        assert!(!sorted(&[(1, 0, 1, 1), (2, 0, 0, 6)]));
        assert!(!sorted(&[(1, 0, -1, 0), (2, 0, 0, 6)]));
    }

    #[test]
    fn indexes_of_shuffled_slices_are_not_used() {
        let used = |mut text: &[u8]| parse_index(&mut text).unwrap().is_some();
        assert!(used(
            b"0\t1\t9\t50\t7\t9\n1\t1\t9\t50\t7\t9\n-1\t0\t1\t50\t7\t9\n"
        ));
        assert!(used(
            b"1\t5\t9\t50\t7\t9\n1\t1\t9\t50\t8\t9\n0\t1\t9\t90\t7\t9\n"
        ));
        assert!(used(b"-1\t0\t1\t50\t7\t9\n0\t1\t9\t50\t7\t9\n"));
        assert!(!used(b"1\t1\t9\t50\t7\t9\n0\t1\t9\t50\t7\t9\n"));
        assert!(!used(b"0\t1\t9\t50\t7\t9\n0\t4\t9\t50\t7\t9\n"));
    }

    /// The index must select the same container as a plain scan.
    #[test]
    fn index_lookup_is_the_same_as_a_scan() {
        let mut x = 1u32;
        let mut random = |n: u32| {
            x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            i64::from((x >> 8) % n)
        };
        for _ in 0..3000 {
            let slices: Vec<(i64, i64, u64)> = (0..random(9))
                .map(|i| (random(30) - 1, random(12) - 1, (random(3) * 10 + i) as u64))
                .collect();
            let mut index = RefIndex::default();
            index.slices.extend(slices.iter().map(|s| IndexEntry {
                start: s.0,
                span: s.1,
                offset: s.2,
                landmark: 0,
            }));
            index.finish();
            for beg in 0..45 {
                let end = beg + 1 + random(6);
                let valid = slices.iter().filter(|s| s.0 > 0 && s.1 > 0);
                let last_end = valid.map(|s| s.0 - 1 + s.1).max();
                assert_eq!(index.last_end, last_end);
                let cut = last_end.filter(|e| *e <= beg);
                let hits = slices
                    .iter()
                    .filter(|s| !is_before(s.0, s.1, beg, cut) && !is_after(s.0, end));
                let last = slices.iter().filter(|s| s.0 <= beg + 1);
                let last = last.max_by_key(|s| (s.0, s.2));
                let want = hits.chain(last).map(|s| s.2).min();
                assert_eq!(index.first(beg, end, cut), want, "{slices:?} {beg} {end}");
                let mut all = index.all(beg, end, cut);
                assert_eq!(all.last().copied(), want);
                assert!(all.windows(2).all(|w| w[0] > w[1]));
                all.reverse();
                let hits = slices
                    .iter()
                    .filter(|s| !is_before(s.0, s.1, beg, cut) && !is_after(s.0, end));
                for hit in hits {
                    assert!(all.contains(&hit.2), "{slices:?} {beg} {end}");
                }
            }
        }
    }
}

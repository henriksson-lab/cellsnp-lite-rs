//! Reference sequences for decoding CRAM.
//!
//! Only a window of the sequence is held in memory. The FASTA files are shared
//! between all readers, so each is opened and indexed once.

use std::collections::{HashMap, HashSet};
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError, Weak};

use md5::{Digest, Md5};

use super::faidx::Faidx;
use super::{bad_data, is_emfile};

/// Slices are checked in steps of at most this many bases.
const MAX_WINDOW: usize = 1 << 24;

/// Size of the pieces that are kept for slices that are not checked.
const PAGE: u64 = 1 << 13;

/// An open FASTA file and the MD5 sums of its sequences, as far as known.
struct Fasta {
    file: Mutex<Faidx>,
    sums: Mutex<HashMap<SeqPart, [[u8; 16]; 2]>>,
}

/// The name of a sequence and the number of bases to look at.
type SeqPart = (Vec<u8>, u64);
type SharedFasta = Arc<Fasta>;

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

static OPEN: Mutex<Vec<(PathBuf, Weak<Fasta>)>> = Mutex::new(Vec::new());

fn open_shared(path: &Path) -> io::Result<SharedFasta> {
    let mut open = lock(&OPEN);
    open.retain(|(_, f)| f.strong_count() > 0);
    if let Some(f) = open
        .iter()
        .find(|(p, _)| p == path)
        .and_then(|(_, f)| f.upgrade())
    {
        return Ok(f);
    }
    let f = Arc::new(Fasta {
        file: Mutex::new(Faidx::open(path)?),
        sums: Mutex::default(),
    });
    open.push((path.to_path_buf(), Arc::downgrade(&f)));
    Ok(f)
}

/// One reference sequence of a CRAM file.
pub(crate) struct RefInfo {
    pub(crate) name: Vec<u8>,
    pub(crate) len: i64,
    pub(crate) md5: Option<[u8; 16]>,
    /// Local file named by the `UR` header field.
    pub(crate) local: Option<PathBuf>,
}

/// Where the reference sequences of a CRAM file come from.
pub(crate) struct RefFiles {
    fasta: Option<PathBuf>,
    seqs: Vec<RefInfo>,
    /// Files used so far, which stay open, or why they are of no use.
    used: Mutex<Vec<(PathBuf, Result<SharedFasta, String>)>>,
    /// References that `check_whole` has looked at.
    checked: Mutex<HashSet<i32>>,
    /// Whether there was a warning; one is enough.
    warned: AtomicBool,
}

impl RefFiles {
    pub(crate) fn new(fasta: Option<&Path>, seqs: Vec<RefInfo>) -> Self {
        Self {
            fasta: fasta.map(Path::to_path_buf),
            seqs,
            used: Mutex::new(Vec::new()),
            checked: Mutex::default(),
            warned: AtomicBool::new(false),
        }
    }

    fn file(&self, path: &Path) -> io::Result<SharedFasta> {
        let mut used = lock(&self.used);
        if let Some((_, f)) = used.iter().find(|(p, _)| p == path) {
            return f.clone().map_err(io::Error::other);
        }
        let f = match open_shared(path) {
            // This may work later.
            Err(e) if is_emfile(&e) => return Err(e),
            f => f.map_err(|e| e.to_string()),
        };
        used.push((path.to_path_buf(), f.clone()));
        f.map_err(io::Error::other)
    }

    fn info(&self, tid: i32) -> io::Result<&RefInfo> {
        usize::try_from(tid)
            .ok()
            .and_then(|t| self.seqs.get(t))
            .ok_or_else(|| bad_data("invalid reference number in CRAM"))
    }

    /// The file with a sequence: like in HTSlib the one that the header names, and
    /// that of `-f` only if the former cannot be opened or lacks the sequence.
    ///
    /// All bases of a sequence come from this file, whatever is wrong with it. A
    /// file that does not fit is reported, but never replaced by the other one.
    fn source<'a>(&'a self, info: &'a RefInfo) -> io::Result<(&'a Path, SharedFasta)> {
        let mut why = None;
        for path in info.local.iter().chain(&self.fasta) {
            match self.file(path) {
                Ok(f) if lock(&f.file).contains(&info.name) => return Ok((path, f)),
                Ok(_) => {}
                Err(e) if is_emfile(&e) => return Err(e),
                Err(e) => why = Some(format!("; {}: {e}", path.display())),
            }
        }
        Err(bad_data(format!(
            "CRAM needs the reference sequence of '{}'; pass the FASTA file that was used to make it with -f{}",
            String::from_utf8_lossy(&info.name),
            why.unwrap_or_default()
        )))
    }

    /// Reads up to `len` bases from 0-based `beg`; fewer at the sequence end.
    fn read(&self, tid: i32, beg: u64, len: usize, out: &mut Vec<u8>) -> io::Result<()> {
        let info = self.info(tid)?;
        let (path, f) = self.source(info)?;
        let got = lock(&f.file).fetch(&info.name, beg, len, out);
        match got {
            Ok(true) => Ok(()),
            Ok(false) => Err(bad_data("the reference sequence is gone")),
            Err(e) if is_emfile(&e) => Err(e),
            Err(e) => Err(bad_data(format!(
                "cannot read the reference sequence of '{}' from {}: {e}",
                String::from_utf8_lossy(&info.name),
                path.display()
            ))),
        }
    }

    /// The length of a sequence in the FASTA file, if less than the header says.
    pub(crate) fn short_len(&self, tid: i32) -> io::Result<Option<i64>> {
        let info = self.info(tid)?;
        match self.source(info) {
            Ok((_, f)) => Ok(lock(&f.file)
                .len(&info.name)
                .and_then(|n| i64::try_from(n).ok())
                .filter(|n| *n < info.len)),
            Err(e) if is_emfile(&e) => Err(e),
            // Reported when bases are needed.
            Err(_) => Ok(None),
        }
    }

    /// To be called for references of slices without an MD5 sum. Warns if the
    /// sequence is not the one that the header describes. This is no error, as
    /// samtools may keep the sum of a BAM file when it uses another FASTA file.
    pub(crate) fn check_whole(&self, tid: i32) -> io::Result<()> {
        if self.warned.load(Ordering::Relaxed) || lock(&self.checked).contains(&tid) {
            return Ok(());
        }
        let info = self.info(tid)?;
        let (path, f) = self.source(info)?;
        let what = match &info.md5 {
            Some(md5) => match f.has_md5(&info.name, info.len.max(0) as u64, md5) {
                Ok(true) => None,
                Err(e) if is_emfile(&e) => return Err(e),
                _ => Some("does not have the MD5 sum given in the CRAM header"),
            },
            None => self
                .short_len(tid)?
                .map(|_| "is shorter than the CRAM header says"),
        };
        lock(&self.checked).insert(tid);
        if let Some(what) = what {
            if !self.warned.swap(true, Ordering::Relaxed) {
                eprintln!(
                    "[W::cram] the sequence of '{}' in {} {what}; results are wrong if it is not the one that was used to make the CRAM file",
                    String::from_utf8_lossy(&info.name),
                    path.display()
                );
            }
        }
        Ok(())
    }
}

impl Fasta {
    /// Whether a whole sequence, or its first `len` bases, have this MD5 sum.
    fn has_md5(&self, name: &[u8], len: u64, md5: &[u8; 16]) -> io::Result<bool> {
        const STEP: u64 = 1 << 20;
        // Held all the time, so that other threads wait for the result.
        let mut sums = lock(&self.sums);
        let key = (name.to_vec(), len);
        if let Some(sums) = sums.get(&key) {
            return Ok(sums.contains(md5));
        }
        let mut sum = Md5::new();
        let mut prefix = None;
        let mut at = 0;
        let mut part = Vec::new();
        loop {
            part.clear();
            if !lock(&self.file).fetch(name, at, STEP as usize, &mut part)? {
                return Ok(false);
            }
            let end = at + part.len() as u64;
            if (at..end).contains(&len) {
                let first = &part[..(len - at) as usize];
                prefix = Some(sum.clone().chain_update(first).finalize().into());
            }
            sum.update(&part);
            at = end;
            if (part.len() as u64) < STEP {
                break;
            }
        }
        let whole = sum.finalize().into();
        let both = [whole, prefix.unwrap_or(whole)];
        sums.insert(key, both);
        Ok(both.contains(md5))
    }
}

struct Page {
    seq: Vec<u8>,
    /// Time of the last use.
    used: u64,
}

/// The parts of the reference that are in memory: a window with the bases of the
/// slice that was checked last, and pages for everything else, as the exons of a
/// read can be far apart.
pub(crate) struct RefWindow {
    files: Arc<RefFiles>,
    /// By reference and number.
    pages: HashMap<(i32, u64), Page>,
    max_pages: usize,
    time: u64,
    tid: i32,
    beg: u64,
    /// Bases asked for; `seq` is shorter at the end of a sequence.
    len: usize,
    seq: Vec<u8>,
}

impl RefWindow {
    pub(crate) fn new(files: Arc<RefFiles>, max_pages: usize) -> Self {
        Self {
            files,
            pages: HashMap::new(),
            max_pages,
            time: 0,
            tid: -1,
            beg: 0,
            len: 0,
            seq: Vec::new(),
        }
    }

    fn load(&mut self, tid: i32, beg: u64, len: usize) -> io::Result<()> {
        if self.holds(tid, beg) && len <= self.len - (beg - self.beg) as usize {
            return Ok(());
        }
        self.len = 0;
        self.seq.clear();
        self.files.read(tid, beg, len, &mut self.seq)?;
        (self.tid, self.beg, self.len) = (tid, beg, len);
        Ok(())
    }

    fn holds(&self, tid: i32, pos: u64) -> bool {
        tid == self.tid && pos >= self.beg && pos - self.beg < self.len as u64
    }

    fn page(&mut self, tid: i32, number: u64) -> io::Result<&[u8]> {
        self.time += 1;
        let key = (tid, number);
        if !self.pages.contains_key(&key) {
            let mut seq = Vec::with_capacity(PAGE as usize);
            if self.pages.len() >= self.max_pages {
                let oldest = self.pages.iter().min_by_key(|p| p.1.used);
                if let Some(page) = oldest.map(|p| *p.0).and_then(|k| self.pages.remove(&k)) {
                    seq = page.seq;
                    seq.clear();
                }
            }
            let beg = number.saturating_mul(PAGE);
            self.files.read(tid, beg, PAGE as usize, &mut seq)?;
            self.pages.insert(key, Page { seq, used: 0 });
        }
        let time = self.time;
        Ok(self.pages.get_mut(&key).map_or(&[], |page| {
            page.used = time;
            &page.seq
        }))
    }

    /// Appends `len` bases from 0-based `pos`, `N` beyond the sequence end.
    pub(crate) fn append(
        &mut self,
        tid: i32,
        mut pos: u64,
        mut len: usize,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        while len > 0 {
            let (have, n) = if self.holds(tid, pos) {
                let from = (pos - self.beg) as usize;
                let have = self.seq.get(from..).unwrap_or_default();
                (have, len.min(self.len - from))
            } else {
                let from = (pos % PAGE) as usize;
                let have = self.page(tid, pos / PAGE)?.get(from..).unwrap_or_default();
                (have, len.min(PAGE as usize - from))
            };
            let have = &have[..n.min(have.len())];
            out.extend_from_slice(have);
            out.resize(out.len() + n - have.len(), b'N');
            pos += n as u64;
            len -= n;
        }
        Ok(())
    }

    /// Whether the `len` bases from 0-based `pos` have this MD5 sum, with or
    /// without those beyond the end of the sequence according to the header.
    fn matches(&mut self, tid: i32, pos: u64, len: u64, md5: &[u8; 16]) -> io::Result<bool> {
        let whole = pos.saturating_add(len);
        let end = whole.min(self.files.info(tid)?.len.max(0) as u64);
        Ok(end <= pos
            || self.has_md5(tid, pos, end, md5)?
            || (end < whole && self.has_md5(tid, pos, whole, md5)?))
    }

    fn has_md5(&mut self, tid: i32, pos: u64, end: u64, md5: &[u8; 16]) -> io::Result<bool> {
        let mut sum = Md5::new();
        let mut at = pos;
        while at < end {
            let n = (end - at).min(MAX_WINDOW as u64);
            self.load(tid, at, n as usize)?;
            let have = self.seq.get((at - self.beg) as usize..).unwrap_or_default();
            sum.update(&have[..have.len().min(n as usize)]);
            if have.len() < n as usize {
                break;
            }
            at += n;
        }
        Ok(sum.finalize()[..] == md5[..])
    }

    /// Checks the bases that a slice refers to.
    pub(crate) fn check(&mut self, tid: i32, pos: u64, len: u64, md5: &[u8; 16]) -> io::Result<()> {
        if self.matches(tid, pos, len, md5)? {
            return Ok(());
        }
        let info = self.files.info(tid)?;
        Err(bad_data(format!(
            "the reference sequence of '{}' in {} is not the one that was used to make the CRAM file (MD5 sums differ)",
            String::from_utf8_lossy(&info.name),
            self.files.source(info)?.0.display()
        )))
    }

    /// See `RefFiles::check_whole`.
    pub(crate) fn check_whole(&self, tid: i32) -> io::Result<()> {
        self.files.check_whole(tid)
    }

    /// Length of a sequence according to the header.
    pub(crate) fn ref_len(&self, tid: i32) -> i64 {
        self.files.info(tid).map_or(i64::MAX, |i| i.len)
    }

    /// Whether bases that match up to `end` contradict the end of their slice.
    /// Slices may end early at the end of a FASTA sequence that is too short.
    pub(crate) fn is_beyond(&self, tid: i32, end: i64, slice_end: i64) -> io::Result<bool> {
        Ok(end.min(self.files.info(tid)?.len) > slice_end
            && self.files.short_len(tid)? != Some(slice_end))
    }
}

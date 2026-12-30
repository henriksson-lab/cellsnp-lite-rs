//! Buffered plain or BGZF files (`jfile.c`).

use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, ErrorKind, Read, Write};
use std::path::PathBuf;

use flate2::Compression;

use crate::aln::bgzf::{BgzfReader, BgzfWriter};
use crate::{
    mirror_bytes, path_from_bytes, truncate_nul_path, unlink_path, KString, EOF, TMP_BUFSIZE,
};

#[doc(hidden)]
#[derive(Default)]
#[allow(private_interfaces)]
pub enum Io {
    #[default]
    Closed,
    Read(BufReader<File>),
    ReadZip(Box<BgzfReader>),
    Write(File),
    WriteZip(Box<BgzfWriter>),
}

/// A buffered output or input file.
///
/// Write errors are sticky: once one happened, `jf_close` reports it even if
/// the return value of the write itself was not checked.
#[derive(Default)]
pub struct jfile_t {
    pub fn_: Option<PathBuf>,
    pub fm: Option<String>,
    pub is_zip: bool,
    pub is_tmp: bool,
    pub is_open: bool,
    /// Data not handed to the file yet.
    pub buf: Vec<u8>,
    pub bufsize: usize,
    #[doc(hidden)]
    pub io: Io,
    #[doc(hidden)]
    pub failed: bool,
    /// Why the last open failed.
    #[doc(hidden)]
    pub error: Option<io::Error>,
}

impl std::fmt::Debug for jfile_t {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("jfile_t")
            .field("fn_", &self.fn_)
            .field("fm", &self.fm)
            .field("is_zip", &self.is_zip)
            .field("is_tmp", &self.is_tmp)
            .field("is_open", &self.is_open)
            .finish_non_exhaustive()
    }
}

pub type JF_ZFILE = jfile_t;

pub fn jf_gzgets(buf: &mut [u8], len: i32, fp: &mut dyn Read) -> Option<String> {
    let n = usize::try_from(len).ok()?.min(buf.len());
    let mut used = 0;
    while used + 1 < n {
        match fp.read(&mut buf[used..=used]) {
            Ok(0) => break,
            Ok(_) => {
                used += 1;
                if buf[used - 1] == b'\n' {
                    break;
                }
            }
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(_) => return None,
        }
    }
    if used == 0 {
        return None;
    }
    buf[used] = 0;
    Some(buf[..used].iter().map(|&b| b as char).collect())
}

/// Reads one line, without its line feed, from an unbuffered reader.
pub fn jf_bgzf_gets(fp: &mut dyn Read, s: &mut KString) -> i32 {
    let mut saw = false;
    let mut byte = [0u8; 1];
    loop {
        match fp.read(&mut byte) {
            Ok(0) => return if saw { 0 } else { EOF },
            Ok(_) => {
                saw = true;
                if byte[0] == b'\n' {
                    return 0;
                }
                s.s.push(byte[0] as char);
            }
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(_) => return EOF,
        }
    }
}

pub fn jf_init() -> jfile_t {
    jfile_t {
        bufsize: TMP_BUFSIZE,
        ..jfile_t::default()
    }
}

pub fn jf_destroy(mut p: jfile_t) {
    jf_close(&mut p);
}

pub fn jf_set_bufsize(p: &mut jfile_t, bufsize: usize) {
    p.bufsize = bufsize;
}

pub fn jf_isopen(p: &jfile_t) -> i32 {
    p.is_open as i32
}

fn open_io(p: &jfile_t, fm: &str) -> io::Result<Io> {
    let path = p
        .fn_
        .as_ref()
        .ok_or_else(|| io::Error::from(ErrorKind::InvalidInput))?;
    let path = truncate_nul_path(path);
    let mut opts = OpenOptions::new();
    match fm.as_bytes().first() {
        // Update mode: overwrites the start of an existing file.
        Some(b'r') if fm.contains('+') => opts.write(true),
        Some(b'r') => {
            let mut file = opts.read(true).open(&path)?;
            // Like bgzf_open, accept files that are not compressed at all.
            if p.is_zip {
                let mut magic = [0u8; 2];
                let gz = match file.read_exact(&mut magic) {
                    Ok(()) => magic == [0x1f, 0x8b],
                    Err(e) if e.kind() == ErrorKind::UnexpectedEof => false,
                    Err(e) => return Err(e),
                };
                file = opts.open(&path)?;
                if gz {
                    return Ok(Io::ReadZip(Box::new(BgzfReader::new(file, 1))));
                }
            }
            return Ok(Io::Read(BufReader::with_capacity(64 * 1024, file)));
        }
        Some(b'w') => opts.write(true).truncate(true),
        Some(b'a') => opts.append(true),
        _ => return Err(ErrorKind::InvalidInput.into()),
    };
    if fm.contains('x') {
        // create_new() rules out truncate().
        opts.truncate(false).create_new(true);
    } else if !fm.starts_with('r') {
        opts.create(true);
    }
    let file = opts.open(path)?;
    Ok(if p.is_zip {
        // Temporary files are read back once, so favour speed over size.
        let level = if p.is_tmp {
            Compression::fast()
        } else {
            Compression::default()
        };
        Io::WriteZip(Box::new(BgzfWriter::new(file, level)))
    } else {
        Io::Write(file)
    })
}

/// Returns 1 on success, 0 if the file is open already and -1 on failure.
/// The reason why the last open failed, as the end of a message.
pub(crate) fn open_error(f: &jfile_t) -> String {
    f.error
        .as_ref()
        .map_or_else(String::new, |e| format!(": {e}"))
}

pub fn jf_open(p: &mut jfile_t, mode: Option<&str>) -> i32 {
    if p.is_open {
        return 0;
    }
    let fm = mode.or(p.fm.as_deref()).unwrap_or("r");
    let fm = fm.split('\0').next().unwrap_or_default();
    match open_io(p, fm) {
        Ok(io) => {
            p.io = io;
            p.is_open = true;
            p.failed = false;
            p.error = None;
            1
        }
        Err(e) => {
            p.error = Some(e);
            -1
        }
    }
}

pub fn jf_zopen(fn_: &str, fm: &str) -> JF_ZFILE {
    let mut p = jf_init();
    p.fn_ = Some(path_from_bytes(&mirror_bytes(fn_)));
    p.fm = Some(fm.chars().take_while(|&ch| ch != '\0').collect());
    p.is_zip = true;
    let _ = jf_open(&mut p, None);
    p
}

pub fn jf_zclose(zfp: &mut JF_ZFILE) -> i32 {
    jf_close(zfp)
}

pub fn jf_zread(zfp: &mut JF_ZFILE, buf: &mut [u8], len: usize) -> isize {
    jf_read(zfp, buf, len)
}

pub fn jf_zgetln(zfp: &mut JF_ZFILE, ks: &mut KString) -> i32 {
    jf_getln(zfp, ks)
}

pub fn jf_zwrite(zfp: &mut JF_ZFILE, buf: &[u8], len: usize) -> i32 {
    jf_write(zfp, buf, len)
}

fn read_some(io: &mut Io, buf: &mut [u8]) -> io::Result<usize> {
    loop {
        let r = match io {
            Io::Read(r) => r.read(buf),
            Io::ReadZip(r) => r.read(buf),
            _ => return Err(ErrorKind::Unsupported.into()),
        };
        match r {
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            r => return r,
        }
    }
}

/// Reads up to `len` bytes; 0 at end of file and -1 on failure.
pub fn jf_read(p: &mut jfile_t, buf: &mut [u8], len: usize) -> isize {
    let n = len.min(buf.len());
    match read_some(&mut p.io, &mut buf[..n]) {
        Ok(n) => n as isize,
        Err(_) => -1,
    }
}

/// Replaces `line` by the next line without its line feed; `false` at the end.
pub(crate) fn read_line(p: &mut jfile_t, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    let n = match &mut p.io {
        Io::Read(r) => r.read_until(b'\n', line)?,
        Io::ReadZip(r) => loop {
            let avail = r.fill()?;
            if avail.is_empty() {
                break line.len();
            }
            match avail.iter().position(|&b| b == b'\n') {
                Some(i) => {
                    line.extend_from_slice(&avail[..=i]);
                    r.consume(i + 1);
                    break line.len();
                }
                None => {
                    line.extend_from_slice(avail);
                    let k = avail.len();
                    r.consume(k);
                }
            }
        },
        _ => return Err(ErrorKind::Unsupported.into()),
    };
    if line.last() == Some(&b'\n') {
        line.pop();
    }
    Ok(n > 0)
}

/// Appends the next line to `s`; `EOF` at the end of the file or on failure.
pub fn jf_getln(p: &mut jfile_t, s: &mut KString) -> i32 {
    let mut line = Vec::new();
    match read_line(p, &mut line) {
        Ok(true) => {
            s.s.extend(line.iter().map(|&b| b as char));
            0
        }
        _ => EOF,
    }
}

pub fn jf_flush(p: &mut jfile_t) -> i32 {
    if p.buf.is_empty() {
        return 0;
    }
    let r = match &mut p.io {
        Io::Write(f) => f.write_all(&p.buf),
        Io::WriteZip(w) => w.write_all(&p.buf),
        _ => Err(ErrorKind::Unsupported.into()),
    };
    p.buf.clear();
    if r.is_err() {
        p.failed = true;
        return EOF;
    }
    0
}

/// Buffers raw bytes; `false` if writing out a full buffer failed.
#[inline]
pub(crate) fn put_bytes(p: &mut jfile_t, b: &[u8]) -> bool {
    p.buf.extend_from_slice(b);
    p.buf.len() < p.bufsize || jf_flush(p) == 0
}

/// Writes text that is already formatted, up to its first NUL.
pub fn jf_printf(p: &mut jfile_t, text: &str) -> i32 {
    jf_puts(text, p)
}

pub fn jf_putc(c: i32, p: &mut jfile_t) -> i32 {
    if put_bytes(p, &[c as u8]) {
        i32::from(c as u8)
    } else {
        EOF
    }
}

pub fn jf_putc_(c: i32, p: &mut jfile_t) -> i32 {
    if put_bytes(p, &[c as u8]) {
        1
    } else {
        EOF
    }
}

pub fn jf_puts(s: &str, p: &mut jfile_t) -> i32 {
    let b = mirror_bytes(s);
    if put_bytes(p, &b) {
        b.len() as i32
    } else {
        EOF
    }
}

pub fn jf_write(p: &mut jfile_t, buf: &[u8], len: usize) -> i32 {
    let n = len.min(buf.len());
    if put_bytes(p, &buf[..n]) {
        n as i32
    } else {
        EOF
    }
}

/// Closes a file that was written to. Network file systems may only notice now
/// that the disk is full, which is lost if a `File` is just dropped.
#[cfg(unix)]
#[allow(unsafe_code)]
fn close_file(file: File) -> io::Result<()> {
    use std::os::fd::IntoRawFd;
    // SAFETY: into_raw_fd() gives up the ownership, so it is closed only here.
    if unsafe { libc::close(file.into_raw_fd()) } == 0 {
        return Ok(());
    }
    match io::Error::last_os_error() {
        // The file is closed nevertheless.
        e if e.kind() == ErrorKind::Interrupted => Ok(()),
        e => Err(e),
    }
}

#[cfg(not(unix))]
fn close_file(file: File) -> io::Result<()> {
    drop(file);
    Ok(())
}

/// Writes pending data and closes the file. Returns `EOF` if this or any
/// earlier write failed.
pub fn jf_close(p: &mut jfile_t) -> i32 {
    if !p.is_open {
        return 0;
    }
    jf_flush(p);
    let closed = match std::mem::take(&mut p.io) {
        Io::Write(f) => close_file(f),
        Io::WriteZip(w) => w.finish().and_then(close_file),
        _ => Ok(()),
    };
    p.failed |= closed.is_err();
    p.is_open = false;
    // Finished jobs wait for the merge; do not keep their buffers.
    p.buf = Vec::new();
    if std::mem::take(&mut p.failed) {
        EOF
    } else {
        0
    }
}

pub fn jf_remove(p: &mut jfile_t) -> i32 {
    let Some(path) = p.fn_.as_ref() else {
        return -1;
    };
    match unlink_path(truncate_nul_path(path)) {
        Ok(()) => 1,
        Err(e) if e.kind() == ErrorKind::NotFound => 0,
        Err(_) => -1,
    }
}

pub fn jf_remove_all(fs: &mut [jfile_t], n: i32) -> i32 {
    let Some(fs) = fs.get_mut(..n.max(0) as usize) else {
        return -1;
    };
    let mut removed = 0;
    for f in fs {
        let ret = jf_remove(f);
        if ret < 0 {
            return -1;
        }
        removed += ret;
    }
    removed
}

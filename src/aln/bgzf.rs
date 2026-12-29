//! BGZF reading (with a block cache for random access) and writing.

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};
use std::path::Path;

use flate2::{Compress, Compression, Crc, Decompress, FlushCompress, FlushDecompress, Status};

use super::bad_data;

/// Maximum uncompressed size of one BGZF block.
const MAX_BLOCK: usize = 0x10000;
/// Payload put in each written block, as in HTSlib.
const WRITE_BLOCK: usize = 0xff00;
/// The empty block that marks the end of a BGZF file.
pub(crate) const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

struct Block {
    /// File offset of the block, `u64::MAX` for an unused slot.
    start: u64,
    /// File offset of the following block.
    next: u64,
    data: Vec<u8>,
    tick: u64,
}

pub(crate) struct BgzfReader {
    inner: BufReader<File>,
    inner_pos: u64,
    slots: Vec<Block>,
    capacity: usize,
    cur: usize,
    off: usize,
    /// Offset of the block to load once the current one is used up.
    next: u64,
    tick: u64,
    cdata: Vec<u8>,
    inflate: Decompress,
}

impl BgzfReader {
    /// `cache_blocks` is the number of uncompressed blocks kept for reuse.
    pub(crate) fn new(file: File, cache_blocks: usize) -> Self {
        Self {
            inner: BufReader::with_capacity(32 * 1024, file),
            inner_pos: 0,
            slots: Vec::new(),
            capacity: cache_blocks.max(1),
            cur: usize::MAX,
            off: 0,
            next: 0,
            tick: 0,
            cdata: Vec::new(),
            inflate: Decompress::new(false),
        }
    }

    fn move_to(&mut self, pos: u64) -> io::Result<()> {
        if pos != self.inner_pos {
            match i64::try_from(i128::from(pos) - i128::from(self.inner_pos)) {
                Ok(delta) => self.inner.seek_relative(delta)?,
                Err(_) => {
                    self.inner.seek(SeekFrom::Start(pos))?;
                }
            }
            self.inner_pos = pos;
        }
        Ok(())
    }

    /// Reads the raw block at `pos` into `self.cdata`, returning
    /// `(block size, start of the deflate data)`; `None` at end of file.
    fn read_raw(&mut self, pos: u64) -> io::Result<Option<(usize, usize)>> {
        self.move_to(pos)?;
        self.cdata.clear();
        let got = (&mut self.inner).take(12).read_to_end(&mut self.cdata)?;
        self.inner_pos += got as u64;
        if got == 0 {
            return Ok(None);
        }
        let h = &self.cdata;
        if got < 12 || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || h[3] & 4 == 0 {
            if got >= 4 && h[..3] == [0x1f, 0x8b, 8] && h[3] & 4 == 0 {
                return Err(bad_data(
                    "the file is compressed with gzip; please use bgzip instead",
                ));
            }
            return Err(bad_data("invalid BGZF block header"));
        }
        let xlen = usize::from(u16::from_le_bytes([h[10], h[11]]));
        let got = (&mut self.inner)
            .take(xlen as u64)
            .read_to_end(&mut self.cdata)?;
        self.inner_pos += got as u64;
        if got != xlen {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let mut extra = &self.cdata[12..];
        let mut bsize = None;
        while extra.len() >= 4 {
            let len = usize::from(u16::from_le_bytes([extra[2], extra[3]]));
            let Some(body) = extra.get(4..4 + len) else {
                break;
            };
            if extra[0] == b'B' && extra[1] == b'C' && len == 2 {
                bsize = Some(usize::from(u16::from_le_bytes([body[0], body[1]])) + 1);
                break;
            }
            extra = &extra[4 + len..];
        }
        let head = 12 + xlen;
        let bsize = bsize.ok_or_else(|| bad_data("gzip data is not BGZF"))?;
        if bsize < head + 8 {
            return Err(bad_data("invalid BGZF block size"));
        }
        let want = bsize - head;
        let got = (&mut self.inner)
            .take(want as u64)
            .read_to_end(&mut self.cdata)?;
        self.inner_pos += got as u64;
        if got != want {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        Ok(Some((bsize, head)))
    }

    /// Makes the block at `pos` current. Returns `false` at end of file.
    fn load(&mut self, pos: u64) -> io::Result<bool> {
        self.off = 0;
        self.tick += 1;
        if let Some(i) = self.slots.iter().position(|b| b.start == pos) {
            self.slots[i].tick = self.tick;
            self.next = self.slots[i].next;
            self.cur = i;
            return Ok(true);
        }
        self.cur = usize::MAX;
        self.next = pos;
        let Some((bsize, head)) = self.read_raw(pos)? else {
            return Ok(false);
        };
        let tail = &self.cdata[bsize - 8..bsize];
        let crc = u32::from_le_bytes([tail[0], tail[1], tail[2], tail[3]]);
        let isize = u32::from_le_bytes([tail[4], tail[5], tail[6], tail[7]]) as usize;
        if isize > MAX_BLOCK {
            return Err(bad_data("oversized BGZF block"));
        }
        let slot = if self.slots.len() < self.capacity {
            self.slots.push(Block {
                start: u64::MAX,
                next: 0,
                data: Vec::new(),
                tick: 0,
            });
            self.slots.len() - 1
        } else {
            let mut oldest = 0;
            for (i, b) in self.slots.iter().enumerate() {
                if b.tick < self.slots[oldest].tick {
                    oldest = i;
                }
            }
            oldest
        };
        let block = &mut self.slots[slot];
        block.start = u64::MAX;
        block.data.resize(isize, 0);
        self.inflate.reset(false);
        let status = self
            .inflate
            .decompress(
                &self.cdata[head..bsize - 8],
                &mut block.data,
                FlushDecompress::Finish,
            )
            .map_err(|e| bad_data(format!("BGZF inflate failed: {e}")))?;
        // An empty output buffer can stop inflate before it reports the end.
        if self.inflate.total_out() != isize as u64 || (status != Status::StreamEnd && isize != 0) {
            return Err(bad_data("BGZF block has an unexpected length"));
        }
        let mut sum = Crc::new();
        sum.update(&block.data);
        if sum.sum() != crc {
            return Err(bad_data("BGZF checksum mismatch"));
        }
        block.start = pos;
        block.next = pos + bsize as u64;
        block.tick = self.tick;
        self.next = block.next;
        self.cur = slot;
        Ok(true)
    }

    /// The unread part of the current block; empty only at end of file.
    pub(crate) fn fill(&mut self) -> io::Result<&[u8]> {
        while self
            .slots
            .get(self.cur)
            .map_or(true, |b| self.off >= b.data.len())
        {
            if !self.load(self.next)? {
                return Ok(&[]);
            }
        }
        Ok(&self.slots[self.cur].data[self.off..])
    }

    pub(crate) fn consume(&mut self, n: usize) {
        self.off += n;
    }

    /// Appends up to `n` bytes to `out`, returning how many were available.
    pub(crate) fn read_append(&mut self, out: &mut Vec<u8>, n: usize) -> io::Result<usize> {
        let mut left = n;
        while left > 0 {
            let avail = self.fill()?;
            if avail.is_empty() {
                break;
            }
            let k = avail.len().min(left);
            out.extend_from_slice(&avail[..k]);
            self.consume(k);
            left -= k;
        }
        Ok(n - left)
    }

    /// Reads exactly four bytes, or `None` when already at end of file.
    pub(crate) fn read_u32(&mut self) -> io::Result<Option<u32>> {
        let mut b = [0u8; 4];
        let mut n = 0;
        while n < 4 {
            let k = self.read(&mut b[n..])?;
            if k == 0 {
                break;
            }
            n += k;
        }
        match n {
            0 => Ok(None),
            4 => Ok(Some(u32::from_le_bytes(b))),
            _ => Err(io::ErrorKind::UnexpectedEof.into()),
        }
    }

    /// Current virtual offset.
    pub(crate) fn tell(&self) -> u64 {
        match self.slots.get(self.cur) {
            Some(b) if self.off < b.data.len() => (b.start << 16) | self.off as u64,
            _ => self.next << 16,
        }
    }

    pub(crate) fn seek_virtual(&mut self, voff: u64) -> io::Result<()> {
        let (start, off) = (voff >> 16, (voff & 0xffff) as usize);
        let same = self.slots.get(self.cur).is_some_and(|b| b.start == start);
        if !same && !self.load(start)? {
            return if off == 0 {
                Ok(())
            } else {
                Err(bad_data("virtual offset is past the end of the file"))
            };
        }
        if off > self.slots[self.cur].data.len() {
            return Err(bad_data("virtual offset is past the end of its block"));
        }
        self.off = off;
        Ok(())
    }

    /// Whether the file ends with the empty block that marks its end.
    pub(crate) fn has_eof_marker(path: &Path) -> io::Result<bool> {
        let mut file = File::open(path)?;
        let len = file.metadata()?.len();
        let mut tail = [0u8; EOF_BLOCK.len()];
        let Some(at) = len.checked_sub(tail.len() as u64) else {
            return Ok(false);
        };
        file.seek(SeekFrom::Start(at))?;
        file.read_exact(&mut tail)?;
        Ok(tail == EOF_BLOCK)
    }

    /// Lists `(compressed, uncompressed)` start offsets of all blocks but the
    /// first, i.e. the content of a `.gzi` index.
    pub(crate) fn scan_blocks(&mut self) -> io::Result<Vec<(u64, u64)>> {
        let mut out = Vec::new();
        let (mut pos, mut upos) = (0u64, 0u64);
        while let Some((bsize, _)) = self.read_raw(pos)? {
            let t = &self.cdata[bsize - 4..bsize];
            pos += bsize as u64;
            upos += u64::from(u32::from_le_bytes([t[0], t[1], t[2], t[3]]));
            out.push((pos, upos));
        }
        Ok(out)
    }
}

impl Read for BgzfReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let avail = self.fill()?;
        let n = avail.len().min(buf.len());
        buf[..n].copy_from_slice(&avail[..n]);
        self.consume(n);
        Ok(n)
    }
}

pub(crate) struct BgzfWriter {
    inner: File,
    buf: Vec<u8>,
    out: Vec<u8>,
    deflate: Compress,
}

impl BgzfWriter {
    pub(crate) fn new(inner: File, level: Compression) -> Self {
        Self {
            inner,
            buf: Vec::with_capacity(WRITE_BLOCK),
            out: Vec::with_capacity(MAX_BLOCK),
            deflate: Compress::new(level, false),
        }
    }

    fn write_block(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        self.out.clear();
        self.out.extend_from_slice(&EOF_BLOCK[..18]);
        self.deflate.reset();
        let status = self
            .deflate
            .compress_vec(&self.buf, &mut self.out, FlushCompress::Finish)
            .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;
        if status != Status::StreamEnd || self.out.len() + 8 > MAX_BLOCK {
            // Incompressible data: fall back to one stored deflate block.
            self.out.truncate(18);
            let n = self.buf.len() as u16;
            self.out.push(1);
            self.out.extend_from_slice(&n.to_le_bytes());
            self.out.extend_from_slice(&(!n).to_le_bytes());
            self.out.extend_from_slice(&self.buf);
        }
        let mut sum = Crc::new();
        sum.update(&self.buf);
        self.out.extend_from_slice(&sum.sum().to_le_bytes());
        self.out
            .extend_from_slice(&(self.buf.len() as u32).to_le_bytes());
        let bsize = (self.out.len() - 1) as u16;
        self.out[16..18].copy_from_slice(&bsize.to_le_bytes());
        self.buf.clear();
        self.inner.write_all(&self.out)
    }

    /// Flushes everything and writes the end-of-file marker.
    pub(crate) fn finish(mut self) -> io::Result<File> {
        self.write_block()?;
        self.inner.write_all(&EOF_BLOCK)?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

impl Write for BgzfWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let mut rest = data;
        while !rest.is_empty() {
            let k = rest.len().min(WRITE_BLOCK - self.buf.len());
            self.buf.extend_from_slice(&rest[..k]);
            rest = &rest[k..];
            if self.buf.len() == WRITE_BLOCK {
                self.write_block()?;
            }
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.write_block()?;
        self.inner.flush()
    }
}

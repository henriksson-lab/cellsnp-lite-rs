//! A BAM record kept in its encoded form, validated when it is loaded.

use std::io;

use super::bad_data;

pub(crate) const CMATCH: u32 = 0;
pub(crate) const CINS: u32 = 1;
pub(crate) const CDEL: u32 = 2;
pub(crate) const CREF_SKIP: u32 = 3;
pub(crate) const CSOFT_CLIP: u32 = 4;
pub(crate) const CEQUAL: u32 = 7;
pub(crate) const CDIFF: u32 = 8;

pub(crate) const FUNMAP: u16 = 4;

/// Size of the fixed part of an encoded record.
pub(crate) const FIXED: usize = 32;

/// The operation consumes both query and reference.
#[inline]
pub(crate) fn is_match(op: u32) -> bool {
    op == CMATCH || op == CEQUAL || op == CDIFF
}

/// The operation consumes the reference.
#[inline]
pub(crate) fn consumes_ref(op: u32) -> bool {
    is_match(op) || op == CDEL || op == CREF_SKIP
}

#[derive(Debug, Default, Clone)]
pub(crate) struct BamRec {
    /// Encoded record without its leading block size.
    pub(crate) data: Vec<u8>,
    pub(crate) tid: i32,
    pub(crate) pos: i64,
    pub(crate) mapq: u8,
    pub(crate) flag: u16,
    pub(crate) l_seq: usize,
    n_cigar: usize,
    cigar_off: usize,
    seq_off: usize,
    aux_off: usize,
}

#[inline]
fn le32(d: &[u8], at: usize) -> u32 {
    match d.get(at..at + 4) {
        Some(b) => u32::from_le_bytes([b[0], b[1], b[2], b[3]]),
        None => 0,
    }
}

impl BamRec {
    /// Decodes and validates the layout of `self.data`.
    pub(crate) fn index_fields(&mut self) -> io::Result<()> {
        let d = &self.data;
        if d.len() < FIXED {
            return Err(bad_data("truncated BAM record"));
        }
        self.tid = le32(d, 0) as i32;
        self.pos = i64::from(le32(d, 4) as i32);
        let l_name = usize::from(d[8]);
        self.mapq = d[9];
        self.n_cigar = usize::from(u16::from_le_bytes([d[12], d[13]]));
        self.flag = u16::from_le_bytes([d[14], d[15]]);
        self.l_seq = usize::try_from(le32(d, 16) as i32)
            .map_err(|_| bad_data("negative sequence length in BAM record"))?;
        self.cigar_off = FIXED + l_name;
        self.seq_off = self.cigar_off + 4 * self.n_cigar;
        self.aux_off = self.seq_off + self.l_seq.div_ceil(2) + self.l_seq;
        if l_name == 0 || self.aux_off > d.len() {
            return Err(bad_data("inconsistent field lengths in BAM record"));
        }
        self.use_long_cigar()?;
        self.check_query_len()
    }

    fn check_query_len(&self) -> io::Result<()> {
        if self.n_cigar > 0 && self.l_seq > 0 && self.flag & FUNMAP == 0 {
            let query_len: i64 = (0..self.n_cigar)
                .map(|i| self.cigar(i))
                .filter(|&(op, _)| is_match(op) || op == CINS || op == CSOFT_CLIP)
                .map(|(_, l)| l)
                .sum();
            if query_len != self.l_seq as i64 {
                return Err(bad_data("CIGAR and sequence lengths differ"));
            }
        }
        Ok(())
    }

    /// CIGARs of more than 65535 operations live in the `CG:B,I` tag, leaving
    /// a `<l_seq>S<ref_len>N` placeholder behind. Some tools also write this to
    /// SAM and CRAM files. Returns whether there was one.
    fn use_long_cigar(&mut self) -> io::Result<bool> {
        if self.n_cigar == 0 || self.tid < 0 || self.pos < 0 {
            return Ok(false);
        }
        let first = le32(&self.data, self.cigar_off);
        if first & 0xf != CSOFT_CLIP || (first >> 4) as usize != self.l_seq {
            return Ok(false);
        }
        let corrupt = || bad_data("corrupt optional fields in BAM record");
        let mut at = self.aux_off;
        // Fewer than three bytes cannot be a field; HTSlib ignores them too.
        let ty = loop {
            if self.data.len() < at + 3 {
                return Ok(false);
            }
            let next = self.aux_end(at).ok_or_else(corrupt)?;
            if self.data[at..at + 2] == *b"CG" {
                break self.data[at + 2];
            }
            at = next;
        };
        at += 3;
        if ty != b'B' || self.data.get(at) != Some(&b'I') {
            return Ok(false);
        }
        let n = le32(&self.data, at + 1) as usize;
        if n >= self.n_cigar && n < 1 << 29 && at + 5 + 4 * n <= self.data.len() {
            self.n_cigar = n;
            self.cigar_off = at + 5;
            return Ok(true);
        }
        Ok(false)
    }

    #[inline]
    pub(crate) fn n_cigar(&self) -> usize {
        self.n_cigar
    }

    /// The `(operation, length)` pair at `i`, which must be in range.
    #[inline]
    pub(crate) fn cigar(&self, i: usize) -> (u32, i64) {
        let c = le32(&self.data, self.cigar_off + 4 * i);
        (c & 0xf, i64::from(c >> 4))
    }

    #[inline]
    pub(crate) fn ref_len(&self) -> i64 {
        (0..self.n_cigar)
            .map(|i| self.cigar(i))
            .filter(|&(op, _)| consumes_ref(op))
            .map(|(_, l)| l)
            .sum()
    }

    /// End of the alignment (exclusive); one base past `pos` if nothing aligns.
    pub(crate) fn end_pos(&self) -> i64 {
        let len = if self.flag & FUNMAP != 0 {
            0
        } else {
            self.ref_len()
        };
        self.pos + len.max(1)
    }

    /// The 4-bit base code at query position `i`.
    #[inline]
    pub(crate) fn base(&self, i: usize) -> Option<u8> {
        if i >= self.l_seq {
            return None;
        }
        let b = *self.data.get(self.seq_off + i / 2)?;
        Some(if i % 2 == 0 { b >> 4 } else { b & 0xf })
    }

    #[inline]
    pub(crate) fn qual(&self, i: usize) -> Option<u8> {
        if i >= self.l_seq {
            return None;
        }
        self.data
            .get(self.seq_off + self.l_seq.div_ceil(2) + i)
            .copied()
    }

    /// End of the field at `at`, unless it is corrupt.
    fn aux_end(&self, at: usize) -> Option<usize> {
        let d = &self.data;
        let ty = *d.get(at + 2)?;
        let at = at + 3;
        let len = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => d.get(at..)?.iter().position(|&b| b == 0)? + 1,
            b'B' => {
                let size = match d.get(at)? {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                d.get(at + 1..at + 5)?;
                5 + size * le32(d, at + 1) as usize
            }
            _ => return None,
        };
        at.checked_add(len).filter(|&end| end <= d.len())
    }

    /// Type and payload offset of the first field named `tag`.
    fn aux_find(&self, tag: [u8; 2]) -> Option<(u8, usize)> {
        let d = &self.data;
        let mut at = self.aux_off;
        loop {
            let h = d.get(at..at + 3)?;
            if h[..2] == tag {
                return Some((h[2], at + 3));
            }
            at = self.aux_end(at)?;
        }
    }

    /// Number of bases that are aligned to the reference.
    pub(crate) fn n_aligned(&self) -> i64 {
        (0..self.n_cigar())
            .map(|i| self.cigar(i))
            .filter(|&(op, _)| is_match(op))
            .map(|(_, len)| len)
            .sum()
    }

    /// The value of a string (`Z` or `H`) field.
    #[inline]
    pub(crate) fn aux_str(&self, tag: [u8; 2]) -> Option<&[u8]> {
        let (ty, at) = self.aux_find(tag)?;
        if ty != b'Z' && ty != b'H' {
            return None;
        }
        let v = self.data.get(at..)?;
        Some(&v[..v.iter().position(|&b| b == 0)?])
    }
}

/// Encodes a record; used for SAM and CRAM input.
pub(crate) struct RecBuilder<'a> {
    pub(crate) tid: i32,
    pub(crate) pos: i64,
    pub(crate) mapq: u8,
    pub(crate) flag: u16,
    pub(crate) cigar: &'a [u32],
    /// 4-bit codes, one per byte.
    pub(crate) seq: &'a [u8],
    /// Empty when qualities are missing.
    pub(crate) qual: &'a [u8],
    /// Tag, type and value. The value is kept for strings, and as in BAM files
    /// for type `B`; other types only say that the field is there.
    pub(crate) aux: &'a [([u8; 2], u8, Vec<u8>)],
}

impl RecBuilder<'_> {
    pub(crate) fn build(&self, rec: &mut BamRec) -> io::Result<()> {
        if !self.qual.is_empty() && self.qual.len() != self.seq.len() {
            return Err(bad_data("sequence and quality lengths differ"));
        }
        let d = &mut rec.data;
        d.clear();
        // Only the layout fields computed below are used for built records, so
        // the fixed part (and the 16-bit CIGAR count in it) stays zero.
        d.resize(FIXED, 0);
        d.extend_from_slice(b"*\0");
        rec.tid = self.tid;
        rec.pos = self.pos;
        rec.mapq = self.mapq;
        rec.flag = self.flag;
        rec.l_seq = self.seq.len();
        rec.n_cigar = self.cigar.len();
        rec.cigar_off = d.len();
        for c in self.cigar {
            d.extend_from_slice(&c.to_le_bytes());
        }
        rec.seq_off = d.len();
        d.extend(
            self.seq
                .chunks(2)
                .map(|p| (p[0] << 4) | p.get(1).copied().unwrap_or(0) & 0xf),
        );
        if self.qual.is_empty() {
            d.resize(d.len() + self.seq.len(), 0xff);
        } else {
            d.extend_from_slice(self.qual);
        }
        rec.aux_off = d.len();
        for (tag, ty, value) in self.aux {
            d.extend_from_slice(tag);
            if *ty == b'Z' || *ty == b'H' {
                d.push(*ty);
                d.extend(value.iter().take_while(|&&b| b != 0));
            } else if *ty == b'B' {
                d.push(*ty);
                d.extend(value);
                continue;
            } else {
                d.push(b'A');
            }
            d.push(0);
        }
        if rec.use_long_cigar()? {
            rec.check_query_len()?;
        }
        Ok(())
    }
}

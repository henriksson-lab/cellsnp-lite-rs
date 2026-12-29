//! BAI and CSI binning indexes.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

use super::bad_data;

struct Bin {
    id: u32,
    /// Lowest offset of records overlapping the start of the bin (CSI only).
    loff: u64,
    first: usize,
    n: usize,
}

#[derive(Default)]
struct RefIndex {
    /// Sorted by `id`.
    bins: Vec<Bin>,
    chunks: Vec<(u64, u64)>,
    linear: Vec<u64>,
}

pub(crate) struct Index {
    min_shift: u32,
    depth: u32,
    refs: Vec<RefIndex>,
}

struct Src<'a>(&'a mut dyn Read);

impl Src<'_> {
    fn u32(&mut self) -> io::Result<u32> {
        let mut b = [0; 4];
        self.0.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }
    fn u64(&mut self) -> io::Result<u64> {
        let mut b = [0; 8];
        self.0.read_exact(&mut b)?;
        Ok(u64::from_le_bytes(b))
    }
    fn count(&mut self) -> io::Result<usize> {
        usize::try_from(self.u32()? as i32).map_err(|_| bad_data("negative count in index"))
    }
}

/// First bin of the given level.
fn first_bin(level: u32) -> u64 {
    ((1u64 << (3 * level)) - 1) / 7
}

impl Index {
    pub(crate) fn load(path: &Path, nref: usize) -> io::Result<Self> {
        let mut magic = [0u8; 2];
        let gz = File::open(path)?.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b];
        let file = File::open(path)?;
        if gz {
            Self::parse(&mut MultiGzDecoder::new(BufReader::new(file)), nref)
        } else {
            Self::parse(&mut BufReader::new(file), nref)
        }
    }

    fn parse(src: &mut dyn Read, nref: usize) -> io::Result<Self> {
        let mut src = Src(src);
        let (csi, min_shift, depth) = match &src.u32()?.to_le_bytes() {
            b"BAI\x01" => (false, 14, 5),
            b"CSI\x01" => {
                let shift = src.u32()?;
                let depth = src.u32()?;
                if shift == 0 || shift > 32 || depth > 10 || shift + 3 * depth > 60 {
                    return Err(bad_data("unsupported CSI geometry"));
                }
                let l_aux = src.count()? as u64;
                if io::copy(&mut (&mut *src.0).take(l_aux), &mut io::sink())? != l_aux {
                    return Err(io::ErrorKind::UnexpectedEof.into());
                }
                (true, shift, depth)
            }
            _ => return Err(bad_data("not a BAI or CSI index")),
        };
        let meta_bin = first_bin(depth + 1) + 1;
        let mut refs = Vec::new();
        let n = src.count()?;
        if n > nref {
            return Err(bad_data(
                "the index has more reference sequences than the file; is it outdated?",
            ));
        }
        for _ in 0..n {
            let mut r = RefIndex::default();
            for _ in 0..src.count()? {
                let id = src.u32()?;
                let loff = if csi { src.u64()? } else { 0 };
                let n = src.count()?;
                let first = r.chunks.len();
                for _ in 0..n {
                    let chunk = (src.u64()?, src.u64()?);
                    if u64::from(id) != meta_bin {
                        if chunk.0 > chunk.1 {
                            // HTSlib stores its read counts in a wrong bin at this depth.
                            if depth == 10 {
                                continue;
                            }
                            return Err(bad_data("corrupt index"));
                        }
                        r.chunks.push(chunk);
                    }
                }
                if u64::from(id) != meta_bin {
                    let n = r.chunks.len() - first;
                    r.bins.push(Bin { id, loff, first, n });
                }
            }
            r.bins.sort_by_key(|b| b.id);
            if !csi {
                let mut last = 0;
                for _ in 0..src.count()? {
                    // Windows without reads hold 0; they inherit the previous one.
                    // In a sorted file the offsets never decrease.
                    let offset = src.u64()?;
                    if offset != 0 && offset < last {
                        return Err(bad_data("corrupt index: its offsets are not sorted"));
                    }
                    last = last.max(offset);
                    r.linear.push(last);
                }
            }
            r.bins.shrink_to_fit();
            r.chunks.shrink_to_fit();
            r.linear.shrink_to_fit();
            refs.push(r);
        }
        Ok(Self {
            min_shift,
            depth,
            refs,
        })
    }

    /// Number of reference sequences.
    pub(crate) fn len(&self) -> usize {
        self.refs.len()
    }

    /// Whether the index lists any data for a reference.
    pub(crate) fn has_data(&self, tid: usize) -> bool {
        self.refs.get(tid).is_some_and(|r| !r.chunks.is_empty())
    }

    /// Sorted, merged chunks that may hold records overlapping `[beg, end)`.
    pub(crate) fn query(&self, tid: usize, beg: i64, end: i64, out: &mut Vec<(u64, u64)>) {
        out.clear();
        let Some(r) = self.refs.get(tid) else { return };
        let limit = 1i64 << (self.min_shift + 3 * self.depth);
        let beg = beg.max(0);
        if beg >= end || beg >= limit {
            return;
        }
        let last = end.min(limit) - 1;
        let min_off = if r.linear.is_empty() {
            self.bin_offset(r, beg)
        } else {
            let w = (beg >> self.min_shift) as usize;
            r.linear[w.min(r.linear.len() - 1)]
        };
        for level in 0..=self.depth {
            let shift = self.min_shift + 3 * (self.depth - level);
            let lo = first_bin(level) + (beg >> shift) as u64;
            let hi = first_bin(level) + (last >> shift) as u64;
            let from = r.bins.partition_point(|b| u64::from(b.id) < lo);
            for bin in r.bins[from..].iter().take_while(|b| u64::from(b.id) <= hi) {
                for &(u, v) in &r.chunks[bin.first..bin.first + bin.n] {
                    if v > min_off && v > u {
                        out.push((u.max(min_off), v));
                    }
                }
            }
        }
        out.sort_unstable();
        // Merge chunks that overlap or meet within one block.
        let mut n = 0;
        for i in 1..out.len() {
            let (u, v) = out[i];
            if u <= out[n].1 || u >> 16 == out[n].1 >> 16 {
                out[n].1 = out[n].1.max(v);
            } else {
                n += 1;
                out[n] = (u, v);
            }
        }
        out.truncate(n + 1);
    }

    /// CSI has no linear index: use the offset of the closest preceding bin,
    /// walking up the tree.
    fn bin_offset(&self, r: &RefIndex, beg: i64) -> u64 {
        let mut bin = first_bin(self.depth) + (beg >> self.min_shift) as u64;
        loop {
            if let Ok(i) = r.bins.binary_search_by_key(&bin, |b| u64::from(b.id)) {
                return r.bins[i].loff;
            }
            if bin == 0 {
                return 0;
            }
            let parent = (bin - 1) >> 3;
            let first = (parent << 3) + 1;
            bin = if bin > first { bin - 1 } else { parent };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn damaged_linear_index_is_an_error() {
        let parse = |linear: [u64; 5]| {
            let mut bai = b"BAI\x01".to_vec();
            bai.extend([1i32, 0, 5].map(i32::to_le_bytes).concat());
            bai.extend(linear.map(u64::to_le_bytes).concat());
            Index::parse(&mut &bai[..], 1)
        };
        let index = parse([0x10, 0x10, 0x30, 0, 0x50]).unwrap();
        assert_eq!(index.refs[0].linear, [0x10, 0x10, 0x30, 0x30, 0x50]);
        assert!(parse([0x10, 1 << 60, 0x30, 0, 0x50]).is_err());
    }
}

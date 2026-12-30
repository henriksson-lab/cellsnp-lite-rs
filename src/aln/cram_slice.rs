//! Decoding of CRAM slices into records, following HTSlib's `cram_decode.c`.
//!
//! noodles only decompresses some kinds of data blocks. It reports several kinds of
//! malformed input by panicking, so that runs inside `catch_unwind` and panics
//! become I/O errors.

use std::borrow::Cow;
use std::collections::HashMap;
use std::io::{self, Read};
use std::panic::{catch_unwind, AssertUnwindSafe};

use flate2::read::{GzDecoder, ZlibDecoder};
use flate2::Crc;
use md5::{Digest, Md5};
use noodles::cram::io::reader::Container;

use super::bad_data;
use super::record::{BamRec, RecBuilder};
use super::refseq::RefWindow;
use super::sam::nt16;
use super::{fqzcomp, rans4x8};

/// Largest block that is accepted.
const MAX_BLOCK: usize = 1 << 30;
/// The blocks of a slice may add up to this size, and to more only if there is
/// data to back it. Some encodings pack any number of equal bytes into a few.
const FREE_BLOCKS: usize = 1 << 30;
/// Limit for the decoded size of a slice. Some data takes no space in the file
/// at all, so this keeps malformed files from using all memory.
const MAX_SLICE: usize = 1 << 30;

/// Reference number of containers and slices with reads of several references.
pub(crate) const MULTI_REF: i32 = -2;

const FUNMAP: u16 = 4;
const FMUNMAP: u16 = 8;
const FREVERSE: u16 = 16;
const FMREVERSE: u16 = 32;

/// CRAM record flags.
const CF_QUAL_ARRAY: i32 = 1;
const CF_DETACHED: i32 = 2;
const CF_MATE_DOWNSTREAM: i32 = 4;
const CF_NO_SEQ: i32 = 8;

const CMATCH: u32 = 0;
const CINS: u32 = 1;
const CDEL: u32 = 2;
const CREF_SKIP: u32 = 3;
const CSOFT_CLIP: u32 = 4;
const CHARD_CLIP: u32 = 5;
const CPAD: u32 = 6;

/// A cursor over CRAM structures.
#[derive(Clone, Copy, Default)]
pub(crate) struct Cur<'a>(pub(crate) &'a [u8]);

/// Numbers of compression methods that are decoded here, not by noodles.
const FQZCOMP: u8 = 7;
const RANS_4X8: u8 = 4;

/// A block as it is stored.
struct Block<'a> {
    method: u8,
    content_type: u8,
    id: i32,
    data: &'a [u8],
    size: usize,
    crc_ok: bool,
}

impl<'a> Cur<'a> {
    #[inline]
    pub(crate) fn take(&mut self, n: usize) -> io::Result<&'a [u8]> {
        if n > self.0.len() {
            return Err(bad_data("truncated CRAM data"));
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }

    #[inline]
    pub(crate) fn byte(&mut self) -> io::Result<u8> {
        self.take(1).map(|b| b[0])
    }

    #[inline]
    pub(crate) fn itf8(&mut self) -> io::Result<i32> {
        let first = self.byte()?;
        if first < 0x80 {
            return Ok(i32::from(first));
        }
        let more = (first.leading_ones() as usize).min(4);
        let mut b = [0u32; 5];
        b[0] = first.into();
        for (b, &x) in b[1..].iter_mut().zip(self.take(more)?) {
            *b = x.into();
        }
        Ok((match more {
            1 => (b[0] & 0x3f) << 8 | b[1],
            2 => (b[0] & 0x1f) << 16 | b[1] << 8 | b[2],
            3 => (b[0] & 0x0f) << 24 | b[1] << 16 | b[2] << 8 | b[3],
            _ => (b[0] & 0x0f) << 28 | b[1] << 20 | b[2] << 12 | b[3] << 4 | b[4] & 0x0f,
        }) as i32)
    }

    pub(crate) fn size(&mut self) -> io::Result<usize> {
        size(self.itf8()?)
    }

    /// A number with 7 bits per byte, as used by the CRAM 3.1 codecs.
    pub(crate) fn uint7(&mut self) -> io::Result<usize> {
        let mut v = 0u64;
        for _ in 0..5 {
            let b = self.byte()?;
            v = v << 7 | u64::from(b & 0x7f);
            if b < 0x80 {
                return usize::try_from(v).map_err(|_| bad_data("invalid size in CRAM data"));
            }
        }
        Err(bad_data("invalid size in CRAM data"))
    }

    pub(crate) fn skip_ltf8(&mut self) -> io::Result<()> {
        let first = self.byte()?;
        self.take(first.leading_ones() as usize).map(|_| ())
    }

    fn block(&mut self) -> io::Result<Block<'a>> {
        let all = self.0;
        let method = self.byte()?;
        let content_type = self.byte()?;
        let id = self.itf8()?;
        let packed = self.size()?;
        let size = self.size()?;
        let data = self.take(packed)?;
        let covered = &all[..all.len() - self.0.len()];
        let crc = self.take(4)?;
        if size > MAX_BLOCK {
            return Err(bad_data("CRAM block is too large"));
        }
        let crc_ok = crc32(covered).to_le_bytes() == crc;
        Ok(Block {
            method,
            content_type,
            id,
            data,
            size,
            crc_ok,
        })
    }

    /// The content of a header block, which is hardly ever compressed.
    pub(crate) fn header_block(&mut self, content_type: u8) -> io::Result<Vec<u8>> {
        let b = self.block()?;
        if !b.crc_ok || b.content_type != content_type {
            return Err(bad_data("corrupt CRAM header block"));
        }
        match b.method {
            0 => Ok(b.data.to_vec()),
            1 => {
                let mut out = Vec::new();
                GzDecoder::new(b.data)
                    .take(b.size as u64)
                    .read_to_end(&mut out)?;
                Ok(out)
            }
            _ => Err(bad_data("unsupported compression of a CRAM header block")),
        }
    }
}

fn size(v: i32) -> io::Result<usize> {
    usize::try_from(v).map_err(|_| bad_data("negative size in CRAM"))
}

pub(crate) fn crc32(data: &[u8]) -> u32 {
    let mut crc = Crc::new();
    crc.update(data);
    crc.sum()
}

/// Reads bits of the core data block, most significant bit first.
struct Bits<'a> {
    data: &'a [u8],
    at: usize,
}

impl Bits<'_> {
    #[inline]
    fn bit(&mut self) -> io::Result<u32> {
        let b = self
            .data
            .get(self.at / 8)
            .ok_or_else(|| bad_data("truncated CRAM core data"))?;
        let bit = b >> (7 - self.at % 8) & 1;
        self.at += 1;
        Ok(bit.into())
    }

    fn bits(&mut self, n: u32) -> io::Result<u32> {
        let mut v = 0;
        for _ in 0..n {
            v = v << 1 | self.bit()?;
        }
        Ok(v)
    }
}

/// The data that the values of a slice are read from.
struct Input<'a> {
    core: Bits<'a>,
    ext: Vec<Cur<'a>>,
}

impl<'a> Input<'a> {
    #[inline]
    fn ext(&mut self, slot: usize) -> io::Result<&mut Cur<'a>> {
        self.ext
            .get_mut(slot)
            .ok_or_else(|| bad_data("CRAM slice lacks a data block"))
    }
}

/// Where to find an external block: its ID and its place in `Input::ext`.
#[derive(Debug)]
struct Ext {
    id: i32,
    slot: usize,
}

/// Canonical Huffman codes of one length.
#[derive(Debug)]
struct Codes {
    bits: u32,
    first: u32,
    symbols: Vec<i32>,
}

/// How the values of a data series are stored.
#[derive(Debug)]
enum Enc {
    External(Ext),
    /// A single symbol that takes no space.
    Constant(i32),
    Huffman(Vec<Codes>),
    ArrayLen(Box<Enc>, Box<Enc>),
    ArrayStop(u8, Ext),
    Beta(i32, u32),
    Subexp(i32, u32),
    Gamma(i32),
    /// Encodings that nothing writes; an error only if they are used.
    Unsupported,
}

impl Enc {
    fn parse(c: &mut Cur, nested: bool) -> io::Result<Self> {
        let kind = c.itf8()?;
        let n = c.size()?;
        let mut p = Cur(c.take(n)?);
        let ext = |id| Ext {
            id,
            slot: usize::MAX,
        };
        let bits = |v: i32| {
            u32::try_from(v)
                .ok()
                .filter(|&v| v <= 32)
                .ok_or_else(|| bad_data("invalid CRAM encoding"))
        };
        Ok(match kind {
            1 => Self::External(ext(p.itf8()?)),
            3 => Self::huffman(&mut p)?,
            4 if !nested => {
                let len = Self::parse(&mut p, true)?;
                Self::ArrayLen(Box::new(len), Box::new(Self::parse(&mut p, true)?))
            }
            5 => {
                let stop = p.byte()?;
                Self::ArrayStop(stop, ext(p.itf8()?))
            }
            6 => {
                let offset = p.itf8()?;
                Self::Beta(offset, bits(p.itf8()?)?)
            }
            7 => {
                let offset = p.itf8()?;
                Self::Subexp(offset, bits(p.itf8()?)?)
            }
            9 => Self::Gamma(p.itf8()?),
            _ => Self::Unsupported,
        })
    }

    fn huffman(p: &mut Cur) -> io::Result<Self> {
        let bad = || bad_data("invalid Huffman codes in CRAM");
        let n = p.size()?;
        if n > p.0.len() {
            return Err(bad());
        }
        let symbols = (0..n).map(|_| p.itf8()).collect::<io::Result<Vec<_>>>()?;
        if p.size()? != n {
            return Err(bad());
        }
        let mut codes = Vec::with_capacity(n);
        for symbol in symbols {
            let bits = u32::try_from(p.itf8()?).map_err(|_| bad())?;
            codes.push((bits, symbol));
        }
        match codes[..] {
            [] => return Ok(Self::Unsupported),
            [(0, symbol)] => return Ok(Self::Constant(symbol)),
            _ => {}
        }
        codes.sort_unstable();
        let mut out: Vec<Codes> = Vec::new();
        let mut next = 0u64;
        let mut last = 0;
        for (bits, symbol) in codes {
            if bits == 0 || bits > 31 {
                return Err(bad());
            }
            next <<= bits - last;
            if next >= 1 << bits {
                return Err(bad());
            }
            if bits != last {
                out.push(Codes {
                    bits,
                    first: next as u32,
                    symbols: Vec::new(),
                });
            }
            if let Some(c) = out.last_mut() {
                c.symbols.push(symbol);
            }
            last = bits;
            next += 1;
        }
        Ok(Self::Huffman(out))
    }

    /// Adds the blocks that are used. `false` if there is also something else.
    fn blocks(&self, out: &mut Vec<i32>) -> bool {
        match self {
            Self::External(e) | Self::ArrayStop(_, e) => {
                out.push(e.id);
                true
            }
            Self::ArrayLen(a, b) => a.blocks(out) & b.blocks(out),
            Self::Constant(_) => true,
            _ => false,
        }
    }

    /// Looks up the blocks of the current slice.
    fn resolve(&mut self, slots: &HashMap<i32, usize>) {
        match self {
            Self::External(e) | Self::ArrayStop(_, e) => {
                e.slot = slots.get(&e.id).copied().unwrap_or(usize::MAX);
            }
            Self::ArrayLen(a, b) => {
                a.resolve(slots);
                b.resolve(slots);
            }
            _ => {}
        }
    }

    #[inline]
    fn int(&self, src: &mut Input) -> io::Result<i32> {
        match self {
            Self::External(e) => src.ext(e.slot)?.itf8(),
            _ => self.core_value(src),
        }
    }

    #[inline]
    fn byte(&self, src: &mut Input) -> io::Result<u8> {
        match self {
            Self::External(e) => src.ext(e.slot)?.byte(),
            _ => self.core_value(src).map(|v| v as u8),
        }
    }

    fn core_value(&self, src: &mut Input) -> io::Result<i32> {
        let core = &mut src.core;
        match self {
            Self::Constant(v) => Ok(*v),
            Self::Huffman(codes) => {
                let (mut v, mut have) = (0, 0);
                for c in codes {
                    v = v << (c.bits - have) | core.bits(c.bits - have)?;
                    have = c.bits;
                    let i = v.wrapping_sub(c.first) as usize;
                    if let Some(&symbol) = c.symbols.get(i) {
                        return Ok(symbol);
                    }
                }
                Err(bad_data("invalid Huffman code in CRAM"))
            }
            Self::Beta(offset, bits) => Ok((core.bits(*bits)? as i32).wrapping_sub(*offset)),
            Self::Subexp(offset, k) => {
                let mut n = 0;
                while core.bit()? == 1 {
                    n += 1;
                }
                let bits = if n == 0 { *k } else { n + k - 1 };
                if bits > 31 {
                    return Err(bad_data("invalid number in CRAM core data"));
                }
                let v = core.bits(bits)? | if n == 0 { 0 } else { 1 << bits };
                Ok((v as i32).wrapping_sub(*offset))
            }
            Self::Gamma(offset) => {
                let mut bits = 0;
                while core.bit()? == 0 {
                    bits += 1;
                }
                if bits > 31 {
                    return Err(bad_data("invalid number in CRAM core data"));
                }
                let v = core.bits(bits)? | 1 << bits;
                Ok((v as i32).wrapping_sub(*offset))
            }
            _ => Err(bad_data("unsupported CRAM encoding")),
        }
    }

    /// Appends `n` values of a byte series.
    fn bytes(&self, src: &mut Input, n: usize, out: &mut Vec<u8>) -> io::Result<()> {
        match self {
            _ if n == 0 => {}
            Self::External(e) => out.extend_from_slice(src.ext(e.slot)?.take(n)?),
            Self::Constant(v) => out.resize(out.len() + n, *v as u8),
            _ => {
                for _ in 0..n {
                    out.push(self.byte(src)?);
                }
            }
        }
        Ok(())
    }

    /// Appends one value of a byte array series.
    fn array(&self, src: &mut Input, budget: &mut Budget, out: &mut Vec<u8>) -> io::Result<()> {
        match self {
            Self::ArrayLen(len, values) => {
                let n = size(len.int(src)?)?;
                budget.spend(n)?;
                values.bytes(src, n, out)
            }
            Self::ArrayStop(stop, e) => {
                let c = src.ext(e.slot)?;
                let n =
                    c.0.iter()
                        .position(|b| b == stop)
                        .ok_or_else(|| bad_data("truncated CRAM data"))?;
                out.extend_from_slice(c.take(n)?);
                c.take(1).map(|_| ())
            }
            _ => Err(bad_data("unsupported CRAM encoding")),
        }
    }
}

/// How much more a slice may decode to.
struct Budget(usize);

impl Budget {
    fn spend(&mut self, n: usize) -> io::Result<()> {
        self.0 = self
            .0
            .checked_sub(n)
            .ok_or_else(|| bad_data("CRAM slice claims more data than it can hold"))?;
        Ok(())
    }
}

macro_rules! series {
    ($($name:ident = $key:literal,)*) => {
        /// The data series of a container.
        #[derive(Default)]
        struct Series { $($name: Option<Enc>,)* }

        impl Series {
            fn set(&mut self, key: &[u8], enc: Enc) {
                $(if key == $key { self.$name = Some(enc); return; })*
            }
            fn resolve(&mut self, slots: &HashMap<i32, usize>) {
                $(if let Some(e) = &mut self.$name { e.resolve(slots); })*
            }
            /// The blocks of everything but the read names.
            fn other_blocks(&self, out: &mut Vec<i32>) {
                $(if let Some(e) = self.$name.as_ref().filter(|_| $key != b"RN") {
                    e.blocks(out);
                })*
            }
        }
    };
}

series! {
    bam_flags = b"BF",
    cram_flags = b"CF",
    ref_id = b"RI",
    read_len = b"RL",
    pos = b"AP",
    read_group = b"RG",
    name = b"RN",
    mate_flags = b"MF",
    mate_ref = b"NS",
    mate_pos = b"NP",
    template_len = b"TS",
    mate_distance = b"NF",
    tag_list = b"TL",
    n_features = b"FN",
    feature_code = b"FC",
    feature_pos = b"FP",
    del_len = b"DL",
    bases = b"BB",
    scores = b"QQ",
    substitution = b"BS",
    insertion = b"IN",
    skip_len = b"RS",
    pad_len = b"PD",
    hard_clip = b"HC",
    soft_clip = b"SC",
    mapq = b"MQ",
    base = b"BA",
    qual = b"QS",
}

/// A series that is needed for a value; it may be missing if it is not.
#[inline]
fn need(e: &Option<Enc>) -> io::Result<&Enc> {
    e.as_ref()
        .ok_or_else(|| bad_data("CRAM file lacks a data series"))
}

/// The compression header of a container.
pub(crate) struct Compression {
    names_kept: bool,
    /// Whether qualities are stored in the order of the bases, not of the read.
    quals_as_seq: bool,
    pos_delta: bool,
    needs_ref: bool,
    /// Read bases by reference base (`ACGTN`) and code.
    substitutions: [[u8; 4]; 5],
    /// Tags with their types, for every combination that occurs.
    tag_lists: Vec<Vec<[u8; 3]>>,
    series: Series,
    tags: HashMap<i32, Enc>,
}

impl Compression {
    pub(crate) fn parse(body: &[u8]) -> io::Result<Self> {
        let data = Cur(body).header_block(1)?;
        let mut data = Cur(&data);
        let mut out = Self {
            names_kept: true,
            quals_as_seq: true,
            pos_delta: true,
            needs_ref: true,
            substitutions: [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"],
            tag_lists: Vec::new(),
            series: Series::default(),
            tags: HashMap::new(),
        };
        let mut section = || {
            let n = data.size()?;
            let mut c = Cur(data.take(n)?);
            c.size().map(|count| (c, count))
        };
        let (mut c, count) = section()?;
        for _ in 0..count {
            match c.take(2)? {
                b"RN" => out.names_kept = c.byte()? != 0,
                b"AP" => out.pos_delta = c.byte()? != 0,
                b"RR" => out.needs_ref = c.byte()? != 0,
                b"QO" => out.quals_as_seq = c.byte()? != 0,
                b"SM" => {
                    let codes = c.take(5)?;
                    for (row, &codes) in out.substitutions.iter_mut().zip(codes) {
                        let bases = *row;
                        *row = [b'N'; 4];
                        for (i, base) in bases.into_iter().enumerate() {
                            row[usize::from(codes >> (6 - 2 * i) & 3)] = base;
                        }
                    }
                }
                b"TD" => {
                    let n = c.size()?;
                    let td = c.take(n)?;
                    let td = td.strip_suffix(&[0]).unwrap_or(td);
                    out.tag_lists = td
                        .split(|&b| b == 0)
                        .map(|l| l.chunks_exact(3).map(|t| [t[0], t[1], t[2]]).collect())
                        .collect();
                }
                key => {
                    return Err(bad_data(format!(
                        "unknown key '{}' in CRAM preservation map",
                        key.escape_ascii()
                    )))
                }
            }
        }
        let (mut c, count) = section()?;
        for _ in 0..count {
            let key = c.take(2)?;
            out.series.set(key, Enc::parse(&mut c, false)?);
        }
        let (mut c, count) = section()?;
        for _ in 0..count {
            let key = c.itf8()?;
            out.tags.insert(key, Enc::parse(&mut c, false)?);
        }
        Ok(out)
    }

    /// The blocks with read names, which are not used, if nothing else is in
    /// them. It takes much time and memory to decode them, and noodles cannot
    /// decode all valid ones.
    fn name_blocks(&self) -> Vec<i32> {
        let mut names = Vec::new();
        let known = self.series.name.as_ref().map(|e| e.blocks(&mut names));
        if known != Some(true) {
            return Vec::new();
        }
        let mut others = Vec::new();
        self.series.other_blocks(&mut others);
        for e in self.tags.values() {
            e.blocks(&mut others);
        }
        if names.iter().any(|id| others.contains(id)) {
            return Vec::new();
        }
        names
    }

    fn resolve(&mut self, slots: &HashMap<i32, usize>) {
        self.series.resolve(slots);
        for e in self.tags.values_mut() {
            e.resolve(slots);
        }
    }
}

/// A block that is decoded here, or else by noodles.
struct Decoded<'a> {
    id: i32,
    size: usize,
    data: Option<Cow<'a, [u8]>>,
}

/// The header of a slice, and the encoded blocks that follow it.
pub(crate) struct Slice<'a> {
    pub(crate) tid: i32,
    /// 1-based.
    pub(crate) start: i64,
    pub(crate) span: i64,
    n_records: usize,
    n_blocks: usize,
    embedded_ref: i32,
    md5: [u8; 16],
    blocks: &'a [u8],
}

impl<'a> Slice<'a> {
    pub(crate) fn parse(data: &'a [u8]) -> io::Result<Self> {
        let mut c = Cur(data);
        let header = c.header_block(2)?;
        let blocks = c.0;
        let mut h = Cur(&header);
        let tid = h.itf8()?;
        let start = h.itf8()?.into();
        let span = h.itf8()?.into();
        let n_records = h.size()?;
        h.skip_ltf8()?;
        let n_blocks = h.size()?;
        for _ in 0..h.size()? {
            h.itf8()?;
        }
        let embedded_ref = h.itf8()?;
        let mut md5 = [0; 16];
        md5.copy_from_slice(h.take(16)?);
        Ok(Self {
            tid,
            start,
            span,
            n_records,
            n_blocks,
            embedded_ref,
            md5,
            blocks,
        })
    }

    /// Decodes all records. `read_groups` are the IDs in the header.
    pub(crate) fn decode(
        &self,
        comp: &mut Compression,
        refs: &mut RefWindow,
        read_groups: &[Vec<u8>],
    ) -> io::Result<Vec<BamRec>> {
        let mut skip = comp.name_blocks();
        if skip.contains(&self.embedded_ref) {
            skip.clear();
        }
        let (mut blocks, container) = self.wrap_blocks(&skip)?;
        let (core, ext) = guarded(|| {
            container
                .slices()
                .next()
                .ok_or_else(|| bad_data("empty CRAM container"))??
                .decode_blocks()
        })?;
        if ext.len() + 1 != blocks.len() {
            return Err(bad_data("corrupt CRAM slice"));
        }
        let others = std::iter::once(core).chain(ext.into_iter().map(|(_, d)| d));
        for (b, other) in blocks.iter_mut().zip(others) {
            if b.data.is_none() {
                if other.len() != b.size {
                    return Err(bad_data("CRAM block has the wrong size"));
                }
                b.data = Some(other);
            }
        }
        let data: Vec<&[u8]> = blocks
            .iter()
            .map(|b| b.data.as_deref().unwrap_or_default())
            .collect();
        let (core, ext) = data
            .split_first()
            .ok_or_else(|| bad_data("empty CRAM slice"))?;
        let mut slots = HashMap::new();
        for (i, b) in blocks[1..].iter().enumerate() {
            slots.insert(b.id, i);
        }
        let total: usize = ext.iter().map(|d| d.len()).sum();
        comp.resolve(&slots);
        let embedded = match self.embedded_ref {
            -1 => None,
            id => Some(
                slots
                    .get(&id)
                    .map(|&i| ext[i])
                    .ok_or_else(|| bad_data("CRAM slice lacks its embedded reference"))?,
            ),
        };
        let first = self.start.max(1) as u64 - 1;
        if comp.needs_ref && embedded.is_none() && self.tid >= 0 {
            if self.span > 0 && self.md5 != [0; 16] {
                refs.check(self.tid, first, self.span as u64, &self.md5)?;
            } else {
                refs.check_whole(self.tid)?;
            }
        }
        if let (Some(seq), Ok(span)) = (embedded, usize::try_from(self.span)) {
            // samtools 1.3 and 1.9 may write shorter ones with a wrong checksum.
            let whole = seq.get(..span).filter(|s| !s.is_empty());
            if self.md5 != [0; 16] && whole.is_some_and(|s| Md5::digest(s)[..] != self.md5[..]) {
                return Err(bad_data(
                    "the embedded reference of a CRAM slice is corrupt (MD5 sums differ)",
                ));
            }
        }
        let ref_len = refs.ref_len(self.tid);
        let mut decoder = Decoder {
            comp,
            src: Input {
                core: Bits { data: core, at: 0 },
                ext: ext.iter().map(|d| Cur(d)).collect(),
            },
            budget: Budget(MAX_SLICE.saturating_add(total.saturating_mul(4))),
            source: match embedded {
                Some(seq) => RefBases::Embedded(seq, first),
                None if comp.needs_ref => RefBases::Files(refs),
                None => RefBases::Unknown,
            },
            cigar: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            aux: Vec::new(),
            scratch: Vec::new(),
            checked_tid: -1,
            slice_tid: self.tid,
            skip_names: !skip.is_empty(),
            ref_len,
            slice_end: if self.tid >= 0 && self.span > 0 {
                self.start - 1 + self.span
            } else {
                i64::MAX
            },
        };
        let mut out: Vec<BamRec> = Vec::new();
        let mut mates = Vec::new();
        let mut last_pos = self.start as i32;
        for i in 0..self.n_records {
            let mut rec = BamRec::default();
            let mate = decoder.record(self.tid, &mut last_pos, read_groups, &mut rec)?;
            if let Some(distance) = mate {
                mates.push((i, i.saturating_add(distance).saturating_add(1)));
            }
            out.push(rec);
        }
        link_mates(&mut out, &mates);
        Ok(out)
    }

    /// Decodes some of the blocks and packs the others into a container that
    /// noodles can read. Its own header says nothing about the content, which
    /// noodles would check too strictly.
    fn wrap_blocks(&self, skip: &[i32]) -> io::Result<(Vec<Decoded<'a>>, Container)> {
        let mut c = Cur(self.blocks);
        let mut out = Vec::new();
        let (mut total, mut packed) = (0usize, 0usize);
        let mut blocks = Vec::new();
        for i in 0..self.n_blocks {
            let all = c.0;
            let mut b = c.block()?;
            if !b.crc_ok {
                return Err(bad_data("CRAM block has a wrong checksum"));
            }
            if b.method == FQZCOMP && b.size > 0 {
                // noodles writes a wrong size to the block; HTSlib ignores it.
                b.size = Cur(b.data).uint7()?;
                if b.size > MAX_BLOCK {
                    return Err(bad_data("CRAM block is too large"));
                }
            }
            let data = if i > 0 && b.content_type == 4 && skip.contains(&b.id) {
                Some(Cow::Borrowed(&[][..]))
            } else {
                check_size(&b)?;
                total += b.size;
                packed += b.data.len();
                if total > FREE_BLOCKS.saturating_add(packed.saturating_mul(25_000)) {
                    return Err(bad_data("CRAM slice claims more data than it can hold"));
                }
                if b.size == 0 {
                    Some(Cow::Borrowed(&[][..]))
                } else {
                    match b.method {
                        0 if b.data.len() == b.size => Some(Cow::Borrowed(b.data)),
                        0 => return Err(bad_data("CRAM block has the wrong size")),
                        1 => Some(Cow::Owned(gunzip(&b)?)),
                        RANS_4X8 => Some(Cow::Owned(rans4x8::decode(b.data, b.size)?)),
                        FQZCOMP => Some(Cow::Owned(fqzcomp::decode(b.data, b.size)?)),
                        _ => None,
                    }
                }
            };
            if data.is_some() {
                put_empty_block(&mut blocks, &b);
            } else {
                blocks.extend_from_slice(&all[..all.len() - c.0.len()]);
            }
            out.push(Decoded {
                id: b.id,
                size: b.size,
                data,
            });
        }
        let mut header = Vec::new();
        for v in [-1, 0, 0, 0, 0, self.n_blocks as i32, 0, -1] {
            put_itf8(&mut header, v);
        }
        header.extend([0; 16]);
        let mut body = vec![0, 2, 0];
        put_itf8(&mut body, header.len() as i32);
        put_itf8(&mut body, header.len() as i32);
        body.extend(header);
        let crc = crc32(&body);
        body.extend(crc.to_le_bytes());
        let len = i32::try_from(body.len() + blocks.len())
            .map_err(|_| bad_data("CRAM slice is too large"))?;
        let mut head = len.to_le_bytes().to_vec();
        for v in [-1, 0, 0, 0, 0, 0, self.n_blocks as i32, 1, 0] {
            put_itf8(&mut head, v);
        }
        let crc = crc32(&head);
        head.extend(crc.to_le_bytes());
        let raw = head.chain(&body[..]).chain(&blocks[..]);
        let mut container = Container::default();
        guarded(|| noodles::cram::io::Reader::new(raw).read_container(&mut container))?;
        Ok((out, container))
    }
}

/// `Vec` has no `chain`, slices do.
trait ChainExt {
    fn chain<'a>(&'a self, next: &'a [u8]) -> io::Chain<&'a [u8], &'a [u8]>;
}

impl ChainExt for Vec<u8> {
    fn chain<'a>(&'a self, next: &'a [u8]) -> io::Chain<&'a [u8], &'a [u8]> {
        Read::chain(&self[..], next)
    }
}

fn guarded<T>(f: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
    catch_unwind(AssertUnwindSafe(f))
        .unwrap_or_else(|_| Err(bad_data("CRAM data could not be decompressed")))
}

fn le32(b: &[u8]) -> usize {
    b.iter().rev().fold(0, |v, &b| v << 8 | usize::from(b))
}

/// The decoders of noodles believe the sizes that are stored within the data,
/// so make sure that these agree with the size of the block.
fn check_size(b: &Block) -> io::Result<()> {
    let bad = || bad_data("CRAM block has the wrong size");
    let mut c = Cur(b.data);
    let size = match b.method {
        _ if b.size == 0 => 0,
        RANS_4X8 => {
            c.take(5)?;
            le32(c.take(4)?)
        }
        5 | 6 => check_stream(b.data, b.method == 6, Some(b.size), false)?,
        FQZCOMP => c.uint7()?,
        8 => {
            let size = le32(c.take(4)?);
            let names = le32(c.take(4)?);
            let arith = c.byte()? != 0;
            // noodles needs about 4 kB for each name.
            if names > size || names > (1 << 18) + b.data.len().saturating_mul(16) {
                return Err(bad());
            }
            // Numbers take four bytes for each token of a name, and each token
            // has a type.
            let mut left = size
                .saturating_mul(8)
                .saturating_add(names.saturating_mul(256))
                .saturating_add(1 << 16);
            let mut token = 0u8;
            let mut sizes = HashMap::new();
            while !c.0.is_empty() {
                let kind = c.byte()?;
                if kind & 128 != 0 {
                    if !sizes.is_empty() {
                        token = token.checked_add(1).ok_or_else(bad)?;
                    }
                    if kind & 63 != 0 {
                        // The types of all names, which are the same.
                        sizes.insert((token, 0), names);
                        left = left.checked_sub(names).ok_or_else(bad)?;
                    }
                }
                let n = if kind & 64 != 0 {
                    // A copy of another stream.
                    let from = (c.byte()?, c.byte()?);
                    *sizes.get(&from).ok_or_else(bad)?
                } else {
                    let n = c.uint7()?;
                    check_stream(c.take(n)?, arith, None, false)?
                };
                sizes.insert((token, kind & 63), n);
                left = left.checked_sub(n).ok_or_else(bad)?;
            }
            size
        }
        _ => b.size,
    };
    if size == b.size {
        Ok(())
    } else {
        Err(bad())
    }
}

/// Checks the sizes in rANS Nx16 or arithmetic coder data, which should decode
/// to `want` bytes. Returns the size.
fn check_stream(data: &[u8], arith: bool, want: Option<usize>, nested: bool) -> io::Result<usize> {
    const ORDER_1: u8 = 1;
    const STRIPE: u8 = 8;
    const CAT: u8 = 32;
    const NO_SIZE: u8 = 16;
    const RLE: u8 = 64;
    const PACK: u8 = 128;
    let bad = || bad_data("CRAM block has the wrong size");
    let mut c = Cur(data);
    let flags = c.byte()?;
    let size = if flags & NO_SIZE == 0 {
        c.uint7()?
    } else {
        want.ok_or_else(bad)?
    };
    if want.is_some_and(|w| w != size) || size > MAX_BLOCK {
        return Err(bad());
    }
    if flags & STRIPE != 0 {
        if nested {
            return Err(bad());
        }
        let n = usize::from(c.byte()?);
        let packed = (0..n).map(|_| c.uint7()).collect::<io::Result<Vec<_>>>()?;
        for (i, packed) in packed.into_iter().enumerate() {
            let part = size / n + usize::from(size % n > i);
            check_stream(c.take(packed)?, arith, Some(part), true)?;
        }
        return Ok(size);
    }
    let mut inner = size;
    if flags & PACK != 0 {
        let symbols = c.byte()?;
        c.take(symbols.into())?;
        let n = c.uint7()?;
        if n > inner {
            return Err(bad());
        }
        inner = n;
    }
    if flags & RLE != 0 && !arith {
        // Twice the size of the run lengths, plus one if they are not packed.
        let runs = c.uint7()?;
        let literals = c.uint7()?;
        if runs / 2 > inner.saturating_mul(6).saturating_add(1 << 10) || literals > inner {
            return Err(bad());
        }
        let packed = if runs & 1 == 0 { c.uint7()? } else { runs / 2 };
        c.take(packed)?;
        inner = literals;
    }
    if flags & (ORDER_1 | CAT) == ORDER_1 && !arith && inner > 0 {
        check_table(&mut c)?;
    }
    Ok(size)
}

/// Checks the size of a frequency table in rANS Nx16 data, if it is compressed.
fn check_table(c: &mut Cur) -> io::Result<()> {
    if c.byte()? & 1 != 0 && c.uint7()? > 257 * 257 * 3 {
        return Err(bad_data("CRAM block has an invalid frequency table"));
    }
    Ok(())
}

/// Decodes gzip or, like HTSlib, zlib data and compares its checksum.
fn gunzip(b: &Block) -> io::Result<Vec<u8>> {
    // No more than this is possible.
    if b.size > b.data.len().saturating_mul(1032) {
        return Err(bad_data("CRAM block has the wrong size"));
    }
    let mut out = Vec::with_capacity(b.size + 1);
    let limit = b.size as u64 + 1;
    if b.data.starts_with(&[0x1f, 0x8b]) {
        GzDecoder::new(b.data).take(limit).read_to_end(&mut out)?;
    } else {
        ZlibDecoder::new(b.data).take(limit).read_to_end(&mut out)?;
    }
    if out.len() != b.size {
        return Err(bad_data("CRAM block has the wrong size"));
    }
    Ok(out)
}

/// Writes a block without data, in the place of `b`.
fn put_empty_block(out: &mut Vec<u8>, b: &Block) {
    let start = out.len();
    out.extend([0, b.content_type]);
    put_itf8(out, b.id);
    out.extend([0, 0]);
    let crc = crc32(&out[start..]);
    out.extend(crc.to_le_bytes());
}

/// Writes the longest form for all but the smallest numbers.
fn put_itf8(out: &mut Vec<u8>, v: i32) {
    let u = v as u32;
    if u < 0x80 {
        out.push(u as u8);
    } else {
        out.extend([
            0xf0 | (u >> 28) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0xf) as u8,
        ]);
    }
}

/// Reads of a template point to the next one, and the last one to the first.
fn link_mates(recs: &mut [BamRec], mates: &[(usize, usize)]) {
    let next: HashMap<usize, usize> = mates.iter().copied().collect();
    let mut first_of = HashMap::new();
    let link = |recs: &mut [BamRec], i: usize, mate: usize| {
        let Some(flag) = recs.get(mate).map(|m| m.flag) else {
            return;
        };
        if let Some(r) = recs.get_mut(i) {
            if flag & FUNMAP != 0 {
                r.flag |= FMUNMAP;
            }
            if flag & FREVERSE != 0 {
                r.flag |= FMREVERSE;
            }
        }
    };
    // Pairs are listed in the order of their first read.
    for &(i, mate) in mates {
        let first = first_of.remove(&i).unwrap_or(i);
        link(recs, i, mate);
        if next.contains_key(&mate) {
            first_of.insert(mate, first);
        } else {
            link(recs, mate, first);
        }
    }
}

/// Where the bases come from that match the reference.
enum RefBases<'a> {
    Files(&'a mut RefWindow),
    /// The bases and the position of the first one.
    Embedded(&'a [u8], u64),
    /// The file was made without a reference.
    Unknown,
}

impl RefBases<'_> {
    fn append(&mut self, tid: i32, pos: i64, len: usize, out: &mut Vec<u8>) -> io::Result<()> {
        let end = out.len() + len;
        if let Ok(pos) = u64::try_from(pos) {
            match self {
                Self::Files(refs) => refs.append(tid, pos, len, out)?,
                Self::Embedded(seq, first) => {
                    let from = pos
                        .checked_sub(*first)
                        .and_then(|p| usize::try_from(p).ok());
                    let seq = from.and_then(|p| seq.get(p..)).unwrap_or_default();
                    out.extend_from_slice(&seq[..len.min(seq.len())]);
                }
                Self::Unknown => {}
            }
        }
        out.resize(end, b'N');
        Ok(())
    }
}

struct Decoder<'a> {
    comp: &'a Compression,
    src: Input<'a>,
    budget: Budget,
    source: RefBases<'a>,
    cigar: Vec<u32>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    aux: Vec<([u8; 2], u8, Vec<u8>)>,
    scratch: Vec<u8>,
    checked_tid: i32,
    /// Length of the reference according to the header, if the slice has one.
    ref_len: i64,
    slice_tid: i32,
    skip_names: bool,
    /// End of the slice, if it has one reference.
    slice_end: i64,
}

impl Decoder<'_> {
    /// Decodes a record and returns the distance to its mate, if that follows.
    fn record(
        &mut self,
        slice_tid: i32,
        last_pos: &mut i32,
        read_groups: &[Vec<u8>],
        rec: &mut BamRec,
    ) -> io::Result<Option<usize>> {
        let s = &self.comp.series;
        let src = &mut self.src;
        let mut flag = u16::try_from(need(&s.bam_flags)?.int(src)?)
            .map_err(|_| bad_data("invalid flags in CRAM"))?;
        let cf = need(&s.cram_flags)?.int(src)?;
        let tid = if slice_tid == MULTI_REF {
            need(&s.ref_id)?.int(src)?
        } else {
            slice_tid
        };
        if slice_tid == MULTI_REF && tid != self.checked_tid && flag & FUNMAP == 0 {
            if let RefBases::Files(refs) = &mut self.source {
                refs.check_whole(tid)?;
            }
            self.checked_tid = tid;
        }
        let len = size(need(&s.read_len)?.int(src)?)?;
        self.budget
            .spend(len.saturating_mul(2).saturating_add(128))?;
        let pos = need(&s.pos)?.int(src)?;
        let pos = if self.comp.pos_delta {
            *last_pos = last_pos.wrapping_add(pos);
            *last_pos
        } else {
            pos
        };
        let group = need(&s.read_group)?.int(src)?;
        self.scratch.clear();
        if self.comp.names_kept && !self.skip_names {
            need(&s.name)?.array(src, &mut self.budget, &mut self.scratch)?;
        }
        let mut mate = None;
        if cf & CF_DETACHED != 0 {
            let mf = need(&s.mate_flags)?.int(src)?;
            if !self.comp.names_kept && !self.skip_names {
                need(&s.name)?.array(src, &mut self.budget, &mut self.scratch)?;
            }
            need(&s.mate_ref)?.int(src)?;
            need(&s.mate_pos)?.int(src)?;
            need(&s.template_len)?.int(src)?;
            if mf & 1 != 0 {
                flag |= FMREVERSE;
            }
            if mf & 2 != 0 {
                flag |= FMUNMAP;
            }
        } else if cf & CF_MATE_DOWNSTREAM != 0 {
            mate = Some(size(need(&s.mate_distance)?.int(src)?)?);
        }
        self.aux.clear();
        self.tags()?;
        if let Some(id) = usize::try_from(group).ok().and_then(|g| read_groups.get(g)) {
            self.aux.push((*b"RG", b'Z', id.clone()));
        }
        self.cigar.clear();
        self.seq.clear();
        self.qual.clear();
        let mut mapq = 0;
        if flag & FUNMAP == 0 {
            self.qual.resize(len, 0xff);
            self.alignment(tid, i64::from(pos) - 1, len, cf & CF_NO_SEQ != 0)?;
            mapq = need(&self.comp.series.mapq)?.int(&mut self.src)? as u8;
        } else if len > 0 {
            need(&self.comp.series.base)?.bytes(&mut self.src, len, &mut self.seq)?;
        }
        if cf & CF_QUAL_ARRAY != 0 && len > 0 {
            self.qual.clear();
            need(&self.comp.series.qual)?.bytes(&mut self.src, len, &mut self.qual)?;
        }
        if !self.comp.quals_as_seq && flag & FREVERSE != 0 {
            self.qual.reverse();
        }
        if cf & CF_NO_SEQ != 0 {
            self.seq.clear();
            self.qual.clear();
        }
        for b in &mut self.seq {
            *b = nt16(*b);
        }
        RecBuilder {
            tid,
            pos: i64::from(pos) - 1,
            mapq,
            flag,
            cigar: &self.cigar,
            seq: &self.seq,
            qual: &self.qual,
            aux: &self.aux,
        }
        .build(rec)?;
        // There can be millions of records, so do not waste space.
        rec.data.shrink_to_fit();
        Ok(mate)
    }

    fn tags(&mut self) -> io::Result<()> {
        let list = need(&self.comp.series.tag_list)?.int(&mut self.src)?;
        let list = usize::try_from(list)
            .ok()
            .and_then(|l| self.comp.tag_lists.get(l));
        let Some(list) = list else {
            // There may be no lists at all if no record has tags.
            return if self.comp.tag_lists.is_empty() {
                Ok(())
            } else {
                Err(bad_data("invalid tag list in CRAM"))
            };
        };
        for (i, &[a, b, ty]) in list.iter().enumerate() {
            let key = i32::from(a) << 16 | i32::from(b) << 8 | i32::from(ty);
            let enc = self
                .comp
                .tags
                .get(&key)
                .ok_or_else(|| bad_data("CRAM file lacks the data of a tag"))?;
            self.budget.spend(16)?;
            self.scratch.clear();
            enc.array(&mut self.src, &mut self.budget, &mut self.scratch)?;
            // Only strings and long CIGARs are of interest, and of tags with the
            // same name, which are not valid, the first.
            if matches!(ty, b'Z' | b'H') && list[..i].iter().any(|t| t[..2] == [a, b]) {
                continue;
            }
            if ty == b'Z' || ty == b'H' || (ty == b'B' && [a, b] == *b"CG") {
                self.aux.push(([a, b], ty, self.scratch.clone()));
            } else if [a, b] == *b"CG" {
                self.aux.push(([a, b], b'A', Vec::new()));
            }
        }
        Ok(())
    }

    /// Rebuilds CIGAR, sequence and stored qualities of a mapped read.
    fn alignment(&mut self, tid: i32, pos: i64, len: usize, no_seq: bool) -> io::Result<()> {
        let comp = self.comp;
        let s = &comp.series;
        let too_long = || bad_data("CRAM read features exceed the read length");
        let mut ref_pos = pos;
        let mut at = 0usize;
        let mut has_quals = false;
        let n = size(need(&s.n_features)?.int(&mut self.src)?)?;
        self.budget.spend(n.saturating_mul(8))?;
        for _ in 0..n {
            let code = need(&s.feature_code)?.byte(&mut self.src)?;
            let step = size(need(&s.feature_pos)?.int(&mut self.src)?)?;
            // 1-based position in the read; `len + 1` is after its end.
            at = at.saturating_add(step);
            // htsjdk stores reads without sequence with a length of 0, but with
            // features. Then only what these add counts.
            if at == 0 || (at > len.saturating_add(1) && !(no_seq && at - 1 <= self.seq.len())) {
                return Err(too_long());
            }
            let missing = (at - 1).saturating_sub(self.seq.len());
            self.check_end(tid, ref_pos, missing, no_seq)?;
            self.matching(tid, &mut ref_pos, missing, no_seq)?;
            if matches!(code, b'B' | b'Q' | b'q') && !has_quals {
                // HTSlib's value for bases without a score if others have one.
                self.qual.fill(30);
                has_quals = true;
            }
            let src = &mut self.src;
            let budget = &mut self.budget;
            let start = self.seq.len();
            // Bases must follow those that were there before.
            if matches!(code, b'S' | b'X' | b'I' | b'i' | b'b' | b'B') && start != at - 1 {
                return Err(bad_data("CRAM read features overlap"));
            }
            match code {
                b'S' => {
                    need(&s.soft_clip)?.array(src, budget, &mut self.seq)?;
                    self.push_op(CSOFT_CLIP, self.seq.len() - start);
                }
                b'I' => {
                    need(&s.insertion)?.array(src, budget, &mut self.seq)?;
                    self.push_op(CINS, self.seq.len() - start);
                }
                b'i' => {
                    self.seq.push(need(&s.base)?.byte(src)?);
                    self.push_op(CINS, 1);
                }
                b'X' => {
                    let code = need(&s.substitution)?.byte(src)?;
                    self.matching(tid, &mut ref_pos, 1, no_seq)?;
                    if let Some(base) = self.seq.last_mut() {
                        let row = match base.to_ascii_uppercase() {
                            b'A' => 0,
                            b'C' => 1,
                            b'G' => 2,
                            b'T' => 3,
                            _ => 4,
                        };
                        let row = &comp.substitutions[row];
                        *base = row.get(usize::from(code)).copied().unwrap_or(b'N');
                    }
                }
                b'b' => {
                    need(&s.bases)?.array(src, budget, &mut self.seq)?;
                    let n = self.seq.len() - start;
                    ref_pos += n as i64;
                    self.push_op(CMATCH, n);
                }
                b'B' => {
                    self.seq.push(need(&s.base)?.byte(src)?);
                    let q = need(&s.qual)?.byte(src)?;
                    match self.qual.get_mut(at - 1) {
                        Some(x) => *x = q,
                        None if no_seq => {}
                        None => return Err(too_long()),
                    }
                    ref_pos += 1;
                    self.push_op(CMATCH, 1);
                }
                b'Q' => {
                    let q = need(&s.qual)?.byte(src)?;
                    match self.qual.get_mut(at - 1) {
                        Some(x) => *x = q,
                        None if no_seq => {}
                        None => return Err(too_long()),
                    }
                }
                b'q' => {
                    self.scratch.clear();
                    need(&s.scores)?.array(src, budget, &mut self.scratch)?;
                    match self.qual.get_mut(at - 1..at - 1 + self.scratch.len()) {
                        Some(x) => x.copy_from_slice(&self.scratch),
                        None if no_seq => {}
                        None => return Err(too_long()),
                    }
                }
                b'D' | b'N' | b'P' | b'H' => {
                    let (op, series) = match code {
                        b'D' => (CDEL, &s.del_len),
                        b'N' => (CREF_SKIP, &s.skip_len),
                        b'P' => (CPAD, &s.pad_len),
                        _ => (CHARD_CLIP, &s.hard_clip),
                    };
                    let n = size(need(series)?.int(src)?)?;
                    if op == CDEL || op == CREF_SKIP {
                        ref_pos += n as i64;
                    }
                    self.push_op(op, n);
                }
                _ => return Err(bad_data("unknown read feature in CRAM")),
            }
            if self.seq.len() > len && !no_seq {
                return Err(too_long());
            }
        }
        let rest = len.saturating_sub(self.seq.len());
        self.check_end(tid, ref_pos, rest, no_seq)?;
        self.matching(tid, &mut ref_pos, rest, no_seq)
    }

    /// As in HTSlib, reads that match the reference beyond the end of their
    /// slice are an error. Slices are skipped by their end, so it must be right.
    fn check_end(&self, tid: i32, pos: i64, n: usize, no_seq: bool) -> io::Result<()> {
        let end = pos.saturating_add(n as i64);
        if n == 0 || no_seq {
            return Ok(());
        }
        let bad = match &self.source {
            RefBases::Files(refs) => {
                end > self.slice_end && refs.is_beyond(tid, end, self.slice_end)?
            }
            // Old versions of samtools can write one for several references,
            // which makes no sense.
            RefBases::Embedded(..) if self.slice_tid == MULTI_REF => true,
            RefBases::Embedded(seq, first) => {
                end.min(self.ref_len) > *first as i64 + seq.len() as i64
            }
            RefBases::Unknown => false,
        };
        if bad {
            return Err(bad_data("CRAM read extends beyond the end of its slice"));
        }
        Ok(())
    }

    /// Adds bases that are the same as in the reference.
    fn matching(&mut self, tid: i32, pos: &mut i64, n: usize, no_seq: bool) -> io::Result<()> {
        if n > 0 {
            if no_seq {
                self.seq.resize(self.seq.len() + n, b'N');
            } else {
                self.source.append(tid, *pos, n, &mut self.seq)?;
            }
            *pos += n as i64;
            self.push_op(CMATCH, n);
        }
        Ok(())
    }

    fn push_op(&mut self, op: u32, mut n: usize) {
        const MAX: usize = (1 << 28) - 1;
        if let Some(last) = self.cigar.last_mut().filter(|c| **c & 0xf == op) {
            let more = n.min(MAX - (*last >> 4) as usize);
            *last += (more as u32) << 4;
            n -= more;
        }
        while n > 0 {
            let k = n.min(MAX);
            self.cigar.push((k as u32) << 4 | op);
            n -= k;
        }
    }
}

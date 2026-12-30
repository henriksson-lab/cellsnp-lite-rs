//! Per-sample and total statistics of one position (`mplp.c` and `csp.c`).

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use crate::aln::faidx;
use crate::*;

/// A small deterministic hash for barcodes and UMIs, i.e. short byte strings.
#[derive(Clone, Copy, Default)]
pub struct ByteHasher(u64);

const HASH_K: u64 = 0x9e37_79b9_7f4a_7c15;

impl ByteHasher {
    #[inline]
    fn add(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(HASH_K);
        self.0 ^= self.0 >> 32;
    }
}

impl Hasher for ByteHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for c in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..c.len()].copy_from_slice(c);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u8(&mut self, v: u8) {
        self.add(u64::from(v));
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u128(&mut self, v: u128) {
        self.add(v as u64);
        self.add((v >> 64) as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0.wrapping_mul(HASH_K)
    }
}

type ByteHash = BuildHasherDefault<ByteHasher>;

/// UMIs of up to 15 bytes are stored inline to avoid one allocation per read.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum Umi {
    Short(u128),
    Long(Box<[u8]>),
}

impl Umi {
    #[inline]
    fn new(s: &[u8]) -> Self {
        if s.len() < 16 {
            let mut b = [0u8; 16];
            b[..s.len()].copy_from_slice(s);
            b[15] = s.len() as u8;
            Self::Short(u128::from_le_bytes(b))
        } else {
            Self::Long(s.into())
        }
    }

    fn to_vec(&self) -> Vec<u8> {
        match self {
            Self::Short(v) => {
                let b = v.to_le_bytes();
                b[..usize::from(b[15])].to_vec()
            }
            Self::Long(b) => b.to_vec(),
        }
    }
}

/// The set of UMIs already counted for a sample.
#[derive(Clone, Debug, Default)]
pub struct map_ug_t(HashSet<Umi, ByteHash>);

impl map_ug_t {
    /// Adds a UMI; `false` if it was present.
    pub fn insert(&mut self, umi: &str) -> bool {
        self.insert_bytes(&mirror_bytes(umi))
    }
    #[inline]
    pub(crate) fn insert_bytes(&mut self, umi: &[u8]) -> bool {
        self.0.insert(Umi::new(umi))
    }
    pub fn contains(&self, umi: &str) -> bool {
        self.0.contains(&Umi::new(&mirror_bytes(umi)))
    }
    pub fn len(&self) -> usize {
        self.0.len()
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
    pub fn clear(&mut self) {
        // Clearing takes time in proportion to the capacity, so a table that a
        // very deep position left behind would slow down all later ones.
        if self.0.capacity() > 1024 && self.0.len() < self.0.capacity() / 16 {
            self.0 = HashSet::default();
        } else {
            self.0.clear();
        }
    }
    /// All UMIs in sorted order.
    pub fn sorted(&self) -> Vec<Vec<u8>> {
        let mut v: Vec<_> = self.0.iter().map(Umi::to_vec).collect();
        v.sort_unstable();
        v
    }
}

/// Statistics of one sample (cell or input file).
#[derive(Debug, Clone, Default)]
pub struct csp_plp_t {
    pub bc: [usize; 5],
    pub tc: usize,
    pub ad: usize,
    pub dp: usize,
    pub oth: usize,
    pub qu: [list_qu_t; 5],
    pub qmat: [[f64; 4]; 5],
    pub gl: [f64; 5],
    pub ngl: i32,
    pub hug: map_ug_t,
    pub hug_is_init: bool,
    /// Listed in `csp_mplp_t::touched`.
    #[doc(hidden)]
    pub touched: bool,
}

/// Samples by name. Each one has a fixed slot, in order of insertion.
#[derive(Debug, Clone, Default)]
pub struct map_sg_t {
    index: HashMap<Vec<u8>, usize, ByteHash>,
    plps: Vec<csp_plp_t>,
}

impl map_sg_t {
    #[inline]
    fn slot(&self, name: &[u8]) -> Option<usize> {
        self.index.get(name).copied()
    }
    pub fn get(&self, name: &str) -> Option<&csp_plp_t> {
        self.slot(&mirror_bytes(name)).map(|i| &self.plps[i])
    }
    pub fn get_mut(&mut self, name: &str) -> Option<&mut csp_plp_t> {
        self.slot(&mirror_bytes(name)).map(|i| &mut self.plps[i])
    }
    pub fn contains_key(&self, name: &str) -> bool {
        self.slot(&mirror_bytes(name)).is_some()
    }
    /// Adds or replaces a sample and returns its slot.
    pub fn insert(&mut self, name: &str, plp: csp_plp_t) -> usize {
        let name = mirror_bytes(name).into_owned();
        let slot = *self.index.entry(name).or_insert(self.plps.len());
        if slot < self.plps.len() {
            self.plps[slot] = plp;
        } else {
            self.plps.push(plp);
        }
        slot
    }
    pub fn len(&self) -> usize {
        self.plps.len()
    }
    pub fn is_empty(&self) -> bool {
        self.plps.is_empty()
    }
    pub fn clear(&mut self) {
        self.index.clear();
        self.plps.clear();
    }
    pub fn values_mut(&mut self) -> std::slice::IterMut<'_, csp_plp_t> {
        self.plps.iter_mut()
    }
}

/// An open reference sequence file.
pub struct Faidx(faidx::Faidx);

impl Faidx {
    pub fn open(path: &Path) -> std::io::Result<Self> {
        faidx::Faidx::open(&truncate_nul_path(path)).map(Self)
    }
}

impl std::fmt::Debug for Faidx {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Faidx")
    }
}

/// Statistics of one position over all samples.
#[derive(Debug, Default)]
pub struct csp_mplp_t {
    pub chrom: Option<String>,
    pub pos: hts_pos_t,
    pub ref_idx: i8,
    pub alt_idx: i8,
    pub inf_rid: i8,
    pub inf_aid: i8,
    pub bc: [usize; 5],
    pub tc: usize,
    pub ad: usize,
    pub dp: usize,
    pub oth: usize,
    pub nr_ad: usize,
    pub nr_dp: usize,
    pub nr_oth: usize,
    pub hsg: map_sg_t,
    /// Sample names in output order.
    pub hsg_iter: Vec<String>,
    pub nsg: i32,
    pub qvec: [f64; 4],
    pub fai: Option<Faidx>,
    /// Slots of `hsg` in output order.
    #[doc(hidden)]
    pub slots: Vec<usize>,
    /// Slots that got a read at this position. Only these are visited by the
    /// statistics, as most cells have no read at most positions.
    #[doc(hidden)]
    pub touched: Vec<usize>,
    /// Results of `get_qual_vector` by quality value.
    #[doc(hidden)]
    pub qvecs: Vec<Option<[f64; 4]>>,
}

pub fn map_ug_reset(h: &mut map_ug_t) {
    h.clear();
}

pub fn map_ug_destroy(h: map_ug_t) {
    drop(h)
}

pub fn map_sg_reset_val(h: &mut map_sg_t) {
    for plp in h.values_mut() {
        csp_plp_reset(plp);
    }
}

pub fn map_sg_destroy(h: map_sg_t) {
    drop(h)
}

pub fn csp_plp_init() -> csp_plp_t {
    csp_plp_t::default()
}

pub fn csp_plp_destroy(p: csp_plp_t) {
    drop(p)
}

pub fn csp_plp_reset(p: &mut csp_plp_t) {
    p.bc = [0; 5];
    p.tc = 0;
    p.ad = 0;
    p.dp = 0;
    p.oth = 0;
    p.qu.iter_mut().for_each(list_qu_reset);
    p.qmat = [[0.0; 4]; 5];
    p.ngl = 0;
    p.hug.clear();
    p.touched = false;
}

pub fn csp_plp_print(fp: &mut dyn Write, p: &csp_plp_t, prefix: &str) {
    let mut out = Vec::new();
    let pre = mirror_bytes(prefix);
    let mut line = |text: String| {
        out.extend_from_slice(&pre);
        out.extend_from_slice(text.as_bytes());
        out.push(b'\n');
    };
    line(format!("total read count = {}", p.tc));
    line(format!("base count (A/C/G/T/N):{}", spaced(&p.bc)));
    line("qual matrix 5x4:".to_string());
    for row in &p.qmat {
        line(format!("\t{}", spaced_f64(row)));
    }
    line(format!("num of geno likelihood = {}", p.ngl));
    if p.ngl > 0 {
        let gl = &p.gl[..(p.ngl as usize).min(p.gl.len())];
        line(format!("geno likelihood:{}", spaced_f64(gl)));
    }
    if p.hug_is_init || !p.hug.is_empty() {
        line(format!("size of the map_ug = {}", p.hug.len()));
        if !p.hug.is_empty() {
            out.extend_from_slice(&pre);
            for umi in p.hug.sorted() {
                out.push(b' ');
                out.extend_from_slice(&umi);
            }
            out.push(b'\n');
        }
    }
    let _ = fp.write_all(&out);
}

fn spaced(a: &[usize]) -> String {
    a.iter().map(|v| format!(" {v}")).collect()
}

fn spaced_f64(a: &[f64]) -> String {
    a.iter()
        .map(|&v| format!(" {}", format_c_f64(v, "%.2f")))
        .collect()
}

/// Appends the decimal digits of `v`.
#[inline]
pub(crate) fn put_uint(out: &mut Vec<u8>, mut v: usize) {
    let mut b = [0u8; 20];
    let mut i = b.len();
    loop {
        i -= 1;
        b[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&b[i..]);
}

/// Formats the sample column of `cellSNP.cells.vcf`.
fn plp_vcf(p: &csp_plp_t, out: &mut Vec<u8>) -> i32 {
    if p.tc == 0 {
        out.extend_from_slice(b".:.:.:.:.:.");
        return 0;
    }
    let Some(gl) = p.gl.get(..p.ngl.max(0) as usize) else {
        return -1;
    };
    let mut m = 0;
    for i in 1..3 {
        if p.gl[i] > p.gl[m] {
            m = i;
        }
    }
    out.extend_from_slice(csp_plp_gt[m].as_bytes());
    for v in [p.ad, p.dp, p.oth] {
        out.push(b':');
        put_uint(out, v);
    }
    out.push(b':');
    let tmp = -10.0 / 10.0_f64.ln();
    for (i, &v) in gl.iter().enumerate() {
        if i != 0 {
            out.push(b',');
        }
        let r = (v * tmp).round_ties_even();
        if (0.0..1e15).contains(&r) && r.is_sign_positive() {
            put_uint(out, r as usize);
        } else {
            out.extend_from_slice(format_c_f64(v * tmp, "%.0f").as_bytes());
        }
    }
    for (i, &v) in p.bc.iter().enumerate() {
        out.push(if i == 0 { b':' } else { b',' });
        put_uint(out, v);
    }
    0
}

fn append_mirror(s: &mut KString, bytes: &[u8]) {
    s.s.extend(bytes.iter().map(|&b| b as char));
}

pub fn csp_plp_str_vcf(p: &csp_plp_t, s: &mut KString) -> i32 {
    let mut out = Vec::new();
    let ret = plp_vcf(p, &mut out);
    append_mirror(s, &out);
    ret
}

pub fn csp_plp_to_vcf(p: &csp_plp_t, s: &mut jfile_t) -> i32 {
    plp_vcf(p, &mut s.buf)
}

pub fn csp_mplp_init() -> csp_mplp_t {
    csp_mplp_t::default()
}

pub fn csp_mplp_destroy(p: csp_mplp_t) {
    drop(p)
}

fn reset_totals(p: &mut csp_mplp_t) {
    p.bc = [0; 5];
    p.tc = 0;
    p.ad = 0;
    p.dp = 0;
    p.oth = 0;
    p.nr_ad = 0;
    p.nr_dp = 0;
    p.nr_oth = 0;
    p.qvec = [0.0; 4];
}

pub fn csp_mplp_reset(p: &mut csp_mplp_t) {
    reset_totals(p);
    map_sg_reset_val(&mut p.hsg);
    p.touched.clear();
}

/// `csp_mplp_reset` for statistics that were only filled by pushing reads.
pub(crate) fn reset_touched(p: &mut csp_mplp_t) {
    reset_totals(p);
    for slot in p.touched.drain(..) {
        csp_plp_reset(&mut p.hsg.plps[slot]);
    }
}

pub fn csp_mplp_print_(fp: &mut dyn Write, p: &csp_mplp_t, prefix: &str) {
    let mut out = Vec::new();
    for text in [
        format!("ref_idx = {}, alt_idx = {}", p.ref_idx, p.alt_idx),
        format!("inf_rid = {}, inf_aid = {}", p.inf_rid, p.inf_aid),
        format!("total base count = {}", p.tc),
        format!("base count (A/C/G/T/N):{}", spaced(&p.bc)),
        format!("num of sample group = {}", p.nsg),
    ] {
        out.extend_from_slice(&mirror_bytes(prefix));
        out.extend_from_slice(text.as_bytes());
        out.push(b'\n');
    }
    let _ = fp.write_all(&out);
}

pub fn csp_mplp_print(fp: &mut dyn Write, p: &csp_mplp_t, prefix: &str) {
    csp_mplp_print_(fp, p, prefix);
    let child = format!("{}\t", trim_nul(prefix));
    for (i, name) in p.hsg_iter.iter().take(p.nsg.max(0) as usize).enumerate() {
        let _ = fp.write_all(&mirror_bytes(prefix));
        let _ = write!(fp, "SG-{i} = ");
        let _ = fp.write_all(&mirror_bytes(name));
        let _ = writeln!(fp, ":");
        if let Some(plp) = p.slots.get(i).and_then(|&slot| p.hsg.plps.get(slot)) {
            csp_plp_print(fp, plp, &child);
        }
    }
}

/// Sets the sample names. Returns -2 for duplicates and -1 for bad arguments.
pub fn csp_mplp_set_sg(p: &mut csp_mplp_t, s: &[String], n: i32) -> i32 {
    let Some(names) = usize::try_from(n)
        .ok()
        .filter(|&n| n > 0)
        .and_then(|n| s.get(..n))
    else {
        return -1;
    };
    p.touched.clear();
    p.slots.clear();
    p.hsg_iter.clear();
    p.nsg = 0;
    for name in names {
        if p.hsg.contains_key(name) {
            return -2;
        }
        p.slots.push(p.hsg.insert(name, csp_plp_t::default()));
        p.hsg_iter.push(trim_nul(name).to_owned());
    }
    p.nsg = n;
    0
}

/// Slots of all samples in output order; `None` if `nsg` is inconsistent.
fn sample_slots(p: &csp_mplp_t) -> Option<&[usize]> {
    p.slots
        .get(..p.nsg.max(0) as usize)
        // The public map may have been changed since `csp_mplp_set_sg`.
        .filter(|s| s.iter().all(|&i| i < p.hsg.plps.len()))
}

pub fn csp_mplp_prepare(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    mplp.hsg.clear();
    let (names, n) = if use_barcodes(gs) {
        (&gs.barcodes, gs.nbarcode)
    } else if use_sid(gs) {
        (&gs.sample_ids, gs.nsid)
    } else {
        return -1;
    };
    match csp_mplp_set_sg(mplp, names, n) {
        0 => {}
        -2 => {
            eprintln!("[E::csp_mplp_prepare] the barcodes or sample IDs are not unique.");
            return -1;
        }
        _ => {
            eprintln!("[E::csp_mplp_prepare] failed to set sample names.");
            return -1;
        }
    }
    for plp in mplp.hsg.values_mut() {
        plp.hug_is_init = use_umi(gs);
    }
    if let Some(path) = gs.refseq_file.as_ref() {
        match Faidx::open(path) {
            Ok(fai) => mplp.fai = Some(fai),
            Err(e) => {
                eprintln!(
                    "[E::csp_mplp_prepare] failed to load the reference '{}': {e}",
                    path.display()
                );
                if aln::is_emfile(&e) {
                    return -2;
                }
                return -1;
            }
        }
    }
    0
}

pub fn csp_mplp_base2int(c: i8) -> i8 {
    let i = seq_nt16_char2int(i32::from(c));
    if !(0..=4).contains(&i) || (i == 4 && c != b'N' as i8) {
        -1
    } else {
        i
    }
}

/// The reference base at the current position, also trying the chromosome name
/// with its `chr` prefix added or removed.
fn ref_base(mplp: &mut csp_mplp_t) -> std::io::Result<Option<u8>> {
    let (Some(chrom), Some(fai)) = (mplp.chrom.as_deref(), mplp.fai.as_mut()) else {
        return Ok(None);
    };
    let chrom = mirror_bytes(chrom);
    if fai.0.contains(&chrom) {
        fai.0.base(&chrom, mplp.pos)
    } else {
        let other = match chrom.strip_prefix(b"chr") {
            Some(rest) => rest.to_vec(),
            None => [b"chr", &chrom[..]].concat(),
        };
        if !fai.0.contains(&other) {
            fai.0.warn_missing(&chrom);
        }
        fai.0.base(&other, mplp.pos)
    }
}

pub fn csp_mplp_get_ref(mplp: &mut csp_mplp_t, len: &mut hts_pos_t) -> Option<String> {
    match ref_base(mplp) {
        Ok(Some(b)) => {
            *len = 1;
            Some((b as char).to_string())
        }
        _ => {
            *len = -1;
            None
        }
    }
}

/// Adds a read. Returns 0 if it was counted, 1 if its barcode is not listed,
/// 2 if its UMI was seen before and a negative value on error.
pub fn csp_mplp_push(
    pileup: &csp_pileup_t,
    mplp: &mut csp_mplp_t,
    sid: i32,
    gs: &global_settings,
) -> i32 {
    push(
        pileup.base,
        pileup.qual,
        use_umi(gs).then(|| mirror_bytes(pileup.umi.as_deref().unwrap_or_default())),
        use_barcodes(gs).then(|| mirror_bytes(pileup.cb.as_deref().unwrap_or_default())),
        mplp,
        sid,
    )
}

#[inline]
pub(crate) fn push<B: AsRef<[u8]>>(
    base: i8,
    qual: i8,
    umi: Option<B>,
    cb: Option<B>,
    mplp: &mut csp_mplp_t,
    sid: i32,
) -> i32 {
    let slot = match cb {
        Some(cb) => match mplp.hsg.slot(cb.as_ref()) {
            Some(slot) => slot,
            None => return 1,
        },
        None => match usize::try_from(sid).ok().and_then(|i| mplp.slots.get(i)) {
            Some(&slot) => slot,
            None => return -1,
        },
    };
    let Ok(idx) = usize::try_from(seq_nt16_idx2int(i32::from(base))) else {
        return -1;
    };
    let Some(plp) = mplp.hsg.plps.get_mut(slot) else {
        return -1;
    };
    if !plp.touched {
        plp.touched = true;
        mplp.touched.push(slot);
    }
    if let Some(umi) = umi {
        plp.hug_is_init = true;
        if !plp.hug.insert_bytes(umi.as_ref()) {
            return 2;
        }
    }
    plp.bc[idx] += 1;
    plp.qu[idx].push(qual);
    0
}

/// Computes all statistics of the position. Returns 1 if it is filtered.
pub fn csp_mplp_stat(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    let Some(slots) = sample_slots(mplp).map(<[usize]>::to_vec) else {
        return -1;
    };
    stat(mplp, gs, &slots)
}

/// `csp_mplp_stat` for statistics that were only filled by pushing reads.
pub(crate) fn stat_touched(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    let mut slots = std::mem::take(&mut mplp.touched);
    slots.retain(|&s| s < mplp.hsg.plps.len());
    // Slots follow the output order.
    slots.sort_unstable();
    let ret = stat(mplp, gs, &slots);
    mplp.touched = slots;
    ret
}

fn stat(mplp: &mut csp_mplp_t, gs: &global_settings, slots: &[usize]) -> i32 {
    // The field is public, so make sure of its size.
    mplp.qvecs.resize(256, None);
    for &slot in slots {
        let plp = &mut mplp.hsg.plps[slot];
        for (total, &n) in mplp.bc.iter_mut().zip(&plp.bc) {
            plp.tc = plp.tc.saturating_add(n);
            *total = total.saturating_add(n);
        }
    }
    mplp.tc = mplp.bc.iter().fold(mplp.tc, |a, &b| a.saturating_add(b));
    if mplp.tc < gs.min_count.max(0) as usize {
        return 1;
    }
    infer_allele(&mplp.bc, &mut mplp.inf_rid, &mut mplp.inf_aid);
    if (mplp.bc[mplp.inf_aid as usize] as f64) < mplp.tc as f64 * gs.min_maf {
        return 1;
    }
    if mplp.ref_idx < 0 {
        if mplp.fai.is_some() {
            let base = match ref_base(mplp) {
                Ok(Some(base)) => base,
                Ok(None) => return 1,
                Err(e) => {
                    eprintln!("[E::csp_mplp_stat] failed to read the reference: {e}");
                    return -1;
                }
            };
            mplp.ref_idx = seq_nt16_char2int(i32::from(base));
            infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
        } else {
            mplp.ref_idx = mplp.inf_rid;
            mplp.alt_idx = mplp.inf_aid;
        }
    } else if mplp.alt_idx < 0 {
        infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
    }
    let (Ok(ridx), Ok(aidx)) = (usize::try_from(mplp.ref_idx), usize::try_from(mplp.alt_idx))
    else {
        return -1;
    };
    if ridx >= 5 || aidx >= 5 {
        return -1;
    }
    // If the input lists the same base as REF and ALT, its reads must not be
    // counted twice (`oth` would wrap around).
    let depth = |bc: &[usize; 5]| {
        if ridx == aidx {
            bc[aidx]
        } else {
            bc[ridx].saturating_add(bc[aidx])
        }
    };
    mplp.ad = mplp.bc[aidx];
    mplp.dp = depth(&mplp.bc);
    mplp.oth = mplp.tc.saturating_sub(mplp.dp);
    for &slot in slots {
        let plp = &mut mplp.hsg.plps[slot];
        plp.ad = plp.bc[aidx];
        plp.dp = depth(&plp.bc);
        plp.oth = plp.tc.saturating_sub(plp.dp);
        mplp.nr_ad += usize::from(plp.ad != 0);
        mplp.nr_dp += usize::from(plp.dp != 0);
        mplp.nr_oth += usize::from(plp.oth != 0);
        if gs.is_genotype {
            for (qu, row) in plp.qu.iter().zip(&mut plp.qmat) {
                for &q in qu {
                    let v = mplp.qvecs[usize::from(q as u8)].get_or_insert_with(|| {
                        let mut v = [0.0; 4];
                        get_qual_vector(f64::from(q), 45.0, 0.25, &mut v);
                        v
                    });
                    for (sum, x) in row.iter_mut().zip(v) {
                        *sum += *x;
                    }
                }
            }
            if qual_matrix_to_geno(
                &plp.qmat,
                &plp.bc,
                mplp.ref_idx,
                mplp.alt_idx,
                gs.doublet_gl as i32,
                &mut plp.gl,
                &mut plp.ngl,
            ) < 0
            {
                return -1;
            }
        }
    }
    0
}

fn mplp_vcf(p: &csp_mplp_t, out: &mut Vec<u8>) -> i32 {
    let Some(slots) = sample_slots(p) else {
        return -1;
    };
    for &slot in slots {
        out.push(b'\t');
        if plp_vcf(&p.hsg.plps[slot], out) < 0 {
            return -1;
        }
    }
    0
}

pub fn csp_mplp_str_vcf(p: &csp_mplp_t, s: &mut KString) -> i32 {
    let mut out = Vec::new();
    let ret = mplp_vcf(p, &mut out);
    append_mirror(s, &out);
    ret
}

pub fn csp_mplp_to_vcf(p: &csp_mplp_t, s: &mut jfile_t) -> i32 {
    mplp_vcf(p, &mut s.buf)
}

/// Formats matrix entries; `idx` is the SNP column, left out in tmp files.
fn plp_mtx(plp: &csp_plp_t, sample: usize, idx: [Option<usize>; 3], out: [&mut Vec<u8>; 3]) {
    for ((v, idx), out) in [plp.ad, plp.dp, plp.oth].into_iter().zip(idx).zip(out) {
        if v != 0 {
            if let Some(idx) = idx {
                put_uint(out, idx);
                out.push(b'\t');
            }
            put_uint(out, sample);
            out.push(b'\t');
            put_uint(out, v);
            out.push(b'\n');
        }
    }
}

fn mplp_mtx(mplp: &csp_mplp_t, idx: [Option<usize>; 3], out: [&mut Vec<u8>; 3]) -> i32 {
    let Some(slots) = sample_slots(mplp) else {
        return -1;
    };
    let [ad, dp, oth] = out;
    for (i, &slot) in slots.iter().enumerate() {
        plp_mtx(&mplp.hsg.plps[slot], i + 1, idx, [ad, dp, oth]);
    }
    0
}

fn str_mtx(mplp: &csp_mplp_t, ks: [&mut KString; 3], idx: Option<usize>) -> i32 {
    let mut out = [Vec::new(), Vec::new(), Vec::new()];
    let [ad, dp, oth] = &mut out;
    let ret = mplp_mtx(mplp, [idx; 3], [ad, dp, oth]);
    for (ks, out) in ks.into_iter().zip(&mut out) {
        if ret == 0 && idx.is_none() {
            out.push(b'\n');
        }
        append_mirror(ks, out);
    }
    ret
}

pub fn csp_mplp_str_mtx(
    mplp: &csp_mplp_t,
    ks_ad: &mut KString,
    ks_dp: &mut KString,
    ks_oth: &mut KString,
    idx: usize,
) -> i32 {
    str_mtx(mplp, [ks_ad, ks_dp, ks_oth], Some(idx))
}

pub fn csp_mplp_str_mtx_tmp(
    mplp: &csp_mplp_t,
    ks_ad: &mut KString,
    ks_dp: &mut KString,
    ks_oth: &mut KString,
) -> i32 {
    str_mtx(mplp, [ks_ad, ks_dp, ks_oth], None)
}

fn finish_mtx(fs: [&mut jfile_t; 3]) -> i32 {
    let mut ok = true;
    for f in fs {
        let end: &[u8] = if f.is_tmp { b"\n" } else { b"" };
        ok &= put_bytes(f, end);
    }
    if ok {
        0
    } else {
        -1
    }
}

pub fn csp_mplp_to_mtx(
    mplp: &csp_mplp_t,
    fs_ad: &mut jfile_t,
    fs_dp: &mut jfile_t,
    fs_oth: &mut jfile_t,
    idx: usize,
) -> i32 {
    let col = |f: &jfile_t| (!f.is_tmp).then_some(idx);
    let idx = [col(fs_ad), col(fs_dp), col(fs_oth)];
    if mplp_mtx(mplp, idx, [&mut fs_ad.buf, &mut fs_dp.buf, &mut fs_oth.buf]) < 0 {
        return -1;
    }
    finish_mtx([fs_ad, fs_dp, fs_oth])
}

/// `csp_mplp_to_mtx` for tmp files after `stat_touched`. Samples that were
/// not touched have nothing to write.
pub(crate) fn to_mtx_touched(
    mplp: &csp_mplp_t,
    fs_ad: &mut jfile_t,
    fs_dp: &mut jfile_t,
    fs_oth: &mut jfile_t,
) -> i32 {
    // csp_mplp_prepare fills an empty map, so slots are sample numbers.
    for &slot in &mplp.touched {
        plp_mtx(
            &mplp.hsg.plps[slot],
            slot + 1,
            [None; 3],
            [&mut fs_ad.buf, &mut fs_dp.buf, &mut fs_oth.buf],
        );
    }
    finish_mtx([fs_ad, fs_dp, fs_oth])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn umi_set_gives_back_a_large_table() {
        let mut set = map_ug_t::default();
        for i in 0..50_000 {
            assert!(set.insert(&format!("{i}")));
        }
        set.clear();
        assert!(set.is_empty() && set.insert("ACGT") && !set.insert("ACGT"));
        set.clear();
        assert!(set.0.capacity() <= 1024);
        assert!(set.insert("ACGT"));
    }
}

//! Read filtering and base extraction shared by the fetch and pileup modes.

use std::borrow::Cow;

use crate::aln::record::{consumes_ref, is_match, BamRec, CINS, CREF_SKIP, CSOFT_CLIP};
use crate::*;

/// Access to the fields of an alignment, implemented by encoded BAM records
/// and by the public [`BamRecord`], so that both take the same code path.
pub(crate) trait Aln {
    fn tid(&self) -> i32;
    fn pos(&self) -> i64;
    fn flag(&self) -> i32;
    fn mapq(&self) -> i32;
    fn n_cigar(&self) -> usize;
    fn cigar(&self, i: usize) -> (u32, i64);
    /// 4-bit base code and quality, `None` past the stored sequence.
    fn base_qual(&self, i: usize) -> Option<(i8, i8)>;
    fn aux(&self, tag: [u8; 2]) -> Option<Cow<'_, [u8]>>;
}

impl Aln for BamRec {
    fn tid(&self) -> i32 {
        self.tid
    }
    fn pos(&self) -> i64 {
        self.pos
    }
    fn flag(&self) -> i32 {
        i32::from(self.flag)
    }
    fn mapq(&self) -> i32 {
        i32::from(self.mapq)
    }
    fn n_cigar(&self) -> usize {
        BamRec::n_cigar(self)
    }
    fn cigar(&self, i: usize) -> (u32, i64) {
        BamRec::cigar(self, i)
    }
    fn base_qual(&self, i: usize) -> Option<(i8, i8)> {
        Some((self.base(i)? as i8, self.qual(i)? as i8))
    }
    fn aux(&self, tag: [u8; 2]) -> Option<Cow<'_, [u8]>> {
        self.aux_str(tag).map(Cow::Borrowed)
    }
}

impl Aln for BamRecord {
    fn tid(&self) -> i32 {
        self.tid
    }
    fn pos(&self) -> i64 {
        self.pos
    }
    fn flag(&self) -> i32 {
        self.flag
    }
    fn mapq(&self) -> i32 {
        self.mapq
    }
    fn n_cigar(&self) -> usize {
        self.cigar.len()
    }
    fn cigar(&self, i: usize) -> (u32, i64) {
        let (op, len) = self.cigar[i];
        (op as u32, i64::from(len.max(0)))
    }
    fn base_qual(&self, i: usize) -> Option<(i8, i8)> {
        Some((*self.seq.get(i)?, self.qual.get(i).copied().unwrap_or(0)))
    }
    fn aux(&self, tag: [u8; 2]) -> Option<Cow<'_, [u8]>> {
        self.aux.get(&tag).map(|s| mirror_bytes(s))
    }
}

/// The read filters of the settings in a form that is cheap to apply.
pub(crate) struct Filter {
    umi_tag: Option<[u8; 2]>,
    cell_tag: Option<[u8; 2]>,
    min_mapq: i32,
    exclude: i32,
    require: i32,
    no_orphan: bool,
    min_len: i64,
}

/// What a read contributes to a position.
#[derive(Default)]
pub(crate) struct Obs<'a> {
    pub(crate) umi: Option<Cow<'a, [u8]>>,
    pub(crate) cb: Option<Cow<'a, [u8]>>,
    pub(crate) base: i8,
    pub(crate) qual: i8,
    pub(crate) qpos: i64,
    pub(crate) is_del: bool,
    pub(crate) is_refskip: bool,
    pub(crate) laln: i64,
}

/// Base code of `N`.
const BASE_N: i8 = 15;

fn mapped_len<R: Aln>(r: &R) -> i64 {
    (0..r.n_cigar())
        .map(|i| r.cigar(i))
        .filter(|&(op, _)| is_match(op))
        .map(|(_, l)| l)
        .sum()
}

impl Filter {
    pub(crate) fn new(gs: &global_settings) -> Self {
        Self {
            umi_tag: gs.umi_tag.as_deref().map(c_aux_tag2),
            cell_tag: gs.cell_tag.as_deref().map(c_aux_tag2),
            min_mapq: gs.min_mapq,
            exclude: gs.rflag_filter,
            require: gs.rflag_require,
            no_orphan: gs.no_orphan,
            min_len: i64::from(gs.min_len),
        }
    }

    /// Flag and mapping quality filters.
    #[inline]
    pub(crate) fn keep<R: Aln>(&self, r: &R) -> bool {
        let flag = r.flag();
        !(r.tid() < 0
            || flag & BAM_FUNMAP != 0
            || r.mapq() < self.min_mapq
            || self.exclude & flag != 0
            || (self.require != 0 && self.require & flag == 0)
            || (self.no_orphan && flag & BAM_FPAIRED != 0 && flag & BAM_FPROPER_PAIR == 0))
    }

    #[inline]
    fn tags<'a, R: Aln>(&self, r: &'a R, o: &mut Obs<'a>) -> bool {
        if let Some(tag) = self.umi_tag {
            o.umi = r.aux(tag);
            if o.umi.is_none() {
                return false;
            }
        }
        if let Some(tag) = self.cell_tag {
            o.cb = r.aux(tag);
            if o.cb.is_none() {
                return false;
            }
        }
        true
    }

    /// `fetch_read` of `csp_fetch.c`: 0 if the read is usable at `pos`,
    /// 1 without the required tags, 2 if filtered and -1 on misuse.
    pub(crate) fn fetch<'a, R: Aln>(&self, pos: i64, r: &'a R, o: &mut Obs<'a>) -> i32 {
        if !self.tags(r, o) {
            return 1;
        }
        if !self.keep(r) {
            return 2;
        }
        if r.pos() > pos {
            return -1;
        }
        let (mut x, mut y) = (r.pos(), 0);
        let mut hit = false;
        for i in 0..r.n_cigar() {
            let (op, len) = r.cigar(i);
            if consumes_ref(op) {
                if x.saturating_add(len) > pos {
                    if !is_match(op) {
                        o.is_del = true;
                        o.is_refskip = op == CREF_SKIP;
                        o.qpos = y;
                        return 2;
                    }
                    o.qpos = y + (pos - x);
                    hit = true;
                    break;
                }
                x = x.saturating_add(len);
            }
            if is_match(op) || op == CINS || op == CSOFT_CLIP {
                y += len;
            }
        }
        if !hit {
            // No aligned base at all, e.g. a CIGAR of insertions only.
            return 2;
        }
        let laln = mapped_len(r);
        if laln < self.min_len {
            return 2;
        }
        o.laln = laln;
        self.base(r, o);
        0
    }

    /// `pileup_read` of `csp_pileup.c`; return values as for `fetch`. The
    /// position fields of `o` are set by the caller.
    #[inline]
    pub(crate) fn pileup<'a, R: Aln>(&self, r: &'a R, o: &mut Obs<'a>) -> i32 {
        if !self.tags(r, o) {
            return 1;
        }
        if o.is_del || o.is_refskip {
            return 2;
        }
        if self.min_len > 0 {
            // Usually set by the caller, as it is the same in every column.
            let laln = if o.laln > 0 { o.laln } else { mapped_len(r) };
            if laln < self.min_len {
                return 2;
            }
            o.laln = laln;
        }
        self.base(r, o);
        0
    }

    #[inline]
    fn base<R: Aln>(&self, r: &R, o: &mut Obs<'_>) {
        // Records may come without sequence (`*`); such reads count as N.
        (o.base, o.qual) = usize::try_from(o.qpos)
            .ok()
            .and_then(|i| r.base_qual(i))
            .unwrap_or((BASE_N, 0));
    }
}

use std::{
    collections::HashMap,
    ffi::{c_char, c_int, c_void, CStr},
};

use crate::htslib_mini_rs::bgzf::{bgzf_check_EOF, bgzf_peek, bgzf_read};
use crate::htslib_mini_rs::hts::{
    htsFile, hts_idx_load3, hts_idx_t, hts_itr_multi_next, hts_itr_next, hts_itr_query, hts_itr_t,
    hts_pos_t, hts_reg2bin, kputc, kputc_, kputd, kputsn, kputsn_, kputuw, kputw, ks_expand,
    kstring_t, BGZF, HTS_FMT_BAI, HTS_FMT_CRAI, HTS_FORMAT_BAM, HTS_FORMAT_CRAM,
    HTS_FORMAT_EMPTY_FORMAT, HTS_FORMAT_FASTA_FORMAT, HTS_FORMAT_FASTQ_FORMAT, HTS_FORMAT_SAM,
    HTS_IDX_SAVE_REMOTE, HTS_POS_MAX,
};

extern "C" {
    fn hpeek(
        fp: *mut crate::htslib_mini_rs::hts::hFILE,
        buffer: *mut c_void,
        nbytes: usize,
    ) -> isize;
}

pub const BAM_CMATCH: c_int = 0;
pub const BAM_CINS: c_int = 1;
pub const BAM_CDEL: c_int = 2;
pub const BAM_CREF_SKIP: c_int = 3;
pub const BAM_CSOFT_CLIP: c_int = 4;
pub const BAM_CHARD_CLIP: c_int = 5;
pub const BAM_CPAD: c_int = 6;
pub const BAM_CEQUAL: c_int = 7;
pub const BAM_CDIFF: c_int = 8;
pub const BAM_CIGAR_SHIFT: u32 = 4;
pub const BAM_CIGAR_MASK: u32 = 0x0f;

pub const BAM_CIGAR_TYPE: [i32; 16] = [3, 1, 2, 2, 1, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0];
pub static BAM_CIGAR_TABLE: [i8; 16] = [3, 1, 2, 2, 1, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0];

pub const BAM_FPAIRED: c_int = 1;
pub const BAM_FPROPER_PAIR: c_int = 2;
pub const BAM_FUNMAP: c_int = 4;
pub const BAM_FMUNMAP: c_int = 8;
pub const BAM_FREVERSE: c_int = 16;
pub const BAM_FMREVERSE: c_int = 32;
pub const BAM_FREAD1: c_int = 64;
pub const BAM_FREAD2: c_int = 128;
pub const BAM_FSECONDARY: c_int = 256;
pub const BAM_FQCFAIL: c_int = 512;
pub const BAM_FDUP: c_int = 1024;
pub const BAM_FSUPPLEMENTARY: c_int = 2048;

pub const BAM_USER_OWNS_STRUCT: u32 = 1;
pub const BAM_USER_OWNS_DATA: u32 = 2;

fn set_pileup_is_del(p: *mut bam_pileup1_t, value: bool) {
    unsafe {
        if value {
            (*p).bitfields |= 1;
        } else {
            (*p).bitfields &= !1;
        }
    }
}

fn set_pileup_is_head(p: *mut bam_pileup1_t, value: bool) {
    unsafe {
        if value {
            (*p).bitfields |= 1 << 1;
        } else {
            (*p).bitfields &= !(1 << 1);
        }
    }
}

fn set_pileup_is_tail(p: *mut bam_pileup1_t, value: bool) {
    unsafe {
        if value {
            (*p).bitfields |= 1 << 2;
        } else {
            (*p).bitfields &= !(1 << 2);
        }
    }
}

fn set_pileup_is_refskip(p: *mut bam_pileup1_t, value: bool) {
    unsafe {
        if value {
            (*p).bitfields |= 1 << 3;
        } else {
            (*p).bitfields &= !(1 << 3);
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct bam1_core_t {
    pub pos: hts_pos_t,
    pub tid: i32,
    pub bin: u16,
    pub qual: u8,
    pub l_extranul: u8,
    pub flag: u16,
    pub l_qname: u16,
    pub n_cigar: u32,
    pub l_qseq: i32,
    pub mtid: i32,
    pub mpos: hts_pos_t,
    pub isize: hts_pos_t,
}

#[repr(C)]
pub struct bam1_t {
    pub core: bam1_core_t,
    pub id: u64,
    pub data: *mut u8,
    pub l_data: c_int,
    pub m_data: u32,
    pub mempolicy_and_reserved: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub union bam_pileup_cd {
    pub p: *mut c_void,
    pub i: i64,
    pub f: f64,
}

#[repr(C)]
pub struct bam_pileup1_t {
    pub b: *mut bam1_t,
    pub qpos: i32,
    pub indel: i32,
    pub level: i32,
    pub bitfields: u32,
    pub cd: bam_pileup_cd,
    pub cigar_ind: i32,
}

#[repr(C)]
pub struct sam_hrec_sq_t {
    pub name: *const c_char,
    pub len: hts_pos_t,
    pub ty: *mut c_void,
}

#[repr(C)]
pub struct sam_hrecs_t {
    pub h: *mut c_void,
    pub first_line: *mut c_void,
    pub str_pool: *mut c_void,
    pub type_pool: *mut c_void,
    pub tag_pool: *mut c_void,
    pub nref: c_int,
    pub ref_sz: c_int,
    pub ref_: *mut sam_hrec_sq_t,
    pub ref_hash: *mut c_void,
    pub nrg: c_int,
    pub rg_sz: c_int,
    pub rg: *mut c_void,
    pub rg_hash: *mut c_void,
    pub npg: c_int,
    pub pg_sz: c_int,
    pub npg_end: c_int,
    pub npg_end_alloc: c_int,
    pub pg: *mut c_void,
    pub pg_hash: *mut c_void,
    pub pg_end: *mut c_int,
    pub ID_buf: *mut c_char,
    pub ID_buf_sz: u32,
    pub ID_cnt: c_int,
    pub dirty: c_int,
    pub refs_changed: c_int,
    pub pgs_changed: c_int,
    pub type_count: c_int,
    pub type_order: *mut [c_char; 3],
}

#[repr(C)]
pub struct khash_s2i_t {
    pub n_buckets: u32,
    pub size: u32,
    pub n_occupied: u32,
    pub upper_bound: u32,
    pub flags: *mut u32,
    pub keys: *mut *mut c_char,
    pub vals: *mut i64,
}

#[repr(C)]
pub struct khash_m_s2i_t {
    pub n_buckets: u32,
    pub size: u32,
    pub n_occupied: u32,
    pub upper_bound: u32,
    pub flags: *mut u32,
    pub keys: *mut *mut c_char,
    pub vals: *mut c_int,
}

#[repr(C)]
pub struct sam_hdr_t {
    pub n_targets: i32,
    pub ignore_sam_err: i32,
    pub l_text: usize,
    pub target_len: *mut u32,
    pub cigar_tab: *const i8,
    pub target_name: *mut *mut c_char,
    pub text: *mut c_char,
    pub sdict: *mut c_void,
    pub hrecs: *mut sam_hrecs_t,
    pub ref_count: u32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct cstate_t {
    pub k: c_int,
    pub y: c_int,
    pub x: hts_pos_t,
    pub end: hts_pos_t,
}

pub const G_CSTATE_NULL: cstate_t = cstate_t {
    k: -1,
    y: 0,
    x: 0,
    end: 0,
};

#[repr(C)]
pub struct lbnode_t {
    pub b: bam1_t,
    pub beg: hts_pos_t,
    pub end: hts_pos_t,
    pub s: cstate_t,
    pub next: *mut lbnode_t,
    pub cd: bam_pileup_cd,
}

#[repr(C)]
pub struct mempool_t {
    pub cnt: c_int,
    pub n: c_int,
    pub max: c_int,
    pub padding_0: c_int,
    pub buf: *mut *mut lbnode_t,
}

#[repr(C)]
pub struct olap_hash_t {
    _private: [u8; 0],
}

type OlapHash = HashMap<Vec<u8>, *mut lbnode_t>;

pub type bam_plp_t = *mut bam_plp_s;
pub type bam_plp_auto_f = Option<unsafe extern "C" fn(*mut c_void, *mut bam1_t) -> c_int>;
pub type bam_plp_constructor_f =
    Option<unsafe extern "C" fn(*mut c_void, *const bam1_t, *mut bam_pileup_cd) -> c_int>;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct bam_plp_s {
    pub mp: *mut mempool_t,
    pub head: *mut lbnode_t,
    pub tail: *mut lbnode_t,
    pub tid: i32,
    pub max_tid: i32,
    pub pos: hts_pos_t,
    pub max_pos: hts_pos_t,
    pub is_eof: c_int,
    pub max_plp: c_int,
    pub error: c_int,
    pub maxcnt: c_int,
    pub id: u64,
    pub plp: *mut bam_pileup1_t,
    pub b: *mut bam1_t,
    pub func: bam_plp_auto_f,
    pub data: *mut c_void,
    pub overlaps: *mut olap_hash_t,
    pub plp_construct: bam_plp_constructor_f,
    pub plp_destruct: bam_plp_constructor_f,
}

pub type bam_mplp_t = *mut bam_mplp_s;

#[repr(C)]
pub struct bam_mplp_s {
    pub n: c_int,
    pub min_tid: i32,
    pub tid: *mut i32,
    pub min_pos: hts_pos_t,
    pub pos: *mut hts_pos_t,
    pub iter: *mut bam_plp_t,
    pub n_plp: *mut c_int,
    pub plp: *mut *const bam_pileup1_t,
}

pub unsafe fn sam_hdr_init() -> *mut sam_hdr_t {
    let h = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<sam_hdr_t>() as u64)
        .cast::<sam_hdr_t>();
    if h.is_null() {
        return std::ptr::null_mut();
    }
    (*h).cigar_tab = BAM_CIGAR_TABLE.as_ptr();
    h
}

unsafe fn parse_sq_target(line: &[u8]) -> Option<(&[u8], u32)> {
    if !line.starts_with(b"@SQ\t") {
        return None;
    }
    let mut name = None;
    let mut len = None;
    for field in line.split(|&b| b == b'\t').skip(1) {
        if field.starts_with(b"SN:") {
            name = Some(&field[3..]);
        } else if field.starts_with(b"LN:") {
            let mut value = 0u64;
            let digits = &field[3..];
            if digits.is_empty() {
                return None;
            }
            for &ch in digits {
                if !ch.is_ascii_digit() {
                    return None;
                }
                value = value.checked_mul(10)?.checked_add((ch - b'0') as u64)?;
                if value > u32::MAX as u64 {
                    return None;
                }
            }
            len = Some(value as u32);
        }
    }
    Some((name?, len?))
}

unsafe fn sam_hdr_append_target(h: *mut sam_hdr_t, name: &[u8], len: u32) -> c_int {
    let new_n = (*h).n_targets + 1;
    if new_n <= 0 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
        return -1;
    }

    let target_len = crate::htslib_mini_rs::c_compat::realloc(
        (*h).target_len.cast(),
        new_n as u64 * std::mem::size_of::<u32>() as u64,
    )
    .cast::<u32>();
    if target_len.is_null() {
        return -1;
    }
    (*h).target_len = target_len;

    let target_name = crate::htslib_mini_rs::c_compat::realloc(
        (*h).target_name.cast(),
        new_n as u64 * std::mem::size_of::<*mut c_char>() as u64,
    )
    .cast::<*mut c_char>();
    if target_name.is_null() {
        return -1;
    }
    (*h).target_name = target_name;

    let dup = crate::htslib_mini_rs::c_compat::malloc(name.len() as u64 + 1).cast::<c_char>();
    if dup.is_null() {
        return -1;
    }
    crate::htslib_mini_rs::c_compat::memcpy(dup.cast(), name.as_ptr().cast(), name.len() as u64);
    *dup.add(name.len()) = 0;

    let idx = (*h).n_targets as usize;
    *(*h).target_name.add(idx) = dup;
    *(*h).target_len.add(idx) = len;
    (*h).n_targets = new_n;
    0
}

unsafe fn sam_hdr_fill_targets_from_text(h: *mut sam_hdr_t) -> c_int {
    if (*h).text.is_null() || (*h).l_text == 0 {
        return 0;
    }
    let text = std::slice::from_raw_parts((*h).text.cast::<u8>(), (*h).l_text);
    for raw in text.split(|&b| b == b'\n') {
        let line = raw.strip_suffix(b"\r").unwrap_or(raw);
        if line.is_empty() {
            continue;
        }
        if line.starts_with(b"@SQ\t") {
            let Some((name, len)) = parse_sq_target(line) else {
                return -1;
            };
            if sam_hdr_append_target(h, name, len) < 0 {
                return -1;
            }
        }
    }
    0
}

pub unsafe fn sam_hdr_add_lines(_h: *mut sam_hdr_t, _lines: *const c_char, _len: usize) -> c_int {
    if _h.is_null() || _lines.is_null() {
        return -1;
    }
    if _len == 0 && *_lines == 0 {
        return 0;
    }
    if !(*_h).hrecs.is_null() {
        return -1;
    }

    let old_len = (*_h).l_text;
    let new_len = match old_len.checked_add(_len) {
        Some(v) => v,
        None => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
            return -1;
        }
    };
    let text = crate::htslib_mini_rs::c_compat::realloc((*_h).text.cast(), new_len as u64 + 1)
        .cast::<c_char>();
    if text.is_null() {
        return -1;
    }
    (*_h).text = text;
    if _len > 0 {
        crate::htslib_mini_rs::c_compat::memcpy(
            (*_h).text.add(old_len).cast(),
            _lines.cast(),
            _len as u64,
        );
    }
    (*_h).l_text = new_len;
    *(*_h).text.add(new_len) = 0;

    let mut tmp = sam_hdr_t {
        n_targets: 0,
        ignore_sam_err: 0,
        l_text: _len,
        target_len: std::ptr::null_mut(),
        cigar_tab: std::ptr::null(),
        target_name: std::ptr::null_mut(),
        text: _lines.cast_mut(),
        sdict: std::ptr::null_mut(),
        hrecs: std::ptr::null_mut(),
        ref_count: 0,
    };
    let ret = sam_hdr_fill_targets_from_text(&mut tmp);
    if ret < 0 {
        for i in 0..tmp.n_targets {
            crate::htslib_mini_rs::c_compat::free(
                *tmp.target_name.add(i as usize).cast::<*mut c_void>(),
            );
        }
        crate::htslib_mini_rs::c_compat::free(tmp.target_name.cast());
        crate::htslib_mini_rs::c_compat::free(tmp.target_len.cast());
        return ret;
    }
    if tmp.n_targets > 0 {
        let old_n = (*_h).n_targets;
        let new_n = old_n + tmp.n_targets;
        let target_len = crate::htslib_mini_rs::c_compat::realloc(
            (*_h).target_len.cast(),
            new_n as u64 * std::mem::size_of::<u32>() as u64,
        )
        .cast::<u32>();
        if target_len.is_null() {
            for i in 0..tmp.n_targets {
                crate::htslib_mini_rs::c_compat::free(
                    *tmp.target_name.add(i as usize).cast::<*mut c_void>(),
                );
            }
            crate::htslib_mini_rs::c_compat::free(tmp.target_name.cast());
            crate::htslib_mini_rs::c_compat::free(tmp.target_len.cast());
            return -1;
        }
        (*_h).target_len = target_len;
        let target_name = crate::htslib_mini_rs::c_compat::realloc(
            (*_h).target_name.cast(),
            new_n as u64 * std::mem::size_of::<*mut c_char>() as u64,
        )
        .cast::<*mut c_char>();
        if target_name.is_null() {
            for i in 0..tmp.n_targets {
                crate::htslib_mini_rs::c_compat::free(
                    *tmp.target_name.add(i as usize).cast::<*mut c_void>(),
                );
            }
            crate::htslib_mini_rs::c_compat::free(tmp.target_name.cast());
            crate::htslib_mini_rs::c_compat::free(tmp.target_len.cast());
            return -1;
        }
        (*_h).target_name = target_name;
        for i in 0..tmp.n_targets {
            *(*_h).target_name.add((old_n + i) as usize) = *tmp.target_name.add(i as usize);
            *(*_h).target_len.add((old_n + i) as usize) = *tmp.target_len.add(i as usize);
            *tmp.target_name.add(i as usize) = std::ptr::null_mut();
        }
        (*_h).n_targets = new_n;
    }
    crate::htslib_mini_rs::c_compat::free(tmp.target_name.cast());
    crate::htslib_mini_rs::c_compat::free(tmp.target_len.cast());
    ret
}

pub unsafe fn sam_hdr_parse(_l_text: usize, _text: *const c_char) -> *mut sam_hdr_t {
    let h = sam_hdr_init();
    if h.is_null() {
        return std::ptr::null_mut();
    }
    if sam_hdr_add_lines(h, _text, _l_text) != 0 {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    h
}

pub unsafe fn sam_hdr_length(_h: *mut sam_hdr_t) -> usize {
    if _h.is_null() {
        return usize::MAX;
    }
    if !(*_h).hrecs.is_null() {
        return hts_sys::sam_hdr_length(_h.cast()) as usize;
    }
    (*_h).l_text as usize
}

pub unsafe fn sam_hdr_str(_h: *mut sam_hdr_t) -> *const c_char {
    if _h.is_null() {
        return std::ptr::null();
    }
    if !(*_h).hrecs.is_null() {
        return hts_sys::sam_hdr_str(_h.cast());
    }
    (*_h).text
}

pub unsafe fn sam_hdr_nref(_h: *const sam_hdr_t) -> c_int {
    if _h.is_null() {
        return -1;
    }
    if !(*_h).hrecs.is_null() {
        return (*(*_h).hrecs).nref;
    }
    (*_h).n_targets
}

pub unsafe fn sam_hdr_dup(_h0: *const sam_hdr_t) -> *mut sam_hdr_t {
    if _h0.is_null() {
        return std::ptr::null_mut();
    }
    if !(*_h0).hrecs.is_null() || !(*_h0).sdict.is_null() {
        return hts_sys::sam_hdr_dup(_h0.cast()).cast();
    }

    let h = sam_hdr_init();
    if h.is_null() {
        return std::ptr::null_mut();
    }

    (*h).n_targets = 0;
    (*h).ignore_sam_err = (*_h0).ignore_sam_err;
    (*h).l_text = 0;

    if (*_h0).n_targets > 0 {
        (*h).target_len = crate::htslib_mini_rs::c_compat::calloc(
            (*_h0).n_targets as u64,
            std::mem::size_of::<u32>() as u64,
        )
        .cast();
        if (*h).target_len.is_null() {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
        (*h).target_name = crate::htslib_mini_rs::c_compat::calloc(
            (*_h0).n_targets as u64,
            std::mem::size_of::<*mut c_char>() as u64,
        )
        .cast();
        if (*h).target_name.is_null() {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }

        let mut i = 0;
        while i < (*_h0).n_targets {
            *(*h).target_len.add(i as usize) = *(*_h0).target_len.add(i as usize);
            *(*h).target_name.add(i as usize) =
                crate::htslib_mini_rs::c_compat::strdup(*(*_h0).target_name.add(i as usize));
            if (*(*h).target_name.add(i as usize)).is_null() {
                break;
            }
            i += 1;
        }
        (*h).n_targets = i;
        if i < (*_h0).n_targets {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
    }

    (*h).l_text = if !(*_h0).text.is_null() {
        (*_h0).l_text
    } else {
        0
    };
    (*h).text = crate::htslib_mini_rs::c_compat::malloc((*h).l_text as u64 + 1).cast();
    if (*h).text.is_null() {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    if !(*_h0).text.is_null() {
        crate::htslib_mini_rs::c_compat::memcpy(
            (*h).text.cast(),
            (*_h0).text.cast(),
            (*h).l_text as u64,
        );
    }
    *(*h).text.add((*h).l_text as usize) = 0;

    h
}

pub unsafe fn bam_hdr_init() -> *mut sam_hdr_t {
    sam_hdr_init()
}

pub unsafe fn bam_hdr_destroy(_h: *mut sam_hdr_t) {
    sam_hdr_destroy(_h);
}

pub unsafe fn bam_hdr_dup(_h0: *const sam_hdr_t) -> *mut sam_hdr_t {
    sam_hdr_dup(_h0)
}

pub unsafe fn bam_hdr_read(_fp: *mut BGZF) -> *mut sam_hdr_t {
    let _ = bgzf_check_EOF(_fp.cast());
    let mut buf = [0u8; 4];
    let mut bytes = bgzf_read(_fp.cast(), buf.as_mut_ptr().cast(), 4);
    if bytes != 4 || &buf != b"BAM\x01" {
        return std::ptr::null_mut();
    }

    let h = sam_hdr_init();
    if h.is_null() {
        return std::ptr::null_mut();
    }

    let mut num_names = 0;
    bytes = bgzf_read(_fp.cast(), buf.as_mut_ptr().cast(), 4);
    if bytes != 4 {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    (*h).l_text = u32::from_le_bytes(buf) as usize;

    let bufsize = (*h).l_text.wrapping_add(1);
    if bufsize < (*h).l_text {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    (*h).text = crate::htslib_mini_rs::c_compat::malloc(bufsize as _).cast();
    if (*h).text.is_null() {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    *(*h).text.add((*h).l_text) = 0;
    bytes = bgzf_read(_fp.cast(), (*h).text.cast(), (*h).l_text as _);
    if bytes != (*h).l_text as _ {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }

    bytes = bgzf_read(_fp.cast(), buf.as_mut_ptr().cast(), 4);
    if bytes != 4 {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }
    (*h).n_targets = i32::from_le_bytes(buf);
    if (*h).n_targets < 0 {
        sam_hdr_destroy(h);
        return std::ptr::null_mut();
    }

    if (*h).n_targets > 0 {
        (*h).target_name = crate::htslib_mini_rs::c_compat::calloc(
            (*h).n_targets as u64,
            std::mem::size_of::<*mut c_char>() as u64,
        )
        .cast();
        if (*h).target_name.is_null() {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
        (*h).target_len = crate::htslib_mini_rs::c_compat::calloc(
            (*h).n_targets as u64,
            std::mem::size_of::<u32>() as u64,
        )
        .cast();
        if (*h).target_len.is_null() {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
    }

    let mut i = 0;
    while i != (*h).n_targets {
        bytes = bgzf_read(_fp.cast(), buf.as_mut_ptr().cast(), 4);
        if bytes != 4 {
            (*h).n_targets = num_names;
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
        let name_len = i32::from_le_bytes(buf);
        if name_len <= 0 {
            (*h).n_targets = num_names;
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }

        *(*h).target_name.add(i as usize) =
            crate::htslib_mini_rs::c_compat::malloc(name_len as _).cast();
        if (*(*h).target_name.add(i as usize)).is_null() {
            (*h).n_targets = num_names;
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
        num_names += 1;

        bytes = bgzf_read(
            _fp.cast(),
            (*(*h).target_name.add(i as usize)).cast(),
            name_len as _,
        );
        if bytes != name_len as _ {
            (*h).n_targets = num_names;
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }

        if *(*(*h).target_name.add(i as usize)).add(name_len as usize - 1) != 0 {
            if name_len == c_int::MAX {
                (*h).n_targets = num_names;
                sam_hdr_destroy(h);
                return std::ptr::null_mut();
            }
            let new_name = crate::htslib_mini_rs::c_compat::realloc(
                (*(*h).target_name.add(i as usize)).cast(),
                (name_len as usize + 1) as _,
            )
            .cast::<c_char>();
            if new_name.is_null() {
                (*h).n_targets = num_names;
                sam_hdr_destroy(h);
                return std::ptr::null_mut();
            }
            *(*h).target_name.add(i as usize) = new_name;
            *new_name.add(name_len as usize) = 0;
        }

        bytes = bgzf_read(_fp.cast(), buf.as_mut_ptr().cast(), 4);
        if bytes != 4 {
            (*h).n_targets = num_names;
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
        *(*h).target_len.add(i as usize) = u32::from_le_bytes(buf);
        i += 1;
    }

    h
}

unsafe fn sam_hdr_sanitise(_h: *mut sam_hdr_t) -> *mut sam_hdr_t {
    if _h.is_null() {
        return std::ptr::null_mut();
    }
    if (*_h).l_text == 0 {
        return _h;
    }

    let mut i = 0usize;
    let mut last = b'\n' as c_char;
    while i < (*_h).l_text {
        let ch = *(*_h).text.add(i);
        if ch == 0 {
            break;
        }
        if last == b'\n' as c_char && ch != b'@' as c_char {
            sam_hdr_destroy(_h);
            return std::ptr::null_mut();
        }
        last = ch;
        i += 1;
    }

    if last != b'\n' as c_char {
        if (*_h).l_text < 2 || i >= (*_h).l_text - 2 {
            if (*_h).l_text >= usize::MAX - 2 {
                sam_hdr_destroy(_h);
                return std::ptr::null_mut();
            }
            let cp = crate::htslib_mini_rs::c_compat::realloc(
                (*_h).text.cast(),
                ((*_h).l_text + 2) as _,
            )
            .cast::<c_char>();
            if cp.is_null() {
                sam_hdr_destroy(_h);
                return std::ptr::null_mut();
            }
            (*_h).text = cp;
        }
        *(*_h).text.add(i) = b'\n' as c_char;
        i += 1;
        if (*_h).l_text < i {
            (*_h).l_text = i;
        }
        *(*_h).text.add((*_h).l_text) = 0;
    }

    _h
}

unsafe fn sam_hdr_create_from_sam_file(fp: *mut htsFile) -> *mut sam_hdr_t {
    let h = sam_hdr_init();
    if h.is_null() {
        return std::ptr::null_mut();
    }

    loop {
        let next_c = if ((*fp).bitfields & (1 << 4)) != 0 {
            bgzf_peek((*fp).fp.bgzf.cast())
        } else {
            let mut nc = 0u8;
            let pret = hpeek((*fp).fp.hfile, (&mut nc as *mut u8).cast(), 1);
            if pret > 0 {
                nc as c_int
            } else {
                pret as c_int - 1
            }
        };
        if next_c != b'@' as c_int {
            (*fp).line.l = 0;
            break;
        }

        let ret = hts_sys::hts_getline(
            fp.cast(),
            2,
            (&mut (*fp).line as *mut crate::htslib_mini_rs::hts::kstring_t).cast(),
        );
        if ret < 0 {
            if ret < -1 {
                sam_hdr_destroy(h);
                return std::ptr::null_mut();
            }
            break;
        }
        if (*fp).line.l == 0 || *(*fp).line.s != b'@' as c_char {
            (*fp).line.l = 0;
            break;
        }
        if sam_hdr_add_lines(h, (*fp).line.s, (*fp).line.l) != 0
            || sam_hdr_add_lines(h, b"\n".as_ptr().cast(), 1) != 0
        {
            sam_hdr_destroy(h);
            return std::ptr::null_mut();
        }
    }

    if !(*fp).bam_header.is_null() {
        sam_hdr_destroy((*fp).bam_header.cast());
    }
    (*fp).bam_header = sam_hdr_sanitise(h).cast();
    if (*fp).bam_header.is_null() {
        return std::ptr::null_mut();
    }
    (*(*fp).bam_header.cast::<sam_hdr_t>()).ref_count = 1;
    (*fp).bam_header.cast()
}

pub unsafe fn sam_hdr_read(_fp: *mut htsFile) -> *mut sam_hdr_t {
    if _fp.is_null() {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return std::ptr::null_mut();
    }
    match (*_fp).format.format {
        HTS_FORMAT_BAM => sam_hdr_sanitise(bam_hdr_read((*_fp).fp.bgzf)),
        HTS_FORMAT_FASTQ_FORMAT | HTS_FORMAT_FASTA_FORMAT => sam_hdr_init(),
        HTS_FORMAT_EMPTY_FORMAT => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EPIPE as c_int;
            std::ptr::null_mut()
        }
        HTS_FORMAT_SAM => sam_hdr_create_from_sam_file(_fp),
        HTS_FORMAT_CRAM => hts_sys::sam_hdr_read(_fp.cast()).cast(),
        _ => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::ENOEXEC as c_int;
            std::ptr::null_mut()
        }
    }
}

pub unsafe fn sam_hdr_destroy(_h: *mut sam_hdr_t) {
    if _h.is_null() {
        return;
    }
    if (*_h).ref_count > 0 {
        (*_h).ref_count -= 1;
        return;
    }
    if !(*_h).hrecs.is_null() {
        hts_sys::sam_hdr_destroy(_h.cast());
        return;
    }
    if !(*_h).target_name.is_null() {
        for i in 0..(*_h).n_targets {
            crate::htslib_mini_rs::c_compat::free(
                *(*_h).target_name.add(i as usize).cast::<*mut c_void>(),
            );
        }
        crate::htslib_mini_rs::c_compat::free((*_h).target_name.cast());
        crate::htslib_mini_rs::c_compat::free((*_h).target_len.cast());
    }
    crate::htslib_mini_rs::c_compat::free((*_h).text.cast());
    kh_destroy_s2i((*_h).sdict.cast());
    crate::htslib_mini_rs::c_compat::free(_h.cast());
}

pub unsafe fn sam_hdr_name2tid(_h: *mut sam_hdr_t, _ref_: *const c_char) -> c_int {
    if _h.is_null() || _ref_.is_null() {
        return -1;
    }
    if (*_h).target_name.is_null()
        && (*_h).n_targets == 0
        && (*_h).hrecs.is_null()
        && sam_hdr_fill_targets_from_text(_h) < 0
    {
        return -2;
    }
    if !(*_h).target_name.is_null() {
        let needle = CStr::from_ptr(_ref_);
        for tid in 0..(*_h).n_targets {
            let name = *(*_h).target_name.add(tid as usize);
            if !name.is_null() && CStr::from_ptr(name) == needle {
                return tid;
            }
        }
    }
    let hrecs = (*_h).hrecs;
    if hrecs.is_null() {
        return -1;
    }
    let ref_hash = (*hrecs).ref_hash.cast::<khash_m_s2i_t>();
    if ref_hash.is_null() {
        -1
    } else {
        let k = kh_get_m_s2i(ref_hash, _ref_);
        if k == (*ref_hash).n_buckets {
            -1
        } else {
            *(*ref_hash).vals.add(k as usize)
        }
    }
}

pub unsafe fn bam_name2id(_h: *mut sam_hdr_t, _ref_: *const c_char) -> c_int {
    sam_hdr_name2tid(_h, _ref_)
}

pub unsafe fn sam_hdr_tid2len(_h: *const sam_hdr_t, _tid: c_int) -> hts_pos_t {
    if _h.is_null() || _tid < 0 {
        return 0;
    }
    let hrecs = (*_h).hrecs;
    if !hrecs.is_null() && _tid < (*hrecs).nref {
        return (*(*hrecs).ref_.add(_tid as usize)).len;
    }
    if _tid < (*_h).n_targets {
        let len = *(*_h).target_len.add(_tid as usize);
        if len < u32::MAX || (*_h).sdict.is_null() {
            return len as hts_pos_t;
        }
        let long_refs = (*_h).sdict.cast::<khash_s2i_t>();
        let k = kh_get_s2i(long_refs, *(*_h).target_name.add(_tid as usize));
        return if k == (*long_refs).n_buckets {
            u32::MAX as hts_pos_t
        } else {
            *(*long_refs).vals.add(k as usize) as hts_pos_t
        };
    }
    0
}

pub unsafe fn sam_hdr_tid2name(_h: *const sam_hdr_t, _tid: c_int) -> *const c_char {
    if _h.is_null() || _tid < 0 {
        return std::ptr::null();
    }
    let hrecs = (*_h).hrecs;
    if !hrecs.is_null() && _tid < (*hrecs).nref {
        return (*(*hrecs).ref_.add(_tid as usize)).name;
    }
    if _tid < (*_h).n_targets {
        return *(*_h).target_name.add(_tid as usize);
    }
    std::ptr::null()
}

pub unsafe fn bam_set_mempolicy(b: *mut bam1_t, policy: u32) {
    (*b).mempolicy_and_reserved = policy;
}

pub unsafe fn bam_get_mempolicy(b: *mut bam1_t) -> u32 {
    (*b).mempolicy_and_reserved
}

fn kroundup32(mut x: u32) -> u32 {
    if x == 0 {
        return 0;
    }
    x -= 1;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x + 1
}

pub unsafe fn sam_realloc_bam_data(b: *mut bam1_t, desired: usize) -> c_int {
    if desired > (i32::MAX as f64 * 0.666) as usize {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    }
    let mut new_m_data = kroundup32(desired as u32);
    new_m_data = new_m_data.wrapping_add(32);
    if (new_m_data as usize) < desired {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    }

    let new_data = if (bam_get_mempolicy(b) & BAM_USER_OWNS_DATA) == 0 {
        crate::htslib_mini_rs::c_compat::realloc((*b).data.cast(), new_m_data as u64).cast::<u8>()
    } else {
        let ptr = crate::htslib_mini_rs::c_compat::malloc(new_m_data as u64).cast::<u8>();
        if !ptr.is_null() {
            if (*b).l_data > 0 {
                let copied = ((*b).l_data as u32).min((*b).m_data) as u64;
                crate::htslib_mini_rs::c_compat::memcpy(ptr.cast(), (*b).data.cast(), copied);
            }
            bam_set_mempolicy(b, bam_get_mempolicy(b) & !BAM_USER_OWNS_DATA);
        }
        ptr
    };
    if new_data.is_null() {
        return -1;
    }
    (*b).data = new_data;
    (*b).m_data = new_m_data;
    0
}

pub unsafe fn realloc_bam_data(b: *mut bam1_t, desired: usize) -> c_int {
    if desired <= (*b).m_data as usize {
        return 0;
    }
    sam_realloc_bam_data(b, desired)
}

pub unsafe fn bam_init1() -> *mut bam1_t {
    crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<bam1_t>() as u64).cast()
}

pub unsafe fn bam_destroy1(b: *mut bam1_t) {
    if b.is_null() {
        return;
    }
    if (bam_get_mempolicy(b) & BAM_USER_OWNS_DATA) == 0 {
        crate::htslib_mini_rs::c_compat::free((*b).data.cast());
        if (bam_get_mempolicy(b) & BAM_USER_OWNS_STRUCT) != 0 {
            (*b).data = std::ptr::null_mut();
            (*b).m_data = 0;
            (*b).l_data = 0;
        }
    }
    if (bam_get_mempolicy(b) & BAM_USER_OWNS_STRUCT) == 0 {
        crate::htslib_mini_rs::c_compat::free(b.cast());
    }
}

pub unsafe fn bam_copy1(bdst: *mut bam1_t, bsrc: *const bam1_t) -> *mut bam1_t {
    if realloc_bam_data(bdst, (*bsrc).l_data as usize) < 0 {
        return std::ptr::null_mut();
    }
    crate::htslib_mini_rs::c_compat::memcpy(
        (*bdst).data.cast(),
        (*bsrc).data.cast(),
        (*bsrc).l_data as u64,
    );
    (*bdst).core = (*bsrc).core;
    (*bdst).l_data = (*bsrc).l_data;
    (*bdst).id = (*bsrc).id;
    bdst
}

pub unsafe fn bam_dup1(bsrc: *const bam1_t) -> *mut bam1_t {
    if bsrc.is_null() {
        return std::ptr::null_mut();
    }
    let bdst = bam_init1();
    if bdst.is_null() {
        return std::ptr::null_mut();
    }
    if bam_copy1(bdst, bsrc).is_null() {
        bam_destroy1(bdst);
        return std::ptr::null_mut();
    }
    bdst
}

pub unsafe fn mp_init() -> *mut mempool_t {
    crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<mempool_t>() as u64).cast()
}

pub unsafe fn mp_destroy(mp: *mut mempool_t) {
    for k in 0..(*mp).n {
        let node = *(*mp).buf.add(k as usize);
        crate::htslib_mini_rs::c_compat::free((*node).b.data.cast());
        crate::htslib_mini_rs::c_compat::free(node.cast());
    }
    crate::htslib_mini_rs::c_compat::free((*mp).buf.cast());
    crate::htslib_mini_rs::c_compat::free(mp.cast());
}

pub unsafe fn mp_alloc(mp: *mut mempool_t) -> *mut lbnode_t {
    (*mp).cnt += 1;
    if (*mp).n == 0 {
        crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<lbnode_t>() as u64).cast()
    } else {
        (*mp).n -= 1;
        *(*mp).buf.add((*mp).n as usize)
    }
}

pub unsafe fn mp_free(mp: *mut mempool_t, p: *mut lbnode_t) {
    (*mp).cnt -= 1;
    (*p).next = std::ptr::null_mut();
    if (*mp).n == (*mp).max {
        (*mp).max = if (*mp).max != 0 { (*mp).max << 1 } else { 256 };
        (*mp).buf = crate::htslib_mini_rs::c_compat::realloc(
            (*mp).buf.cast(),
            (std::mem::size_of::<*mut lbnode_t>() * (*mp).max as usize) as u64,
        )
        .cast();
    }
    *(*mp).buf.add((*mp).n as usize) = p;
    (*mp).n += 1;
}

pub unsafe fn resolve_cigar2(p: *mut bam_pileup1_t, pos: hts_pos_t, s: *mut cstate_t) -> c_int {
    let b = (*p).b;
    let c = &(*b).core;
    let cigar = bam_get_cigar(b);

    if (*s).k == -1 {
        (*p).qpos = 0;
        if c.n_cigar == 1 {
            let op = bam_cigar_op(*cigar);
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                (*s).k = 0;
                (*s).x = c.pos;
                (*s).y = 0;
            }
        } else {
            (*s).x = c.pos;
            (*s).y = 0;
            let mut k = 0;
            while k < c.n_cigar {
                let cg = *cigar.add(k as usize);
                let op = bam_cigar_op(cg);
                let l = bam_cigar_oplen(cg) as c_int;
                if op == BAM_CMATCH
                    || op == BAM_CDEL
                    || op == BAM_CREF_SKIP
                    || op == BAM_CEQUAL
                    || op == BAM_CDIFF
                {
                    break;
                } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
                    (*s).y += l;
                }
                k += 1;
            }
            assert!(k < c.n_cigar);
            (*s).k = k as c_int;
        }
    } else {
        let mut l = bam_cigar_oplen(*cigar.add((*s).k as usize)) as hts_pos_t;
        if pos - (*s).x >= l {
            assert!((*s).k < c.n_cigar as c_int);
            let op = bam_cigar_op(*cigar.add((*s).k as usize + 1));
            if op == BAM_CMATCH
                || op == BAM_CDEL
                || op == BAM_CREF_SKIP
                || op == BAM_CEQUAL
                || op == BAM_CDIFF
            {
                let cur_op = bam_cigar_op(*cigar.add((*s).k as usize));
                if cur_op == BAM_CMATCH || cur_op == BAM_CEQUAL || cur_op == BAM_CDIFF {
                    (*s).y += l as c_int;
                }
                (*s).x += l;
                (*s).k += 1;
            } else {
                let cur_op = bam_cigar_op(*cigar.add((*s).k as usize));
                if cur_op == BAM_CMATCH || cur_op == BAM_CEQUAL || cur_op == BAM_CDIFF {
                    (*s).y += l as c_int;
                }
                (*s).x += l;
                let mut k = (*s).k + 1;
                while k < c.n_cigar as c_int {
                    let cg = *cigar.add(k as usize);
                    let op = bam_cigar_op(cg);
                    l = bam_cigar_oplen(cg) as hts_pos_t;
                    if op == BAM_CMATCH
                        || op == BAM_CDEL
                        || op == BAM_CREF_SKIP
                        || op == BAM_CEQUAL
                        || op == BAM_CDIFF
                    {
                        break;
                    } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
                        (*s).y += l as c_int;
                    }
                    k += 1;
                }
                (*s).k = k;
            }
            assert!((*s).k < c.n_cigar as c_int);
        }
    }

    let op = bam_cigar_op(*cigar.add((*s).k as usize));
    let l = bam_cigar_oplen(*cigar.add((*s).k as usize)) as hts_pos_t;
    set_pileup_is_del(p, false);
    (*p).indel = 0;
    set_pileup_is_refskip(p, false);
    if (*s).x + l - 1 == pos && (*s).k + 1 < c.n_cigar as c_int {
        let mut op2 = bam_cigar_op(*cigar.add((*s).k as usize + 1));
        let mut l2 = bam_cigar_oplen(*cigar.add((*s).k as usize + 1)) as c_int;
        if op2 == BAM_CDEL && op != BAM_CDEL {
            (*p).indel = -l2;
            let mut k = (*s).k + 2;
            while k < c.n_cigar as c_int {
                op2 = bam_cigar_op(*cigar.add(k as usize));
                l2 = bam_cigar_oplen(*cigar.add(k as usize)) as c_int;
                if op2 == BAM_CDEL {
                    (*p).indel -= l2;
                } else {
                    break;
                }
                k += 1;
            }
        } else if op2 == BAM_CINS {
            (*p).indel = l2;
            let mut k = (*s).k + 2;
            while k < c.n_cigar as c_int {
                op2 = bam_cigar_op(*cigar.add(k as usize));
                l2 = bam_cigar_oplen(*cigar.add(k as usize)) as c_int;
                if op2 == BAM_CINS {
                    (*p).indel += l2;
                } else if op2 != BAM_CPAD {
                    break;
                }
                k += 1;
            }
        } else if op2 == BAM_CPAD && (*s).k + 2 < c.n_cigar as c_int {
            let mut l3 = 0;
            let mut k = (*s).k + 2;
            while k < c.n_cigar as c_int {
                op2 = bam_cigar_op(*cigar.add(k as usize));
                l2 = bam_cigar_oplen(*cigar.add(k as usize)) as c_int;
                if op2 == BAM_CINS {
                    l3 += l2;
                } else if op2 == BAM_CDEL
                    || op2 == BAM_CMATCH
                    || op2 == BAM_CREF_SKIP
                    || op2 == BAM_CEQUAL
                    || op2 == BAM_CDIFF
                {
                    break;
                }
                k += 1;
            }
            if l3 > 0 {
                (*p).indel = l3;
            }
        }
    }
    if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
        (*p).qpos = (*s).y + (pos - (*s).x) as c_int;
    } else if op == BAM_CDEL || op == BAM_CREF_SKIP {
        set_pileup_is_del(p, true);
        (*p).qpos = (*s).y;
        set_pileup_is_refskip(p, op == BAM_CREF_SKIP);
    }
    set_pileup_is_head(p, pos == c.pos);
    set_pileup_is_tail(p, pos == (*s).end);
    (*p).cigar_ind = (*s).k;
    1
}

unsafe fn cigar_iref2iseq_set(
    cigar: *mut *const u32,
    cigar_max: *const u32,
    icig: *mut hts_pos_t,
    iseq: *mut hts_pos_t,
    iref: *mut hts_pos_t,
) -> c_int {
    let mut pos = *iref;
    if pos < 0 {
        return -1;
    }
    *icig = 0;
    *iseq = 0;
    *iref = 0;
    while *cigar < cigar_max {
        let cig = bam_cigar_op(**cigar);
        let ncig = bam_cigar_oplen(**cigar) as hts_pos_t;
        if cig == BAM_CSOFT_CLIP {
            *cigar = (*cigar).add(1);
            *iseq += ncig;
            *icig = 0;
            continue;
        }
        if cig == BAM_CHARD_CLIP || cig == BAM_CPAD {
            *cigar = (*cigar).add(1);
            *icig = 0;
            continue;
        }
        if cig == BAM_CMATCH || cig == BAM_CEQUAL || cig == BAM_CDIFF {
            pos -= ncig;
            if pos < 0 {
                *icig = ncig + pos;
                *iseq += *icig;
                *iref += *icig;
                return BAM_CMATCH;
            }
            *cigar = (*cigar).add(1);
            *iseq += ncig;
            *icig = 0;
            *iref += ncig;
            continue;
        }
        if cig == BAM_CINS {
            *cigar = (*cigar).add(1);
            *iseq += ncig;
            *icig = 0;
            continue;
        }
        if cig == BAM_CDEL || cig == BAM_CREF_SKIP {
            pos -= ncig;
            if pos < 0 {
                pos = 0;
            }
            *cigar = (*cigar).add(1);
            *icig = 0;
            *iref += ncig;
            continue;
        }
        return -2;
    }
    *iseq = -1;
    -1
}

unsafe fn cigar_iref2iseq_next(
    cigar: *mut *const u32,
    cigar_max: *const u32,
    icig: *mut hts_pos_t,
    iseq: *mut hts_pos_t,
    iref: *mut hts_pos_t,
) -> c_int {
    while *cigar < cigar_max {
        let cig = bam_cigar_op(**cigar);
        let ncig = bam_cigar_oplen(**cigar) as hts_pos_t;
        if cig == BAM_CMATCH || cig == BAM_CEQUAL || cig == BAM_CDIFF {
            if *icig >= ncig - 1 {
                *icig = -1;
                *cigar = (*cigar).add(1);
                continue;
            }
            *iseq += 1;
            *icig += 1;
            *iref += 1;
            return BAM_CMATCH;
        }
        if cig == BAM_CDEL || cig == BAM_CREF_SKIP {
            *cigar = (*cigar).add(1);
            *iref += ncig;
            *icig = -1;
            continue;
        }
        if cig == BAM_CINS {
            *cigar = (*cigar).add(1);
            *iseq += ncig;
            *icig = -1;
            continue;
        }
        if cig == BAM_CSOFT_CLIP {
            *cigar = (*cigar).add(1);
            *iseq += ncig;
            *icig = -1;
            continue;
        }
        if cig == BAM_CHARD_CLIP || cig == BAM_CPAD {
            *cigar = (*cigar).add(1);
            *icig = -1;
            continue;
        }
        return -2;
    }
    *iseq = -1;
    *iref = -1;
    -1
}

unsafe fn ac_x31_hash_string(s: *const c_char) -> u32 {
    let mut h = *s as u8 as u32;
    if h != 0 {
        let mut p = s.add(1);
        while *p != 0 {
            h = h
                .wrapping_shl(5)
                .wrapping_sub(h)
                .wrapping_add(*p as u8 as u32);
            p = p.add(1);
        }
    }
    h
}

fn ac_wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key.wrapping_shl(15)));
    key ^= key >> 10;
    key = key.wrapping_add(key.wrapping_shl(3));
    key ^= key >> 6;
    key = key.wrapping_add(!(key.wrapping_shl(11)));
    key ^= key >> 16;
    key
}

unsafe fn tweak_overlap_quality(a: *mut bam1_t, b: *mut bam1_t) -> c_int {
    let mut a_cigar = bam_get_cigar(a);
    let a_cigar_max = a_cigar.add((*a).core.n_cigar as usize);
    let mut b_cigar = bam_get_cigar(b);
    let b_cigar_max = b_cigar.add((*b).core.n_cigar as usize);
    let mut a_icig = 0;
    let mut a_iseq = 0;
    let mut b_icig = 0;
    let mut b_iseq = 0;
    let a_qual = bam_get_qual(a) as *mut u8;
    let b_qual = bam_get_qual(b) as *mut u8;
    let a_seq = bam_get_seq(a);
    let b_seq = bam_get_seq(b);
    let mut iref = (*b).core.pos;
    let mut a_iref = iref - (*a).core.pos;
    let mut b_iref = iref - (*b).core.pos;

    let mut a_ret = cigar_iref2iseq_set(
        &mut a_cigar,
        a_cigar_max,
        &mut a_icig,
        &mut a_iseq,
        &mut a_iref,
    );
    if a_ret < 0 {
        return if a_ret < -1 { -1 } else { 0 };
    }
    let mut b_ret = cigar_iref2iseq_set(
        &mut b_cigar,
        b_cigar_max,
        &mut b_icig,
        &mut b_iseq,
        &mut b_iref,
    );
    if b_ret < 0 {
        return if b_ret < -1 { -1 } else { 0 };
    }

    let (amul, bmul) = if (ac_wang_hash(ac_x31_hash_string(bam_get_qname(a))) & 1) != 0 {
        (1u8, 0u8)
    } else {
        (0u8, 1u8)
    };

    loop {
        while a_ret >= 0 && a_iref >= 0 && a_iref < iref - (*a).core.pos {
            a_ret = cigar_iref2iseq_next(
                &mut a_cigar,
                a_cigar_max,
                &mut a_icig,
                &mut a_iseq,
                &mut a_iref,
            );
        }
        if a_ret < 0 {
            return if a_ret < -1 { -1 } else { 0 };
        }
        while b_ret >= 0 && b_iref >= 0 && b_iref < iref - (*b).core.pos {
            b_ret = cigar_iref2iseq_next(
                &mut b_cigar,
                b_cigar_max,
                &mut b_icig,
                &mut b_iseq,
                &mut b_iref,
            );
        }
        if b_ret < 0 {
            return if b_ret < -1 { -1 } else { 0 };
        }
        if iref < a_iref + (*a).core.pos {
            iref = a_iref + (*a).core.pos;
        }
        if iref < b_iref + (*b).core.pos {
            iref = b_iref + (*b).core.pos;
        }
        iref += 1;

        if a_iref + (*a).core.pos != b_iref + (*b).core.pos {
            if a_iref + (*a).core.pos < b_iref + (*b).core.pos
                && b_cigar > bam_get_cigar(b)
                && bam_cigar_op(*b_cigar.sub(1)) == BAM_CDEL
            {
                loop {
                    *a_qual.add(a_iseq as usize) = if amul != 0 {
                        ((*a_qual.add(a_iseq as usize) as f64) * 0.8) as u8
                    } else {
                        0
                    };
                    a_ret = cigar_iref2iseq_next(
                        &mut a_cigar,
                        a_cigar_max,
                        &mut a_icig,
                        &mut a_iseq,
                        &mut a_iref,
                    );
                    if a_ret < 0 {
                        return if a_ret < -1 { -1 } else { 0 };
                    }
                    if a_iref + (*a).core.pos >= b_iref + (*b).core.pos {
                        break;
                    }
                }
            } else if a_cigar > bam_get_cigar(a) && bam_cigar_op(*a_cigar.sub(1)) == BAM_CDEL {
                loop {
                    *b_qual.add(b_iseq as usize) = if bmul != 0 {
                        ((*b_qual.add(b_iseq as usize) as f64) * 0.8) as u8
                    } else {
                        0
                    };
                    b_ret = cigar_iref2iseq_next(
                        &mut b_cigar,
                        b_cigar_max,
                        &mut b_icig,
                        &mut b_iseq,
                        &mut b_iref,
                    );
                    if b_ret < 0 {
                        return if b_ret < -1 { -1 } else { 0 };
                    }
                    if b_iref + (*b).core.pos >= a_iref + (*a).core.pos {
                        break;
                    }
                }
            } else {
                continue;
            }
        }

        if a_iseq > (*a).core.l_qseq as hts_pos_t || b_iseq > (*b).core.l_qseq as hts_pos_t {
            return -1;
        }
        let ai = a_iseq as usize;
        let bi = b_iseq as usize;
        if bam_seqi(a_seq, ai) == bam_seqi(b_seq, bi) {
            let qual = *a_qual.add(ai) as c_int + *b_qual.add(bi) as c_int;
            let capped = if qual > 200 { 200 } else { qual } as u8;
            *a_qual.add(ai) = amul * capped;
            *b_qual.add(bi) = bmul * capped;
        } else if *a_qual.add(ai) > *b_qual.add(bi) {
            *a_qual.add(ai) = ((*a_qual.add(ai) as f64) * 0.8) as u8;
            *b_qual.add(bi) = 0;
        } else if *a_qual.add(ai) < *b_qual.add(bi) {
            *b_qual.add(bi) = ((*b_qual.add(bi) as f64) * 0.8) as u8;
            *a_qual.add(ai) = 0;
        } else {
            *a_qual.add(ai) = amul * (((*a_qual.add(ai) as f64) * 0.8) as u8);
            *b_qual.add(bi) = bmul * (((*b_qual.add(bi) as f64) * 0.8) as u8);
        }
    }
}

unsafe fn overlap_push(iter: bam_plp_t, node: *mut lbnode_t) -> c_int {
    if (*iter).overlaps.is_null() {
        return 0;
    }
    if (((*node).b.core.flag as c_int) & BAM_FMUNMAP) != 0
        || (((*node).b.core.flag as c_int) & BAM_FPROPER_PAIR) == 0
    {
        return 0;
    }
    if ((*node).b.core.mtid >= 0 && (*node).b.core.tid != (*node).b.core.mtid)
        || ((*node).b.core.isize.abs() >= 2 * (*node).b.core.l_qseq as hts_pos_t
            && (*node).b.core.mpos >= (*node).end)
    {
        return 0;
    }

    let overlaps = &mut *((*iter).overlaps.cast::<OlapHash>());
    let key = CStr::from_ptr(bam_get_qname(&(*node).b))
        .to_bytes()
        .to_vec();
    if let Some(a) = overlaps.remove(&key) {
        let err = tweak_overlap_quality(&mut (*a).b, &mut (*node).b);
        debug_assert_eq!((*a).end - 1, (*a).s.end);
        err
    } else {
        if (*node).b.core.mpos >= (*node).b.core.pos
            || (((*node).b.core.flag as c_int) & BAM_FPAIRED) != 0 && (*node).b.core.mpos == -1
        {
            overlaps.insert(key, node);
        }
        0
    }
}

unsafe fn overlap_remove(iter: bam_plp_t, b: *const bam1_t) {
    if (*iter).overlaps.is_null() {
        return;
    }
    let overlaps = &mut *((*iter).overlaps.cast::<OlapHash>());
    if b.is_null() {
        overlaps.clear();
        return;
    }
    if ((*b).core.flag as c_int & BAM_FUNMAP) != 0
        || ((*b).core.flag as c_int & BAM_FPROPER_PAIR) == 0
    {
        return;
    }
    let key = CStr::from_ptr(bam_get_qname(b)).to_bytes();
    overlaps.remove(key);
}

unsafe fn kh_get_m_s2i(h: *const khash_m_s2i_t, key: *const c_char) -> u32 {
    if (*h).n_buckets == 0 {
        return 0;
    }
    let mask = (*h).n_buckets - 1;
    let mut i = kh_str_hash_string(key) & mask;
    let last = i;
    let mut step = 0;
    while !kh_isempty((*h).flags, i)
        && (kh_isdel((*h).flags, i) || !cstr_eq(*(*h).keys.add(i as usize), key))
    {
        step += 1;
        i = (i + step) & mask;
        if i == last {
            return (*h).n_buckets;
        }
    }
    if kh_iseither((*h).flags, i) {
        (*h).n_buckets
    } else {
        i
    }
}

unsafe fn kh_get_s2i(h: *const khash_s2i_t, key: *const c_char) -> u32 {
    if (*h).n_buckets == 0 {
        return 0;
    }
    let mask = (*h).n_buckets - 1;
    let mut i = kh_str_hash_string(key) & mask;
    let last = i;
    let mut step = 0;
    while !kh_isempty((*h).flags, i)
        && (kh_isdel((*h).flags, i) || !cstr_eq(*(*h).keys.add(i as usize), key))
    {
        step += 1;
        i = (i + step) & mask;
        if i == last {
            return (*h).n_buckets;
        }
    }
    if kh_iseither((*h).flags, i) {
        (*h).n_buckets
    } else {
        i
    }
}

unsafe fn kh_destroy_s2i(h: *mut khash_s2i_t) {
    if h.is_null() {
        return;
    }
    crate::htslib_mini_rs::c_compat::free((*h).flags.cast());
    crate::htslib_mini_rs::c_compat::free((*h).keys.cast());
    crate::htslib_mini_rs::c_compat::free((*h).vals.cast());
    crate::htslib_mini_rs::c_compat::free(h.cast());
}

unsafe fn kh_str_hash_string(s: *const c_char) -> u32 {
    let mut h = *s as u8 as u32;
    if h != 0 {
        let mut p = s.add(1);
        while *p != 0 {
            h = (h << 5).wrapping_sub(h).wrapping_add(*p as u8 as u32);
            p = p.add(1);
        }
    }
    h
}

unsafe fn cstr_eq(a: *const c_char, b: *const c_char) -> bool {
    !a.is_null() && !b.is_null() && CStr::from_ptr(a) == CStr::from_ptr(b)
}

unsafe fn kh_isempty(flags: *const u32, i: u32) -> bool {
    ((*flags.add((i >> 4) as usize) >> ((i & 0x0f) << 1)) & 2) != 0
}

unsafe fn kh_isdel(flags: *const u32, i: u32) -> bool {
    ((*flags.add((i >> 4) as usize) >> ((i & 0x0f) << 1)) & 1) != 0
}

unsafe fn kh_iseither(flags: *const u32, i: u32) -> bool {
    ((*flags.add((i >> 4) as usize) >> ((i & 0x0f) << 1)) & 3) != 0
}

pub unsafe fn sam_index_load3(
    _fp: *mut htsFile,
    _fn_: *const c_char,
    _fnidx: *const c_char,
    _flags: c_int,
) -> *mut hts_idx_t {
    match (*_fp).format.format {
        HTS_FORMAT_BAM | HTS_FORMAT_SAM => hts_idx_load3(_fn_, _fnidx, HTS_FMT_BAI, _flags),
        HTS_FORMAT_CRAM => hts_sys::sam_index_load3(_fp.cast(), _fn_, _fnidx, _flags).cast(),
        _ => std::ptr::null_mut(),
    }
}

pub unsafe fn sam_index_load2(
    _fp: *mut htsFile,
    _fn_: *const c_char,
    _fnidx: *const c_char,
) -> *mut hts_idx_t {
    sam_index_load3(_fp, _fn_, _fnidx, HTS_IDX_SAVE_REMOTE)
}

pub unsafe fn sam_index_load(_fp: *mut htsFile, _fn_: *const c_char) -> *mut hts_idx_t {
    sam_index_load3(_fp, _fn_, std::ptr::null(), HTS_IDX_SAVE_REMOTE)
}

pub unsafe fn sam_itr_queryi(
    _idx: *const hts_idx_t,
    _tid: c_int,
    _beg: hts_pos_t,
    _end: hts_pos_t,
) -> *mut hts_itr_t {
    if _idx.is_null() {
        return hts_itr_query(_idx, _tid, _beg, _end, Some(sam_readrec_rest));
    }
    if (*_idx).fmt == HTS_FMT_CRAI {
        return hts_sys::sam_itr_queryi(_idx.cast(), _tid, _beg, _end).cast();
    }
    hts_itr_query(_idx, _tid, _beg, _end, Some(sam_readrec))
}

pub unsafe fn sam_itr_next(_htsfp: *mut htsFile, _itr: *mut hts_itr_t, _r: *mut bam1_t) -> c_int {
    if ((*_htsfp).bitfields & (1 << 4)) == 0 && ((*_htsfp).bitfields & (1 << 3)) == 0 {
        return -2;
    }
    if _itr.is_null() {
        return -2;
    }
    if ((*_itr).bitfields & (1 << 4)) != 0 {
        return hts_itr_multi_next(_htsfp, _itr, _r.cast());
    }
    let fp = if ((*_htsfp).bitfields & (1 << 4)) != 0 {
        (*_htsfp).fp.bgzf
    } else {
        std::ptr::null_mut()
    };
    hts_itr_next(fp, _itr.cast(), _r.cast(), _htsfp.cast::<c_void>())
}

unsafe fn sam_read1_bam(fp: *mut htsFile, h: *mut sam_hdr_t, b: *mut bam1_t) -> c_int {
    let ret = bam_read1((*fp).fp.bgzf, b);
    if !h.is_null()
        && ret >= 0
        && ((*b).core.tid >= (*h).n_targets
            || (*b).core.tid < -1
            || (*b).core.mtid >= (*h).n_targets
            || (*b).core.mtid < -1)
    {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ERANGE as c_int;
        return -3;
    }
    ret
}

pub unsafe fn bam_read1(fp: *mut BGZF, b: *mut bam1_t) -> c_int {
    let c = &mut (*b).core;
    let mut block_len_buf = [0u8; 4];
    let mut core_buf = [0u8; 32];

    (*b).l_data = 0;

    let ret = bgzf_read_small(fp, block_len_buf.as_mut_ptr().cast(), 4);
    if ret != 4 {
        return if ret == 0 { -1 } else { -2 };
    }
    let block_len = i32::from_le_bytes(block_len_buf);
    if block_len < 32 {
        return -4;
    }

    let x = if (*fp).block_length - (*fp).block_offset > 32 {
        let ptr = (*fp)
            .uncompressed_block
            .cast::<u8>()
            .add((*fp).block_offset as usize);
        (*fp).block_offset += 32;
        ptr
    } else {
        if bgzf_read(fp.cast(), core_buf.as_mut_ptr().cast(), 32) != 32 {
            return -3;
        }
        core_buf.as_ptr()
    };

    c.tid = i32::from_le_bytes([*x, *x.add(1), *x.add(2), *x.add(3)]);
    c.pos = i32::from_le_bytes([*x.add(4), *x.add(5), *x.add(6), *x.add(7)]) as hts_pos_t;
    let x2 = u32::from_le_bytes([*x.add(8), *x.add(9), *x.add(10), *x.add(11)]);
    c.bin = (x2 >> 16) as u16;
    c.qual = ((x2 >> 8) & 0xff) as u8;
    c.l_qname = (x2 & 0xff) as u16;
    c.l_extranul = if c.l_qname % 4 != 0 {
        (4 - c.l_qname % 4) as u8
    } else {
        0
    };
    let x3 = u32::from_le_bytes([*x.add(12), *x.add(13), *x.add(14), *x.add(15)]);
    c.flag = (x3 >> 16) as u16;
    c.n_cigar = x3 & 0xffff;
    c.l_qseq = i32::from_le_bytes([*x.add(16), *x.add(17), *x.add(18), *x.add(19)]);
    c.mtid = i32::from_le_bytes([*x.add(20), *x.add(21), *x.add(22), *x.add(23)]);
    c.mpos = i32::from_le_bytes([*x.add(24), *x.add(25), *x.add(26), *x.add(27)]) as hts_pos_t;
    c.isize = i32::from_le_bytes([*x.add(28), *x.add(29), *x.add(30), *x.add(31)]) as hts_pos_t;

    let new_l_data = block_len - 32 + c.l_extranul as c_int;
    if c.l_qseq < 0 || c.l_qname < 1 {
        return -4;
    }
    let min_l_data = ((c.n_cigar as u64) << 2)
        + c.l_qname as u64
        + c.l_extranul as u64
        + (((c.l_qseq as u64) + 1) >> 1)
        + c.l_qseq as u64;
    if new_l_data < 0 || min_l_data > new_l_data as u64 {
        return -4;
    }
    if realloc_bam_data(b, new_l_data as usize) < 0 {
        return -4;
    }
    (*b).l_data = new_l_data;

    if bgzf_read_small(fp, (*b).data.cast(), c.l_qname as usize) != c.l_qname as isize {
        return -4;
    }
    if *(*b).data.add(c.l_qname as usize - 1) != 0 && fixup_missing_qname_nul(b) < 0 {
        return -4;
    }
    for i in 0..c.l_extranul {
        *(*b).data.add(c.l_qname as usize + i as usize) = 0;
    }
    c.l_qname += c.l_extranul as u16;

    if (*b).l_data < c.l_qname as c_int {
        return -4;
    }
    let rest = ((*b).l_data - c.l_qname as c_int) as usize;
    if bgzf_read_small(fp, (*b).data.add(c.l_qname as usize).cast(), rest) != rest as isize {
        return -4;
    }
    if bam_tag2cigar(b, 0, 0) < 0 {
        return -4;
    }

    if c.n_cigar > 0 {
        let mut rlen = 0;
        let mut qlen = 0;
        bam_cigar2rqlens(c.n_cigar as c_int, bam_get_cigar(b), &mut rlen, &mut qlen);
        if (c.flag as c_int & BAM_FUNMAP) != 0 || rlen == 0 {
            rlen = 1;
        }
        c.bin = hts_reg2bin(c.pos, c.pos + rlen, 14, 5) as u16;
        if c.l_qseq > 0 && (c.flag as c_int & BAM_FUNMAP) == 0 && qlen != c.l_qseq as hts_pos_t {
            return -4;
        }
    }

    4 + block_len
}

pub unsafe fn sam_read1(fp: *mut htsFile, h: *mut sam_hdr_t, b: *mut bam1_t) -> c_int {
    if !(*fp).filter.is_null() {
        return hts_sys::sam_read1(fp.cast(), h.cast(), b.cast());
    }
    match (*fp).format.format {
        HTS_FORMAT_BAM => sam_read1_bam(fp, h, b),
        HTS_FORMAT_EMPTY_FORMAT => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EPIPE as c_int;
            -3
        }
        HTS_FORMAT_CRAM | HTS_FORMAT_SAM | HTS_FORMAT_FASTA_FORMAT | HTS_FORMAT_FASTQ_FORMAT => {
            hts_sys::sam_read1(fp.cast(), h.cast(), b.cast())
        }
        _ => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::ENOEXEC as c_int;
            -3
        }
    }
}

unsafe extern "C" fn sam_readrec(
    _ignored: *mut crate::htslib_mini_rs::hts::BGZF,
    fpv: *mut c_void,
    bv: *mut c_void,
    tid: *mut c_int,
    beg: *mut hts_pos_t,
    end: *mut hts_pos_t,
) -> c_int {
    let fp = fpv.cast::<htsFile>();
    let b = bv.cast::<bam1_t>();
    (*fp).line.l = 0;
    let ret = sam_read1(fp, (*fp).bam_header.cast(), b);
    if ret >= 0 {
        *tid = (*b).core.tid;
        *beg = (*b).core.pos;
        *end = bam_endpos(b);
    }
    ret
}

unsafe extern "C" fn sam_readrec_rest(
    _ignored: *mut crate::htslib_mini_rs::hts::BGZF,
    fpv: *mut c_void,
    bv: *mut c_void,
    _tid: *mut c_int,
    _beg: *mut hts_pos_t,
    _end: *mut hts_pos_t,
) -> c_int {
    let fp = fpv.cast::<htsFile>();
    let b = bv.cast::<bam1_t>();
    (*fp).line.l = 0;
    sam_read1(fp, (*fp).bam_header.cast(), b)
}

pub unsafe fn bam_plp_init(_func: bam_plp_auto_f, _data: *mut c_void) -> bam_plp_t {
    let iter = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<bam_plp_s>() as u64)
        .cast::<bam_plp_s>();
    (*iter).mp = mp_init();
    (*iter).head = mp_alloc((*iter).mp);
    (*iter).tail = (*iter).head;
    (*iter).max_tid = -1;
    (*iter).max_pos = -1;
    (*iter).maxcnt = 8000;
    if _func.is_some() {
        (*iter).func = _func;
        (*iter).data = _data;
        (*iter).b = bam_init1();
    }
    iter
}

pub unsafe fn bam_plp_init_overlaps(_iter: bam_plp_t) -> c_int {
    (*_iter).overlaps = Box::into_raw(Box::new(OlapHash::new())).cast::<olap_hash_t>();
    if (*_iter).overlaps.is_null() {
        -1
    } else {
        0
    }
}

pub unsafe fn bam_plp_destroy(_iter: bam_plp_t) {
    if _iter.is_null() {
        return;
    }
    if !(*_iter).overlaps.is_null() {
        drop(Box::from_raw((*_iter).overlaps.cast::<OlapHash>()));
    }
    let mut p = (*_iter).head;
    while !p.is_null() {
        if (*_iter).plp_destruct.is_some() && p != (*_iter).tail {
            (*_iter).plp_destruct.unwrap()((*_iter).data, &(*p).b, &mut (*p).cd);
        }
        let pnext = (*p).next;
        mp_free((*_iter).mp, p);
        p = pnext;
    }
    mp_destroy((*_iter).mp);
    if !(*_iter).b.is_null() {
        bam_destroy1((*_iter).b);
    }
    crate::htslib_mini_rs::c_compat::free((*_iter).plp.cast());
    crate::htslib_mini_rs::c_compat::free(_iter.cast());
}

pub unsafe fn bam_plp_constructor(_plp: bam_plp_t, _func: bam_plp_constructor_f) {
    (*_plp).plp_construct = _func;
}

pub unsafe fn bam_plp_destructor(_plp: bam_plp_t, _func: bam_plp_constructor_f) {
    (*_plp).plp_destruct = _func;
}

pub unsafe fn bam_plp_auto(
    _iter: bam_plp_t,
    _tid: *mut c_int,
    _pos: *mut c_int,
    _n_plp: *mut c_int,
) -> *const bam_pileup1_t {
    let mut pos64 = 0;
    let p = bam_plp64_auto(_iter, _tid, &mut pos64, _n_plp);
    if pos64 < c_int::MAX as hts_pos_t {
        *_pos = pos64 as c_int;
    } else {
        *_pos = c_int::MAX;
        (*_iter).error = 1;
        *_n_plp = -1;
        return std::ptr::null();
    }
    p
}

pub unsafe fn bam_plp64_auto(
    _iter: bam_plp_t,
    _tid: *mut c_int,
    _pos: *mut hts_pos_t,
    _n_plp: *mut c_int,
) -> *const bam_pileup1_t {
    if (*_iter).func.is_none() || (*_iter).error != 0 {
        *_n_plp = -1;
        return std::ptr::null();
    }
    let mut plp = bam_plp64_next(_iter, _tid, _pos, _n_plp);
    if !plp.is_null() {
        return plp;
    }
    *_n_plp = 0;
    if (*_iter).is_eof != 0 {
        return std::ptr::null();
    }
    loop {
        let ret = (*_iter).func.unwrap()((*_iter).data, (*_iter).b);
        if ret < 0 {
            if ret < -1 {
                (*_iter).error = ret;
                *_n_plp = -1;
                return std::ptr::null();
            }
            if bam_plp_push(_iter, std::ptr::null()) < 0 {
                *_n_plp = -1;
                return std::ptr::null();
            }
            plp = bam_plp64_next(_iter, _tid, _pos, _n_plp);
            if !plp.is_null() {
                return plp;
            }
            return std::ptr::null();
        }
        if bam_plp_push(_iter, (*_iter).b) < 0 {
            *_n_plp = -1;
            return std::ptr::null();
        }
        plp = bam_plp64_next(_iter, _tid, _pos, _n_plp);
        if !plp.is_null() {
            return plp;
        }
    }
}

pub unsafe fn bam_plp_set_maxcnt(_iter: bam_plp_t, _maxcnt: c_int) {
    (*_iter).maxcnt = _maxcnt;
}

pub unsafe fn bam_plp64_next(
    _iter: bam_plp_t,
    _tid: *mut c_int,
    _pos: *mut hts_pos_t,
    _n_plp: *mut c_int,
) -> *const bam_pileup1_t {
    if (*_iter).error != 0 {
        *_n_plp = -1;
        return std::ptr::null();
    }
    *_n_plp = 0;
    if (*_iter).is_eof != 0 && (*_iter).head == (*_iter).tail {
        return std::ptr::null();
    }
    while (*_iter).is_eof != 0
        || (*_iter).max_tid > (*_iter).tid
        || ((*_iter).max_tid == (*_iter).tid && (*_iter).max_pos > (*_iter).pos)
    {
        let mut n_plp = 0;
        let mut pptr: *mut *mut lbnode_t = &mut (*_iter).head;
        while *pptr != (*_iter).tail {
            let p = *pptr;
            if (*p).b.core.tid < (*_iter).tid
                || ((*p).b.core.tid == (*_iter).tid && (*p).end <= (*_iter).pos)
            {
                overlap_remove(_iter, &(*p).b);
                if (*_iter).plp_destruct.is_some() {
                    (*_iter).plp_destruct.unwrap()((*_iter).data, &(*p).b, &mut (*p).cd);
                }
                *pptr = (*p).next;
                mp_free((*_iter).mp, p);
            } else {
                if (*p).b.core.tid == (*_iter).tid && (*p).beg <= (*_iter).pos {
                    if n_plp == (*_iter).max_plp {
                        (*_iter).max_plp = if (*_iter).max_plp != 0 {
                            (*_iter).max_plp << 1
                        } else {
                            256
                        };
                        (*_iter).plp = crate::htslib_mini_rs::c_compat::realloc(
                            (*_iter).plp.cast(),
                            (std::mem::size_of::<bam_pileup1_t>() * (*_iter).max_plp as usize)
                                as u64,
                        )
                        .cast();
                    }
                    let out = (*_iter).plp.add(n_plp as usize);
                    (*out).b = &mut (*p).b;
                    (*out).cd = (*p).cd;
                    if resolve_cigar2(out, (*_iter).pos, &mut (*p).s) != 0 {
                        n_plp += 1;
                    }
                }
                pptr = &mut (**pptr).next;
            }
        }
        *_n_plp = n_plp;
        *_tid = (*_iter).tid;
        *_pos = (*_iter).pos;
        if (*_iter).head != (*_iter).tail && (*_iter).tid > (*(*_iter).head).b.core.tid {
            (*_iter).error = 1;
            *_n_plp = -1;
            return std::ptr::null();
        }
        if (*_iter).tid < (*(*_iter).head).b.core.tid {
            (*_iter).tid = (*(*_iter).head).b.core.tid;
            (*_iter).pos = (*(*_iter).head).beg;
        } else if (*_iter).pos < (*(*_iter).head).beg {
            (*_iter).pos = (*(*_iter).head).beg;
        } else {
            (*_iter).pos += 1;
        }
        if n_plp != 0 {
            return (*_iter).plp;
        }
        if (*_iter).is_eof != 0 && (*_iter).head == (*_iter).tail {
            break;
        }
    }
    std::ptr::null()
}

pub unsafe fn bam_plp_next(
    _iter: bam_plp_t,
    _tid: *mut c_int,
    _pos: *mut c_int,
    _n_plp: *mut c_int,
) -> *const bam_pileup1_t {
    let mut pos64 = 0;
    let p = bam_plp64_next(_iter, _tid, &mut pos64, _n_plp);
    if pos64 < c_int::MAX as hts_pos_t {
        *_pos = pos64 as c_int;
    } else {
        *_pos = c_int::MAX;
        (*_iter).error = 1;
        *_n_plp = -1;
        return std::ptr::null();
    }
    p
}

pub unsafe fn bam_plp_push(_iter: bam_plp_t, b: *const bam1_t) -> c_int {
    if (*_iter).error != 0 {
        return -1;
    }
    if !b.is_null() {
        if (*b).core.tid < 0 {
            overlap_remove(_iter, b);
            return 0;
        }
        if ((*b).core.flag as c_int & BAM_FUNMAP) != 0 {
            overlap_remove(_iter, b);
            return 0;
        }
        if (*_iter).tid == (*b).core.tid
            && (*_iter).pos == (*b).core.pos
            && (*(*_iter).mp).cnt > (*_iter).maxcnt
        {
            overlap_remove(_iter, b);
            return 0;
        }
        if bam_copy1(&mut (*(*_iter).tail).b, b).is_null() {
            return -1;
        }
        (*(*_iter).tail).b.id = (*_iter).id;
        (*_iter).id += 1;
        (*(*_iter).tail).beg = (*b).core.pos;
        (*(*_iter).tail).end =
            (*b).core.pos + bam_cigar2rlen((*b).core.n_cigar as c_int, bam_get_cigar(b));
        (*(*_iter).tail).s = G_CSTATE_NULL;
        (*(*_iter).tail).s.end = (*(*_iter).tail).end - 1;
        if (*b).core.tid < (*_iter).max_tid {
            (*_iter).error = 1;
            return -1;
        }
        if (*b).core.tid == (*_iter).max_tid && (*(*_iter).tail).beg < (*_iter).max_pos {
            (*_iter).error = 1;
            return -1;
        }
        (*_iter).max_tid = (*b).core.tid;
        (*_iter).max_pos = (*(*_iter).tail).beg;
        if (*(*_iter).tail).end > (*_iter).pos || (*(*_iter).tail).b.core.tid > (*_iter).tid {
            let next = mp_alloc((*_iter).mp);
            if next.is_null() {
                (*_iter).error = 1;
                return -1;
            }
            if (*_iter).plp_construct.is_some()
                && (*_iter).plp_construct.unwrap()(
                    (*_iter).data,
                    &(*(*_iter).tail).b,
                    &mut (*(*_iter).tail).cd,
                ) < 0
            {
                mp_free((*_iter).mp, next);
                (*_iter).error = 1;
                return -1;
            }
            if overlap_push(_iter, (*_iter).tail) < 0 {
                mp_free((*_iter).mp, next);
                (*_iter).error = 1;
                return -1;
            }
            (*(*_iter).tail).next = next;
            (*_iter).tail = (*(*_iter).tail).next;
        }
    } else {
        (*_iter).is_eof = 1;
    }
    0
}

pub unsafe fn bam_plp_reset(_iter: bam_plp_t) {
    overlap_remove(_iter, std::ptr::null());
    (*_iter).max_tid = -1;
    (*_iter).max_pos = -1;
    (*_iter).tid = 0;
    (*_iter).pos = 0;
    (*_iter).is_eof = 0;
    while (*_iter).head != (*_iter).tail {
        let p = (*_iter).head;
        (*_iter).head = (*p).next;
        mp_free((*_iter).mp, p);
    }
}

pub unsafe fn bam_mplp_init(
    _n: c_int,
    _func: bam_plp_auto_f,
    _data: *mut *mut c_void,
) -> bam_mplp_t {
    let iter = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<bam_mplp_s>() as u64)
        .cast::<bam_mplp_s>();
    (*iter).pos =
        crate::htslib_mini_rs::c_compat::calloc(_n as u64, std::mem::size_of::<hts_pos_t>() as u64)
            .cast();
    (*iter).tid =
        crate::htslib_mini_rs::c_compat::calloc(_n as u64, std::mem::size_of::<i32>() as u64)
            .cast();
    (*iter).n_plp =
        crate::htslib_mini_rs::c_compat::calloc(_n as u64, std::mem::size_of::<c_int>() as u64)
            .cast();
    (*iter).plp = crate::htslib_mini_rs::c_compat::calloc(
        _n as u64,
        std::mem::size_of::<*const bam_pileup1_t>() as u64,
    )
    .cast();
    (*iter).iter =
        crate::htslib_mini_rs::c_compat::calloc(_n as u64, std::mem::size_of::<bam_plp_t>() as u64)
            .cast();
    (*iter).n = _n;
    (*iter).min_pos = HTS_POS_MAX;
    (*iter).min_tid = u32::MAX as i32;
    for i in 0.._n {
        *(*iter).iter.add(i as usize) = bam_plp_init(_func, *_data.add(i as usize));
        *(*iter).pos.add(i as usize) = (*iter).min_pos;
        *(*iter).tid.add(i as usize) = (*iter).min_tid;
    }
    iter
}

pub unsafe fn bam_mplp_destroy(_iter: bam_mplp_t) {
    if _iter.is_null() {
        return;
    }
    for i in 0..(*_iter).n {
        bam_plp_destroy(*(*_iter).iter.add(i as usize));
    }
    crate::htslib_mini_rs::c_compat::free((*_iter).iter.cast());
    crate::htslib_mini_rs::c_compat::free((*_iter).pos.cast());
    crate::htslib_mini_rs::c_compat::free((*_iter).tid.cast());
    crate::htslib_mini_rs::c_compat::free((*_iter).n_plp.cast());
    crate::htslib_mini_rs::c_compat::free((*_iter).plp.cast());
    crate::htslib_mini_rs::c_compat::free(_iter.cast());
}

pub unsafe fn bam_mplp_init_overlaps(_iter: bam_mplp_t) -> c_int {
    let mut r = 0;
    for i in 0..(*_iter).n {
        r |= bam_plp_init_overlaps(*(*_iter).iter.add(i as usize));
    }
    if r == 0 {
        0
    } else {
        -1
    }
}

pub unsafe fn bam_mplp_auto(
    _iter: bam_mplp_t,
    _tid: *mut c_int,
    _pos: *mut c_int,
    _n_plp: *mut c_int,
    _plp: *mut *const bam_pileup1_t,
) -> c_int {
    let mut pos64 = 0;
    let ret = bam_mplp64_auto(_iter, _tid, &mut pos64, _n_plp, _plp);
    if ret >= 0 {
        if pos64 < c_int::MAX as hts_pos_t {
            *_pos = pos64 as c_int;
        } else {
            *_pos = c_int::MAX;
            return -1;
        }
    }
    ret
}

pub unsafe fn bam_mplp64_auto(
    _iter: bam_mplp_t,
    _tid: *mut c_int,
    _pos: *mut hts_pos_t,
    _n_plp: *mut c_int,
    _plp: *mut *const bam_pileup1_t,
) -> c_int {
    let mut ret = 0;
    let mut new_min_pos = HTS_POS_MAX;
    let mut new_min_tid = u32::MAX;
    for i in 0..(*_iter).n {
        let idx = i as usize;
        let tid_ptr = (*_iter).tid.add(idx);
        let pos_ptr = (*_iter).pos.add(idx);
        let n_plp_ptr = (*_iter).n_plp.add(idx);
        let plp_ptr = (*_iter).plp.add(idx);
        if *pos_ptr == (*_iter).min_pos && *tid_ptr == (*_iter).min_tid {
            let mut tid = 0;
            let mut pos = 0;
            *plp_ptr = bam_plp64_auto(*(*_iter).iter.add(idx), &mut tid, &mut pos, n_plp_ptr);
            if (*(*(*_iter).iter.add(idx))).error != 0 {
                return -1;
            }
            if !(*plp_ptr).is_null() {
                *tid_ptr = tid;
                *pos_ptr = pos;
            } else {
                *tid_ptr = 0;
                *pos_ptr = 0;
            }
        }
        if !(*plp_ptr).is_null() {
            let tid_u = *tid_ptr as u32;
            if tid_u < new_min_tid {
                new_min_tid = tid_u;
                new_min_pos = *pos_ptr;
            } else if tid_u == new_min_tid && *pos_ptr < new_min_pos {
                new_min_pos = *pos_ptr;
            }
        }
    }
    (*_iter).min_pos = new_min_pos;
    (*_iter).min_tid = new_min_tid as i32;
    if new_min_pos == HTS_POS_MAX {
        return 0;
    }
    *_tid = new_min_tid as c_int;
    *_pos = new_min_pos;
    for i in 0..(*_iter).n {
        let idx = i as usize;
        let pos = *(*_iter).pos.add(idx);
        let tid = *(*_iter).tid.add(idx);
        if pos == (*_iter).min_pos && tid == (*_iter).min_tid {
            *_n_plp.add(idx) = *(*_iter).n_plp.add(idx);
            *_plp.add(idx) = *(*_iter).plp.add(idx);
            ret += 1;
        } else {
            *_n_plp.add(idx) = 0;
            *_plp.add(idx) = std::ptr::null();
        }
    }
    ret
}

pub unsafe fn bam_mplp_set_maxcnt(_iter: bam_mplp_t, _maxcnt: c_int) {
    for i in 0..(*_iter).n {
        (*(*(*_iter).iter.add(i as usize))).maxcnt = _maxcnt;
    }
}

pub unsafe fn bam_mplp_constructor(_iter: bam_mplp_t, _func: bam_plp_constructor_f) {
    for i in 0..(*_iter).n {
        bam_plp_constructor(*(*_iter).iter.add(i as usize), _func);
    }
}

pub unsafe fn bam_mplp_destructor(_iter: bam_mplp_t, _func: bam_plp_constructor_f) {
    for i in 0..(*_iter).n {
        bam_plp_destructor(*(*_iter).iter.add(i as usize), _func);
    }
}

pub unsafe fn bam_pileup1_is_del(p: *const bam_pileup1_t) -> u32 {
    (*p).bitfields & 1
}

pub unsafe fn bam_pileup1_is_head(p: *const bam_pileup1_t) -> u32 {
    ((*p).bitfields >> 1) & 1
}

pub unsafe fn bam_pileup1_is_tail(p: *const bam_pileup1_t) -> u32 {
    ((*p).bitfields >> 2) & 1
}

pub unsafe fn bam_pileup1_is_refskip(p: *const bam_pileup1_t) -> u32 {
    ((*p).bitfields >> 3) & 1
}

pub unsafe fn bam_pileup1_aux(p: *const bam_pileup1_t) -> u32 {
    (*p).bitfields >> 5
}

pub unsafe fn bam_cigar_op(c: u32) -> c_int {
    (c & 0x0f) as c_int
}

pub unsafe fn bam_cigar_oplen(c: u32) -> u32 {
    c >> 4
}

pub unsafe fn bam_cigar_type(o: c_int) -> c_int {
    BAM_CIGAR_TYPE[o as usize]
}

pub unsafe fn bam_cigar2rlen(n_cigar: c_int, cigar: *const u32) -> hts_pos_t {
    let mut l = 0;
    for k in 0..n_cigar {
        let c = *cigar.add(k as usize);
        if (bam_cigar_type(bam_cigar_op(c)) & 2) != 0 {
            l += bam_cigar_oplen(c) as hts_pos_t;
        }
    }
    l
}

unsafe fn bam_cigar2rqlens(
    n_cigar: c_int,
    cigar: *const u32,
    rlen: *mut hts_pos_t,
    qlen: *mut hts_pos_t,
) {
    let mut r = 0;
    let mut q = 0;
    for k in 0..n_cigar {
        let c = *cigar.add(k as usize);
        let type_ = bam_cigar_type(bam_cigar_op(c));
        let len = bam_cigar_oplen(c) as hts_pos_t;
        if (type_ & 2) != 0 {
            r += len;
        }
        if (type_ & 1) != 0 {
            q += len;
        }
    }
    *rlen = r;
    *qlen = q;
}

pub unsafe fn bam_endpos(b: *const bam1_t) -> hts_pos_t {
    let mut rlen = if ((*b).core.flag as c_int & BAM_FUNMAP) != 0 {
        0
    } else {
        bam_cigar2rlen((*b).core.n_cigar as c_int, bam_get_cigar(b))
    };
    if rlen == 0 {
        rlen = 1;
    }
    (*b).core.pos + rlen
}

pub unsafe fn bam_get_cigar(b: *const bam1_t) -> *const u32 {
    (*b).data.add((*b).core.l_qname as usize) as *const u32
}

pub unsafe fn bam_is_rev(b: *const bam1_t) -> bool {
    ((*b).core.flag as c_int & BAM_FREVERSE) != 0
}

pub unsafe fn bam_is_mrev(b: *const bam1_t) -> bool {
    ((*b).core.flag as c_int & BAM_FMREVERSE) != 0
}

pub unsafe fn bam_get_qname(b: *const bam1_t) -> *mut c_char {
    (*b).data.cast()
}

pub unsafe fn bam_get_seq(b: *const bam1_t) -> *const u8 {
    (*b).data
        .add(((*b).core.n_cigar << 2) as usize + (*b).core.l_qname as usize)
}

pub unsafe fn bam_get_qual(b: *const bam1_t) -> *const u8 {
    (*b).data.add(
        ((*b).core.n_cigar << 2) as usize
            + (*b).core.l_qname as usize
            + (((*b).core.l_qseq + 1) >> 1) as usize,
    )
}

pub unsafe fn bam_get_aux(b: *const bam1_t) -> *const u8 {
    (*b).data.add(
        ((*b).core.n_cigar << 2) as usize
            + (*b).core.l_qname as usize
            + (((*b).core.l_qseq + 1) >> 1) as usize
            + (*b).core.l_qseq as usize,
    )
}

pub unsafe fn bam_get_l_aux(b: *const bam1_t) -> c_int {
    (*b).l_data
        - (((*b).core.n_cigar << 2) as c_int)
        - (*b).core.l_qname as c_int
        - (*b).core.l_qseq
        - (((*b).core.l_qseq + 1) >> 1)
}

unsafe fn bgzf_read_small(fp: *mut BGZF, data: *mut c_void, length: usize) -> isize {
    if (*fp).block_length - (*fp).block_offset > length as c_int {
        crate::htslib_mini_rs::c_compat::memcpy(
            data,
            (*fp)
                .uncompressed_block
                .cast::<u8>()
                .add((*fp).block_offset as usize)
                .cast(),
            length as u64,
        );
        (*fp).block_offset += length as c_int;
        length as isize
    } else {
        bgzf_read(fp, data, length)
    }
}

unsafe fn fixup_missing_qname_nul(b: *mut bam1_t) -> c_int {
    let c = &mut (*b).core;
    if c.l_extranul > 0 {
        *(*b).data.add(c.l_qname as usize) = 0;
        c.l_qname += 1;
        c.l_extranul -= 1;
    } else {
        if (*b).l_data > c_int::MAX - 4 {
            return -1;
        }
        if realloc_bam_data(b, ((*b).l_data + 4) as usize) < 0 {
            return -1;
        }
        (*b).l_data += 4;
        *(*b).data.add(c.l_qname as usize) = 0;
        c.l_qname += 1;
        c.l_extranul = 3;
    }
    0
}

unsafe fn bam_tag2cigar(b: *mut bam1_t, recal_bin: c_int, _give_warning: c_int) -> c_int {
    let c = &mut (*b).core;
    let test_cg = BAM_CSOFT_CLIP as u32 | ((c.l_qseq as u32) << BAM_CIGAR_SHIFT);
    if c.n_cigar == 0 || test_cg != *bam_get_cigar(b) {
        return 0;
    }
    if c.tid < 0 || c.pos < 0 {
        return 0;
    }

    let cg = bam_aux_get(b, b"CG\0".as_ptr().cast());
    let saved_errno = *crate::htslib_mini_rs::c_compat::__errno_location();
    if cg.is_null() {
        if *crate::htslib_mini_rs::c_compat::__errno_location()
            != crate::htslib_mini_rs::c_compat::ENOENT as c_int
        {
            return -1;
        }
        *crate::htslib_mini_rs::c_compat::__errno_location() = saved_errno;
        return 0;
    }
    if *cg != b'B' || (*cg.add(1) != b'I' && *cg.add(1) != b'i') {
        return 0;
    }

    let cigar0 = bam_get_cigar(b).cast_mut();
    let fake_bytes = c.n_cigar * 4;
    let cg_len = u32::from_le_bytes([*cg.add(2), *cg.add(3), *cg.add(4), *cg.add(5)]);
    if cg_len < c.n_cigar || cg_len >= (1_u32 << 29) {
        return 0;
    }

    let cigar_st = (cigar0.cast::<u8>()).offset_from((*b).data) as u32;
    c.n_cigar = cg_len;
    let n_cigar4 = c.n_cigar * 4;
    let cg_st = cg.offset_from((*b).data) as u32 - 2;
    let cg_en = cg_st + 8 + n_cigar4;
    let ori_len = (*b).l_data as u32;
    if possibly_expand_bam_data(b, (n_cigar4 - fake_bytes) as usize) < 0 {
        return -1;
    }
    (*b).l_data = (ori_len - fake_bytes + n_cigar4) as c_int;

    crate::htslib_mini_rs::c_compat::memmove(
        (*b).data.add((cigar_st + n_cigar4) as usize).cast(),
        (*b).data.add((cigar_st + fake_bytes) as usize).cast(),
        (ori_len - (cigar_st + fake_bytes)) as u64,
    );
    crate::htslib_mini_rs::c_compat::memcpy(
        (*b).data.add(cigar_st as usize).cast(),
        (*b).data
            .add((n_cigar4 - fake_bytes + cg_st + 8) as usize)
            .cast(),
        n_cigar4 as u64,
    );
    if ori_len > cg_en {
        crate::htslib_mini_rs::c_compat::memmove(
            (*b).data
                .add((cg_st + n_cigar4 - fake_bytes) as usize)
                .cast(),
            (*b).data
                .add((cg_en + n_cigar4 - fake_bytes) as usize)
                .cast(),
            (ori_len - cg_en) as u64,
        );
    }
    (*b).l_data -= (n_cigar4 + 8) as c_int;
    if recal_bin != 0 {
        c.bin = hts_reg2bin(c.pos, bam_endpos(b), 14, 5) as u16;
    }
    1
}

pub unsafe fn bam_aux_tag(s: *const u8) -> *const c_char {
    s.sub(2).cast()
}

pub unsafe fn bam_aux_type(s: *const u8) -> c_char {
    *s as c_char
}

fn aux_type2size(type_: u8) -> c_int {
    match type_ {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => type_ as c_int,
        _ => 0,
    }
}

unsafe fn skip_aux(mut s: *mut u8, end: *mut u8) -> *mut u8 {
    if s >= end {
        return end;
    }
    let mut size = aux_type2size(*s);
    s = s.add(1);
    match size {
        x if x == b'Z' as c_int || x == b'H' as c_int => {
            while s < end {
                if *s == 0 {
                    return s.add(1);
                }
                s = s.add(1);
            }
            end
        }
        x if x == b'B' as c_int => {
            if end.offset_from(s) < 5 {
                return std::ptr::null_mut();
            }
            size = aux_type2size(*s);
            s = s.add(1);
            let n = u32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]) as isize;
            s = s.add(4);
            if size == 0 || end.offset_from(s) < size as isize * n {
                return std::ptr::null_mut();
            }
            s.offset(size as isize * n)
        }
        0 => std::ptr::null_mut(),
        _ => {
            if end.offset_from(s) < size as isize {
                return std::ptr::null_mut();
            }
            s.add(size as usize)
        }
    }
}

pub unsafe fn bam_aux_first(b: *const bam1_t) -> *mut u8 {
    let s = bam_get_aux(b).cast_mut();
    let end = (*b).data.add((*b).l_data as usize);
    if end.offset_from(s) <= 2 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOENT as c_int;
        return std::ptr::null_mut();
    }
    s.add(2)
}

pub unsafe fn bam_aux_next(b: *const bam1_t, s: *const u8) -> *mut u8 {
    let end = (*b).data.add((*b).l_data as usize);
    let next = if s.is_null() {
        end
    } else {
        skip_aux(s.cast_mut(), end)
    };
    if next.is_null() {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return std::ptr::null_mut();
    }
    if end.offset_from(next) <= 2 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOENT as c_int;
        return std::ptr::null_mut();
    }
    next.add(2)
}

pub unsafe fn bam_aux_get(b: *const bam1_t, tag: *const c_char) -> *mut u8 {
    let mut s = bam_aux_first(b);
    while !s.is_null() {
        if *s.sub(2) == *tag.cast::<u8>() && *s.sub(1) == *tag.cast::<u8>().add(1) {
            let e = skip_aux(s, (*b).data.add((*b).l_data as usize));
            if e.is_null() || ((*s == b'Z' || *s == b'H') && *e.sub(1) != 0) {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null_mut();
            }
            return s;
        }
        s = bam_aux_next(b, s);
    }
    std::ptr::null_mut()
}

pub unsafe fn sam_format_aux1(
    key: *const u8,
    type_: u8,
    tag: *const u8,
    end: *const u8,
    ks: *mut kstring_t,
) -> *const u8 {
    let mut r = 0;
    let mut s = tag;
    r |= (kputsn_(key.cast(), 2, ks) < 0) as c_int;
    r |= (kputc_(b':' as c_int, ks) < 0) as c_int;

    match type_ {
        b'C' => {
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputw(*s as c_int, ks) < 0) as c_int;
            s = s.add(1);
        }
        b'c' => {
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputw(*(s.cast::<i8>()) as c_int, ks) < 0) as c_int;
            s = s.add(1);
        }
        b'S' => {
            if end.offset_from(s) < 2 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputuw(u16::from_le_bytes([*s, *s.add(1)]) as u32, ks) < 0) as c_int;
            s = s.add(2);
        }
        b's' => {
            if end.offset_from(s) < 2 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputw(i16::from_le_bytes([*s, *s.add(1)]) as c_int, ks) < 0) as c_int;
            s = s.add(2);
        }
        b'I' => {
            if end.offset_from(s) < 4 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputuw(
                u32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]),
                ks,
            ) < 0) as c_int;
            s = s.add(4);
        }
        b'i' => {
            if end.offset_from(s) < 4 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"i:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputw(
                i32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]),
                ks,
            ) < 0) as c_int;
            s = s.add(4);
        }
        b'A' => {
            if s >= end {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"A:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputc_(*s as c_int, ks) < 0) as c_int;
            s = s.add(1);
        }
        b'f' => {
            if end.offset_from(s) < 4 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"f:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputd(
                f32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]) as f64,
                ks,
            ) < 0) as c_int;
            s = s.add(4);
        }
        b'd' => {
            if end.offset_from(s) < 8 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"d:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputd(
                f64::from_le_bytes([
                    *s,
                    *s.add(1),
                    *s.add(2),
                    *s.add(3),
                    *s.add(4),
                    *s.add(5),
                    *s.add(6),
                    *s.add(7),
                ]),
                ks,
            ) < 0) as c_int;
            s = s.add(8);
        }
        b'Z' | b'H' => {
            r |= (kputc_(type_ as c_int, ks) < 0) as c_int;
            r |= (kputc_(b':' as c_int, ks) < 0) as c_int;
            while s < end && *s != 0 {
                r |= (kputc_(*s as c_int, ks) < 0) as c_int;
                s = s.add(1);
            }
            r |= (kputsn(std::ptr::null(), 0, ks) < 0) as c_int;
            if s >= end {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            s = s.add(1);
        }
        b'B' => {
            if s >= end {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            let sub_type = *s;
            s = s.add(1);
            let sub_type_size = match sub_type {
                b'A' | b'c' | b'C' => 1usize,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => 0,
            };
            if sub_type_size == 0 || end.offset_from(s) < 4 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            let n = u32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]);
            s = s.add(4);
            if (end.offset_from(s) as usize) / sub_type_size < n as usize {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return std::ptr::null();
            }
            r |= (kputsn_(b"B:".as_ptr().cast(), 2, ks) < 0) as c_int;
            r |= (kputc(sub_type as c_int, ks) < 0) as c_int;
            if ks_expand(ks, n as usize * 12) < 0 {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
                return std::ptr::null();
            }
            for _ in 0..n {
                *(*ks).s.add((*ks).l) = b',' as c_char;
                (*ks).l += 1;
                match sub_type {
                    b'c' => r |= (kputw(*(s.cast::<i8>()) as c_int, ks) < 0) as c_int,
                    b'C' | b'A' => r |= (kputuw(*s as u32, ks) < 0) as c_int,
                    b's' => {
                        r |= (kputw(i16::from_le_bytes([*s, *s.add(1)]) as c_int, ks) < 0) as c_int;
                    }
                    b'S' => {
                        r |= (kputuw(u16::from_le_bytes([*s, *s.add(1)]) as u32, ks) < 0) as c_int;
                    }
                    b'i' => {
                        r |= (kputw(
                            i32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]),
                            ks,
                        ) < 0) as c_int;
                    }
                    b'I' => {
                        r |= (kputuw(
                            u32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]),
                            ks,
                        ) < 0) as c_int;
                    }
                    b'f' => {
                        r |= (kputd(
                            f32::from_le_bytes([*s, *s.add(1), *s.add(2), *s.add(3)]) as f64,
                            ks,
                        ) < 0) as c_int;
                    }
                    _ => {
                        *crate::htslib_mini_rs::c_compat::__errno_location() =
                            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                        return std::ptr::null();
                    }
                }
                s = s.add(sub_type_size);
            }
        }
        _ => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EINVAL as c_int;
            return std::ptr::null();
        }
    }

    if r != 0 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        std::ptr::null()
    } else {
        s
    }
}

pub unsafe fn bam_aux_get_str(b: *const bam1_t, tag: *const c_char, s: *mut kstring_t) -> c_int {
    let t = bam_aux_get(b, tag);
    if t.is_null() {
        return if *crate::htslib_mini_rs::c_compat::__errno_location()
            == crate::htslib_mini_rs::c_compat::ENOENT as c_int
        {
            0
        } else {
            -1
        };
    }

    if sam_format_aux1(
        t.sub(2),
        *t,
        t.add(1),
        (*b).data.add((*b).l_data as usize),
        s,
    )
    .is_null()
    {
        -1
    } else {
        1
    }
}

unsafe fn get_int_aux_val(type_: u8, s: *const u8, idx: u32) -> i64 {
    match type_ {
        b'c' => *(s.add(idx as usize).cast::<i8>()) as i64,
        b'C' => *s.add(idx as usize) as i64,
        b's' => {
            i16::from_le_bytes([*s.add((2 * idx) as usize), *s.add((2 * idx + 1) as usize)]) as i64
        }
        b'S' => {
            u16::from_le_bytes([*s.add((2 * idx) as usize), *s.add((2 * idx + 1) as usize)]) as i64
        }
        b'i' => i32::from_le_bytes([
            *s.add((4 * idx) as usize),
            *s.add((4 * idx + 1) as usize),
            *s.add((4 * idx + 2) as usize),
            *s.add((4 * idx + 3) as usize),
        ]) as i64,
        b'I' => u32::from_le_bytes([
            *s.add((4 * idx) as usize),
            *s.add((4 * idx + 1) as usize),
            *s.add((4 * idx + 2) as usize),
            *s.add((4 * idx + 3) as usize),
        ]) as i64,
        _ => {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EINVAL as c_int;
            0
        }
    }
}

pub unsafe fn bam_aux2i(s: *const u8) -> i64 {
    let type_ = *s;
    get_int_aux_val(type_, s.add(1), 0)
}

pub unsafe fn bam_aux2f(s: *const u8) -> f64 {
    let type_ = *s;
    match type_ {
        b'd' => f64::from_le_bytes([
            *s.add(1),
            *s.add(2),
            *s.add(3),
            *s.add(4),
            *s.add(5),
            *s.add(6),
            *s.add(7),
            *s.add(8),
        ]),
        b'f' => f32::from_le_bytes([*s.add(1), *s.add(2), *s.add(3), *s.add(4)]) as f64,
        _ => get_int_aux_val(type_, s.add(1), 0) as f64,
    }
}

pub unsafe fn bam_aux2A(s: *const u8) -> c_char {
    if *s == b'A' {
        *s.add(1) as c_char
    } else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        0
    }
}

pub unsafe fn bam_aux2Z(s: *const u8) -> *mut c_char {
    if *s == b'Z' || *s == b'H' {
        s.add(1).cast::<c_char>().cast_mut()
    } else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        std::ptr::null_mut()
    }
}

pub unsafe fn bam_auxB_len(s: *const u8) -> u32 {
    if *s != b'B' {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return 0;
    }
    u32::from_le_bytes([*s.add(2), *s.add(3), *s.add(4), *s.add(5)])
}

pub unsafe fn bam_auxB2i(s: *const u8, idx: u32) -> i64 {
    let len = bam_auxB_len(s);
    if idx >= len {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ERANGE as c_int;
        return 0;
    }
    get_int_aux_val(*s.add(1), s.add(6), idx)
}

pub unsafe fn bam_auxB2f(s: *const u8, idx: u32) -> f64 {
    let len = bam_auxB_len(s);
    if idx >= len {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ERANGE as c_int;
        return 0.0;
    }
    if *s.add(1) == b'f' {
        let p = s.add(6 + 4 * idx as usize);
        f32::from_le_bytes([*p, *p.add(1), *p.add(2), *p.add(3)]) as f64
    } else {
        get_int_aux_val(*s.add(1), s.add(6), idx) as f64
    }
}

pub unsafe fn bam_aux_append(
    b: *mut bam1_t,
    tag: *const c_char,
    type_: c_char,
    len: c_int,
    data: *const u8,
) -> c_int {
    let Ok(add_len) = u32::try_from(3_i64 + len as i64) else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    };
    let new_len = (*b).l_data as u32;
    let Some(new_len) = new_len.checked_add(add_len) else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    };
    if new_len > c_int::MAX as u32 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    }
    if realloc_bam_data(b, new_len as usize) < 0 {
        return -1;
    }

    let s = (*b).data.add((*b).l_data as usize);
    *s = *tag.cast::<u8>();
    *s.add(1) = *tag.cast::<u8>().add(1);
    *s.add(2) = type_ as u8;
    crate::htslib_mini_rs::c_compat::memcpy(s.add(3).cast(), data.cast(), len as u64);
    (*b).l_data = new_len as c_int;
    0
}

pub unsafe fn bam_aux_remove(b: *mut bam1_t, s: *mut u8) -> *mut u8 {
    let end = (*b).data.add((*b).l_data as usize);
    let next = skip_aux(s, end);
    if next.is_null() {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return std::ptr::null_mut();
    }

    (*b).l_data -= next.offset_from(s.sub(2)) as c_int;
    if next >= end {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOENT as c_int;
        return std::ptr::null_mut();
    }
    crate::htslib_mini_rs::c_compat::memmove(
        s.sub(2).cast(),
        next.cast(),
        end.offset_from(next) as u64,
    );
    s
}

pub unsafe fn bam_aux_del(b: *mut bam1_t, s: *mut u8) -> c_int {
    let ret = bam_aux_remove(b, s);
    if !ret.is_null()
        || *crate::htslib_mini_rs::c_compat::__errno_location()
            == crate::htslib_mini_rs::c_compat::ENOENT as c_int
    {
        0
    } else {
        -1
    }
}

unsafe fn aux_strlen(mut data: *const c_char) -> usize {
    let start = data;
    while *data != 0 {
        data = data.add(1);
    }
    data.offset_from(start) as usize
}

unsafe fn possibly_expand_bam_data(b: *mut bam1_t, extra: usize) -> c_int {
    let desired = (*b).l_data as usize + extra;
    realloc_bam_data(b, desired)
}

pub unsafe fn bam_aux_update_str(
    b: *mut bam1_t,
    tag: *const c_char,
    len: c_int,
    data: *const c_char,
) -> c_int {
    let ln = if len >= 0 {
        len as usize
    } else {
        aux_strlen(data) + 1
    };
    let mut old_ln = 0usize;
    let need_nul = ln == 0 || *data.cast::<u8>().add(ln - 1) != 0;
    let save_errno = *crate::htslib_mini_rs::c_compat::__errno_location();
    let mut new_tag = 0usize;
    let mut s = bam_aux_get(b, tag);

    if !s.is_null() {
        if *s != b'Z' {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EINVAL as c_int;
            return -1;
        }
        s = s.add(1);
        let mut e = s;
        let end = (*b).data.add((*b).l_data as usize);
        while e < end && *e != 0 {
            e = e.add(1);
        }
        old_ln = e.offset_from(s) as usize + 1;
        s = s.sub(3);
    } else if *crate::htslib_mini_rs::c_compat::__errno_location()
        != crate::htslib_mini_rs::c_compat::ENOENT as c_int
    {
        return -1;
    } else {
        *crate::htslib_mini_rs::c_compat::__errno_location() = save_errno;
        s = (*b).data.add((*b).l_data as usize);
        new_tag = 3;
    }

    let new_ln = ln + usize::from(need_nul);
    if old_ln < new_ln + new_tag {
        let s_offset = s.offset_from((*b).data) as usize;
        if possibly_expand_bam_data(b, new_ln + new_tag - old_ln) < 0 {
            return -1;
        }
        s = (*b).data.add(s_offset);
    }
    if new_tag == 0 {
        crate::htslib_mini_rs::c_compat::memmove(
            s.add(3 + new_ln).cast(),
            s.add(3 + old_ln).cast(),
            ((*b).l_data as usize - (s.add(3).offset_from((*b).data) as usize) - old_ln) as u64,
        );
    }
    (*b).l_data += new_tag as c_int + new_ln as c_int - old_ln as c_int;

    *s = *tag.cast::<u8>();
    *s.add(1) = *tag.cast::<u8>().add(1);
    *s.add(2) = b'Z';
    crate::htslib_mini_rs::c_compat::memmove(s.add(3).cast(), data.cast(), ln as u64);
    if need_nul {
        *s.add(3 + ln) = 0;
    }
    0
}

pub unsafe fn bam_aux_update_int(b: *mut bam1_t, tag: *const c_char, val: i64) -> c_int {
    if val < i32::MIN as i64 || val > u32::MAX as i64 {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
        return -1;
    }
    let (mut type_, mut sz): (u8, u32) = if val < i16::MIN as i64 {
        (b'i', 4)
    } else if val < i8::MIN as i64 {
        (b's', 2)
    } else if val < 0 {
        (b'c', 1)
    } else if val < u8::MAX as i64 {
        (b'C', 1)
    } else if val < u16::MAX as i64 {
        (b'S', 2)
    } else {
        (b'I', 4)
    };

    let mut old_sz = 0u32;
    let mut new = false;
    let mut s = bam_aux_get(b, tag);
    if !s.is_null() {
        old_sz = match *s {
            b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' => 4,
            _ => {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return -1;
            }
        };
    } else if *crate::htslib_mini_rs::c_compat::__errno_location()
        == crate::htslib_mini_rs::c_compat::ENOENT as c_int
    {
        s = (*b).data.add((*b).l_data as usize);
        new = true;
    } else {
        return -1;
    }

    if new || old_sz < sz {
        let s_offset = s.offset_from((*b).data) as usize;
        if possibly_expand_bam_data(b, (if new { 3 } else { 0 }) + sz as usize - old_sz as usize)
            < 0
        {
            return -1;
        }
        s = (*b).data.add(s_offset);
        if new {
            *s = *tag.cast::<u8>();
            *s.add(1) = *tag.cast::<u8>().add(1);
            s = s.add(2);
        } else {
            crate::htslib_mini_rs::c_compat::memmove(
                s.add(sz as usize).cast(),
                s.add(old_sz as usize).cast(),
                ((*b).l_data as usize - s_offset - old_sz as usize) as u64,
            );
        }
    } else {
        sz = old_sz;
        type_ = if val < 0 {
            *b"\0cs\0i".as_ptr().add(old_sz as usize)
        } else {
            *b"\0CS\0I".as_ptr().add(old_sz as usize)
        };
    }
    *s = type_;
    s = s.add(1);
    let le = val.to_le_bytes();
    crate::htslib_mini_rs::c_compat::memcpy(s.cast(), le.as_ptr().cast(), sz as u64);
    (*b).l_data += (if new { 3 } else { 0 }) + sz as c_int - old_sz as c_int;
    0
}

pub unsafe fn bam_aux_update_float(b: *mut bam1_t, tag: *const c_char, val: f32) -> c_int {
    let mut shrink = false;
    let mut new = false;
    let mut s = bam_aux_get(b, tag);
    if !s.is_null() {
        match *s {
            b'f' => {}
            b'd' => shrink = true,
            _ => {
                *crate::htslib_mini_rs::c_compat::__errno_location() =
                    crate::htslib_mini_rs::c_compat::EINVAL as c_int;
                return -1;
            }
        }
    } else if *crate::htslib_mini_rs::c_compat::__errno_location()
        == crate::htslib_mini_rs::c_compat::ENOENT as c_int
    {
        new = true;
    } else {
        return -1;
    }

    if new {
        if possibly_expand_bam_data(b, 7) < 0 {
            return -1;
        }
        s = (*b).data.add((*b).l_data as usize);
        *s = *tag.cast::<u8>();
        *s.add(1) = *tag.cast::<u8>().add(1);
        s = s.add(2);
    } else if shrink {
        crate::htslib_mini_rs::c_compat::memmove(
            s.add(5).cast(),
            s.add(9).cast(),
            ((*b).l_data as usize - s.add(9).offset_from((*b).data) as usize) as u64,
        );
        (*b).l_data -= 4;
    }
    *s = b'f';
    let le = val.to_le_bytes();
    crate::htslib_mini_rs::c_compat::memcpy(s.add(1).cast(), le.as_ptr().cast(), 4);
    if new {
        (*b).l_data += 7;
    }
    0
}

pub unsafe fn bam_aux_update_array(
    b: *mut bam1_t,
    tag: *const c_char,
    type_: u8,
    items: u32,
    data: *mut c_void,
) -> c_int {
    let mut old_sz = 0usize;
    let mut new = false;
    let mut s = bam_aux_get(b, tag);
    if !s.is_null() {
        if *s != b'B' {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EINVAL as c_int;
            return -1;
        }
        old_sz = aux_type2size(*s.add(1)) as usize;
        if !(1..=4).contains(&old_sz) {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::EINVAL as c_int;
            return -1;
        }
        old_sz *= u32::from_le_bytes([*s.add(2), *s.add(3), *s.add(4), *s.add(5)]) as usize;
    } else if *crate::htslib_mini_rs::c_compat::__errno_location()
        == crate::htslib_mini_rs::c_compat::ENOENT as c_int
    {
        s = (*b).data.add((*b).l_data as usize);
        new = true;
    } else {
        return -1;
    }

    let item_sz = aux_type2size(type_) as usize;
    if !(1..=4).contains(&item_sz) {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return -1;
    }
    if items as usize > c_int::MAX as usize / item_sz {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
        return -1;
    }
    let new_sz = item_sz * items as usize;

    if new || old_sz < new_sz {
        let s_offset = s.offset_from((*b).data) as usize;
        if possibly_expand_bam_data(b, (if new { 8 } else { 0 }) + new_sz - old_sz) < 0 {
            return -1;
        }
        s = (*b).data.add(s_offset);
    }
    if new {
        *s = *tag.cast::<u8>();
        *s.add(1) = *tag.cast::<u8>().add(1);
        s = s.add(2);
        *s = b'B';
        (*b).l_data += (8 + new_sz) as c_int;
    } else if old_sz != new_sz {
        crate::htslib_mini_rs::c_compat::memmove(
            s.add(6 + new_sz).cast(),
            s.add(6 + old_sz).cast(),
            ((*b).l_data as usize - s.add(6 + old_sz).offset_from((*b).data) as usize) as u64,
        );
        (*b).l_data += new_sz as c_int - old_sz as c_int;
    }

    *s.add(1) = type_;
    let len = items.to_le_bytes();
    crate::htslib_mini_rs::c_compat::memcpy(s.add(2).cast(), len.as_ptr().cast(), 4);
    if new_sz > 0 {
        crate::htslib_mini_rs::c_compat::memcpy(s.add(6).cast(), data, new_sz as u64);
    }
    0
}

pub unsafe fn bam_seqi(s: *const u8, i: usize) -> u8 {
    (*s.add(i >> 1) >> (((!i) & 1) << 2)) & 0x0f
}

pub unsafe fn bam_set_seqi(s: *mut u8, i: usize, b: u8) {
    let shift = ((!i) & 1) << 2;
    *s.add(i >> 1) = (*s.add(i >> 1) & (0xf0 >> shift)) | (b << shift);
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;
    use std::mem::{align_of, size_of};

    use super::*;

    #[test]
    fn public_bam_struct_layout_matches_htslib_abi_shape() {
        assert_eq!(size_of::<bam1_core_t>(), 48);
        assert_eq!(align_of::<bam1_core_t>(), 8);
        assert_eq!(size_of::<bam1_t>(), 80);
        assert_eq!(align_of::<bam1_t>(), 8);
        assert_eq!(size_of::<bam_pileup_cd>(), 8);
        assert_eq!(align_of::<bam_pileup_cd>(), 8);
        assert_eq!(size_of::<bam_pileup1_t>(), 40);
        assert_eq!(align_of::<bam_pileup1_t>(), 8);
        assert_eq!(size_of::<sam_hrec_sq_t>(), 24);
        assert_eq!(align_of::<sam_hrec_sq_t>(), 8);
        assert_eq!(size_of::<sam_hdr_t>(), 72);
        assert_eq!(align_of::<sam_hdr_t>(), 8);
        assert_eq!(size_of::<cstate_t>(), 24);
        assert_eq!(align_of::<cstate_t>(), 8);
        assert_eq!(size_of::<lbnode_t>(), 136);
        assert_eq!(align_of::<lbnode_t>(), 8);
        assert_eq!(size_of::<mempool_t>(), 24);
        assert_eq!(align_of::<mempool_t>(), 8);
        assert_eq!(size_of::<bam_plp_s>(), 128);
        assert_eq!(align_of::<bam_plp_s>(), 8);
        assert_eq!(size_of::<bam_mplp_s>(), 56);
        assert_eq!(align_of::<bam_mplp_s>(), 8);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, n_targets), 0);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, ignore_sam_err), 4);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, l_text), 8);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, target_len), 16);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, cigar_tab), 24);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, target_name), 32);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, text), 40);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, sdict), 48);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, hrecs), 56);
        assert_eq!(std::mem::offset_of!(sam_hdr_t, ref_count), 64);
        assert_eq!(std::mem::offset_of!(cstate_t, k), 0);
        assert_eq!(std::mem::offset_of!(cstate_t, y), 4);
        assert_eq!(std::mem::offset_of!(cstate_t, x), 8);
        assert_eq!(std::mem::offset_of!(cstate_t, end), 16);
        assert_eq!(std::mem::offset_of!(lbnode_t, b), 0);
        assert_eq!(std::mem::offset_of!(lbnode_t, beg), 80);
        assert_eq!(std::mem::offset_of!(lbnode_t, end), 88);
        assert_eq!(std::mem::offset_of!(lbnode_t, s), 96);
        assert_eq!(std::mem::offset_of!(lbnode_t, next), 120);
        assert_eq!(std::mem::offset_of!(lbnode_t, cd), 128);
        assert_eq!(std::mem::offset_of!(mempool_t, cnt), 0);
        assert_eq!(std::mem::offset_of!(mempool_t, n), 4);
        assert_eq!(std::mem::offset_of!(mempool_t, max), 8);
        assert_eq!(std::mem::offset_of!(mempool_t, buf), 16);
        assert_eq!(std::mem::offset_of!(bam_plp_s, mp), 0);
        assert_eq!(std::mem::offset_of!(bam_plp_s, head), 8);
        assert_eq!(std::mem::offset_of!(bam_plp_s, tail), 16);
        assert_eq!(std::mem::offset_of!(bam_plp_s, tid), 24);
        assert_eq!(std::mem::offset_of!(bam_plp_s, max_tid), 28);
        assert_eq!(std::mem::offset_of!(bam_plp_s, pos), 32);
        assert_eq!(std::mem::offset_of!(bam_plp_s, max_pos), 40);
        assert_eq!(std::mem::offset_of!(bam_plp_s, is_eof), 48);
        assert_eq!(std::mem::offset_of!(bam_plp_s, max_plp), 52);
        assert_eq!(std::mem::offset_of!(bam_plp_s, error), 56);
        assert_eq!(std::mem::offset_of!(bam_plp_s, maxcnt), 60);
        assert_eq!(std::mem::offset_of!(bam_plp_s, id), 64);
        assert_eq!(std::mem::offset_of!(bam_plp_s, plp), 72);
        assert_eq!(std::mem::offset_of!(bam_plp_s, b), 80);
        assert_eq!(std::mem::offset_of!(bam_plp_s, func), 88);
        assert_eq!(std::mem::offset_of!(bam_plp_s, data), 96);
        assert_eq!(std::mem::offset_of!(bam_plp_s, overlaps), 104);
        assert_eq!(std::mem::offset_of!(bam_plp_s, plp_construct), 112);
        assert_eq!(std::mem::offset_of!(bam_plp_s, plp_destruct), 120);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, n), 0);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, min_tid), 4);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, tid), 8);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, min_pos), 16);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, pos), 24);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, iter), 32);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, n_plp), 40);
        assert_eq!(std::mem::offset_of!(bam_mplp_s, plp), 48);
    }

    #[test]
    fn bam_data_accessors_match_htslib_macros() {
        let mut data = vec![0u8; 4 + 8 + 3 + 5 + 7];
        let cigar_offset = 4usize;
        let seq_offset = cigar_offset + 8;
        let qual_offset = seq_offset + 3;
        let aux_offset = qual_offset + 5;
        data[cigar_offset..cigar_offset + 4].copy_from_slice(&((10u32 << 4) | 0).to_ne_bytes());
        data[cigar_offset + 4..cigar_offset + 8].copy_from_slice(&((1u32 << 4) | 2).to_ne_bytes());
        data[seq_offset..seq_offset + 3].copy_from_slice(&[0x12, 0x48, 0xf0]);
        data[qual_offset..qual_offset + 5].copy_from_slice(&[30, 31, 32, 33, 34]);
        data[aux_offset..aux_offset + 7].copy_from_slice(b"NMi\x05\0\0\0");

        let mut b = bam1_t {
            core: bam1_core_t {
                pos: 100,
                tid: 0,
                bin: 0,
                qual: 60,
                l_extranul: 0,
                flag: 0,
                l_qname: 4,
                n_cigar: 2,
                l_qseq: 5,
                mtid: -1,
                mpos: -1,
                isize: 0,
            },
            id: 0,
            data: data.as_mut_ptr(),
            l_data: data.len() as c_int,
            m_data: data.len() as u32,
            mempolicy_and_reserved: 0,
        };

        unsafe {
            assert_eq!(bam_get_qname(&b), data.as_mut_ptr().cast::<c_char>());
            assert!(!bam_is_rev(&b));
            assert!(!bam_is_mrev(&b));
            assert_eq!(
                bam_get_cigar(&b).cast::<u8>(),
                data.as_ptr().add(cigar_offset)
            );
            assert_eq!(bam_get_seq(&b), data.as_ptr().add(seq_offset));
            assert_eq!(bam_get_qual(&b), data.as_ptr().add(qual_offset));
            assert_eq!(bam_get_aux(&b), data.as_ptr().add(aux_offset));
            assert_eq!(bam_get_l_aux(&b), 7);
            let nm = bam_aux_get(&b, b"NM".as_ptr().cast());
            assert_eq!(nm, data.as_mut_ptr().add(aux_offset + 2));
            assert_eq!(bam_aux_first(&b), nm);
            assert!(bam_aux_next(&b, nm).is_null());
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::ENOENT as c_int
            );
            assert_eq!(
                bam_aux_tag(bam_get_aux(&b).add(2)),
                data.as_ptr().add(aux_offset).cast::<c_char>()
            );
            assert_eq!(bam_aux_type(nm), b'i' as c_char);
            assert_eq!(bam_aux2i(nm), 5);
            assert_eq!(bam_aux2f(nm), 5.0);
            assert_eq!(bam_aux2A(nm), 0);
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::EINVAL as c_int
            );
            assert_eq!(*bam_get_cigar(&b), (10u32 << 4) | 0);
            assert_eq!(*bam_get_cigar(&b).add(1), (1u32 << 4) | 2);
            assert_eq!(bam_seqi(bam_get_seq(&b), 0), 1);
            assert_eq!(bam_seqi(bam_get_seq(&b), 1), 2);
            assert_eq!(bam_seqi(bam_get_seq(&b), 2), 4);
            assert_eq!(bam_seqi(bam_get_seq(&b), 3), 8);
            assert_eq!(bam_seqi(bam_get_seq(&b), 4), 15);

            b.core.flag = (BAM_FREVERSE | BAM_FMREVERSE) as u16;
            assert!(bam_is_rev(&b));
            assert!(bam_is_mrev(&b));

            let seq = bam_get_seq(&b) as *mut u8;
            bam_set_seqi(seq, 1, 4);
            bam_set_seqi(seq, 4, 2);
            assert_eq!(bam_seqi(seq, 0), 1);
            assert_eq!(bam_seqi(seq, 1), 4);
            assert_eq!(bam_seqi(seq, 4), 2);
        }
    }

    #[test]
    fn bam_record_allocation_copy_and_destroy_match_htslib_ownership_rules() {
        unsafe {
            let b = bam_init1();
            assert!(!b.is_null());
            assert_eq!((*b).l_data, 0);
            assert_eq!((*b).m_data, 0);
            assert!(bam_get_mempolicy(b) == 0);
            bam_destroy1(b);
        }

        let mut src_data = vec![1u8, 2, 3, 4, 5, 6];
        let src = bam1_t {
            core: bam1_core_t {
                pos: 42,
                tid: 7,
                bin: 0,
                qual: 60,
                l_extranul: 0,
                flag: BAM_FREVERSE as u16,
                l_qname: 0,
                n_cigar: 0,
                l_qseq: 0,
                mtid: -1,
                mpos: -1,
                isize: 0,
            },
            id: 99,
            data: src_data.as_mut_ptr(),
            l_data: src_data.len() as c_int,
            m_data: src_data.len() as u32,
            mempolicy_and_reserved: BAM_USER_OWNS_STRUCT | BAM_USER_OWNS_DATA,
        };

        unsafe {
            let dst = bam_dup1(&src);
            assert!(!dst.is_null());
            assert_ne!((*dst).data, src.data);
            assert_eq!((*dst).core.pos, 42);
            assert_eq!((*dst).core.tid, 7);
            assert_eq!((*dst).core.flag, BAM_FREVERSE as u16);
            assert_eq!((*dst).id, 99);
            assert_eq!((*dst).l_data, src_data.len() as c_int);
            assert_eq!(
                std::slice::from_raw_parts((*dst).data, src_data.len()),
                src_data.as_slice()
            );
            bam_destroy1(dst);
        }

        let mut external = vec![9u8, 8, 7];
        let mut owned_struct = bam1_t {
            core: bam1_core_t {
                pos: 0,
                tid: 0,
                bin: 0,
                qual: 0,
                l_extranul: 0,
                flag: 0,
                l_qname: 0,
                n_cigar: 0,
                l_qseq: 0,
                mtid: 0,
                mpos: 0,
                isize: 0,
            },
            id: 0,
            data: external.as_mut_ptr(),
            l_data: external.len() as c_int,
            m_data: external.len() as u32,
            mempolicy_and_reserved: BAM_USER_OWNS_STRUCT | BAM_USER_OWNS_DATA,
        };

        unsafe {
            assert_eq!(realloc_bam_data(&mut owned_struct, 12), 0);
            assert_ne!(owned_struct.data, external.as_mut_ptr());
            assert_eq!(bam_get_mempolicy(&mut owned_struct) & BAM_USER_OWNS_DATA, 0);
            assert_eq!(
                std::slice::from_raw_parts(owned_struct.data, external.len()),
                external.as_slice()
            );
            bam_destroy1(&mut owned_struct);
            assert!(owned_struct.data.is_null());
            assert_eq!(owned_struct.l_data, 0);
            assert_eq!(owned_struct.m_data, 0);
        }
    }

    #[test]
    fn bam_aux_mutation_helpers_append_update_and_remove_tags() {
        unsafe {
            let b = bam_init1();
            assert!(!b.is_null());

            let nm_val = 5i32.to_le_bytes();
            assert_eq!(
                bam_aux_append(
                    b,
                    b"NM".as_ptr().cast(),
                    b'i' as c_char,
                    nm_val.len() as c_int,
                    nm_val.as_ptr(),
                ),
                0
            );
            let nm = bam_aux_get(b, b"NM".as_ptr().cast());
            assert!(!nm.is_null());
            assert_eq!(bam_aux_type(nm), b'i' as c_char);
            assert_eq!(bam_aux2i(nm), 5);
            assert_eq!((*b).l_data, 7);

            assert_eq!(bam_aux_update_int(b, b"NM".as_ptr().cast(), -3), 0);
            let nm = bam_aux_get(b, b"NM".as_ptr().cast());
            assert!(!nm.is_null());
            assert_eq!(bam_aux_type(nm), b'i' as c_char);
            assert_eq!(bam_aux2i(nm), -3);

            assert_eq!(
                bam_aux_update_str(b, b"CB".as_ptr().cast(), 3, b"abc".as_ptr().cast()),
                0
            );
            let cb = bam_aux_get(b, b"CB".as_ptr().cast());
            assert!(!cb.is_null());
            assert_eq!(bam_aux_type(cb), b'Z' as c_char);
            assert_eq!(CStr::from_ptr(bam_aux2Z(cb)).to_bytes(), b"abc");

            assert_eq!(
                bam_aux_update_str(b, b"CB".as_ptr().cast(), -1, b"xy\0".as_ptr().cast()),
                0
            );
            let cb = bam_aux_get(b, b"CB".as_ptr().cast());
            assert!(!cb.is_null());
            assert_eq!(CStr::from_ptr(bam_aux2Z(cb)).to_bytes(), b"xy");

            assert_eq!(bam_aux_update_float(b, b"FZ".as_ptr().cast(), 1.5), 0);
            let fz = bam_aux_get(b, b"FZ".as_ptr().cast());
            assert!(!fz.is_null());
            assert_eq!(bam_aux_type(fz), b'f' as c_char);
            assert!((bam_aux2f(fz) - 1.5).abs() < 1e-6);

            let d2 = 2.5f64.to_le_bytes();
            assert_eq!(
                bam_aux_append(
                    b,
                    b"D2".as_ptr().cast(),
                    b'd' as c_char,
                    d2.len() as c_int,
                    d2.as_ptr(),
                ),
                0
            );
            assert_eq!(bam_aux_update_float(b, b"D2".as_ptr().cast(), 3.25), 0);
            let d2 = bam_aux_get(b, b"D2".as_ptr().cast());
            assert!(!d2.is_null());
            assert_eq!(bam_aux_type(d2), b'f' as c_char);
            assert!((bam_aux2f(d2) - 3.25).abs() < 1e-6);

            let arr = [10u16, 20u16];
            assert_eq!(
                bam_aux_update_array(
                    b,
                    b"XA".as_ptr().cast(),
                    b'S',
                    arr.len() as u32,
                    arr.as_ptr().cast_mut().cast::<c_void>(),
                ),
                0
            );
            let xa = bam_aux_get(b, b"XA".as_ptr().cast());
            assert!(!xa.is_null());
            assert_eq!(bam_aux_type(xa), b'B' as c_char);
            assert_eq!(bam_auxB_len(xa), 2);
            assert_eq!(bam_auxB2i(xa, 0), 10);
            assert_eq!(bam_auxB2i(xa, 1), 20);

            let shrunk = [7u8];
            assert_eq!(
                bam_aux_update_array(
                    b,
                    b"XA".as_ptr().cast(),
                    b'C',
                    shrunk.len() as u32,
                    shrunk.as_ptr().cast_mut().cast::<c_void>(),
                ),
                0
            );
            let xa = bam_aux_get(b, b"XA".as_ptr().cast());
            assert!(!xa.is_null());
            assert_eq!(bam_auxB_len(xa), 1);
            assert_eq!(bam_auxB2i(xa, 0), 7);

            let mut ks = kstring_t {
                l: 0,
                m: 0,
                s: std::ptr::null_mut(),
            };
            assert_eq!(
                bam_aux_get_str(b, b"NM".as_ptr().cast(), &mut ks as *mut kstring_t),
                1
            );
            assert_eq!(
                std::str::from_utf8(std::slice::from_raw_parts(ks.s.cast::<u8>(), ks.l)).unwrap(),
                "NM:i:-3"
            );
            ks.l = 0;
            assert_eq!(
                bam_aux_get_str(b, b"CB".as_ptr().cast(), &mut ks as *mut kstring_t),
                1
            );
            assert_eq!(
                std::str::from_utf8(std::slice::from_raw_parts(ks.s.cast::<u8>(), ks.l)).unwrap(),
                "CB:Z:xy"
            );
            ks.l = 0;
            assert_eq!(
                bam_aux_get_str(b, b"FZ".as_ptr().cast(), &mut ks as *mut kstring_t),
                1
            );
            assert_eq!(
                std::str::from_utf8(std::slice::from_raw_parts(ks.s.cast::<u8>(), ks.l)).unwrap(),
                "FZ:f:1.5"
            );
            ks.l = 0;
            assert_eq!(
                bam_aux_get_str(b, b"XA".as_ptr().cast(), &mut ks as *mut kstring_t),
                1
            );
            assert_eq!(
                std::str::from_utf8(std::slice::from_raw_parts(ks.s.cast::<u8>(), ks.l)).unwrap(),
                "XA:B:C,7"
            );
            ks.l = 0;
            assert_eq!(
                bam_aux_get_str(b, b"ZZ".as_ptr().cast(), &mut ks as *mut kstring_t),
                0
            );
            crate::htslib_mini_rs::c_compat::free(ks.s.cast());

            let cb = bam_aux_get(b, b"CB".as_ptr().cast());
            let next = bam_aux_remove(b, cb);
            assert!(!next.is_null());
            assert!(bam_aux_get(b, b"CB".as_ptr().cast()).is_null());
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::ENOENT as c_int
            );

            let xa = bam_aux_get(b, b"XA".as_ptr().cast());
            assert_eq!(bam_aux_del(b, xa), 0);
            assert!(bam_aux_get(b, b"XA".as_ptr().cast()).is_null());

            bam_destroy1(b);
        }
    }

    #[test]
    fn pileup_mempool_reuses_nodes_like_htslib_static_pool() {
        unsafe {
            assert_eq!(G_CSTATE_NULL.k, -1);
            assert_eq!(G_CSTATE_NULL.y, 0);
            assert_eq!(G_CSTATE_NULL.x, 0);
            assert_eq!(G_CSTATE_NULL.end, 0);

            let mp = mp_init();
            assert!(!mp.is_null());
            assert_eq!((*mp).cnt, 0);
            assert_eq!((*mp).n, 0);
            assert_eq!((*mp).max, 0);
            assert!((*mp).buf.is_null());

            let node = mp_alloc(mp);
            assert!(!node.is_null());
            assert_eq!((*mp).cnt, 1);
            assert_eq!((*node).b.l_data, 0);
            assert_eq!((*node).beg, 0);
            assert_eq!((*node).s.k, 0);
            (*node).next = node;
            (*node).b.data = crate::htslib_mini_rs::c_compat::malloc(4).cast();
            (*node).b.m_data = 4;

            mp_free(mp, node);
            assert_eq!((*mp).cnt, 0);
            assert_eq!((*mp).n, 1);
            assert_eq!((*mp).max, 256);
            assert!((*node).next.is_null());

            let reused = mp_alloc(mp);
            assert_eq!(reused, node);
            assert_eq!((*mp).cnt, 1);
            assert_eq!((*mp).n, 0);

            mp_free(mp, reused);
            mp_destroy(mp);
        }
    }

    unsafe extern "C" fn test_plp_auto_callback(_data: *mut c_void, _b: *mut bam1_t) -> c_int {
        -1
    }

    #[test]
    fn bam_plp_init_and_destroy_match_htslib_initial_state() {
        unsafe {
            let iter = bam_plp_init(None, std::ptr::null_mut());
            assert!(!iter.is_null());
            assert!(!(*iter).mp.is_null());
            assert_eq!((*iter).head, (*iter).tail);
            assert!(!(*iter).head.is_null());
            assert_eq!((*(*iter).mp).cnt, 1);
            assert_eq!((*iter).max_tid, -1);
            assert_eq!((*iter).max_pos, -1);
            assert_eq!((*iter).maxcnt, 8000);
            assert!((*iter).func.is_none());
            assert!((*iter).data.is_null());
            assert!((*iter).b.is_null());
            bam_plp_destroy(iter);

            let mut data = 7u8;
            let iter = bam_plp_init(
                Some(test_plp_auto_callback),
                (&mut data as *mut u8).cast::<c_void>(),
            );
            assert_eq!(
                (*iter).func.map(|f| f as usize),
                Some(test_plp_auto_callback as usize)
            );
            assert_eq!((*iter).data, (&mut data as *mut u8).cast::<c_void>());
            assert!(!(*iter).b.is_null());
            bam_plp_destroy(iter);
        }
    }

    #[test]
    fn bam_plp_push_next_and_auto_emit_simple_match_pileup() {
        let mut data = vec![0u8; 4 + 4 + 2 + 3];
        data[0] = b'r';
        data[4..8].copy_from_slice(&((3u32 << BAM_CIGAR_SHIFT) | BAM_CMATCH as u32).to_ne_bytes());
        data[8] = 0x12;
        data[9] = 0x40;
        data[10..13].copy_from_slice(&[30, 31, 32]);
        let record = bam1_t {
            core: bam1_core_t {
                pos: 10,
                tid: 0,
                bin: 0,
                qual: 60,
                l_extranul: 0,
                flag: 0,
                l_qname: 4,
                n_cigar: 1,
                l_qseq: 3,
                mtid: -1,
                mpos: -1,
                isize: 0,
            },
            id: 0,
            data: data.as_mut_ptr(),
            l_data: data.len() as c_int,
            m_data: data.len() as u32,
            mempolicy_and_reserved: BAM_USER_OWNS_STRUCT | BAM_USER_OWNS_DATA,
        };

        unsafe {
            let iter = bam_plp_init(None, std::ptr::null_mut());
            assert_eq!(bam_plp_push(iter, &record), 0);
            assert_eq!(bam_plp_push(iter, std::ptr::null()), 0);

            let mut tid = -1;
            let mut pos = -1;
            let mut n_plp = -1;
            let plp = bam_plp64_next(iter, &mut tid, &mut pos, &mut n_plp);
            assert!(!plp.is_null());
            assert_eq!(tid, 0);
            assert_eq!(pos, 10);
            assert_eq!(n_plp, 1);
            assert_eq!((*plp).qpos, 0);
            assert_eq!(bam_pileup1_is_head(plp), 1);
            assert_eq!(bam_pileup1_is_tail(plp), 0);
            assert_eq!(bam_pileup1_is_del(plp), 0);

            let plp = bam_plp64_next(iter, &mut tid, &mut pos, &mut n_plp);
            assert!(!plp.is_null());
            assert_eq!(pos, 11);
            assert_eq!((*plp).qpos, 1);
            assert_eq!(bam_pileup1_is_head(plp), 0);
            assert_eq!(bam_pileup1_is_tail(plp), 0);

            let plp = bam_plp64_next(iter, &mut tid, &mut pos, &mut n_plp);
            assert!(!plp.is_null());
            assert_eq!(pos, 12);
            assert_eq!((*plp).qpos, 2);
            assert_eq!(bam_pileup1_is_tail(plp), 1);

            assert!(bam_plp64_next(iter, &mut tid, &mut pos, &mut n_plp).is_null());
            assert_eq!(n_plp, 0);
            bam_plp_destroy(iter);
        }
    }

    #[test]
    fn bam_plp_overlap_quality_adjusts_mate_pair_bases() {
        let mut left_data = vec![0u8; 8 + 4 + 2 + 4];
        let mut right_data = vec![0u8; 8 + 4 + 2 + 4];
        left_data[..5].copy_from_slice(b"read\0");
        right_data[..5].copy_from_slice(b"read\0");
        left_data[8..12].copy_from_slice(&((4u32 << 4) | BAM_CMATCH as u32).to_ne_bytes());
        right_data[8..12].copy_from_slice(&((4u32 << 4) | BAM_CMATCH as u32).to_ne_bytes());
        left_data[12..14].copy_from_slice(&[0x11, 0x11]);
        right_data[12..14].copy_from_slice(&[0x11, 0x11]);
        left_data[14..18].copy_from_slice(&[30, 30, 30, 30]);
        right_data[14..18].copy_from_slice(&[30, 30, 30, 30]);

        let core = bam1_core_t {
            pos: 0,
            tid: 0,
            bin: 0,
            qual: 60,
            l_extranul: 3,
            flag: (BAM_FPAIRED | BAM_FPROPER_PAIR) as u16,
            l_qname: 8,
            n_cigar: 1,
            l_qseq: 4,
            mtid: 0,
            mpos: 0,
            isize: 4,
        };
        let left = bam1_t {
            core,
            id: 0,
            data: left_data.as_mut_ptr(),
            l_data: left_data.len() as c_int,
            m_data: left_data.len() as u32,
            mempolicy_and_reserved: BAM_USER_OWNS_STRUCT | BAM_USER_OWNS_DATA,
        };
        let right = bam1_t {
            core,
            id: 0,
            data: right_data.as_mut_ptr(),
            l_data: right_data.len() as c_int,
            m_data: right_data.len() as u32,
            mempolicy_and_reserved: BAM_USER_OWNS_STRUCT | BAM_USER_OWNS_DATA,
        };

        unsafe {
            let iter = bam_plp_init(None, std::ptr::null_mut());
            assert_eq!(bam_plp_init_overlaps(iter), 0);
            assert_eq!(bam_plp_push(iter, &left), 0);
            assert_eq!(bam_plp_push(iter, &right), 0);

            let left_node = (*iter).head;
            let right_node = (*left_node).next;
            assert!(!left_node.is_null());
            assert!(!right_node.is_null());
            let left_qual = bam_get_qual(&(*left_node).b);
            let right_qual = bam_get_qual(&(*right_node).b);
            for i in 0..4 {
                let lq = *left_qual.add(i);
                let rq = *right_qual.add(i);
                assert_eq!(lq as u16 + rq as u16, 60);
                assert!(lq == 0 || rq == 0);
            }

            bam_plp_destroy(iter);
        }
    }

    #[test]
    fn bam_endpos_and_cigar_rlen_match_htslib_rules() {
        let mut data = vec![0u8; 4 + 16];
        data[4..8].copy_from_slice(&((5u32 << 4) | BAM_CSOFT_CLIP as u32).to_ne_bytes());
        data[8..12].copy_from_slice(&((10u32 << 4) | BAM_CMATCH as u32).to_ne_bytes());
        data[12..16].copy_from_slice(&((2u32 << 4) | BAM_CDEL as u32).to_ne_bytes());
        data[16..20].copy_from_slice(&((3u32 << 4) | BAM_CINS as u32).to_ne_bytes());

        let mut b = bam1_t {
            core: bam1_core_t {
                pos: 100,
                tid: 0,
                bin: 0,
                qual: 60,
                l_extranul: 0,
                flag: 0,
                l_qname: 4,
                n_cigar: 4,
                l_qseq: 18,
                mtid: -1,
                mpos: -1,
                isize: 0,
            },
            id: 0,
            data: data.as_mut_ptr(),
            l_data: data.len() as c_int,
            m_data: data.len() as u32,
            mempolicy_and_reserved: 0,
        };

        unsafe {
            assert_eq!(bam_cigar_op((10u32 << 4) | BAM_CMATCH as u32), BAM_CMATCH);
            assert_eq!(bam_cigar_oplen((10u32 << 4) | BAM_CMATCH as u32), 10);
            assert_eq!(bam_cigar_type(BAM_CMATCH) & 2, 2);
            assert_eq!(bam_cigar_type(BAM_CDEL) & 2, 2);
            assert_eq!(bam_cigar_type(BAM_CINS) & 2, 0);
            assert_eq!(bam_cigar2rlen(4, bam_get_cigar(&b)), 12);
            assert_eq!(bam_endpos(&b), 112);
            b.core.flag = BAM_FUNMAP as u16;
            assert_eq!(bam_endpos(&b), 101);
            b.core.flag = 0;
            b.core.n_cigar = 0;
            assert_eq!(bam_endpos(&b), 101);
        }
    }

    #[test]
    fn pileup_bitfield_accessors_match_c_bit_order_on_little_endian_targets() {
        let p = bam_pileup1_t {
            b: std::ptr::null_mut(),
            qpos: 0,
            indel: 0,
            level: 0,
            bitfields: 0b10101,
            cd: bam_pileup_cd { i: 0 },
            cigar_ind: 0,
        };

        unsafe {
            assert_eq!(bam_pileup1_is_del(&p), 1);
            assert_eq!(bam_pileup1_is_head(&p), 0);
            assert_eq!(bam_pileup1_is_tail(&p), 1);
            assert_eq!(bam_pileup1_is_refskip(&p), 0);
            assert_eq!(bam_pileup1_aux(&p), 0);
        }
    }

    #[test]
    fn sam_itr_next_inline_rejects_non_bgzf_non_cram_and_null_iter_like_htslib() {
        let mut fp = crate::htslib_mini_rs::hts::htsFile {
            bitfields: 0,
            padding_0: 0,
            lineno: 0,
            line: crate::htslib_mini_rs::hts::kstring_t {
                l: 0,
                m: 0,
                s: std::ptr::null_mut(),
            },
            fn_: std::ptr::null_mut(),
            fn_aux: std::ptr::null_mut(),
            fp: crate::htslib_mini_rs::hts::htsFilePtr {
                bgzf: std::ptr::null_mut(),
            },
            state: std::ptr::null_mut(),
            format: crate::htslib_mini_rs::hts::htsFormat {
                category: 0,
                format: 0,
                version: crate::htslib_mini_rs::hts::htsFormatVersion { major: 0, minor: 0 },
                compression: 0,
                compression_level: 0,
                specific: std::ptr::null_mut(),
            },
            idx: std::ptr::null_mut(),
            fnidx: std::ptr::null(),
            bam_header: std::ptr::null_mut(),
            filter: std::ptr::null_mut(),
        };
        let mut record = bam1_t {
            core: bam1_core_t {
                pos: 0,
                tid: 0,
                bin: 0,
                qual: 0,
                l_extranul: 0,
                flag: 0,
                l_qname: 0,
                n_cigar: 0,
                l_qseq: 0,
                mtid: 0,
                mpos: 0,
                isize: 0,
            },
            id: 0,
            data: std::ptr::null_mut(),
            l_data: 0,
            m_data: 0,
            mempolicy_and_reserved: 0,
        };

        unsafe {
            assert_eq!(sam_itr_next(&mut fp, std::ptr::null_mut(), &mut record), -2);
            fp.bitfields = 1 << 4;
            assert_eq!(sam_itr_next(&mut fp, std::ptr::null_mut(), &mut record), -2);
        }
    }

    #[test]
    fn sam_hdr_tid_accessors_match_htslib_field_order() {
        let chr1 = b"chr1\0";
        let chr2 = b"chr2\0";
        let mut target_lens = [100u32, 200u32];
        let mut target_names = [chr1.as_ptr() as *mut c_char, chr2.as_ptr() as *mut c_char];
        let mut hdr = sam_hdr_t {
            n_targets: 2,
            ignore_sam_err: 0,
            l_text: 0,
            target_len: target_lens.as_mut_ptr(),
            cigar_tab: std::ptr::null(),
            target_name: target_names.as_mut_ptr(),
            text: std::ptr::null_mut(),
            sdict: std::ptr::null_mut(),
            hrecs: std::ptr::null_mut(),
            ref_count: 1,
        };

        unsafe {
            assert_eq!(sam_hdr_name2tid(&mut hdr, chr1.as_ptr().cast()), 0);
            assert_eq!(bam_name2id(&mut hdr, chr1.as_ptr().cast()), 0);
            assert_eq!(sam_hdr_name2tid(&mut hdr, chr2.as_ptr().cast()), 1);
            assert_eq!(sam_hdr_tid2name(&hdr, -1), std::ptr::null());
            assert_eq!(sam_hdr_tid2name(&hdr, 0), chr1.as_ptr().cast());
            assert_eq!(sam_hdr_tid2name(&hdr, 1), chr2.as_ptr().cast());
            assert_eq!(sam_hdr_tid2name(&hdr, 2), std::ptr::null());
            assert_eq!(sam_hdr_tid2len(&hdr, -1), 0);
            assert_eq!(sam_hdr_tid2len(&hdr, 0), 100);
            assert_eq!(sam_hdr_tid2len(&hdr, 1), 200);
            assert_eq!(sam_hdr_tid2len(&hdr, 2), 0);
            assert_eq!(sam_hdr_name2tid(&mut hdr, b"missing\0".as_ptr().cast()), -1);
        }

        let alt = b"alt\0";
        let mut ref_hash_keys = [alt.as_ptr() as *mut c_char];
        let mut ref_hash_vals = [0 as c_int];
        let mut ref_hash_flags = [0u32];
        let mut ref_hash = khash_m_s2i_t {
            n_buckets: 1,
            size: 1,
            n_occupied: 1,
            upper_bound: 1,
            flags: ref_hash_flags.as_mut_ptr(),
            keys: ref_hash_keys.as_mut_ptr(),
            vals: ref_hash_vals.as_mut_ptr(),
        };
        let mut refs = [sam_hrec_sq_t {
            name: alt.as_ptr().cast(),
            len: 999,
            ty: std::ptr::null_mut(),
        }];
        let mut hrecs = sam_hrecs_t {
            h: std::ptr::null_mut(),
            first_line: std::ptr::null_mut(),
            str_pool: std::ptr::null_mut(),
            type_pool: std::ptr::null_mut(),
            tag_pool: std::ptr::null_mut(),
            nref: 1,
            ref_sz: 1,
            ref_: refs.as_mut_ptr(),
            ref_hash: (&mut ref_hash as *mut khash_m_s2i_t).cast(),
            nrg: 0,
            rg_sz: 0,
            rg: std::ptr::null_mut(),
            rg_hash: std::ptr::null_mut(),
            npg: 0,
            pg_sz: 0,
            npg_end: 0,
            npg_end_alloc: 0,
            pg: std::ptr::null_mut(),
            pg_hash: std::ptr::null_mut(),
            pg_end: std::ptr::null_mut(),
            ID_buf: std::ptr::null_mut(),
            ID_buf_sz: 0,
            ID_cnt: 0,
            dirty: 0,
            refs_changed: 0,
            pgs_changed: 0,
            type_count: 0,
            type_order: std::ptr::null_mut(),
        };
        hdr.hrecs = &mut hrecs;

        unsafe {
            assert_eq!(sam_hdr_name2tid(&mut hdr, alt.as_ptr().cast()), 0);
            assert_eq!(sam_hdr_tid2name(&hdr, 0), alt.as_ptr().cast());
            assert_eq!(sam_hdr_tid2len(&hdr, 0), 999);
            assert_eq!(sam_hdr_tid2name(&hdr, 1), chr2.as_ptr().cast());
            assert_eq!(sam_hdr_tid2len(&hdr, 1), 200);
        }

        hdr.hrecs = std::ptr::null_mut();
        let mut long_target_lens = [u32::MAX, 200u32];
        hdr.target_len = long_target_lens.as_mut_ptr();
        let long_len = (u32::MAX as i64) + 10;
        let mut sdict_keys = [chr1.as_ptr() as *mut c_char];
        let mut sdict_vals = [long_len];
        let mut sdict_flags = [0u32];
        let mut sdict = khash_s2i_t {
            n_buckets: 1,
            size: 1,
            n_occupied: 1,
            upper_bound: 1,
            flags: sdict_flags.as_mut_ptr(),
            keys: sdict_keys.as_mut_ptr(),
            vals: sdict_vals.as_mut_ptr(),
        };
        hdr.sdict = (&mut sdict as *mut khash_s2i_t).cast();

        unsafe {
            assert_eq!(sam_hdr_tid2len(&hdr, 0), long_len as hts_pos_t);
        }
    }

    #[test]
    fn sam_hdr_destroy_refcount_prefix_matches_htslib_without_freeing() {
        let mut hdr = sam_hdr_t {
            n_targets: 0,
            ignore_sam_err: 0,
            l_text: 0,
            target_len: std::ptr::null_mut(),
            cigar_tab: std::ptr::null(),
            target_name: std::ptr::null_mut(),
            text: std::ptr::null_mut(),
            sdict: std::ptr::null_mut(),
            hrecs: std::ptr::null_mut(),
            ref_count: 2,
        };

        unsafe {
            sam_hdr_destroy(std::ptr::null_mut());
            sam_hdr_destroy(&mut hdr);
            assert_eq!(hdr.ref_count, 1);
            sam_hdr_destroy(&mut hdr);
            assert_eq!(hdr.ref_count, 0);
        }
    }

    #[test]
    fn sam_hdr_destroy_frees_simple_c_allocated_header() {
        unsafe {
            let hdr =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<sam_hdr_t>() as u64)
                    .cast::<sam_hdr_t>();
            assert!(!hdr.is_null());
            (*hdr).n_targets = 1;
            (*hdr).target_name = crate::htslib_mini_rs::c_compat::calloc(
                1,
                std::mem::size_of::<*mut c_char>() as u64,
            )
            .cast();
            (*hdr).target_len =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<u32>() as u64)
                    .cast();
            (*hdr).text = crate::htslib_mini_rs::c_compat::malloc(5).cast();
            let name = crate::htslib_mini_rs::c_compat::malloc(5).cast::<c_char>();
            assert!(!(*hdr).target_name.is_null());
            assert!(!(*hdr).target_len.is_null());
            assert!(!(*hdr).text.is_null());
            assert!(!name.is_null());
            std::ptr::copy_nonoverlapping(b"chr1\0".as_ptr().cast::<c_char>(), name, 5);
            std::ptr::copy_nonoverlapping(b"@HD\n\0".as_ptr().cast::<c_char>(), (*hdr).text, 5);
            *(*hdr).target_name = name;
            *(*hdr).target_len = 100;

            sam_hdr_destroy(hdr);
        }
    }

    #[test]
    fn sam_hdr_destroy_frees_c_allocated_long_ref_hash() {
        unsafe {
            let hdr =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<sam_hdr_t>() as u64)
                    .cast::<sam_hdr_t>();
            assert!(!hdr.is_null());
            (*hdr).n_targets = 1;
            (*hdr).target_name = crate::htslib_mini_rs::c_compat::calloc(
                1,
                std::mem::size_of::<*mut c_char>() as u64,
            )
            .cast();
            (*hdr).target_len =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<u32>() as u64)
                    .cast();
            let name = crate::htslib_mini_rs::c_compat::malloc(5).cast::<c_char>();
            assert!(!name.is_null());
            std::ptr::copy_nonoverlapping(b"chr1\0".as_ptr().cast::<c_char>(), name, 5);
            *(*hdr).target_name = name;
            *(*hdr).target_len = u32::MAX;

            let sdict = crate::htslib_mini_rs::c_compat::calloc(
                1,
                std::mem::size_of::<khash_s2i_t>() as u64,
            )
            .cast::<khash_s2i_t>();
            assert!(!sdict.is_null());
            (*sdict).n_buckets = 1;
            (*sdict).size = 1;
            (*sdict).n_occupied = 1;
            (*sdict).upper_bound = 1;
            (*sdict).flags =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<u32>() as u64)
                    .cast();
            (*sdict).keys = crate::htslib_mini_rs::c_compat::calloc(
                1,
                std::mem::size_of::<*mut c_char>() as u64,
            )
            .cast();
            (*sdict).vals =
                crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<i64>() as u64)
                    .cast();
            assert!(!(*sdict).flags.is_null());
            assert!(!(*sdict).keys.is_null());
            assert!(!(*sdict).vals.is_null());
            *(*sdict).keys = name;
            *(*sdict).vals = (u32::MAX as i64) + 123;
            (*hdr).sdict = sdict.cast();

            sam_hdr_destroy(hdr);
        }
    }

    #[test]
    fn sam_hdr_init_matches_htslib_initial_state() {
        unsafe {
            let hdr = sam_hdr_init();
            assert!(!hdr.is_null());
            assert_eq!((*hdr).n_targets, 0);
            assert_eq!((*hdr).ignore_sam_err, 0);
            assert_eq!((*hdr).l_text, 0);
            assert!((*hdr).target_len.is_null());
            assert_eq!((*hdr).cigar_tab, BAM_CIGAR_TABLE.as_ptr());
            assert!((*hdr).target_name.is_null());
            assert!((*hdr).text.is_null());
            assert!((*hdr).sdict.is_null());
            assert!((*hdr).hrecs.is_null());
            assert_eq!((*hdr).ref_count, 0);
            sam_hdr_destroy(hdr);
        }
    }

    #[test]
    fn sam_hdr_read_translated_simple_format_branches_match_htslib() {
        let mut fp = crate::htslib_mini_rs::hts::htsFile {
            bitfields: 0,
            padding_0: 0,
            lineno: 0,
            line: crate::htslib_mini_rs::hts::kstring_t {
                l: 0,
                m: 0,
                s: std::ptr::null_mut(),
            },
            fn_: std::ptr::null_mut(),
            fn_aux: std::ptr::null_mut(),
            fp: crate::htslib_mini_rs::hts::htsFilePtr {
                bgzf: std::ptr::null_mut(),
            },
            state: std::ptr::null_mut(),
            format: crate::htslib_mini_rs::hts::htsFormat {
                category: 0,
                format: HTS_FORMAT_FASTA_FORMAT,
                version: crate::htslib_mini_rs::hts::htsFormatVersion { major: 0, minor: 0 },
                compression: 0,
                compression_level: 0,
                specific: std::ptr::null_mut(),
            },
            idx: std::ptr::null_mut(),
            fnidx: std::ptr::null(),
            bam_header: std::ptr::null_mut(),
            filter: std::ptr::null_mut(),
        };

        unsafe {
            assert!(sam_hdr_read(std::ptr::null_mut()).is_null());
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::EINVAL as c_int
            );

            let hdr = sam_hdr_read(&mut fp);
            assert!(!hdr.is_null());
            assert_eq!((*hdr).n_targets, 0);
            sam_hdr_destroy(hdr);

            fp.format.format = HTS_FORMAT_EMPTY_FORMAT;
            assert!(sam_hdr_read(&mut fp).is_null());
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::EPIPE as c_int
            );

            let mut record = bam1_t {
                core: bam1_core_t {
                    pos: 0,
                    tid: 0,
                    bin: 0,
                    qual: 0,
                    l_extranul: 0,
                    flag: 0,
                    l_qname: 0,
                    n_cigar: 0,
                    l_qseq: 0,
                    mtid: 0,
                    mpos: 0,
                    isize: 0,
                },
                id: 0,
                data: std::ptr::null_mut(),
                l_data: 0,
                m_data: 0,
                mempolicy_and_reserved: 0,
            };
            assert_eq!(sam_read1(&mut fp, std::ptr::null_mut(), &mut record), -3);
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::EPIPE as c_int
            );

            fp.format.format = crate::htslib_mini_rs::hts::HTS_FORMAT_BINARY_FORMAT;
            assert_eq!(sam_read1(&mut fp, std::ptr::null_mut(), &mut record), -3);
            assert_eq!(
                *crate::htslib_mini_rs::c_compat::__errno_location(),
                crate::htslib_mini_rs::c_compat::ENOEXEC as c_int
            );
        }
    }

    #[test]
    fn sam_hdr_read_sam_branch_reads_header_without_consuming_first_record() {
        let path = std::env::temp_dir().join(format!(
            "htslib-mini-rs-sam-header-{}-{}.sam",
            std::process::id(),
            line!()
        ));
        std::fs::write(
            &path,
            b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20\nr1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\tFFFF\n",
        )
        .unwrap();

        let path_c = CString::new(path.to_str().unwrap()).unwrap();
        unsafe {
            let fp = crate::htslib_mini_rs::hts::hts_open(path_c.as_ptr(), b"r\0".as_ptr().cast());
            assert!(!fp.is_null());
            let hdr = sam_hdr_read(fp);
            assert!(!hdr.is_null());
            assert_eq!(sam_hdr_name2tid(hdr, b"chr1\0".as_ptr().cast()), 0);
            assert_eq!(sam_hdr_tid2len(hdr, 0), 20);

            let b = bam_init1();
            assert!(!b.is_null());
            let ret = sam_read1(fp, hdr, b);
            assert!(ret >= 0);
            assert_eq!((*b).core.tid, 0);
            assert_eq!((*b).core.pos, 2);
            assert_eq!((*b).core.l_qseq, 4);
            bam_destroy1(b);

            sam_hdr_destroy(hdr);
            assert_eq!(crate::htslib_mini_rs::hts::hts_close(fp), 0);
        }
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn bam_read1_matches_htslib_on_generated_bam_record() {
        use std::process::Command;

        let dir = std::env::temp_dir().join(format!(
            "htslib-mini-rs-bam-read1-{}-{}",
            std::process::id(),
            line!()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let sam_path = dir.join("input.sam");
        let bam_path = dir.join("input.bam");
        std::fs::write(
            &sam_path,
            b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:50\nr1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tACGT\tFFFF\tCB:Z:cell1\tUB:Z:umi1\n",
        )
        .unwrap();

        let Ok(status) = Command::new("samtools")
            .arg("view")
            .arg("-b")
            .arg("-o")
            .arg(&bam_path)
            .arg(&sam_path)
            .status()
        else {
            let _ = std::fs::remove_dir_all(&dir);
            return;
        };
        if !status.success() {
            let _ = std::fs::remove_dir_all(&dir);
            return;
        }
        let Ok(status) = Command::new("samtools")
            .arg("index")
            .arg(&bam_path)
            .status()
        else {
            let _ = std::fs::remove_dir_all(&dir);
            return;
        };
        if !status.success() {
            let _ = std::fs::remove_dir_all(&dir);
            return;
        }

        let bam_c = CString::new(bam_path.to_str().unwrap()).unwrap();
        unsafe {
            let fp_rust =
                crate::htslib_mini_rs::hts::hts_open(bam_c.as_ptr(), b"r\0".as_ptr().cast());
            let fp_c = hts_sys::hts_open(bam_c.as_ptr(), b"r\0".as_ptr().cast());
            assert!(!fp_rust.is_null());
            assert!(!fp_c.is_null());
            let hdr_rust = sam_hdr_read(fp_rust);
            let hdr_c = hts_sys::sam_hdr_read(fp_c);
            assert!(!hdr_rust.is_null());
            assert!(!hdr_c.is_null());

            let b_rust = bam_init1();
            let b_c = bam_init1();
            let ret_rust = bam_read1((*fp_rust).fp.bgzf, b_rust);
            let ret_c = hts_sys::bam_read1((*fp_c).fp.bgzf, b_c.cast());
            assert_eq!(ret_rust, ret_c);
            assert!(ret_rust > 0);
            assert_eq!((*b_rust).core.tid, (*b_c).core.tid);
            assert_eq!((*b_rust).core.pos, (*b_c).core.pos);
            assert_eq!((*b_rust).core.bin, (*b_c).core.bin);
            assert_eq!((*b_rust).core.qual, (*b_c).core.qual);
            assert_eq!((*b_rust).core.flag, (*b_c).core.flag);
            assert_eq!((*b_rust).core.n_cigar, (*b_c).core.n_cigar);
            assert_eq!((*b_rust).core.l_qseq, (*b_c).core.l_qseq);
            assert_eq!((*b_rust).l_data, (*b_c).l_data);
            assert_eq!(
                std::slice::from_raw_parts((*b_rust).data, (*b_rust).l_data as usize),
                std::slice::from_raw_parts((*b_c).data, (*b_c).l_data as usize)
            );
            assert_eq!(bam_read1((*fp_rust).fp.bgzf, b_rust), -1);
            assert_eq!(hts_sys::bam_read1((*fp_c).fp.bgzf, b_c.cast()), -1);

            bam_destroy1(b_rust);
            bam_destroy1(b_c);
            sam_hdr_destroy(hdr_rust);
            hts_sys::sam_hdr_destroy(hdr_c);
            assert_eq!(crate::htslib_mini_rs::hts::hts_close(fp_rust), 0);
            assert_eq!(hts_sys::hts_close(fp_c), 0);

            let fp_query =
                crate::htslib_mini_rs::hts::hts_open(bam_c.as_ptr(), b"r\0".as_ptr().cast());
            assert!(!fp_query.is_null());
            let hdr_query = sam_hdr_read(fp_query);
            assert!(!hdr_query.is_null());
            let idx = sam_index_load(fp_query, bam_c.as_ptr());
            assert!(!idx.is_null());
            let itr = sam_itr_queryi(idx, 0, 0, 50);
            assert!(!itr.is_null());
            let b_query = bam_init1();
            assert!(sam_itr_next(fp_query, itr, b_query) >= 0);
            assert_eq!((*b_query).core.tid, 0);
            assert_eq!((*b_query).core.pos, 2);
            assert_eq!(sam_itr_next(fp_query, itr, b_query), -1);
            bam_destroy1(b_query);
            crate::htslib_mini_rs::hts::hts_itr_destroy(itr);
            crate::htslib_mini_rs::hts::hts_idx_destroy(idx);
            sam_hdr_destroy(hdr_query);
            assert_eq!(crate::htslib_mini_rs::hts::hts_close(fp_query), 0);

            let bai_path = bam_path.with_extension("bam.bai");
            let bai_c = CString::new(bai_path.to_str().unwrap()).unwrap();
            let idx2 = crate::htslib_mini_rs::hts::hts_idx_load2(bam_c.as_ptr(), bai_c.as_ptr());
            assert!(!idx2.is_null());
            crate::htslib_mini_rs::hts::hts_idx_destroy(idx2);
        }

        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn sam_hdr_parse_uses_rust_init_and_simple_add_lines() {
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:123\n@SQ\tSN:chr2\tLN:456\n";
        let chr1 = b"chr1\0";
        let chr2 = b"chr2\0";
        unsafe {
            let hdr = sam_hdr_parse(text.len(), text.as_ptr().cast());
            assert!(!hdr.is_null());
            assert_eq!(sam_hdr_length(hdr), text.len());
            assert_eq!(
                std::slice::from_raw_parts(sam_hdr_str(hdr).cast::<u8>(), sam_hdr_length(hdr)),
                text
            );
            assert_eq!(sam_hdr_name2tid(hdr, chr1.as_ptr().cast()), 0);
            assert_eq!(sam_hdr_name2tid(hdr, chr2.as_ptr().cast()), 1);
            assert_eq!(sam_hdr_tid2len(hdr, 0), 123);
            assert_eq!(sam_hdr_tid2len(hdr, 1), 456);
            assert_eq!(
                CStr::from_ptr(sam_hdr_tid2name(hdr, 0)),
                CStr::from_bytes_with_nul(chr1).unwrap()
            );
            sam_hdr_destroy(hdr);
        }
    }

    #[test]
    fn sam_hdr_name2tid_fills_simple_target_arrays_from_text() {
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chrA\tLN:11\n";
        let chr = b"chrA\0";
        unsafe {
            let hdr = sam_hdr_init();
            assert!(!hdr.is_null());
            (*hdr).text = crate::htslib_mini_rs::c_compat::malloc(text.len() as u64 + 1).cast();
            assert!(!(*hdr).text.is_null());
            crate::htslib_mini_rs::c_compat::memcpy(
                (*hdr).text.cast(),
                text.as_ptr().cast(),
                text.len() as u64,
            );
            *(*hdr).text.add(text.len()) = 0;
            (*hdr).l_text = text.len();

            assert_eq!((*hdr).n_targets, 0);
            assert_eq!(sam_hdr_name2tid(hdr, chr.as_ptr().cast()), 0);
            assert_eq!((*hdr).n_targets, 1);
            assert_eq!(sam_hdr_tid2len(hdr, 0), 11);
            assert_eq!(sam_hdr_name2tid(hdr, b"missing\0".as_ptr().cast()), -1);
            sam_hdr_destroy(hdr);
        }
    }

    #[test]
    fn sam_hdr_nref_matches_htslib_target_count_selection() {
        let mut hdr = sam_hdr_t {
            n_targets: 2,
            ignore_sam_err: 0,
            l_text: 0,
            target_len: std::ptr::null_mut(),
            cigar_tab: std::ptr::null(),
            target_name: std::ptr::null_mut(),
            text: std::ptr::null_mut(),
            sdict: std::ptr::null_mut(),
            hrecs: std::ptr::null_mut(),
            ref_count: 0,
        };
        let mut hrecs = sam_hrecs_t {
            h: std::ptr::null_mut(),
            first_line: std::ptr::null_mut(),
            str_pool: std::ptr::null_mut(),
            type_pool: std::ptr::null_mut(),
            tag_pool: std::ptr::null_mut(),
            nref: 3,
            ref_sz: 0,
            ref_: std::ptr::null_mut(),
            ref_hash: std::ptr::null_mut(),
            nrg: 0,
            rg_sz: 0,
            rg: std::ptr::null_mut(),
            rg_hash: std::ptr::null_mut(),
            npg: 0,
            pg_sz: 0,
            npg_end: 0,
            npg_end_alloc: 0,
            pg: std::ptr::null_mut(),
            pg_hash: std::ptr::null_mut(),
            pg_end: std::ptr::null_mut(),
            ID_buf: std::ptr::null_mut(),
            ID_buf_sz: 0,
            ID_cnt: 0,
            dirty: 0,
            refs_changed: 0,
            pgs_changed: 0,
            type_count: 0,
            type_order: std::ptr::null_mut(),
        };

        unsafe {
            assert_eq!(sam_hdr_nref(std::ptr::null()), -1);
            assert_eq!(sam_hdr_nref(&hdr), 2);
            hdr.hrecs = &mut hrecs;
            assert_eq!(sam_hdr_nref(&hdr), 3);
        }
    }

    #[test]
    fn sam_hdr_text_accessors_match_simple_header_fields() {
        let text = b"@HD\tVN:1.6\n\0";
        let mut hdr = sam_hdr_t {
            n_targets: 0,
            ignore_sam_err: 0,
            l_text: text.len() - 1,
            target_len: std::ptr::null_mut(),
            cigar_tab: std::ptr::null(),
            target_name: std::ptr::null_mut(),
            text: text.as_ptr().cast_mut().cast::<c_char>(),
            sdict: std::ptr::null_mut(),
            hrecs: std::ptr::null_mut(),
            ref_count: 0,
        };

        unsafe {
            assert_eq!(sam_hdr_length(std::ptr::null_mut()), usize::MAX);
            assert_eq!(sam_hdr_str(std::ptr::null_mut()), std::ptr::null());
            assert_eq!(sam_hdr_length(&mut hdr), text.len() - 1);
            assert_eq!(sam_hdr_str(&mut hdr), text.as_ptr().cast::<c_char>());
        }
    }

    #[test]
    fn sam_hdr_dup_copies_simple_header_like_htslib() {
        let chr1 = b"chr1\0";
        let chr2 = b"chr2\0";
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:200\n\0";
        let mut target_len = [100u32, 200u32];
        let mut target_name = [
            chr1.as_ptr().cast_mut().cast::<c_char>(),
            chr2.as_ptr().cast_mut().cast::<c_char>(),
        ];
        let hdr = sam_hdr_t {
            n_targets: 2,
            ignore_sam_err: 7,
            l_text: text.len() - 1,
            target_len: target_len.as_mut_ptr(),
            cigar_tab: std::ptr::null(),
            target_name: target_name.as_mut_ptr(),
            text: text.as_ptr().cast_mut().cast::<c_char>(),
            sdict: std::ptr::null_mut(),
            hrecs: std::ptr::null_mut(),
            ref_count: 0,
        };

        unsafe {
            assert!(sam_hdr_dup(std::ptr::null()).is_null());
            let dup = sam_hdr_dup(&hdr);
            assert!(!dup.is_null());
            assert_ne!((*dup).target_name, hdr.target_name);
            assert_ne!((*dup).target_len, hdr.target_len);
            assert_ne!((*dup).text, hdr.text);
            assert_eq!((*dup).n_targets, 2);
            assert_eq!((*dup).ignore_sam_err, 7);
            assert_eq!((*dup).l_text, hdr.l_text);
            assert_eq!(*(*dup).target_len, 100);
            assert_eq!(*(*dup).target_len.add(1), 200);
            assert_eq!(
                CStr::from_ptr(*(*dup).target_name),
                CStr::from_bytes_with_nul(chr1).unwrap()
            );
            assert_eq!(
                CStr::from_ptr(*(*dup).target_name.add(1)),
                CStr::from_bytes_with_nul(chr2).unwrap()
            );
            assert_eq!(
                CStr::from_ptr((*dup).text),
                CStr::from_bytes_with_nul(text).unwrap()
            );
            sam_hdr_destroy(dup);

            let alias = bam_hdr_init();
            assert!(!alias.is_null());
            bam_hdr_destroy(alias);
            let alias_dup = bam_hdr_dup(&hdr);
            assert!(!alias_dup.is_null());
            bam_hdr_destroy(alias_dup);
        }
    }

    #[test]
    fn pileup_maxcnt_setters_match_htslib_field_assignment() {
        let mut plp0 = bam_plp_s {
            mp: std::ptr::null_mut(),
            head: std::ptr::null_mut(),
            tail: std::ptr::null_mut(),
            tid: 0,
            max_tid: 0,
            pos: 0,
            max_pos: 0,
            is_eof: 0,
            max_plp: 0,
            error: 0,
            maxcnt: 8000,
            id: 0,
            plp: std::ptr::null_mut(),
            b: std::ptr::null_mut(),
            func: None,
            data: std::ptr::null_mut(),
            overlaps: std::ptr::null_mut(),
            plp_construct: None,
            plp_destruct: None,
        };
        let mut plp1 = bam_plp_s {
            maxcnt: 8000,
            ..plp0
        };
        let mut iters = [&mut plp0 as bam_plp_t, &mut plp1 as bam_plp_t];
        let mut mplp = bam_mplp_s {
            n: 2,
            min_tid: 0,
            tid: std::ptr::null_mut(),
            min_pos: 0,
            pos: std::ptr::null_mut(),
            iter: iters.as_mut_ptr(),
            n_plp: std::ptr::null_mut(),
            plp: std::ptr::null_mut(),
        };

        unsafe {
            bam_plp_set_maxcnt(&mut plp0, 123);
            assert_eq!(plp0.maxcnt, 123);
            assert_eq!(plp1.maxcnt, 8000);

            bam_mplp_set_maxcnt(&mut mplp, 456);
            assert_eq!(plp0.maxcnt, 456);
            assert_eq!(plp1.maxcnt, 456);
        }
    }

    unsafe extern "C" fn test_pileup_cd_callback(
        _data: *mut c_void,
        _b: *const bam1_t,
        _cd: *mut bam_pileup_cd,
    ) -> c_int {
        0
    }

    #[test]
    fn pileup_constructor_destructor_setters_match_htslib_field_assignment() {
        let mut plp0 = bam_plp_s {
            mp: std::ptr::null_mut(),
            head: std::ptr::null_mut(),
            tail: std::ptr::null_mut(),
            tid: 0,
            max_tid: 0,
            pos: 0,
            max_pos: 0,
            is_eof: 0,
            max_plp: 0,
            error: 0,
            maxcnt: 8000,
            id: 0,
            plp: std::ptr::null_mut(),
            b: std::ptr::null_mut(),
            func: None,
            data: std::ptr::null_mut(),
            overlaps: std::ptr::null_mut(),
            plp_construct: None,
            plp_destruct: None,
        };
        let mut plp1 = bam_plp_s {
            plp_construct: None,
            plp_destruct: None,
            ..plp0
        };
        let mut iters = [&mut plp0 as bam_plp_t, &mut plp1 as bam_plp_t];
        let mut mplp = bam_mplp_s {
            n: 2,
            min_tid: 0,
            tid: std::ptr::null_mut(),
            min_pos: 0,
            pos: std::ptr::null_mut(),
            iter: iters.as_mut_ptr(),
            n_plp: std::ptr::null_mut(),
            plp: std::ptr::null_mut(),
        };

        unsafe {
            bam_plp_constructor(&mut plp0, Some(test_pileup_cd_callback));
            assert_eq!(
                plp0.plp_construct.map(|f| f as usize),
                Some(test_pileup_cd_callback as usize)
            );
            assert!(plp0.plp_destruct.is_none());

            bam_mplp_destructor(&mut mplp, Some(test_pileup_cd_callback));
            assert_eq!(
                plp0.plp_destruct.map(|f| f as usize),
                Some(test_pileup_cd_callback as usize)
            );
            assert_eq!(
                plp1.plp_destruct.map(|f| f as usize),
                Some(test_pileup_cd_callback as usize)
            );

            bam_mplp_constructor(&mut mplp, None);
            assert!(plp0.plp_construct.is_none());
            assert!(plp1.plp_construct.is_none());
        }
    }

    #[test]
    fn bam_mplp_init_matches_htslib_initial_state() {
        let mut user_data = [std::ptr::null_mut::<c_void>(), std::ptr::null_mut()];
        unsafe {
            let mplp = bam_mplp_init(2, None, user_data.as_mut_ptr());
            assert!(!mplp.is_null());
            assert_eq!((*mplp).n, 2);
            assert_eq!((*mplp).min_pos, HTS_POS_MAX);
            assert_eq!((*mplp).min_tid, -1);
            for i in 0..2 {
                let idx = i as usize;
                assert_eq!(*(*mplp).pos.add(idx), HTS_POS_MAX);
                assert_eq!(*(*mplp).tid.add(idx), -1);
                assert_eq!(*(*mplp).n_plp.add(idx), 0);
                assert!((*(*mplp).plp.add(idx)).is_null());
                assert!(!(*(*mplp).iter.add(idx)).is_null());
            }
            bam_mplp_destroy(mplp);
        }
    }

    #[test]
    fn empty_mplp_auto_returns_zero_like_htslib_merge_loop() {
        let mut mplp = bam_mplp_s {
            n: 0,
            min_tid: -1,
            tid: std::ptr::null_mut(),
            min_pos: HTS_POS_MAX,
            pos: std::ptr::null_mut(),
            iter: std::ptr::null_mut(),
            n_plp: std::ptr::null_mut(),
            plp: std::ptr::null_mut(),
        };
        let mut tid = -1;
        let mut pos = -1;
        unsafe {
            assert_eq!(
                bam_mplp64_auto(
                    &mut mplp,
                    &mut tid,
                    &mut pos,
                    std::ptr::null_mut(),
                    std::ptr::null_mut()
                ),
                0
            );
        }
        assert_eq!(mplp.min_pos, HTS_POS_MAX);
        assert_eq!(mplp.min_tid, -1);
    }
}

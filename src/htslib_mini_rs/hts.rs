use std::{
    ffi::{c_char, c_int, c_short, c_void, CStr},
    path::PathBuf,
};

use super::bgzf::{bgzf_close, bgzf_open, bgzf_read, bgzf_seek, bgzf_write};
use super::{path_bytes, path_from_bytes};

pub type hts_pos_t = i64;
pub const HTS_POS_MAX: hts_pos_t = ((i32::MAX as hts_pos_t) << 32) | i32::MAX as hts_pos_t;
pub type size_t = usize;
pub type htsFormatCategory = u32;
pub type htsExactFormat = u32;
pub type htsCompression = u32;
pub const HTS_FORMAT_BINARY_FORMAT: htsExactFormat = 1;
pub const HTS_FORMAT_TEXT_FORMAT: htsExactFormat = 2;
pub const HTS_FORMAT_SAM: htsExactFormat = 3;
pub const HTS_FORMAT_BAM: htsExactFormat = 4;
pub const HTS_FORMAT_CRAM: htsExactFormat = 6;
pub const HTS_FORMAT_VCF: htsExactFormat = 8;
pub const HTS_FORMAT_BCF: htsExactFormat = 9;
pub const HTS_FORMAT_BED: htsExactFormat = 12;
pub const HTS_FORMAT_EMPTY_FORMAT: htsExactFormat = 15;
pub const HTS_FORMAT_FASTA_FORMAT: htsExactFormat = 16;
pub const HTS_FORMAT_FASTQ_FORMAT: htsExactFormat = 17;
pub const HTS_COMPRESSION_NO_COMPRESSION: htsCompression = 0;
pub const HTS_FMT_CSI: c_int = 0;
pub const HTS_FMT_BAI: c_int = 1;
pub const HTS_FMT_CRAI: c_int = 3;
pub const HTS_IDX_SAVE_REMOTE: c_int = 1;
pub const HTS_IDX_NOCOOR: c_int = -2;
pub const HTS_IDX_START: c_int = -3;
pub const HTS_IDX_REST: c_int = -4;
pub const HTS_IDX_NONE: c_int = -5;
pub type hts_readrec_func = Option<
    unsafe extern "C" fn(
        fp: *mut BGZF,
        data: *mut c_void,
        r: *mut c_void,
        tid: *mut c_int,
        beg: *mut hts_pos_t,
        end: *mut hts_pos_t,
    ) -> c_int,
>;
pub type hts_seek_func =
    Option<unsafe extern "C" fn(fp: *mut c_void, offset: i64, where_: c_int) -> c_int>;
pub type hts_tell_func = Option<unsafe extern "C" fn(fp: *mut c_void) -> i64>;

pub fn hts_bin_first(l: c_int) -> c_int {
    ((1 << ((l << 1) + l)) - 1) / 7
}

pub fn hts_bin_parent(b: c_int) -> c_int {
    (b - 1) >> 3
}

pub fn hts_reg2bin(beg: hts_pos_t, mut end: hts_pos_t, min_shift: c_int, n_lvls: c_int) -> c_int {
    let mut s = min_shift;
    let mut t = ((1 << ((n_lvls << 1) + n_lvls)) - 1) / 7;
    end -= 1;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return t + (beg >> s) as c_int;
        }
        l -= 1;
        s += 3;
        t -= 1 << ((l << 1) + l);
    }
    0
}

pub fn hts_bin_level(bin: c_int) -> c_int {
    let mut l = 0;
    let mut b = bin;
    while b != 0 {
        l += 1;
        b = hts_bin_parent(b);
    }
    l
}

pub fn hts_bin_bot(bin: c_int, n_lvls: c_int) -> c_int {
    let l = hts_bin_level(bin);
    (bin - hts_bin_first(l)) << ((n_lvls - l) * 3)
}

pub fn hts_bin_maxpos(min_shift: c_int, n_lvls: c_int) -> hts_pos_t {
    1_i64 << (min_shift + n_lvls * 3)
}

pub fn ed_is_big() -> c_int {
    if cfg!(target_endian = "big") {
        1
    } else {
        0
    }
}

pub fn ed_swap_2(v: u16) -> u16 {
    v.swap_bytes()
}

pub unsafe fn ed_swap_2p(x: *mut c_void) -> *mut c_void {
    *x.cast::<u16>() = ed_swap_2(*x.cast::<u16>());
    x
}

pub fn ed_swap_4(v: u32) -> u32 {
    v.swap_bytes()
}

pub unsafe fn ed_swap_4p(x: *mut c_void) -> *mut c_void {
    *x.cast::<u32>() = ed_swap_4(*x.cast::<u32>());
    x
}

pub fn ed_swap_8(v: u64) -> u64 {
    v.swap_bytes()
}

pub unsafe fn ed_swap_8p(x: *mut c_void) -> *mut c_void {
    *x.cast::<u64>() = ed_swap_8(*x.cast::<u64>());
    x
}

#[repr(C)]
pub struct BGZF {
    pub bitfields: u32,
    pub cache_size: c_int,
    pub block_length: c_int,
    pub block_clength: c_int,
    pub block_offset: c_int,
    pub block_address: i64,
    pub uncompressed_address: i64,
    pub uncompressed_block: *mut c_void,
    pub compressed_block: *mut c_void,
    pub cache: *mut c_void,
    pub fp: *mut hFILE,
    pub mt: *mut c_void,
    pub idx: *mut c_void,
    pub idx_build_otf: c_int,
    pub gz_stream: *mut c_void,
    pub seeked: i64,
}

#[repr(C)]
pub struct cram_fd {
    _private: [u8; 0],
}

#[repr(C)]
pub struct hFILE {
    _private: [u8; 0],
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct kstring_t {
    pub l: size_t,
    pub m: size_t,
    pub s: *mut c_char,
}

pub unsafe fn ks_resize(s: *mut kstring_t, mut size: size_t) -> c_int {
    if (*s).m < size {
        if size <= usize::MAX >> 2 {
            size += size >> 1;
        }
        let tmp =
            crate::htslib_mini_rs::c_compat::realloc((*s).s.cast(), size as u64).cast::<c_char>();
        if tmp.is_null() {
            return -1;
        }
        (*s).s = tmp;
        (*s).m = size;
    }
    0
}

pub unsafe fn ks_expand(s: *mut kstring_t, expansion: size_t) -> c_int {
    let Some(new_size) = (*s).l.checked_add(expansion) else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
        return -1;
    };
    ks_resize(s, new_size)
}

pub unsafe fn kputsn(p: *const c_char, l: size_t, s: *mut kstring_t) -> c_int {
    let Some(new_sz) = (*s).l.checked_add(l).and_then(|v| v.checked_add(2)) else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
        return -1;
    };
    if ks_resize(s, new_sz) < 0 {
        return -1;
    }
    if l > 0 {
        crate::htslib_mini_rs::c_compat::memcpy((*s).s.add((*s).l).cast(), p.cast(), l as u64);
    }
    (*s).l += l;
    *(*s).s.add((*s).l) = 0;
    l as c_int
}

pub unsafe fn kputc(c: c_int, s: *mut kstring_t) -> c_int {
    if ks_resize(s, (*s).l + 2) < 0 {
        return -1;
    }
    *(*s).s.add((*s).l) = c as c_char;
    (*s).l += 1;
    *(*s).s.add((*s).l) = 0;
    (c as u8) as c_int
}

pub unsafe fn kputc_(c: c_int, s: *mut kstring_t) -> c_int {
    if ks_resize(s, (*s).l + 1) < 0 {
        return -1;
    }
    *(*s).s.add((*s).l) = c as c_char;
    (*s).l += 1;
    1
}

pub unsafe fn kputsn_(p: *const c_void, l: size_t, s: *mut kstring_t) -> c_int {
    let Some(new_sz) = (*s).l.checked_add(l) else {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EOVERFLOW as c_int;
        return -1;
    };
    if ks_resize(s, if new_sz == 0 { 1 } else { new_sz }) < 0 {
        return -1;
    }
    if l > 0 {
        crate::htslib_mini_rs::c_compat::memcpy((*s).s.add((*s).l).cast(), p, l as u64);
    }
    (*s).l += l;
    l as c_int
}

pub unsafe fn kputuw(x: u32, s: *mut kstring_t) -> c_int {
    let text = x.to_string();
    kputsn(text.as_ptr().cast(), text.len(), s);
    0
}

pub unsafe fn kputw(c: c_int, s: *mut kstring_t) -> c_int {
    if c < 0 {
        if kputc(b'-' as c_int, s) < 0 {
            return -1;
        }
        kputuw(c.wrapping_neg() as u32, s)
    } else {
        kputuw(c as u32, s)
    }
}

pub unsafe fn kputd(d: f64, s: *mut kstring_t) -> c_int {
    let before = (*s).l;
    if d == 0.0 {
        if d.is_sign_negative() {
            return kputsn(b"-0\0".as_ptr().cast(), 2, s);
        }
        return kputsn(b"0\0".as_ptr().cast(), 1, s);
    }

    let mut d = d;
    let mut len = 0;
    if d < 0.0 {
        if kputc(b'-' as c_int, s) < 0 {
            return -1;
        }
        len = 1;
        d = -d;
    }

    if !(0.0001..=999999.0).contains(&d) {
        let text = format!("{d:e}");
        let mut mantissa_exp = text.split('e');
        let mut mantissa = mantissa_exp
            .next()
            .unwrap_or_default()
            .trim_end_matches('0')
            .to_string();
        if mantissa.ends_with('.') {
            mantissa.pop();
        }
        let exp = mantissa_exp
            .next()
            .and_then(|e| e.parse::<i32>().ok())
            .unwrap_or(0);
        let text = format!("{mantissa}e{exp:+03}");
        if kputsn(text.as_ptr().cast(), text.len(), s) < 0 {
            return -1;
        }
        return ((*s).l - before) as c_int;
    }

    let text = format!("{d:.6}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if kputsn(text.as_ptr().cast(), text.len(), s) < 0 {
        return -1;
    }
    len + text.len() as c_int
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct htsFormatVersion {
    pub major: c_short,
    pub minor: c_short,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct htsFormat {
    pub category: htsFormatCategory,
    pub format: htsExactFormat,
    pub version: htsFormatVersion,
    pub compression: htsCompression,
    pub compression_level: c_short,
    pub specific: *mut c_void,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub union htsFilePtr {
    pub bgzf: *mut BGZF,
    pub cram: *mut cram_fd,
    pub hfile: *mut hFILE,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct hts_pair64_t {
    pub u: u64,
    pub v: u64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct hts_pair64_max_t {
    pub u: u64,
    pub v: u64,
    pub max: u64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct hts_pair_pos_t {
    pub beg: hts_pos_t,
    pub end: hts_pos_t,
}

#[repr(C)]
pub struct hts_idx_bins_t {
    pub m: i32,
    pub n: i32,
    pub loff: u64,
    pub list: *mut hts_pair64_t,
}

#[repr(C)]
pub struct hts_idx_bidx_t {
    pub n_buckets: u32,
    pub size: u32,
    pub n_occupied: u32,
    pub upper_bound: u32,
    pub flags: *mut u32,
    pub keys: *mut u32,
    pub vals: *mut hts_idx_bins_t,
}

#[repr(C)]
pub struct hts_idx_lidx_t {
    pub n: hts_pos_t,
    pub m: hts_pos_t,
    pub offset: *mut u64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct hts_idx_z_t {
    pub last_bin: u32,
    pub save_bin: u32,
    pub last_coor: hts_pos_t,
    pub last_tid: c_int,
    pub save_tid: c_int,
    pub finished: c_int,
    pub padding_0: c_int,
    pub last_off: u64,
    pub save_off: u64,
    pub off_beg: u64,
    pub off_end: u64,
    pub n_mapped: u64,
    pub n_unmapped: u64,
}

#[repr(C)]
pub struct hts_idx_t {
    pub fmt: c_int,
    pub min_shift: c_int,
    pub n_lvls: c_int,
    pub n_bins: c_int,
    pub l_meta: u32,
    pub n: i32,
    pub m: i32,
    pub padding_0: i32,
    pub n_no_coor: u64,
    pub bidx: *mut *mut hts_idx_bidx_t,
    pub lidx: *mut hts_idx_lidx_t,
    pub meta: *mut u8,
    pub tbi_n: c_int,
    pub last_tbi_tid: c_int,
    pub z: hts_idx_z_t,
    pub otf_fp: *mut BGZF,
}

#[repr(C)]
pub struct hts_itr_t {
    pub bitfields: u32,
    pub tid: c_int,
    pub n_off: c_int,
    pub i: c_int,
    pub n_reg: c_int,
    pub beg: hts_pos_t,
    pub end: hts_pos_t,
    pub reg_list: *mut hts_reglist_t,
    pub curr_tid: c_int,
    pub curr_reg: c_int,
    pub curr_intv: c_int,
    pub curr_beg: hts_pos_t,
    pub curr_end: hts_pos_t,
    pub curr_off: u64,
    pub nocoor_off: u64,
    pub off: *mut hts_pair64_max_t,
    pub readrec: hts_readrec_func,
    pub seek: hts_seek_func,
    pub tell: hts_tell_func,
    pub bins: hts_itr_bins_t,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct hts_itr_bins_t {
    pub n: c_int,
    pub m: c_int,
    pub a: *mut c_int,
}

#[repr(C)]
pub struct hts_reglist_t {
    pub reg: *const c_char,
    pub intervals: *mut hts_pair_pos_t,
    pub tid: c_int,
    pub count: u32,
    pub min_beg: hts_pos_t,
    pub max_end: hts_pos_t,
}

#[repr(C)]
pub struct htsFile {
    pub bitfields: u32,
    pub padding_0: u32,
    pub lineno: i64,
    pub line: kstring_t,
    pub fn_: *mut c_char,
    pub fn_aux: *mut c_char,
    pub fp: htsFilePtr,
    pub state: *mut c_void,
    pub format: htsFormat,
    pub idx: *mut hts_idx_t,
    pub fnidx: *const c_char,
    pub bam_header: *mut c_void,
    pub filter: *mut c_void,
}

extern "C" {
    fn hclose(fp: *mut hFILE) -> c_int;
}

unsafe fn bgzf_is_compressed(fp: *const BGZF) -> bool {
    ((*fp).bitfields & (1 << 30)) != 0
}

unsafe fn hts_idx_close_otf_fp(idx: *mut hts_idx_t) -> c_int {
    if idx.is_null() || (*idx).otf_fp.is_null() {
        return 0;
    }

    let mut ret = 0;
    if !bgzf_is_compressed((*idx).otf_fp) {
        let n_no_coor = (*idx).n_no_coor.to_le_bytes();
        if bgzf_write((*idx).otf_fp.cast(), n_no_coor.as_ptr().cast(), 8) < 0 {
            ret = 1;
        }
    }
    if bgzf_close((*idx).otf_fp.cast()) < 0 {
        ret = 1;
    }
    (*idx).otf_fp = std::ptr::null_mut();

    if ret == 0 {
        0
    } else {
        -1
    }
}

pub unsafe fn hts_open_format(
    fn_: *const c_char,
    mode: *const c_char,
    fmt: *const htsFormat,
) -> *mut htsFile {
    if let Some(fp) = hts_open_format_bam_read(fn_, mode, fmt) {
        return fp;
    }
    hts_sys::hts_open_format(fn_, mode, fmt.cast()).cast()
}

unsafe fn hts_open_format_bam_read(
    fn_: *const c_char,
    mode: *const c_char,
    fmt: *const htsFormat,
) -> Option<*mut htsFile> {
    if fn_.is_null() || mode.is_null() || !fmt.is_null() {
        return None;
    }
    let mode_bytes = std::ffi::CStr::from_ptr(mode).to_bytes();
    if !mode_bytes.contains(&b'r')
        || mode_bytes.contains(&b'w')
        || mode_bytes.contains(&b'a')
        || mode_bytes.contains(&b',')
    {
        return None;
    }

    let bgzf = bgzf_open(fn_, b"r\0".as_ptr().cast());
    if bgzf.is_null() {
        return None;
    }
    let mut magic = [0u8; 4];
    if bgzf_read(bgzf, magic.as_mut_ptr().cast(), 4) != 4 || &magic != b"BAM\x01" {
        bgzf_close(bgzf.cast());
        return None;
    }
    if bgzf_seek(bgzf, 0, 0) < 0 {
        bgzf_close(bgzf.cast());
        return None;
    }

    let fp = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<htsFile>() as u64)
        .cast::<htsFile>();
    if fp.is_null() {
        bgzf_close(bgzf.cast());
        return None;
    }
    (*fp).fn_ = crate::htslib_mini_rs::c_compat::strdup(fn_);
    if (*fp).fn_.is_null() {
        bgzf_close(bgzf.cast());
        crate::htslib_mini_rs::c_compat::free(fp.cast());
        return None;
    }
    (*fp).bitfields = 1 | (1 << 4);
    if ed_is_big() != 0 {
        (*fp).bitfields |= 1 << 2;
    }
    (*fp).fp.bgzf = bgzf;
    (*fp).format.format = HTS_FORMAT_BAM;
    (*fp).format.compression = 2;
    (*fp).format.version.major = -1;
    (*fp).format.version.minor = -1;
    (*fp).format.compression_level = -1;
    Some(fp)
}

pub unsafe fn hts_open(fn_: *const c_char, mode: *const c_char) -> *mut htsFile {
    hts_open_format(fn_, mode, std::ptr::null())
}

pub unsafe fn hts_close(fp: *mut htsFile) -> c_int {
    if fp.is_null() {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return -1;
    }
    if !(*fp).filter.is_null() {
        return hts_sys::hts_close(fp.cast());
    }
    match (*fp).format.format {
        HTS_FORMAT_BINARY_FORMAT | HTS_FORMAT_BAM | HTS_FORMAT_BCF => {
            let ret = bgzf_close((*fp).fp.bgzf.cast()) | hts_idx_close_otf_fp((*fp).idx);
            super::sam::sam_hdr_destroy((*fp).bam_header.cast());
            hts_idx_destroy((*fp).idx);
            crate::htslib_mini_rs::c_compat::free((*fp).fn_.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).fn_aux.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).line.s.cast());
            crate::htslib_mini_rs::c_compat::free(fp.cast());
            ret
        }
        HTS_FORMAT_EMPTY_FORMAT | HTS_FORMAT_TEXT_FORMAT | HTS_FORMAT_BED | HTS_FORMAT_VCF => {
            let ret = if (*fp).format.compression != HTS_COMPRESSION_NO_COMPRESSION {
                bgzf_close((*fp).fp.bgzf.cast())
            } else {
                hclose((*fp).fp.hfile)
            } | hts_idx_close_otf_fp((*fp).idx);
            super::sam::sam_hdr_destroy((*fp).bam_header.cast());
            hts_idx_destroy((*fp).idx);
            crate::htslib_mini_rs::c_compat::free((*fp).fn_.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).fn_aux.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).line.s.cast());
            crate::htslib_mini_rs::c_compat::free(fp.cast());
            ret
        }
        HTS_FORMAT_CRAM => {
            if ((*fp).bitfields & (1 << 1)) == 0 {
                let _ = hts_sys::cram_eof((*fp).fp.cram.cast());
            }
            let ret = hts_sys::cram_close((*fp).fp.cram.cast()) | hts_idx_close_otf_fp((*fp).idx);
            super::sam::sam_hdr_destroy((*fp).bam_header.cast());
            hts_idx_destroy((*fp).idx);
            crate::htslib_mini_rs::c_compat::free((*fp).fn_.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).fn_aux.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).line.s.cast());
            crate::htslib_mini_rs::c_compat::free(fp.cast());
            ret
        }
        HTS_FORMAT_SAM | HTS_FORMAT_FASTA_FORMAT | HTS_FORMAT_FASTQ_FORMAT
            if (*fp).state.is_null() =>
        {
            let ret = if (*fp).format.compression != HTS_COMPRESSION_NO_COMPRESSION {
                bgzf_close((*fp).fp.bgzf.cast())
            } else {
                hclose((*fp).fp.hfile)
            } | hts_idx_close_otf_fp((*fp).idx);
            super::sam::sam_hdr_destroy((*fp).bam_header.cast());
            hts_idx_destroy((*fp).idx);
            crate::htslib_mini_rs::c_compat::free((*fp).fn_.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).fn_aux.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).line.s.cast());
            crate::htslib_mini_rs::c_compat::free(fp.cast());
            ret
        }
        HTS_FORMAT_SAM | HTS_FORMAT_FASTA_FORMAT | HTS_FORMAT_FASTQ_FORMAT => {
            hts_sys::hts_close(fp.cast())
        }
        _ => {
            let _ = hts_idx_close_otf_fp((*fp).idx);
            super::sam::sam_hdr_destroy((*fp).bam_header.cast());
            hts_idx_destroy((*fp).idx);
            crate::htslib_mini_rs::c_compat::free((*fp).fn_.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).fn_aux.cast());
            crate::htslib_mini_rs::c_compat::free((*fp).line.s.cast());
            crate::htslib_mini_rs::c_compat::free(fp.cast());
            -1
        }
    }
}

pub unsafe fn hts_idx_destroy(idx: *mut hts_idx_t) {
    if idx.is_null() {
        return;
    }
    if (*idx).fmt == HTS_FMT_CRAI {
        hts_sys::hts_idx_destroy(idx.cast());
        return;
    }
    for i in 0..(*idx).m {
        let bidx = *(*idx).bidx.add(i as usize);
        crate::htslib_mini_rs::c_compat::free((*(*idx).lidx.add(i as usize)).offset.cast());
        if bidx.is_null() {
            continue;
        }
        for k in 0..(*bidx).n_buckets {
            if kh_exist((*bidx).flags, k) {
                crate::htslib_mini_rs::c_compat::free((*(*bidx).vals.add(k as usize)).list.cast());
            }
        }
        crate::htslib_mini_rs::c_compat::free((*bidx).flags.cast());
        crate::htslib_mini_rs::c_compat::free((*bidx).keys.cast());
        crate::htslib_mini_rs::c_compat::free((*bidx).vals.cast());
        crate::htslib_mini_rs::c_compat::free(bidx.cast());
    }
    crate::htslib_mini_rs::c_compat::free((*idx).bidx.cast());
    crate::htslib_mini_rs::c_compat::free((*idx).lidx.cast());
    crate::htslib_mini_rs::c_compat::free((*idx).meta.cast());
    crate::htslib_mini_rs::c_compat::free(idx.cast());
}

pub unsafe fn hts_idx_load3(
    fn_: *const c_char,
    fnidx: *const c_char,
    fmt: c_int,
    flags: c_int,
) -> *mut hts_idx_t {
    if fmt == HTS_FMT_BAI || fmt == HTS_FMT_CSI || (fmt == 0 && !fnidx.is_null()) {
        if let Some(idx) = hts_idx_load3_local_index(fn_, fnidx, fmt) {
            return idx;
        }
    }
    hts_sys::hts_idx_load3(fn_, fnidx, fmt, flags).cast()
}

pub unsafe fn hts_idx_load(fn_: *const c_char, fmt: c_int) -> *mut hts_idx_t {
    hts_idx_load3(fn_, std::ptr::null(), fmt, HTS_IDX_SAVE_REMOTE)
}

pub unsafe fn hts_idx_load2(fn_: *const c_char, fnidx: *const c_char) -> *mut hts_idx_t {
    hts_idx_load3(fn_, fnidx, 0, 0)
}

unsafe fn hts_idx_load3_local_index(
    fn_: *const c_char,
    fnidx: *const c_char,
    fmt: c_int,
) -> Option<*mut hts_idx_t> {
    let idx_path = local_index_path(fn_, fnidx, fmt)?;
    let idx_c = std::ffi::CString::new(path_bytes(&idx_path).as_ref()).ok()?;
    let fp = bgzf_open(idx_c.as_ptr(), b"r\0".as_ptr().cast());
    if fp.is_null() {
        return None;
    }
    let idx = read_local_index(fp);
    bgzf_close(fp.cast());
    idx
}

unsafe fn local_index_path(
    fn_: *const c_char,
    fnidx: *const c_char,
    fmt: c_int,
) -> Option<PathBuf> {
    if !fnidx.is_null() {
        let path = path_from_bytes(CStr::from_ptr(fnidx).to_bytes());
        return path.exists().then_some(path);
    }
    if fn_.is_null() {
        return None;
    }
    let data_path = path_from_bytes(CStr::from_ptr(fn_).to_bytes());
    if let Some(path) = index_path_with_ext(&data_path, b".csi") {
        return Some(path);
    }
    if fmt == HTS_FMT_CSI {
        return None;
    }
    index_path_with_ext(&data_path, b".bai")
}

fn index_path_with_ext(data_path: &PathBuf, ext: &[u8]) -> Option<PathBuf> {
    let mut bytes = path_bytes(data_path).into_owned();
    bytes.extend_from_slice(ext);
    let path = path_from_bytes(&bytes);
    if path.exists() {
        return Some(path);
    }
    let mut bytes = path_bytes(data_path).into_owned();
    if let Some(pos) = bytes.iter().rposition(|&b| b == b'.') {
        bytes.truncate(pos);
        bytes.extend_from_slice(ext);
        let path = path_from_bytes(&bytes);
        if path.exists() {
            return Some(path);
        }
    }
    None
}

unsafe fn bgzf_read_exact(fp: *mut BGZF, dst: *mut c_void, len: usize) -> bool {
    bgzf_read(fp, dst, len) == len as isize
}

unsafe fn bgzf_read_u32(fp: *mut BGZF) -> Option<u32> {
    let mut buf = [0u8; 4];
    bgzf_read_exact(fp, buf.as_mut_ptr().cast(), 4).then(|| u32::from_le_bytes(buf))
}

unsafe fn bgzf_read_u64(fp: *mut BGZF) -> Option<u64> {
    let mut buf = [0u8; 8];
    bgzf_read_exact(fp, buf.as_mut_ptr().cast(), 8).then(|| u64::from_le_bytes(buf))
}

unsafe fn read_local_index(fp: *mut BGZF) -> Option<*mut hts_idx_t> {
    let mut magic = [0u8; 4];
    if !bgzf_read_exact(fp, magic.as_mut_ptr().cast(), 4) {
        return None;
    }
    if &magic == b"CSI\x01" {
        return read_csi_index(fp);
    }
    if &magic != b"BAI\x01" {
        return None;
    }
    read_bai_index(fp)
}

unsafe fn read_bai_index(fp: *mut BGZF) -> Option<*mut hts_idx_t> {
    let n = bgzf_read_u32(fp)?;
    if n > c_int::MAX as u32 {
        return None;
    }
    let idx = hts_idx_init_local(n as c_int, HTS_FMT_BAI, 14, 5)?;
    for tid in 0..n as c_int {
        if read_index_reference(fp, idx, tid).is_none() {
            hts_idx_destroy(idx);
            return None;
        }
    }
    (*idx).n_no_coor = bgzf_read_u64(fp).unwrap_or(0);
    Some(idx)
}

unsafe fn read_csi_index(fp: *mut BGZF) -> Option<*mut hts_idx_t> {
    let min_shift = bgzf_read_u32(fp)?;
    let n_lvls = bgzf_read_u32(fp)?;
    let l_meta = bgzf_read_u32(fp)?;
    let mut meta = std::ptr::null_mut();
    if l_meta > 0 {
        meta = crate::htslib_mini_rs::c_compat::malloc(l_meta as u64 + 1).cast::<u8>();
        if meta.is_null() {
            return None;
        }
        if !bgzf_read_exact(fp, meta.cast(), l_meta as usize) {
            crate::htslib_mini_rs::c_compat::free(meta.cast());
            return None;
        }
        *meta.add(l_meta as usize) = 0;
    }
    let n = bgzf_read_u32(fp)?;
    if n > c_int::MAX as u32 || min_shift > c_int::MAX as u32 || n_lvls > c_int::MAX as u32 {
        crate::htslib_mini_rs::c_compat::free(meta.cast());
        return None;
    }
    let idx = hts_idx_init_local(n as c_int, HTS_FMT_CSI, min_shift as c_int, n_lvls as c_int)?;
    (*idx).l_meta = l_meta;
    (*idx).meta = meta;
    for tid in 0..n as c_int {
        if read_index_reference(fp, idx, tid).is_none() {
            hts_idx_destroy(idx);
            return None;
        }
    }
    (*idx).n_no_coor = bgzf_read_u64(fp).unwrap_or(0);
    Some(idx)
}

unsafe fn hts_idx_init_local(
    n: c_int,
    fmt: c_int,
    min_shift: c_int,
    n_lvls: c_int,
) -> Option<*mut hts_idx_t> {
    let idx = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<hts_idx_t>() as u64)
        .cast::<hts_idx_t>();
    if idx.is_null() {
        return None;
    }
    (*idx).fmt = fmt;
    (*idx).min_shift = min_shift;
    (*idx).n_lvls = n_lvls;
    (*idx).n_bins = ((1 << (3 * (*idx).n_lvls + 3)) - 1) / 7;
    (*idx).n = n;
    (*idx).m = n;
    (*idx).tbi_n = -1;
    (*idx).last_tbi_tid = -1;
    (*idx).z.save_tid = -1;
    (*idx).z.last_tid = -1;
    (*idx).z.save_bin = u32::MAX;
    (*idx).z.last_bin = u32::MAX;
    (*idx).z.last_coor = u32::MAX as hts_pos_t;
    if n > 0 {
        (*idx).bidx = crate::htslib_mini_rs::c_compat::calloc(
            n as u64,
            std::mem::size_of::<*mut hts_idx_bidx_t>() as u64,
        )
        .cast();
        (*idx).lidx = crate::htslib_mini_rs::c_compat::calloc(
            n as u64,
            std::mem::size_of::<hts_idx_lidx_t>() as u64,
        )
        .cast();
        if (*idx).bidx.is_null() || (*idx).lidx.is_null() {
            hts_idx_destroy(idx);
            return None;
        }
    }
    Some(idx)
}

unsafe fn read_index_reference(fp: *mut BGZF, idx: *mut hts_idx_t, tid: c_int) -> Option<()> {
    let n_bin = bgzf_read_u32(fp)?;
    let bidx = alloc_bidx(n_bin)?;
    *(*idx).bidx.add(tid as usize) = bidx;
    for _ in 0..n_bin {
        let bin = bgzf_read_u32(fp)?;
        let k = insert_bidx_bin(bidx, bin)?;
        let val = (*bidx).vals.add(k as usize);
        if (*idx).fmt == HTS_FMT_CSI {
            (*val).loff = bgzf_read_u64(fp)?;
        }
        let n_chunk = bgzf_read_u32(fp)?;
        (*val).n = n_chunk as c_int;
        (*val).m = n_chunk as c_int;
        if n_chunk > 0 {
            (*val).list = crate::htslib_mini_rs::c_compat::malloc(
                n_chunk as u64 * std::mem::size_of::<hts_pair64_t>() as u64,
            )
            .cast();
            if (*val).list.is_null() {
                return None;
            }
            if !bgzf_read_exact(
                fp,
                (*val).list.cast(),
                n_chunk as usize * std::mem::size_of::<hts_pair64_t>(),
            ) {
                return None;
            }
        }
    }
    if (*idx).fmt == HTS_FMT_CSI {
        return Some(());
    }
    let n_intv = bgzf_read_u32(fp)?;
    let lidx = (*idx).lidx.add(tid as usize);
    (*lidx).n = n_intv as hts_pos_t;
    (*lidx).m = n_intv as hts_pos_t;
    if n_intv > 0 {
        (*lidx).offset = crate::htslib_mini_rs::c_compat::malloc(
            n_intv as u64 * std::mem::size_of::<u64>() as u64,
        )
        .cast();
        if (*lidx).offset.is_null() {
            return None;
        }
        if !bgzf_read_exact(
            fp,
            (*lidx).offset.cast(),
            n_intv as usize * std::mem::size_of::<u64>(),
        ) {
            return None;
        }
        let mut k = 0usize;
        while k < n_intv as usize && *(*lidx).offset.add(k) == 0 {
            k += 1;
        }
        let mut j = n_intv as isize - 1;
        while j > k as isize {
            if *(*lidx).offset.add((j - 1) as usize) == 0 {
                *(*lidx).offset.add((j - 1) as usize) = *(*lidx).offset.add(j as usize);
            }
            j -= 1;
        }
    }
    update_bai_loff(idx, tid);
    Some(())
}

unsafe fn alloc_bidx(n_bin: u32) -> Option<*mut hts_idx_bidx_t> {
    let bidx =
        crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<hts_idx_bidx_t>() as u64)
            .cast::<hts_idx_bidx_t>();
    if bidx.is_null() {
        return None;
    }
    if n_bin == 0 {
        return Some(bidx);
    }
    let mut n_buckets = 2u32;
    while n_buckets < n_bin.saturating_mul(2) {
        n_buckets <<= 1;
    }
    (*bidx).n_buckets = n_buckets;
    (*bidx).size = 0;
    (*bidx).n_occupied = 0;
    (*bidx).upper_bound = (n_buckets as f64 * 0.77) as u32;
    let n_flags = if n_buckets < 16 { 1 } else { n_buckets >> 4 };
    (*bidx).flags =
        crate::htslib_mini_rs::c_compat::malloc(n_flags as u64 * std::mem::size_of::<u32>() as u64)
            .cast();
    (*bidx).keys = crate::htslib_mini_rs::c_compat::malloc(
        n_buckets as u64 * std::mem::size_of::<u32>() as u64,
    )
    .cast();
    (*bidx).vals = crate::htslib_mini_rs::c_compat::calloc(
        n_buckets as u64,
        std::mem::size_of::<hts_idx_bins_t>() as u64,
    )
    .cast();
    if (*bidx).flags.is_null() || (*bidx).keys.is_null() || (*bidx).vals.is_null() {
        crate::htslib_mini_rs::c_compat::free((*bidx).flags.cast());
        crate::htslib_mini_rs::c_compat::free((*bidx).keys.cast());
        crate::htslib_mini_rs::c_compat::free((*bidx).vals.cast());
        crate::htslib_mini_rs::c_compat::free(bidx.cast());
        return None;
    }
    for i in 0..n_flags {
        *(*bidx).flags.add(i as usize) = 0xaaaa_aaaa;
    }
    Some(bidx)
}

unsafe fn insert_bidx_bin(bidx: *mut hts_idx_bidx_t, bin: u32) -> Option<u32> {
    if (*bidx).n_buckets == 0 {
        return None;
    }
    let mask = (*bidx).n_buckets - 1;
    let mut k = bin & mask;
    let mut step = 0;
    while kh_exist((*bidx).flags, k) {
        if *(*bidx).keys.add(k as usize) == bin {
            return None;
        }
        step += 1;
        k = (k + step) & mask;
    }
    *(*bidx).keys.add(k as usize) = bin;
    let flag = (*bidx).flags.add((k >> 4) as usize);
    *flag &= !(3 << ((k & 0x0f) << 1));
    (*bidx).size += 1;
    (*bidx).n_occupied += 1;
    Some(k)
}

unsafe fn update_bai_loff(idx: *mut hts_idx_t, tid: c_int) {
    let bidx = *(*idx).bidx.add(tid as usize);
    if bidx.is_null() {
        return;
    }
    let lidx = (*idx).lidx.add(tid as usize);
    for k in 0..(*bidx).n_buckets {
        if !kh_exist((*bidx).flags, k) {
            continue;
        }
        let key = *(*bidx).keys.add(k as usize);
        let val = (*bidx).vals.add(k as usize);
        if key < (*idx).n_bins as u32 {
            let bot_bin = hts_bin_bot(key as c_int, (*idx).n_lvls);
            (*val).loff = if bot_bin >= 0 && (bot_bin as hts_pos_t) < (*lidx).n {
                *(*lidx).offset.add(bot_bin as usize)
            } else {
                0
            };
        } else {
            (*val).loff = 0;
        }
    }
}

unsafe fn kh_exist(flags: *const u32, i: u32) -> bool {
    ((*flags.add((i >> 4) as usize) >> ((i & 0x0f) << 1)) & 3) == 0
}

unsafe fn kh_get_bin(h: *const hts_idx_bidx_t, key: u32) -> u32 {
    if h.is_null() {
        return 0;
    }
    let mut k = 0;
    while k < (*h).n_buckets {
        if kh_exist((*h).flags, k) && *(*h).keys.add(k as usize) == key {
            return k;
        }
        k += 1;
    }
    (*h).n_buckets
}

fn meta_bin(idx: *const hts_idx_t) -> u32 {
    unsafe { ((*idx).n_bins + 1) as u32 }
}

pub unsafe fn hts_itr_destroy(iter: *mut hts_itr_t) {
    if !iter.is_null() {
        if ((*iter).bitfields & (1 << 4)) != 0 {
            hts_sys::hts_reglist_free((*iter).reg_list.cast(), (*iter).n_reg);
        } else {
            crate::htslib_mini_rs::c_compat::free((*iter).bins.a.cast());
        }
        if !(*iter).off.is_null() {
            crate::htslib_mini_rs::c_compat::free((*iter).off.cast());
        }
        crate::htslib_mini_rs::c_compat::free(iter.cast());
    }
}

pub unsafe fn hts_itr_next(
    fp: *mut BGZF,
    iter: *mut hts_itr_t,
    r: *mut c_void,
    data: *mut c_void,
) -> c_int {
    let mut tid = 0;
    let mut beg = 0;
    let mut end = 0;
    if iter.is_null() || itr_finished(iter) {
        return -1;
    }
    if itr_read_rest(iter) {
        if (*iter).curr_off != 0 {
            if bgzf_seek(fp, (*iter).curr_off as i64, 0) < 0 {
                return -2;
            }
            (*iter).curr_off = 0;
        }
        let ret = if let Some(readrec) = (*iter).readrec {
            readrec(fp, data, r, &mut tid, &mut beg, &mut end)
        } else {
            -1
        };
        if ret < 0 {
            itr_set_finished(iter);
        }
        (*iter).curr_tid = tid;
        (*iter).curr_beg = beg;
        (*iter).curr_end = end;
        return ret;
    }

    loop {
        let off = (*iter).off.cast::<hts_pair64_t>();
        if (*iter).curr_off == 0 || (*iter).curr_off >= (*off.add((*iter).i as usize)).v {
            if (*iter).i == (*iter).n_off - 1 {
                itr_set_finished(iter);
                return -1;
            }
            if (*iter).i < 0
                || (*off.add((*iter).i as usize)).v != (*off.add(((*iter).i + 1) as usize)).u
            {
                if bgzf_seek(fp, (*off.add(((*iter).i + 1) as usize)).u as i64, 0) < 0 {
                    return -2;
                }
                (*iter).curr_off = bgzf_tell(fp);
            }
            (*iter).i += 1;
        }
        let ret = if let Some(readrec) = (*iter).readrec {
            readrec(fp, data, r, &mut tid, &mut beg, &mut end)
        } else {
            -1
        };
        if ret >= 0 {
            (*iter).curr_off = bgzf_tell(fp);
            if tid != (*iter).tid || beg >= (*iter).end {
                itr_set_finished(iter);
                return -1;
            }
            if end > (*iter).beg && (*iter).end > beg {
                (*iter).curr_tid = tid;
                (*iter).curr_beg = beg;
                (*iter).curr_end = end;
                return ret;
            }
        } else {
            itr_set_finished(iter);
            return ret;
        }
    }
}

unsafe fn bgzf_tell(fp: *const BGZF) -> u64 {
    (((*fp).block_address as u64) << 16) | ((*fp).block_offset as u64 & 0xffff)
}

unsafe fn itr_read_rest(iter: *const hts_itr_t) -> bool {
    ((*iter).bitfields & 1) != 0
}

unsafe fn itr_finished(iter: *const hts_itr_t) -> bool {
    ((*iter).bitfields & (1 << 1)) != 0
}

unsafe fn itr_is_cram(iter: *const hts_itr_t) -> bool {
    ((*iter).bitfields & (1 << 2)) != 0
}

unsafe fn itr_nocoor(iter: *const hts_itr_t) -> bool {
    ((*iter).bitfields & (1 << 3)) != 0
}

unsafe fn itr_set_finished(iter: *mut hts_itr_t) {
    (*iter).bitfields |= 1 << 1;
}

unsafe fn reg2bins_narrow(
    beg: hts_pos_t,
    mut end: hts_pos_t,
    itr: *mut hts_itr_t,
    min_shift: c_int,
    n_lvls: c_int,
    bidx: *const hts_idx_bidx_t,
) -> c_int {
    end -= 1;
    let mut s = min_shift + n_lvls * 3;
    let mut t = 0i32;
    for l in 0..=n_lvls {
        let b = t as hts_pos_t + (beg >> s);
        let e = t as hts_pos_t + (end >> s);
        let mut i = b;
        while i <= e {
            if kh_get_bin(bidx, i as u32) != (*bidx).n_buckets {
                *(*itr).bins.a.add((*itr).bins.n as usize) = i as c_int;
                (*itr).bins.n += 1;
            }
            i += 1;
        }
        s -= 3;
        t += 1 << ((l << 1) + l);
    }
    (*itr).bins.n
}

unsafe fn reg2bins_wide(
    beg: hts_pos_t,
    mut end: hts_pos_t,
    itr: *mut hts_itr_t,
    min_shift: c_int,
    n_lvls: c_int,
    bidx: *const hts_idx_bidx_t,
) -> c_int {
    end -= 1;
    let beg = beg.max(0);
    let max_shift = 3 * n_lvls + min_shift;
    for i in 0..(*bidx).n_buckets {
        if !kh_exist((*bidx).flags, i) {
            continue;
        }
        let bin = *(*bidx).keys.add(i as usize) as hts_pos_t;
        let level = hts_bin_level(bin as c_int);
        if level > n_lvls {
            continue;
        }
        let first = hts_bin_first(level) as hts_pos_t;
        let beg_at_level = first + (beg >> (max_shift - 3 * level));
        let end_at_level = first + (end >> (max_shift - 3 * level));
        if beg_at_level <= bin && bin <= end_at_level {
            *(*itr).bins.a.add((*itr).bins.n as usize) = bin as c_int;
            (*itr).bins.n += 1;
        }
    }
    (*itr).bins.n
}

unsafe fn reg2bins(
    beg: hts_pos_t,
    mut end: hts_pos_t,
    itr: *mut hts_itr_t,
    min_shift: c_int,
    n_lvls: c_int,
    bidx: *const hts_idx_bidx_t,
) -> c_int {
    let mut s = min_shift + n_lvls * 3;
    if end >= 1_i64 << s {
        end = 1_i64 << s;
    }
    if beg >= end {
        return 0;
    }
    let end1 = end - 1;
    let mut reg_bin_count = 0usize;
    for _ in 0..=n_lvls {
        reg_bin_count += ((end1 >> s) - (beg >> s) + 1) as usize;
        s -= 3;
    }
    let hash_bin_count = (*bidx).n_buckets as usize;
    let max_bins = reg_bin_count.min((*bidx).size as usize);
    if ((*itr).bins.m - (*itr).bins.n) < max_bins as c_int {
        if max_bins > c_int::MAX as usize {
            *crate::htslib_mini_rs::c_compat::__errno_location() =
                crate::htslib_mini_rs::c_compat::ENOMEM as c_int;
            return -1;
        }
        let new_m = max_bins + (*itr).bins.n as usize;
        let new_a = crate::htslib_mini_rs::c_compat::realloc(
            (*itr).bins.a.cast(),
            new_m as u64 * std::mem::size_of::<c_int>() as u64,
        )
        .cast::<c_int>();
        if new_a.is_null() {
            return -1;
        }
        (*itr).bins.a = new_a;
        (*itr).bins.m = new_m as c_int;
    }
    if reg_bin_count < hash_bin_count {
        reg2bins_narrow(beg, end, itr, min_shift, n_lvls, bidx)
    } else {
        reg2bins_wide(beg, end, itr, min_shift, n_lvls, bidx)
    }
}

unsafe fn hts_itr_off(idx: *const hts_idx_t, tid: c_int) -> u64 {
    match tid {
        HTS_IDX_START => {
            if idx.is_null() {
                return u64::MAX;
            }
            let mut off0 = u64::MAX;
            for i in 0..(*idx).n {
                let bidx = *(*idx).bidx.add(i as usize);
                if bidx.is_null() {
                    continue;
                }
                let k = kh_get_bin(bidx, meta_bin(idx));
                if k == (*bidx).n_buckets {
                    continue;
                }
                let off = (*(*(*bidx).vals.add(k as usize)).list).u;
                if off0 > off {
                    off0 = off;
                }
            }
            if off0 == u64::MAX && (*idx).n_no_coor != 0 {
                0
            } else {
                off0
            }
        }
        HTS_IDX_NOCOOR => {
            if idx.is_null() {
                return u64::MAX;
            }
            let mut off0 = u64::MAX;
            for i in 0..(*idx).n {
                let bidx = *(*idx).bidx.add(i as usize);
                if bidx.is_null() {
                    continue;
                }
                let k = kh_get_bin(bidx, meta_bin(idx));
                if k != (*bidx).n_buckets {
                    let off = (*(*(*bidx).vals.add(k as usize)).list).v;
                    if off0 == u64::MAX || off0 < off {
                        off0 = off;
                    }
                }
            }
            if off0 == u64::MAX && (*idx).n_no_coor != 0 {
                0
            } else {
                off0
            }
        }
        HTS_IDX_REST | HTS_IDX_NONE => 0,
        _ => u64::MAX,
    }
}

pub unsafe fn hts_itr_query(
    idx: *const hts_idx_t,
    tid: c_int,
    beg: hts_pos_t,
    end: hts_pos_t,
    readrec: hts_readrec_func,
) -> *mut hts_itr_t {
    if idx.is_null() && !(tid == HTS_IDX_REST || tid == HTS_IDX_NONE) {
        *crate::htslib_mini_rs::c_compat::__errno_location() =
            crate::htslib_mini_rs::c_compat::EINVAL as c_int;
        return std::ptr::null_mut();
    }

    let iter = crate::htslib_mini_rs::c_compat::calloc(1, std::mem::size_of::<hts_itr_t>() as u64)
        .cast::<hts_itr_t>();
    if iter.is_null() {
        return std::ptr::null_mut();
    }

    if tid < 0 {
        let off = hts_itr_off(idx, tid);
        if off == u64::MAX {
            crate::htslib_mini_rs::c_compat::free(iter.cast());
            return std::ptr::null_mut();
        }
        (*iter).bitfields |= 1;
        (*iter).curr_off = off;
        (*iter).readrec = readrec;
        if tid == HTS_IDX_NONE {
            itr_set_finished(iter);
        }
        return iter;
    }

    if tid >= (*idx).n || (*(*idx).bidx.add(tid as usize)).is_null() {
        itr_set_finished(iter);
        return iter;
    }

    let bidx = *(*idx).bidx.add(tid as usize);
    let beg = beg.max(0);
    if end < beg {
        crate::htslib_mini_rs::c_compat::free(iter.cast());
        return std::ptr::null_mut();
    }

    let meta_k = kh_get_bin(bidx, meta_bin(idx));
    let unmapped = if meta_k != (*bidx).n_buckets {
        (*(*bidx).vals.add(meta_k as usize)).list.add(1).read().v as u32
    } else {
        1
    };

    (*iter).tid = tid;
    (*iter).beg = beg;
    (*iter).end = end;
    (*iter).i = -1;
    (*iter).readrec = readrec;

    if (*bidx).size == 0 {
        itr_set_finished(iter);
        return iter;
    }

    let idx_maxpos = hts_bin_maxpos((*idx).min_shift, (*idx).n_lvls);
    if beg >= idx_maxpos {
        itr_set_finished(iter);
        return iter;
    }

    let rel_off = (beg >> (*idx).min_shift) as u32;
    let mut bin = (hts_bin_first((*idx).n_lvls) as u32).wrapping_add(rel_off);
    let mut k;
    loop {
        k = kh_get_bin(bidx, bin);
        if k != (*bidx).n_buckets {
            break;
        }
        let first = ((hts_bin_parent(bin as c_int) << 3) + 1) as u32;
        if bin > first {
            bin -= 1;
        } else {
            bin = hts_bin_parent(bin as c_int) as u32;
        }
        if bin == 0 {
            break;
        }
    }
    if bin == 0 {
        k = kh_get_bin(bidx, 0);
    }
    let mut min_off = if k != (*bidx).n_buckets {
        (*(*bidx).vals.add(k as usize)).loff
    } else {
        0
    };

    let lidx = (*idx).lidx.add(tid as usize);
    if !(*lidx).offset.is_null() && (rel_off as hts_pos_t) < (*lidx).n {
        let lin = *(*lidx).offset.add(rel_off as usize);
        if min_off < lin {
            min_off = lin;
        }
        if unmapped != 0 {
            let mut tmp_off = rel_off as i32 - 1;
            while tmp_off >= 0 {
                let off = *(*lidx).offset.add(tmp_off as usize);
                if off < min_off {
                    min_off = off;
                    break;
                }
                tmp_off -= 1;
            }
            if k != (*bidx).n_buckets
                && (min_off < (*(*bidx).vals.add(k as usize)).loff || tmp_off < 0)
            {
                min_off = (*(*bidx).vals.add(k as usize)).loff;
            }
        }
    } else if unmapped != 0 && k != (*bidx).n_buckets {
        min_off = (*(*bidx).vals.add(k as usize)).loff;
    }

    let max_off = if end <= idx_maxpos {
        let mut bin = (hts_bin_first((*idx).n_lvls) as hts_pos_t
            + ((end - 1) >> (*idx).min_shift)
            + 1) as u32;
        if bin >= (*idx).n_bins as u32 {
            bin = 0;
        }
        loop {
            while bin % 8 == 1 {
                bin = hts_bin_parent(bin as c_int) as u32;
            }
            if bin == 0 {
                break u64::MAX;
            }
            let k = kh_get_bin(bidx, bin);
            if k != (*bidx).n_buckets && (*(*bidx).vals.add(k as usize)).n > 0 {
                break (*(*(*bidx).vals.add(k as usize)).list).u;
            }
            bin = bin.wrapping_add(1);
        }
    } else {
        u64::MAX
    };

    if reg2bins(beg, end, iter, (*idx).min_shift, (*idx).n_lvls, bidx) < 0 {
        hts_itr_destroy(iter);
        return std::ptr::null_mut();
    }

    let mut n_off = 0usize;
    for i in 0..(*iter).bins.n {
        let k = kh_get_bin(bidx, *(*iter).bins.a.add(i as usize) as u32);
        if k != (*bidx).n_buckets {
            n_off += (*(*bidx).vals.add(k as usize)).n as usize;
        }
    }
    if n_off == 0 {
        itr_set_finished(iter);
        return iter;
    }

    let off = crate::htslib_mini_rs::c_compat::calloc(
        n_off as u64,
        std::mem::size_of::<hts_pair64_max_t>() as u64,
    )
    .cast::<hts_pair64_max_t>();
    if off.is_null() {
        hts_itr_destroy(iter);
        return std::ptr::null_mut();
    }

    n_off = 0;
    for i in 0..(*iter).bins.n {
        let k = kh_get_bin(bidx, *(*iter).bins.a.add(i as usize) as u32);
        if k == (*bidx).n_buckets {
            continue;
        }
        let p = (*bidx).vals.add(k as usize);
        for j in 0..(*p).n {
            let chunk = *(*p).list.add(j as usize);
            if chunk.v > min_off && chunk.u < max_off {
                (*off.add(n_off)).u = min_off.max(chunk.u);
                (*off.add(n_off)).v = max_off.min(chunk.v);
                (*off.add(n_off)).max = ((tid as u64) << 32) | j as u64;
                n_off += 1;
            }
        }
    }

    if n_off == 0 {
        crate::htslib_mini_rs::c_compat::free(off.cast());
        itr_set_finished(iter);
        return iter;
    }

    let off_slice = std::slice::from_raw_parts_mut(off, n_off);
    off_slice.sort_by(|a, b| a.u.cmp(&b.u).then_with(|| a.max.cmp(&b.max)));

    let mut l = 0usize;
    for i in 1..n_off {
        if off_slice[l].v < off_slice[i].v {
            l += 1;
            off_slice[l] = off_slice[i];
        }
    }
    n_off = l + 1;

    for i in 1..n_off {
        if off_slice[i - 1].v >= off_slice[i].u {
            off_slice[i - 1].v = off_slice[i].u;
        }
    }

    l = 0;
    for i in 1..n_off {
        if off_slice[l].v >> 16 == off_slice[i].u >> 16 {
            off_slice[l].v = off_slice[i].v;
        } else {
            l += 1;
            off_slice[l] = off_slice[i];
        }
    }
    n_off = l + 1;
    (*iter).n_off = n_off as c_int;
    (*iter).off = off;
    iter
}

pub unsafe fn hts_itr_multi_next(fd: *mut htsFile, iter: *mut hts_itr_t, r: *mut c_void) -> c_int {
    let mut tid = 0;
    let mut beg = 0;
    let mut end = 0;
    if iter.is_null() || itr_finished(iter) {
        return -1;
    }
    if itr_is_cram(iter) && !itr_read_rest(iter) {
        return hts_sys::hts_itr_multi_next(fd.cast(), iter.cast(), r);
    }
    let fp = if itr_is_cram(iter) {
        (*fd).fp.cram.cast::<c_void>()
    } else {
        (*fd).fp.bgzf.cast::<c_void>()
    };
    if itr_read_rest(iter) {
        if (*iter).curr_off != 0 {
            if let Some(seek) = (*iter).seek {
                if seek(fp, (*iter).curr_off as i64, 0) < 0 {
                    return -2;
                }
            } else {
                return -2;
            }
            (*iter).curr_off = 0;
        }
        let ret = if let Some(readrec) = (*iter).readrec {
            readrec(
                fp.cast::<BGZF>(),
                fd.cast(),
                r,
                &mut tid,
                &mut beg,
                &mut end,
            )
        } else {
            -1
        };
        if ret < 0 {
            itr_set_finished(iter);
        }
        (*iter).curr_tid = tid;
        (*iter).curr_beg = beg;
        (*iter).curr_end = end;
        return ret;
    }
    let mut ret;
    let mut next_range = false;

    loop {
        if next_range
            || (*iter).curr_off == 0
            || (*iter).i >= (*iter).n_off
            || (*iter).curr_off >= (*(*iter).off.add((*iter).i as usize)).v
            || ((*(*iter).off.add((*iter).i as usize)).max >> 32 == (*iter).curr_tid as u64
                && ((*(*iter).off.add((*iter).i as usize)).max & 0xffff_ffff)
                    < (*iter).curr_intv as u64)
        {
            loop {
                (*iter).i += 1;
                if (*iter).i >= (*iter).n_off {
                    break;
                }
                let off = *(*iter).off.add((*iter).i as usize);
                if !((*iter).curr_off >= off.v
                    || (off.max >> 32 == (*iter).curr_tid as u64
                        && (off.max & 0xffff_ffff) < (*iter).curr_intv as u64))
                {
                    break;
                }
            }

            if (*iter).i >= (*iter).n_off {
                if itr_nocoor(iter) {
                    if let Some(seek) = (*iter).seek {
                        if seek(fp, (*iter).nocoor_off as i64, 0) < 0 {
                            return -2;
                        }
                    } else {
                        return -2;
                    }
                    loop {
                        ret = if let Some(readrec) = (*iter).readrec {
                            readrec(
                                fp.cast::<BGZF>(),
                                fd.cast(),
                                r,
                                &mut tid,
                                &mut beg,
                                &mut end,
                            )
                        } else {
                            -1
                        };
                        if !(tid >= 0 && ret >= 0) {
                            break;
                        }
                    }
                    if ret < 0 {
                        itr_set_finished(iter);
                    } else {
                        (*iter).bitfields |= 1;
                    }
                    (*iter).curr_off = 0;
                    (*iter).curr_tid = tid;
                    (*iter).curr_beg = beg;
                    (*iter).curr_end = end;
                    return ret;
                }
                ret = -1;
                break;
            } else if (*iter).i < (*iter).n_off {
                let off = *(*iter).off.add((*iter).i as usize);
                if (*iter).curr_off < off.u || next_range {
                    (*iter).curr_off = off.u;
                    if let Some(seek) = (*iter).seek {
                        if seek(fp, (*iter).curr_off as i64, 0) < 0 {
                            return -2;
                        }
                    } else {
                        return -2;
                    }
                }
            }
        }

        ret = if let Some(readrec) = (*iter).readrec {
            readrec(
                fp.cast::<BGZF>(),
                fd.cast(),
                r,
                &mut tid,
                &mut beg,
                &mut end,
            )
        } else {
            -1
        };
        if ret < 0 {
            break;
        }

        (*iter).curr_off = if let Some(tell) = (*iter).tell {
            tell(fp) as u64
        } else {
            0
        };

        if tid != (*iter).curr_tid {
            let mut found = -1;
            for j in 0..(*iter).n_reg {
                if (*(*iter).reg_list.add(j as usize)).tid == tid {
                    found = j;
                    break;
                }
            }
            if found < 0 {
                continue;
            }
            (*iter).curr_reg = found;
            (*iter).curr_tid = tid;
            (*iter).curr_intv = 0;
        }

        let cr = (*iter).curr_reg;
        let ci = (*iter).curr_intv;
        let reg = (*iter).reg_list.add(cr as usize);
        let mut i = ci;
        while i < (*reg).count as c_int {
            let interval = *(*reg).intervals.add(i as usize);
            if end > interval.beg && interval.end > beg {
                (*iter).curr_beg = beg;
                (*iter).curr_end = end;
                (*iter).curr_intv = i;
                return ret;
            }
            if beg > interval.end {
                (*iter).curr_intv = i + 1;
            }
            if end < interval.beg {
                break;
            }
            i += 1;
        }
        next_range = false;
    }

    itr_set_finished(iter);
    ret
}

#[cfg(test)]
mod tests {
    use std::{
        ffi::c_void,
        mem::{align_of, size_of},
    };

    use super::*;

    #[test]
    fn public_hts_struct_layout_matches_htslib_abi_shape() {
        assert_eq!(size_of::<kstring_t>(), 24);
        assert_eq!(align_of::<kstring_t>(), 8);
        assert_eq!(size_of::<htsFormatVersion>(), 4);
        assert_eq!(align_of::<htsFormatVersion>(), 2);
        assert_eq!(size_of::<htsFormat>(), 32);
        assert_eq!(align_of::<htsFormat>(), 8);
        assert_eq!(size_of::<htsFilePtr>(), 8);
        assert_eq!(align_of::<htsFilePtr>(), 8);
        assert_eq!(size_of::<BGZF>(), 112);
        assert_eq!(align_of::<BGZF>(), 8);
        assert_eq!(size_of::<htsFile>(), 136);
        assert_eq!(align_of::<htsFile>(), 8);
        assert_eq!(size_of::<hts_pair64_t>(), 16);
        assert_eq!(align_of::<hts_pair64_t>(), 8);
        assert_eq!(size_of::<hts_pair64_max_t>(), 24);
        assert_eq!(align_of::<hts_pair64_max_t>(), 8);
        assert_eq!(size_of::<hts_pair_pos_t>(), 16);
        assert_eq!(align_of::<hts_pair_pos_t>(), 8);
        assert_eq!(size_of::<hts_reglist_t>(), 40);
        assert_eq!(align_of::<hts_reglist_t>(), 8);
        assert_eq!(size_of::<hts_idx_bins_t>(), 24);
        assert_eq!(align_of::<hts_idx_bins_t>(), 8);
        assert_eq!(size_of::<hts_idx_bidx_t>(), 40);
        assert_eq!(align_of::<hts_idx_bidx_t>(), 8);
        assert_eq!(size_of::<hts_idx_lidx_t>(), 24);
        assert_eq!(align_of::<hts_idx_lidx_t>(), 8);
        assert_eq!(size_of::<hts_idx_z_t>(), 80);
        assert_eq!(align_of::<hts_idx_z_t>(), 8);
        assert_eq!(size_of::<hts_idx_t>(), 160);
        assert_eq!(align_of::<hts_idx_t>(), 8);
        assert_eq!(size_of::<hts_itr_bins_t>(), 16);
        assert_eq!(align_of::<hts_itr_bins_t>(), 8);
        assert_eq!(size_of::<hts_itr_t>(), 144);
        assert_eq!(align_of::<hts_itr_t>(), 8);

        assert_eq!(std::mem::offset_of!(htsFile, lineno), 8);
        assert_eq!(std::mem::offset_of!(htsFile, line), 16);
        assert_eq!(std::mem::offset_of!(htsFile, fn_), 40);
        assert_eq!(std::mem::offset_of!(htsFile, fn_aux), 48);
        assert_eq!(std::mem::offset_of!(htsFile, fp), 56);
        assert_eq!(std::mem::offset_of!(htsFile, state), 64);
        assert_eq!(std::mem::offset_of!(htsFile, format), 72);
        assert_eq!(std::mem::offset_of!(htsFile, idx), 104);
        assert_eq!(std::mem::offset_of!(htsFile, fnidx), 112);
        assert_eq!(std::mem::offset_of!(htsFile, bam_header), 120);
        assert_eq!(std::mem::offset_of!(htsFile, filter), 128);
        assert_eq!(std::mem::offset_of!(BGZF, cache_size), 4);
        assert_eq!(std::mem::offset_of!(BGZF, block_length), 8);
        assert_eq!(std::mem::offset_of!(BGZF, block_offset), 16);
        assert_eq!(std::mem::offset_of!(BGZF, block_address), 24);
        assert_eq!(std::mem::offset_of!(hts_idx_t, fmt), 0);
        assert_eq!(std::mem::offset_of!(hts_idx_t, l_meta), 16);
        assert_eq!(std::mem::offset_of!(hts_idx_t, n_no_coor), 32);
        assert_eq!(std::mem::offset_of!(hts_idx_t, bidx), 40);
        assert_eq!(std::mem::offset_of!(hts_idx_t, lidx), 48);
        assert_eq!(std::mem::offset_of!(hts_idx_t, meta), 56);
        assert_eq!(std::mem::offset_of!(hts_idx_t, tbi_n), 64);
        assert_eq!(std::mem::offset_of!(hts_idx_t, z), 72);
        assert_eq!(std::mem::offset_of!(hts_idx_t, otf_fp), 152);

        assert_eq!(std::mem::offset_of!(hts_itr_t, tid), 4);
        assert_eq!(std::mem::offset_of!(hts_itr_t, n_off), 8);
        assert_eq!(std::mem::offset_of!(hts_itr_t, i), 12);
        assert_eq!(std::mem::offset_of!(hts_itr_t, n_reg), 16);
        assert_eq!(std::mem::offset_of!(hts_itr_t, beg), 24);
        assert_eq!(std::mem::offset_of!(hts_itr_t, end), 32);
        assert_eq!(std::mem::offset_of!(hts_itr_t, reg_list), 40);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_tid), 48);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_reg), 52);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_intv), 56);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_beg), 64);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_end), 72);
        assert_eq!(std::mem::offset_of!(hts_itr_t, curr_off), 80);
        assert_eq!(std::mem::offset_of!(hts_itr_t, nocoor_off), 88);
        assert_eq!(std::mem::offset_of!(hts_itr_t, off), 96);
        assert_eq!(std::mem::offset_of!(hts_itr_t, readrec), 104);
        assert_eq!(std::mem::offset_of!(hts_itr_t, seek), 112);
        assert_eq!(std::mem::offset_of!(hts_itr_t, tell), 120);
        assert_eq!(std::mem::offset_of!(hts_itr_t, bins), 128);
        assert_eq!(std::mem::offset_of!(hts_itr_bins_t, n), 0);
        assert_eq!(std::mem::offset_of!(hts_itr_bins_t, m), 4);
        assert_eq!(std::mem::offset_of!(hts_itr_bins_t, a), 8);
        assert_eq!(std::mem::offset_of!(hts_pair64_max_t, max), 16);
        assert_eq!(std::mem::offset_of!(hts_pair_pos_t, end), 8);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, reg), 0);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, intervals), 8);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, tid), 16);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, count), 20);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, min_beg), 24);
        assert_eq!(std::mem::offset_of!(hts_reglist_t, max_end), 32);
    }

    #[test]
    fn hts_inline_binning_and_endian_helpers_match_c_rules() {
        assert_eq!(hts_bin_first(0), 0);
        assert_eq!(hts_bin_first(1), 1);
        assert_eq!(hts_bin_first(5), 4681);
        assert_eq!(hts_bin_parent(9), 1);
        assert_eq!(hts_bin_level(0), 0);
        assert_eq!(hts_bin_level(4681), 5);
        assert_eq!(hts_bin_bot(4681, 5), 0);
        assert_eq!(hts_bin_maxpos(14, 5), 1_i64 << 29);
        assert_eq!(hts_reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(hts_reg2bin(0, 1_i64 << 29, 14, 5), 0);
        assert_eq!(ed_is_big(), if cfg!(target_endian = "big") { 1 } else { 0 });
        assert_eq!(ed_swap_2(0x1234), 0x3412);
        assert_eq!(ed_swap_4(0x1234_5678), 0x7856_3412);
        assert_eq!(ed_swap_8(0x0123_4567_89ab_cdef), 0xefcd_ab89_6745_2301);
        unsafe {
            let mut v2 = 0x1234u16;
            let mut v4 = 0x1234_5678u32;
            let mut v8 = 0x0123_4567_89ab_cdefu64;
            assert_eq!(
                ed_swap_2p((&mut v2 as *mut u16).cast()),
                (&mut v2 as *mut u16).cast()
            );
            assert_eq!(v2, 0x3412);
            assert_eq!(
                ed_swap_4p((&mut v4 as *mut u32).cast()),
                (&mut v4 as *mut u32).cast()
            );
            assert_eq!(v4, 0x7856_3412);
            assert_eq!(
                ed_swap_8p((&mut v8 as *mut u64).cast()),
                (&mut v8 as *mut u64).cast()
            );
            assert_eq!(v8, 0xefcd_ab89_6745_2301);
        }
    }

    #[test]
    fn hts_idx_destroy_frees_synthetic_bai_like_index() {
        unsafe {
            let idx = crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_t>() as u64)
                .cast::<hts_idx_t>();
            (*idx).fmt = 1;
            (*idx).m = 1;
            (*idx).bidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<*mut hts_idx_bidx_t>() as u64)
                    .cast();
            (*idx).lidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_lidx_t>() as u64)
                    .cast();
            (*idx).meta = crate::htslib_mini_rs::c_compat::calloc(2, 1).cast();

            let bidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_bidx_t>() as u64)
                    .cast::<hts_idx_bidx_t>();
            (*bidx).n_buckets = 1;
            (*bidx).flags =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<u32>() as u64).cast();
            (*bidx).keys =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<u32>() as u64).cast();
            (*bidx).vals =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_bins_t>() as u64)
                    .cast();
            (*(*bidx).vals).list =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_pair64_t>() as u64).cast();
            *(*idx).bidx = bidx;
            (*(*idx).lidx).offset =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<u64>() as u64).cast();

            hts_idx_destroy(idx);
        }
    }

    #[test]
    fn hts_itr_query_builds_bai_chunk_list_without_htslib_delegate() {
        unsafe {
            let idx = crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_t>() as u64)
                .cast::<hts_idx_t>();
            (*idx).fmt = HTS_FMT_BAI;
            (*idx).min_shift = 14;
            (*idx).n_lvls = 5;
            (*idx).n_bins = hts_bin_first(6);
            (*idx).n = 1;
            (*idx).m = 1;
            (*idx).bidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<*mut hts_idx_bidx_t>() as u64)
                    .cast();
            (*idx).lidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_lidx_t>() as u64)
                    .cast();

            let bidx =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_idx_bidx_t>() as u64)
                    .cast::<hts_idx_bidx_t>();
            (*bidx).n_buckets = 2;
            (*bidx).size = 1;
            (*bidx).n_occupied = 1;
            (*bidx).flags =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<u32>() as u64).cast();
            *(*bidx).flags = 2 << 2;
            (*bidx).keys =
                crate::htslib_mini_rs::c_compat::calloc(2, size_of::<u32>() as u64).cast();
            *(*bidx).keys = hts_bin_first(5) as u32;
            (*bidx).vals =
                crate::htslib_mini_rs::c_compat::calloc(2, size_of::<hts_idx_bins_t>() as u64)
                    .cast();
            let bin = (*bidx).vals;
            (*bin).n = 1;
            (*bin).m = 1;
            (*bin).loff = 90;
            (*bin).list =
                crate::htslib_mini_rs::c_compat::calloc(1, size_of::<hts_pair64_t>() as u64).cast();
            *(*bin).list = hts_pair64_t { u: 100, v: 200 };
            *(*idx).bidx = bidx;

            let iter = hts_itr_query(idx, 0, 10, 20, Some(synthetic_readrec));
            assert!(!iter.is_null());
            assert_eq!((*iter).tid, 0);
            assert_eq!((*iter).beg, 10);
            assert_eq!((*iter).end, 20);
            assert_eq!((*iter).i, -1);
            assert_eq!((*iter).n_off, 1);
            assert_eq!((*(*iter).off).u, 100);
            assert_eq!((*(*iter).off).v, 200);
            assert_eq!((*(*iter).off).max, 0);
            assert_ne!((*iter).bins.n, 0);
            hts_itr_destroy(iter);

            let iter = hts_itr_query(idx, 1, 10, 20, Some(synthetic_readrec));
            assert!(!iter.is_null());
            assert_ne!((*iter).bitfields & (1 << 1), 0);
            hts_itr_destroy(iter);

            let iter = hts_itr_query(
                std::ptr::null(),
                HTS_IDX_NONE,
                0,
                0,
                Some(synthetic_readrec),
            );
            assert!(!iter.is_null());
            assert_ne!((*iter).bitfields & 1, 0);
            assert_ne!((*iter).bitfields & (1 << 1), 0);
            assert_eq!((*iter).curr_off, 0);
            hts_itr_destroy(iter);

            hts_idx_destroy(idx);
        }
    }

    unsafe extern "C" fn synthetic_readrec(
        _fp: *mut BGZF,
        data: *mut c_void,
        _r: *mut c_void,
        tid: *mut c_int,
        beg: *mut hts_pos_t,
        end: *mut hts_pos_t,
    ) -> c_int {
        let calls = data.cast::<c_int>();
        if *calls == 0 {
            *calls += 1;
            *tid = 7;
            *beg = 11;
            *end = 13;
            42
        } else {
            -1
        }
    }

    unsafe extern "C" fn synthetic_multi_readrec(
        _fp: *mut BGZF,
        _data: *mut c_void,
        r: *mut c_void,
        tid: *mut c_int,
        beg: *mut hts_pos_t,
        end: *mut hts_pos_t,
    ) -> c_int {
        let calls = r.cast::<c_int>();
        if *calls == 0 {
            *calls += 1;
            *tid = 7;
            *beg = 11;
            *end = 13;
            42
        } else {
            -1
        }
    }

    unsafe extern "C" fn synthetic_seek(fp: *mut c_void, offset: i64, _where_: c_int) -> c_int {
        *fp.cast::<u64>() = offset as u64;
        0
    }

    unsafe extern "C" fn synthetic_tell(fp: *mut c_void) -> i64 {
        *fp.cast::<u64>() as i64
    }

    unsafe extern "C" fn synthetic_chunked_multi_readrec(
        fp: *mut BGZF,
        _data: *mut c_void,
        r: *mut c_void,
        tid: *mut c_int,
        beg: *mut hts_pos_t,
        end: *mut hts_pos_t,
    ) -> c_int {
        let calls = r.cast::<c_int>();
        match *calls {
            0 => {
                *calls += 1;
                *fp.cast::<u64>() = 110;
                *tid = 7;
                *beg = 0;
                *end = 5;
                11
            }
            1 => {
                *calls += 1;
                *fp.cast::<u64>() = 150;
                *tid = 7;
                *beg = 12;
                *end = 13;
                42
            }
            _ => -1,
        }
    }

    #[test]
    fn hts_itr_next_read_rest_matches_htslib_state_updates() {
        let mut iter = hts_itr_t {
            bitfields: 1,
            tid: 0,
            n_off: 0,
            i: 0,
            n_reg: 0,
            beg: 0,
            end: 0,
            reg_list: std::ptr::null_mut(),
            curr_tid: 0,
            curr_reg: 0,
            curr_intv: 0,
            curr_beg: 0,
            curr_end: 0,
            curr_off: 0,
            nocoor_off: 0,
            off: std::ptr::null_mut(),
            readrec: Some(synthetic_readrec),
            seek: None,
            tell: None,
            bins: hts_itr_bins_t {
                n: 0,
                m: 0,
                a: std::ptr::null_mut(),
            },
        };
        let mut calls = 0;
        unsafe {
            assert_eq!(
                hts_itr_next(
                    std::ptr::null_mut(),
                    &mut iter,
                    std::ptr::null_mut(),
                    (&mut calls as *mut c_int).cast()
                ),
                42
            );
            assert_eq!(iter.curr_tid, 7);
            assert_eq!(iter.curr_beg, 11);
            assert_eq!(iter.curr_end, 13);
            assert_eq!(iter.bitfields & (1 << 1), 0);

            assert_eq!(
                hts_itr_next(
                    std::ptr::null_mut(),
                    &mut iter,
                    std::ptr::null_mut(),
                    (&mut calls as *mut c_int).cast()
                ),
                -1
            );
            assert_ne!(iter.bitfields & (1 << 1), 0);
        }
    }

    #[test]
    fn hts_itr_multi_next_read_rest_matches_htslib_state_updates() {
        let mut fp = htsFile {
            bitfields: 1 << 4,
            padding_0: 0,
            lineno: 0,
            line: kstring_t {
                l: 0,
                m: 0,
                s: std::ptr::null_mut(),
            },
            fn_: std::ptr::null_mut(),
            fn_aux: std::ptr::null_mut(),
            fp: htsFilePtr {
                bgzf: std::ptr::null_mut(),
            },
            state: std::ptr::null_mut(),
            format: htsFormat {
                category: 0,
                format: HTS_FORMAT_BAM,
                version: htsFormatVersion { major: 0, minor: 0 },
                compression: 0,
                compression_level: 0,
                specific: std::ptr::null_mut(),
            },
            idx: std::ptr::null_mut(),
            fnidx: std::ptr::null(),
            bam_header: std::ptr::null_mut(),
            filter: std::ptr::null_mut(),
        };
        let mut iter = hts_itr_t {
            bitfields: 1,
            tid: 0,
            n_off: 0,
            i: 0,
            n_reg: 0,
            beg: 0,
            end: 0,
            reg_list: std::ptr::null_mut(),
            curr_tid: 0,
            curr_reg: 0,
            curr_intv: 0,
            curr_beg: 0,
            curr_end: 0,
            curr_off: 0,
            nocoor_off: 0,
            off: std::ptr::null_mut(),
            readrec: Some(synthetic_multi_readrec),
            seek: None,
            tell: None,
            bins: hts_itr_bins_t {
                n: 0,
                m: 0,
                a: std::ptr::null_mut(),
            },
        };
        let mut calls = 0;
        unsafe {
            assert_eq!(
                hts_itr_multi_next(&mut fp, &mut iter, (&mut calls as *mut c_int).cast()),
                42
            );
            assert_eq!(iter.curr_tid, 7);
            assert_eq!(iter.curr_beg, 11);
            assert_eq!(iter.curr_end, 13);
            assert_eq!(iter.bitfields & (1 << 1), 0);

            assert_eq!(
                hts_itr_multi_next(&mut fp, &mut iter, (&mut calls as *mut c_int).cast()),
                -1
            );
            assert_ne!(iter.bitfields & (1 << 1), 0);
        }
    }

    #[test]
    fn hts_itr_multi_next_chunked_bam_filters_against_region_intervals() {
        let mut fake_offset = 0u64;
        let mut fp = htsFile {
            bitfields: 1 << 4,
            padding_0: 0,
            lineno: 0,
            line: kstring_t {
                l: 0,
                m: 0,
                s: std::ptr::null_mut(),
            },
            fn_: std::ptr::null_mut(),
            fn_aux: std::ptr::null_mut(),
            fp: htsFilePtr {
                bgzf: (&mut fake_offset as *mut u64).cast::<BGZF>(),
            },
            state: std::ptr::null_mut(),
            format: htsFormat {
                category: 0,
                format: HTS_FORMAT_BAM,
                version: htsFormatVersion { major: 0, minor: 0 },
                compression: 0,
                compression_level: 0,
                specific: std::ptr::null_mut(),
            },
            idx: std::ptr::null_mut(),
            fnidx: std::ptr::null(),
            bam_header: std::ptr::null_mut(),
            filter: std::ptr::null_mut(),
        };
        let mut intervals = [hts_pair_pos_t { beg: 10, end: 20 }];
        let mut reg_list = [hts_reglist_t {
            reg: std::ptr::null(),
            intervals: intervals.as_mut_ptr(),
            tid: 7,
            count: 1,
            min_beg: 10,
            max_end: 20,
        }];
        let mut off = [hts_pair64_max_t {
            u: 100,
            v: 200,
            max: 7u64 << 32,
        }];
        let mut iter = hts_itr_t {
            bitfields: 1 << 4,
            tid: 0,
            n_off: 1,
            i: -1,
            n_reg: 1,
            beg: 0,
            end: 0,
            reg_list: reg_list.as_mut_ptr(),
            curr_tid: 7,
            curr_reg: 0,
            curr_intv: 0,
            curr_beg: 0,
            curr_end: 0,
            curr_off: 0,
            nocoor_off: 0,
            off: off.as_mut_ptr(),
            readrec: Some(synthetic_chunked_multi_readrec),
            seek: Some(synthetic_seek),
            tell: Some(synthetic_tell),
            bins: hts_itr_bins_t {
                n: 0,
                m: 0,
                a: std::ptr::null_mut(),
            },
        };
        let mut calls = 0;
        unsafe {
            assert_eq!(
                hts_itr_multi_next(&mut fp, &mut iter, (&mut calls as *mut c_int).cast()),
                42
            );
            assert_eq!(calls, 2);
            assert_eq!(iter.curr_off, 150);
            assert_eq!(iter.curr_tid, 7);
            assert_eq!(iter.curr_beg, 12);
            assert_eq!(iter.curr_end, 13);
            assert_eq!(iter.curr_intv, 0);

            assert_eq!(
                hts_itr_multi_next(&mut fp, &mut iter, (&mut calls as *mut c_int).cast()),
                -1
            );
            assert_ne!(iter.bitfields & (1 << 1), 0);
        }
    }
}

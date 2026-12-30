//! Rust translation of cellsnp-lite: pileup of expressed alleles in
//! single-cell or bulk alignment files.
//!
//! Functions and types keep the names of the C sources. Text that comes from
//! files or the command line is held in "mirror" strings, in which every byte
//! is one `char`, so that any input survives unchanged.
#![deny(unsafe_code)]
#![allow(
    dead_code,
    non_camel_case_types,
    non_snake_case,
    non_upper_case_globals,
    unused_variables
)]

use std::borrow::Cow;
use std::collections::HashMap;
use std::fs::{remove_file as unlink_path, File};
use std::io::{ErrorKind, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicI32, Ordering};
use std::sync::Arc;

/// Unlike the macro of the standard library, which this replaces in the whole
/// crate, it does not panic if stderr cannot be written, e.g. to a full disk.
macro_rules! eprintln {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let mut line = format!($($arg)*);
        line.push('\n');
        // One write per message, as threads have to wait for each other.
        let _ = std::io::stderr().write_all(line.as_bytes());
    }};
}

mod aln;
mod csp_fetch;
mod csp_pileup;
mod filter;
mod jfile;
mod mplp;
mod run;
mod thpool;

pub use csp_fetch::{csp_fetch, csp_fetch_core, fetch_read, fetch_snp};
pub use csp_pileup::{csp_pileup, csp_pileup_core, mp_func, pileup_read, pileup_snp};
pub use jfile::*;
pub use mplp::*;
pub use run::csp_bam_fs;
pub use thpool::*;

/// The largest number of reads to use per file and site. A negative `max_depth`
/// is no limit; `check_args` sets the limit for 0 as well.
pub(crate) fn depth_limit(gs: &global_settings) -> usize {
    usize::try_from(gs.max_depth).unwrap_or(usize::MAX)
}

/// An argument or a name from a file as text for messages.
pub(crate) fn shown(s: &str) -> String {
    String::from_utf8_lossy(&mirror_bytes(s)).into_owned()
}

/// The bytes of a mirror string up to its first NUL.
#[inline]
pub(crate) fn mirror_bytes(s: &str) -> Cow<'_, [u8]> {
    let b = s.as_bytes();
    if b.is_ascii() {
        Cow::Borrowed(&b[..b.iter().position(|&c| c == 0).unwrap_or(b.len())])
    } else {
        Cow::Owned(
            s.chars()
                .take_while(|&c| c != '\0')
                .map(|c| c as u8)
                .collect(),
        )
    }
}

/// `s` up to its first NUL.
pub(crate) fn trim_nul(s: &str) -> &str {
    s.split('\0').next().unwrap_or_default()
}

/// Reads a whole text file, decompressing it if necessary.
fn read_hts_text_bytes(path: &Path) -> std::io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    aln::sam::open_text(path)?.read_to_end(&mut bytes)?;
    Ok(bytes)
}

#[cfg(unix)]
fn path_bytes(path: &Path) -> std::borrow::Cow<'_, [u8]> {
    use std::os::unix::ffi::OsStrExt;
    std::borrow::Cow::Borrowed(path.as_os_str().as_bytes())
}

#[cfg(not(unix))]
fn path_bytes(path: &Path) -> std::borrow::Cow<'_, [u8]> {
    std::borrow::Cow::Owned(path.to_string_lossy().into_owned().into_bytes())
}

#[cfg(unix)]
fn path_from_bytes(bytes: &[u8]) -> PathBuf {
    use std::os::unix::ffi::OsStringExt;
    PathBuf::from(std::ffi::OsString::from_vec(bytes.to_vec()))
}

#[cfg(not(unix))]
fn path_from_bytes(bytes: &[u8]) -> PathBuf {
    PathBuf::from(String::from_utf8_lossy(bytes).into_owned())
}

fn truncate_nul_path(path: &Path) -> PathBuf {
    let bytes = path_bytes(path);
    let n = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
    path_from_bytes(&bytes[..n])
}

pub type hts_pos_t = i64;
pub type khiter_t = usize;
pub type qual_t = i8;
pub type mtx_value_t = usize;
pub type mtx_iter_t = i32;
pub type mtx_value_func_t = fn(&mut csp_mplp_t, &mut csp_plp_t) -> mtx_value_t;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct option {
    pub name: Option<&'static str>,
    pub has_arg: i32,
    pub flag: Option<i32>,
    pub val: i32,
}

pub const DEBUG: i32 = 0;
pub const VERBOSE: i32 = 1;
pub const DEVELOP: i32 = 0;
pub const CSP_FIT_MULTI_SMP: i32 = 1;
pub const CSP_NAME: &str = "cellsnp-lite";
pub const CSP_VERSION: &str = "1.2.4";
pub const CSP_AUTHOR: &str = "xianjie5@connect.hku.hk";
pub const CSP_CHROM_ALL: [&str; 22] = [
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17",
    "18", "19", "20", "21", "22",
];
pub const CSP_NCHROM: i32 = 22;
pub const CSP_CELL_TAG: &str = "CB";
pub const CSP_UMI_TAG: &str = "Auto";
pub const CSP_NTHREAD: i32 = 1;
pub const CSP_MIN_COUNT: i32 = 20;
pub const CSP_MIN_MAF: f64 = 0.0;
pub const CSP_MIN_LEN: i32 = 30;
pub const CSP_MIN_MAPQ: i32 = 20;
pub const BAM_FPAIRED: i32 = 0x1;
pub const BAM_FPROPER_PAIR: i32 = 0x2;
pub const BAM_FUNMAP: i32 = 0x4;
pub const BAM_FMUNMAP: i32 = 0x8;
pub const BAM_FREVERSE: i32 = 0x10;
pub const BAM_FMREVERSE: i32 = 0x20;
pub const BAM_FREAD1: i32 = 0x40;
pub const BAM_FREAD2: i32 = 0x80;
pub const BAM_FSECONDARY: i32 = 0x100;
pub const BAM_FQCFAIL: i32 = 0x200;
pub const BAM_FDUP: i32 = 0x400;
pub const BAM_FSUPPLEMENTARY: i32 = 0x800;
pub const BAM_FLAG_NAMES: [(&str, i32); 12] = [
    ("PAIRED", BAM_FPAIRED),
    ("PROPER_PAIR", BAM_FPROPER_PAIR),
    ("UNMAP", BAM_FUNMAP),
    ("MUNMAP", BAM_FMUNMAP),
    ("REVERSE", BAM_FREVERSE),
    ("MREVERSE", BAM_FMREVERSE),
    ("READ1", BAM_FREAD1),
    ("READ2", BAM_FREAD2),
    ("SECONDARY", BAM_FSECONDARY),
    ("QCFAIL", BAM_FQCFAIL),
    ("DUP", BAM_FDUP),
    ("SUPPLEMENTARY", BAM_FSUPPLEMENTARY),
];
pub const CSP_MAX_SAM_FLAG: i32 = 4096;
pub const CSP_MAX_FLAG_WITH_UMI: i32 = CSP_MAX_SAM_FLAG;
pub const CSP_MAX_FLAG_WITHOUT_UMI: i32 = 255;
pub const CSP_EXCL_FMASK_UMI: i32 = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL;
pub const CSP_EXCL_FMASK_NOUMI: i32 = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP;
pub const CSP_INCL_FMASK: i32 = 0;
pub const CSP_MAX_DEPTH: i32 = 0;
pub const CSP_MAX_PILEUP: i32 = 0;
pub const CSP_NO_ORPHAN: i32 = 1;
pub const CSP_TMP_ZIP: i32 = 1;
pub const TP_EUNDEF: i32 = 1;
pub const TP_EMFILE: i32 = 1 << 1;
pub const TP_MAX_OPEN: i32 = 1024;
pub const JF_GZIP: i32 = 1;
pub const JF_BGZIP: i32 = 2;
pub const JF_ZIP_TYPE: i32 = JF_BGZIP;
pub const THPOOL_DEBUG: i32 = 0;
pub const TMP_BUFSIZE: usize = 1_048_576;
pub const INT_MAX: i32 = i32::MAX;
pub const EOF: i32 = -1;
pub const no_argument: i32 = 0;
pub const required_argument: i32 = 1;
pub const BAM_CIGAR_MASK: i32 = 0x0f;
pub const BAM_CIGAR_SHIFT: i32 = 4;
pub const BAM_CMATCH: i32 = 0;
pub const BAM_CINS: i32 = 1;
pub const BAM_CDEL: i32 = 2;
pub const BAM_CREF_SKIP: i32 = 3;
pub const BAM_CSOFT_CLIP: i32 = 4;
pub const BAM_CHARD_CLIP: i32 = 5;
pub const BAM_CPAD: i32 = 6;
pub const BAM_CEQUAL: i32 = 7;
pub const BAM_CDIFF: i32 = 8;
pub const BAM_CBACK: i32 = 9;
pub const csp_nt5_str: &[u8; 5] = b"ACGTN";
pub const seq_nt16_str: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
pub const seq_nt16_int: [i8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
pub const seq_nt16_table: [i8; 256] = build_seq_nt16_table();
pub const CSP_NT5_STR: &[u8; 5] = csp_nt5_str;
pub const SEQ_NT16_STR: &[u8; 16] = seq_nt16_str;
pub const CSP_OUT_VCF_CELLS: &str = "cellSNP.cells.vcf";
pub const CSP_OUT_VCF_BASE: &str = "cellSNP.base.vcf";
pub const CSP_OUT_SAMPLES: &str = "cellSNP.samples.tsv";
pub const CSP_OUT_MTX_AD: &str = "cellSNP.tag.AD.mtx";
pub const CSP_OUT_MTX_DP: &str = "cellSNP.tag.DP.mtx";
pub const CSP_OUT_MTX_OTH: &str = "cellSNP.tag.OTH.mtx";
pub const CSP_MTX_HEADER: &str = "%%MatrixMarket matrix coordinate integer general\n%\n";
pub const csp_plp_gt: [&str; 3] = ["0/0", "1/0", "1/1"];
pub const CSP_VCF_BASE_HEADER: &str = concat!(
    "##fileformat=VCFv4.2\n",
    "##source=cellSNP_v1.2.4\n",
    "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    "##FILTER=<ID=.,Description=\"Filter info not available\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"total counts for ALT and REF\">\n",
    "##INFO=<ID=AD,Number=1,Type=Integer,Description=\"total counts for ALT\">\n",
    "##INFO=<ID=OTH,Number=1,Type=Integer,Description=\"total counts for other bases from REF and ALT\">\n"
);
pub const CSP_VCF_CELLS_HEADER: &str = concat!(
    "##fileformat=VCFv4.2\n",
    "##source=cellSNP_v1.2.4\n",
    "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    "##FILTER=<ID=.,Description=\"Filter info not available\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"total counts for ALT and REF\">\n",
    "##INFO=<ID=AD,Number=1,Type=Integer,Description=\"total counts for ALT\">\n",
    "##INFO=<ID=OTH,Number=1,Type=Integer,Description=\"total counts for other bases from REF and ALT\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"List of Phred-scaled genotype likelihoods\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"total counts for ALT and REF\">\n",
    "##FORMAT=<ID=AD,Number=1,Type=Integer,Description=\"total counts for ALT\">\n",
    "##FORMAT=<ID=OTH,Number=1,Type=Integer,Description=\"total counts for other bases from REF and ALT\">\n",
    "##FORMAT=<ID=ALL,Number=5,Type=Integer,Description=\"total counts for all bases in order of A,C,G,T,N\">\n"
);
pub const CSP_VCF_CONTIG: &str = concat!(
    "##contig=<ID=1>\n##contig=<ID=2>\n##contig=<ID=3>\n##contig=<ID=4>\n##contig=<ID=5>\n",
    "##contig=<ID=6>\n##contig=<ID=7>\n##contig=<ID=8>\n##contig=<ID=9>\n##contig=<ID=10>\n",
    "##contig=<ID=11>\n##contig=<ID=12>\n##contig=<ID=13>\n##contig=<ID=14>\n##contig=<ID=15>\n",
    "##contig=<ID=16>\n##contig=<ID=17>\n##contig=<ID=18>\n##contig=<ID=19>\n##contig=<ID=20>\n",
    "##contig=<ID=21>\n##contig=<ID=22>\n##contig=<ID=X>\n##contig=<ID=Y>\n"
);
pub const CSP_VCF_CELLS_CONTIG: &str = CSP_VCF_CONTIG;
pub const CSP_VCF_BASE_CONTIG: &str = CSP_VCF_CONTIG;
pub const cellsnp_getopt_short_opts: &str = "hVs:S:O:R:T:b:i:I:p:f:";

pub const lopts: [option; 59] = [
    option {
        name: Some("help"),
        has_arg: no_argument,
        flag: None,
        val: b'h' as i32,
    },
    option {
        name: Some("version"),
        has_arg: no_argument,
        flag: None,
        val: b'V' as i32,
    },
    option {
        name: Some("samFile"),
        has_arg: required_argument,
        flag: None,
        val: b's' as i32,
    },
    option {
        name: Some("samfile"),
        has_arg: required_argument,
        flag: None,
        val: b's' as i32,
    },
    option {
        name: Some("samFileList"),
        has_arg: required_argument,
        flag: None,
        val: b'S' as i32,
    },
    option {
        name: Some("samfilelist"),
        has_arg: required_argument,
        flag: None,
        val: b'S' as i32,
    },
    option {
        name: Some("outDir"),
        has_arg: required_argument,
        flag: None,
        val: b'O' as i32,
    },
    option {
        name: Some("outdir"),
        has_arg: required_argument,
        flag: None,
        val: b'O' as i32,
    },
    option {
        name: Some("regionsVCF"),
        has_arg: required_argument,
        flag: None,
        val: b'R' as i32,
    },
    option {
        name: Some("regionsvcf"),
        has_arg: required_argument,
        flag: None,
        val: b'R' as i32,
    },
    option {
        name: Some("targetsVCF"),
        has_arg: required_argument,
        flag: None,
        val: b'T' as i32,
    },
    option {
        name: Some("targetsvcf"),
        has_arg: required_argument,
        flag: None,
        val: b'T' as i32,
    },
    option {
        name: Some("barcodeFile"),
        has_arg: required_argument,
        flag: None,
        val: b'b' as i32,
    },
    option {
        name: Some("barcodefile"),
        has_arg: required_argument,
        flag: None,
        val: b'b' as i32,
    },
    option {
        name: Some("sampleList"),
        has_arg: required_argument,
        flag: None,
        val: b'i' as i32,
    },
    option {
        name: Some("samplelist"),
        has_arg: required_argument,
        flag: None,
        val: b'i' as i32,
    },
    option {
        name: Some("sampleIDs"),
        has_arg: required_argument,
        flag: None,
        val: b'I' as i32,
    },
    option {
        name: Some("sampleids"),
        has_arg: required_argument,
        flag: None,
        val: b'I' as i32,
    },
    option {
        name: Some("nproc"),
        has_arg: required_argument,
        flag: None,
        val: b'p' as i32,
    },
    option {
        name: Some("refseq"),
        has_arg: required_argument,
        flag: None,
        val: b'f' as i32,
    },
    option {
        name: Some("chrom"),
        has_arg: required_argument,
        flag: None,
        val: 1,
    },
    option {
        name: Some("allContigs"),
        has_arg: no_argument,
        flag: None,
        val: 19,
    },
    option {
        name: Some("allcontigs"),
        has_arg: no_argument,
        flag: None,
        val: 19,
    },
    option {
        name: Some("cellTAG"),
        has_arg: required_argument,
        flag: None,
        val: 2,
    },
    option {
        name: Some("celltag"),
        has_arg: required_argument,
        flag: None,
        val: 2,
    },
    option {
        name: Some("UMItag"),
        has_arg: required_argument,
        flag: None,
        val: 3,
    },
    option {
        name: Some("umitag"),
        has_arg: required_argument,
        flag: None,
        val: 3,
    },
    option {
        name: Some("minCOUNT"),
        has_arg: required_argument,
        flag: None,
        val: 4,
    },
    option {
        name: Some("minCount"),
        has_arg: required_argument,
        flag: None,
        val: 4,
    },
    option {
        name: Some("mincount"),
        has_arg: required_argument,
        flag: None,
        val: 4,
    },
    option {
        name: Some("minMAF"),
        has_arg: required_argument,
        flag: None,
        val: 5,
    },
    option {
        name: Some("minMaf"),
        has_arg: required_argument,
        flag: None,
        val: 5,
    },
    option {
        name: Some("minmaf"),
        has_arg: required_argument,
        flag: None,
        val: 5,
    },
    option {
        name: Some("doubletGL"),
        has_arg: no_argument,
        flag: None,
        val: 6,
    },
    option {
        name: Some("doubletGl"),
        has_arg: no_argument,
        flag: None,
        val: 6,
    },
    option {
        name: Some("doubletgl"),
        has_arg: no_argument,
        flag: None,
        val: 6,
    },
    option {
        name: Some("minLEN"),
        has_arg: required_argument,
        flag: None,
        val: 8,
    },
    option {
        name: Some("minLen"),
        has_arg: required_argument,
        flag: None,
        val: 8,
    },
    option {
        name: Some("minlen"),
        has_arg: required_argument,
        flag: None,
        val: 8,
    },
    option {
        name: Some("minMAPQ"),
        has_arg: required_argument,
        flag: None,
        val: 9,
    },
    option {
        name: Some("minMapq"),
        has_arg: required_argument,
        flag: None,
        val: 9,
    },
    option {
        name: Some("minmapq"),
        has_arg: required_argument,
        flag: None,
        val: 9,
    },
    option {
        name: Some("genotype"),
        has_arg: no_argument,
        flag: None,
        val: 11,
    },
    option {
        name: Some("gzip"),
        has_arg: no_argument,
        flag: None,
        val: 12,
    },
    option {
        name: Some("printSkipSNPs"),
        has_arg: no_argument,
        flag: None,
        val: 13,
    },
    option {
        name: Some("printskipsnps"),
        has_arg: no_argument,
        flag: None,
        val: 13,
    },
    option {
        name: Some("inclFLAG"),
        has_arg: required_argument,
        flag: None,
        val: 14,
    },
    option {
        name: Some("inclflag"),
        has_arg: required_argument,
        flag: None,
        val: 14,
    },
    option {
        name: Some("exclFLAG"),
        has_arg: required_argument,
        flag: None,
        val: 15,
    },
    option {
        name: Some("exclflag"),
        has_arg: required_argument,
        flag: None,
        val: 15,
    },
    option {
        name: Some("countORPHAN"),
        has_arg: no_argument,
        flag: None,
        val: 16,
    },
    option {
        name: Some("countorphan"),
        has_arg: no_argument,
        flag: None,
        val: 16,
    },
    option {
        name: Some("maxDEPTH"),
        has_arg: required_argument,
        flag: None,
        val: 17,
    },
    option {
        name: Some("maxDepth"),
        has_arg: required_argument,
        flag: None,
        val: 17,
    },
    option {
        name: Some("maxdepth"),
        has_arg: required_argument,
        flag: None,
        val: 17,
    },
    option {
        name: Some("maxMEM"),
        has_arg: required_argument,
        flag: None,
        val: 18,
    },
    option {
        name: Some("maxMem"),
        has_arg: required_argument,
        flag: None,
        val: 18,
    },
    option {
        name: Some("maxmem"),
        has_arg: required_argument,
        flag: None,
        val: 18,
    },
    option {
        name: None,
        has_arg: 0,
        flag: None,
        val: 0,
    },
];

const fn build_seq_nt16_table() -> [i8; 256] {
    let mut table = [15_i8; 256];
    table[b'A' as usize] = 1;
    table[b'a' as usize] = 1;
    table[b'C' as usize] = 2;
    table[b'c' as usize] = 2;
    table[b'M' as usize] = 3;
    table[b'm' as usize] = 3;
    table[b'G' as usize] = 4;
    table[b'g' as usize] = 4;
    table[b'R' as usize] = 5;
    table[b'r' as usize] = 5;
    table[b'S' as usize] = 6;
    table[b's' as usize] = 6;
    table[b'V' as usize] = 7;
    table[b'v' as usize] = 7;
    table[b'T' as usize] = 8;
    table[b't' as usize] = 8;
    table[b'W' as usize] = 9;
    table[b'w' as usize] = 9;
    table[b'Y' as usize] = 10;
    table[b'y' as usize] = 10;
    table[b'H' as usize] = 11;
    table[b'h' as usize] = 11;
    table[b'K' as usize] = 12;
    table[b'k' as usize] = 12;
    table[b'D' as usize] = 13;
    table[b'd' as usize] = 13;
    table[b'B' as usize] = 14;
    table[b'b' as usize] = 14;
    table[b'N' as usize] = 15;
    table[b'n' as usize] = 15;
    table
}

pub fn min2<T: PartialOrd + Copy>(a: T, b: T) -> T {
    if a < b {
        a
    } else {
        b
    }
}

pub fn max2<T: PartialOrd + Copy>(a: T, b: T) -> T {
    if a > b {
        a
    } else {
        b
    }
}

pub fn get_cigar_op(c: i32) -> i32 {
    c & BAM_CIGAR_MASK
}

pub fn get_cigar_len(c: i32) -> i32 {
    ((c as u32) >> BAM_CIGAR_SHIFT) as i32
}

pub fn seq_nt16_char2idx(c: i32) -> i8 {
    seq_nt16_table[c as u8 as usize]
}

pub fn seq_nt16_idx2int(i: i32) -> i8 {
    if (0..seq_nt16_int.len() as i32).contains(&i) {
        seq_nt16_int[i as usize]
    } else {
        -1
    }
}

pub fn seq_nt16_char2int(c: i32) -> i8 {
    seq_nt16_idx2int(seq_nt16_char2idx(c) as i32)
}

pub fn seq_nt16_int2char(i: i32) -> i8 {
    usize::try_from(i)
        .ok()
        .and_then(|i| csp_nt5_str.get(i))
        .map_or(b'N' as i8, |&b| b as i8)
}

pub fn bam_seq_idx2base(i: i32) -> i8 {
    seq_nt16_str[(i & 0xf) as usize] as i8
}

pub fn bam_seq_qual2char(i: i8) -> i8 {
    i.wrapping_add(33)
}

pub fn safe_strdup(s: Option<&str>) -> Option<String> {
    s.map(|v| v.chars().take_while(|&ch| ch != '\0').collect())
}

pub fn c_strlen(s: &str) -> usize {
    s.chars().take_while(|&ch| ch != '\0').count()
}

pub fn c_strcmp(x: &str, y: &str) -> i32 {
    let mut xi = x.chars().map(|ch| ch as u8);
    let mut yi = y.chars().map(|ch| ch as u8);
    loop {
        let a = xi.next().unwrap_or(0);
        let b = yi.next().unwrap_or(0);
        if a == 0 || b == 0 || a != b {
            return a as i32 - b as i32;
        }
    }
}

pub fn c_strncmp(x: &str, y: &str, n: usize) -> i32 {
    let mut xi = x.chars().map(|ch| ch as u8);
    let mut yi = y.chars().map(|ch| ch as u8);
    for _ in 0..n {
        let a = xi.next().unwrap_or(0);
        let b = yi.next().unwrap_or(0);
        if a == 0 || b == 0 || a != b {
            return a as i32 - b as i32;
        }
    }
    0
}

pub fn use_barcodes(gs: &global_settings) -> bool {
    gs.cell_tag.is_some()
}

pub fn has_barcodes(gs: &global_settings) -> bool {
    gs.barcodes_present || !gs.barcodes.is_empty()
}

pub fn use_sid(gs: &global_settings) -> bool {
    gs.sample_ids_present || !gs.sample_ids.is_empty()
}

pub fn has_chroms(gs: &global_settings) -> bool {
    gs.chroms_present || !gs.chroms.is_empty()
}

pub fn has_in_fns(gs: &global_settings) -> bool {
    gs.in_fns_present || !gs.in_fns.is_empty()
}

pub fn use_umi(gs: &global_settings) -> bool {
    gs.umi_tag.is_some()
}

pub fn use_target(gs: &global_settings) -> bool {
    gs.is_target
}

/// `isspace` in the C locale, which includes the vertical tab.
fn is_c_space(b: u8) -> bool {
    b.is_ascii_whitespace() || b == 0x0b
}

pub fn bam_str2flag(v: &str) -> Option<i32> {
    let v: String = v.chars().take_while(|&ch| ch != '\0').collect();
    let bytes: Vec<u8> = v.chars().map(|ch| ch as u8).collect();
    let mut start = 0usize;
    while start < bytes.len() && is_c_space(bytes[start]) {
        start += 1;
    }
    let mut end = start;
    if end < bytes.len() && matches!(bytes[end], b'+' | b'-') {
        end += 1;
    }
    let mut radix = 10;
    let mut hex_zero_prefix = false;
    if end + 1 < bytes.len() && bytes[end] == b'0' && matches!(bytes[end + 1], b'x' | b'X') {
        radix = 16;
        hex_zero_prefix = true;
        end += 2;
    } else if end < bytes.len() && bytes[end] == b'0' {
        radix = 8;
        end += 1;
    }
    let digits_start = end;
    while end < bytes.len() {
        let c = bytes[end] as char;
        if c.is_digit(radix) {
            end += 1;
        } else {
            break;
        }
    }
    if end > digits_start
        || (radix == 8 && digits_start == end && start < bytes.len())
        || (hex_zero_prefix && digits_start == end)
    {
        let sign = if bytes[start] == b'-' { -1_i64 } else { 1_i64 };
        let mut value = 0_u128;
        let mut j = digits_start;
        while j < end {
            let d = match bytes[j] {
                b'0'..=b'9' => bytes[j] - b'0',
                b'a'..=b'f' => bytes[j] - b'a' + 10,
                b'A'..=b'F' => bytes[j] - b'A' + 10,
                _ => return None,
            };
            value = value
                .saturating_mul(radix as u128)
                .saturating_add(d as u128);
            j += 1;
        }
        // Numbers that do not fit are errors; C lets them wrap around.
        let value = i64::try_from(value).ok()?;
        return i32::try_from(sign * value).ok();
    }
    if v.is_empty() {
        return Some(0);
    }
    let mut mask = 0;
    for item in v.split(',') {
        let Some((_, bit)) = BAM_FLAG_NAMES
            .iter()
            .find(|(name, _)| item.eq_ignore_ascii_case(name))
        else {
            return None;
        };
        mask |= *bit;
    }
    Some(mask)
}

pub fn bam_flag2str(flag: i32) -> String {
    let mut parts = Vec::new();
    for (name, mask) in BAM_FLAG_NAMES {
        if flag & mask != 0 {
            parts.push(name);
        }
    }
    parts.join(",")
}

pub fn get_sum_of_arr_i32(a: &[i32], n: i32) -> i32 {
    let mut sum = 0i32;
    for &v in a.iter().take(n.max(0) as usize) {
        sum = sum.wrapping_add(v);
    }
    sum
}

pub fn get_sum_of_arr_usize(a: &[usize], n: i32) -> usize {
    let mut sum = 0usize;
    for &v in a.iter().take(n.max(0) as usize) {
        sum = sum.wrapping_add(v);
    }
    sum
}

pub fn get_sum_of_arr_f64(a: &[f64], n: i32) -> f64 {
    let mut sum = 0.0;
    for &v in a.iter().take(n.max(0) as usize) {
        sum += v;
    }
    sum
}

/// Index of the first maximum of the first `n` elements, -1 if there are none.
fn idx_of_max<T: PartialOrd>(a: &[T], n: i32) -> i32 {
    let mut j = 0;
    let a = &a[..a.len().min(n.max(0) as usize)];
    for (i, v) in a.iter().enumerate() {
        if *v > a[j] {
            j = i;
        }
    }
    if a.is_empty() {
        -1
    } else {
        j as i32
    }
}

pub fn get_idx_of_max_i32(a: &[i32], n: i32) -> i32 {
    idx_of_max(a, n)
}

pub fn get_idx_of_max_usize(a: &[usize], n: i32) -> i32 {
    idx_of_max(a, n)
}

pub fn get_idx_of_max_f64(a: &[f64], n: i32) -> i32 {
    idx_of_max(a, n)
}

pub fn join_arr_to_str_i32(a: &[i32], n: i32, c: i32, fmt: &str, s: &mut KString) -> i32 {
    join_arr_to_str_with(a, n, c, fmt, s, |v, fmt| format_c_i32(*v, fmt))
}

pub fn join_arr_to_str_usize(a: &[usize], n: i32, c: i32, fmt: &str, s: &mut KString) -> i32 {
    join_arr_to_str_with(a, n, c, fmt, s, |v, fmt| format_c_usize(*v, fmt))
}

pub fn join_arr_to_str_f64(a: &[f64], n: i32, c: i32, fmt: &str, s: &mut KString) -> i32 {
    join_arr_to_str_with(a, n, c, fmt, s, |v, fmt| format_c_f64(*v, fmt))
}

pub fn snplist_destroy(v: &mut snplist_t) {
    for snp in v.drain(..) {
        snp_destroy(snp);
    }
}

pub fn list_uu_reset(v: &mut list_uu_t) {
    v.clear();
}

pub fn list_qu_reset(v: &mut list_qu_t) {
    v.clear();
}

pub fn get_snplist(fn_: &str, pl: &mut snplist_t, ret: &mut i32, print_skip: i32) -> usize {
    get_snplist_from_vcf(fn_, pl, ret, print_skip)
}

fn join_arr_to_str_with<T, F>(
    a: &[T],
    n: i32,
    c: i32,
    fmt: &str,
    s: &mut KString,
    mut format_one: F,
) -> i32
where
    F: FnMut(&T, &str) -> String,
{
    for (i, v) in a.iter().take(n.max(0) as usize).enumerate() {
        if i > 0 {
            s.s.push((c as u8) as char);
        }
        s.s.push_str(&format_one(v, fmt));
    }
    n
}

fn format_c_i32(v: i32, fmt: &str) -> String {
    match fmt {
        "%d" | "%i" => format!("{v}"),
        "%u" | "%zu" | "%lu" => format!("{}", v as u32),
        _ => format!("{v}"),
    }
}

fn format_c_usize(v: usize, fmt: &str) -> String {
    match fmt {
        "%d" | "%i" => format!("{}", v as i32),
        "%u" => format!("{}", v as u32),
        "%zu" | "%lu" => format!("{v}"),
        "%ld" => format_c_ld_usize(v),
        _ => format!("{v}"),
    }
}

fn format_c_ld_usize(v: usize) -> String {
    (v as isize).to_string()
}

fn format_c_f64(v: f64, fmt: &str) -> String {
    let format_fixed = |precision: usize| {
        if v.is_nan() {
            if v.is_sign_negative() {
                "-nan".to_string()
            } else {
                "nan".to_string()
            }
        } else {
            format!("{v:.precision$}")
        }
    };
    if fmt == "%f" {
        format_fixed(6)
    } else if let Some(precision) = fmt
        .strip_prefix("%.")
        .and_then(|s| s.strip_suffix('f'))
        .and_then(|s| s.parse::<usize>().ok())
    {
        // Formatting panics for more digits than this.
        format_fixed(precision.min(usize::from(u16::MAX)))
    } else {
        format!("{v}")
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct KString {
    pub s: String,
}

#[derive(Debug, Clone, Default)]
pub struct BamRecord {
    pub tid: i32,
    pub flag: i32,
    pub mapq: i32,
    pub pos: hts_pos_t,
    pub cigar: Vec<(i32, i32)>,
    pub seq: Vec<i8>,
    pub qual: Vec<i8>,
    pub aux: HashMap<[u8; 2], String>,
}

#[derive(Debug, Clone, Default)]
pub struct BamHeader {
    pub reference_names: Vec<String>,
}

#[derive(Debug, Clone, Default)]
pub struct BamPileup1 {
    pub b: Arc<BamRecord>,
    pub qpos: i32,
    pub is_refskip: bool,
    pub is_del: bool,
}

#[derive(Debug, Clone, Default)]
pub struct snp_t {
    pub chr: Option<String>,
    pub pos: hts_pos_t,
    pub ref_: i8,
    pub alt: i8,
}

pub type snplist_t = Vec<snp_t>;

#[derive(Debug, Clone, Default)]
pub struct biallele_t {
    pub ref_: i8,
    pub alt: i8,
}

#[derive(Debug, Clone, Default)]
pub struct csp_pileup_t {
    pub b: Option<BamRecord>,
    pub qpos: i32,
    pub base: i8,
    pub qual: i8,
    pub is_refskip: bool,
    pub is_del: bool,
    pub umi: Option<String>,
    pub cb: Option<String>,
    pub laln: u32,
}

#[derive(Debug, Clone, Default)]
pub struct umi_unit_t {
    pub base: i8,
    pub qual: i8,
}

pub type list_uu_t = Vec<umi_unit_t>;
/// One listed SNP of `-T`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Target {
    pub pos: hts_pos_t,
    pub ref_: i8,
    pub alt: i8,
}

/// The first target within `beg..=end` of a sorted list.
#[inline]
pub(crate) fn first_target(t: &[Target], beg: hts_pos_t, end: hts_pos_t) -> Option<&Target> {
    t.get(t.partition_point(|t| t.pos < beg))
        .filter(|t| t.pos <= end)
}

/// The SNPs of `-T` by chromosome.
#[derive(Debug, Clone, Default)]
pub struct Regidx {
    names: Vec<String>,
    by_name: HashMap<String, Vec<Target>>,
    pub nregs: usize,
}

impl Regidx {
    pub fn new(snps: impl IntoIterator<Item = snp_t>) -> Self {
        let mut r = Self::default();
        for snp in snps {
            let chrom = trim_nul(snp.chr.as_deref().unwrap_or_default());
            if !r.by_name.contains_key(chrom) {
                r.names.push(chrom.to_owned());
                r.by_name.insert(chrom.to_owned(), Vec::new());
            }
            if let Some(t) = r.by_name.get_mut(chrom) {
                t.push(Target {
                    pos: snp.pos,
                    ref_: snp.ref_,
                    alt: snp.alt,
                });
                r.nregs += 1;
            }
        }
        for t in r.by_name.values_mut() {
            // Stable: of several alleles at one position the first one counts.
            t.sort_by_key(|t| t.pos);
            t.shrink_to_fit();
        }
        r
    }

    /// Chromosome names in order of appearance.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The sorted targets of a chromosome.
    pub fn on_chrom(&self, chrom: &str) -> &[Target] {
        self.by_name.get(trim_nul(chrom)).map_or(&[], Vec::as_slice)
    }

    /// The first target within `beg..=end`.
    pub fn overlap(&self, chrom: &str, beg: hts_pos_t, end: hts_pos_t) -> Option<&Target> {
        first_target(self.on_chrom(chrom), beg, end)
    }
}

/// The opened input files of a job.
#[doc(hidden)]
#[derive(Default)]
pub struct job_inputs(pub(crate) Vec<Arc<aln::reader::AlnMeta>>);

impl std::fmt::Debug for job_inputs {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} inputs", self.0.len())
    }
}

/// One job of a run and its results.
#[derive(Debug, Default)]
pub struct thread_data {
    pub gs: Option<Arc<global_settings>>,
    #[doc(hidden)]
    pub inputs: job_inputs,
    /// Number of SNPs or chromosomes to process.
    pub m: usize,
    /// First SNP or chromosome to process.
    pub n: usize,
    pub i: i32,
    /// 0 if the job succeeded, 1 if it stopped because another one failed.
    pub ret: i32,
    pub ns: usize,
    pub nr_ad: usize,
    pub nr_dp: usize,
    pub nr_oth: usize,
    pub out_mtx_ad: Option<jfile_t>,
    pub out_mtx_dp: Option<jfile_t>,
    pub out_mtx_oth: Option<jfile_t>,
    pub out_vcf_base: Option<jfile_t>,
    pub out_vcf_cells: Option<jfile_t>,
}

pub type list_qu_t = Vec<qual_t>;

#[derive(Debug, Default)]
pub struct global_settings {
    pub in_fn_file: Option<PathBuf>,
    pub nin: i32,
    pub in_fns: Vec<PathBuf>,
    pub in_fns_present: bool,
    pub out_dir: Option<PathBuf>,
    pub out_vcf_cells: Option<jfile_t>,
    pub out_vcf_base: Option<jfile_t>,
    pub out_samples: Option<jfile_t>,
    pub out_mtx_ad: Option<jfile_t>,
    pub out_mtx_dp: Option<jfile_t>,
    pub out_mtx_oth: Option<jfile_t>,
    pub is_out_zip: bool,
    pub is_genotype: bool,
    pub snp_list_file: Option<PathBuf>,
    pub pl: snplist_t,
    pub is_target: bool,
    pub targets: Option<Regidx>,
    pub barcode_file: Option<PathBuf>,
    pub barcodes: Vec<String>,
    pub barcodes_present: bool,
    pub nbarcode: i32,
    pub sid_list_file: Option<PathBuf>,
    pub sample_ids: Vec<String>,
    pub sample_ids_present: bool,
    pub nsid: i32,
    pub refseq_file: Option<PathBuf>,
    pub chroms: Vec<String>,
    pub chroms_present: bool,
    pub nchrom: i32,
    pub all_contigs: bool,
    pub cell_tag: Option<String>,
    pub umi_tag: Option<String>,
    pub nthread: i32,
    pub tp: Option<threadpool>,
    pub mthread: i32,
    pub tp_errno: AtomicI32,
    pub tp_ntry: i32,
    pub tp_max_open: i32,
    pub min_count: i32,
    pub min_maf: f64,
    pub doublet_gl: bool,
    pub min_len: i32,
    pub min_mapq: i32,
    pub rflag_filter: i32,
    pub rflag_require: i32,
    pub max_depth: i32,
    pub max_pileup: i32,
    pub max_mem_mb: i64,
    pub no_orphan: bool,
}

#[derive(Debug, Clone)]
pub struct mtx_tag_fs {
    pub out_fn: Option<PathBuf>,
    pub vfunc: mtx_value_func_t,
}

impl Default for mtx_tag_fs {
    fn default() -> Self {
        Self {
            out_fn: None,
            vfunc: mtx_value_AD,
        }
    }
}

/// Runs the command line program and returns its exit code.
pub fn cli_main() -> i32 {
    let argv: Vec<String> = std::env::args_os()
        .map(|arg| {
            path_bytes(Path::new(&arg))
                .iter()
                .map(|&b| b as char)
                .collect()
        })
        .collect();
    cellsnp_main(argv.len() as i32, &argv)
}

pub fn str_arr_destroy(a: &mut [String], n: i32) {
    let n = n.max(0) as usize;
    for s in a.iter_mut().take(n) {
        s.clear();
    }
}
pub fn str_arr_join(a: &[String], n: i32, c: i32, s: &mut KString) -> i32 {
    if n <= 0 {
        return n;
    }
    for (i, v) in a.iter().take(n as usize).enumerate() {
        if i > 0 {
            s.s.push((c as u8) as char);
        }
        s.s.push_str(trim_nul(v));
    }
    n
}
/// Number of files that a job keeps open.
fn files_per_job(gs: &global_settings) -> i32 {
    gs.nin
        .saturating_add(4 + i32::from(gs.is_genotype))
        .saturating_add(i32::from(gs.refseq_file.is_some()))
        .max(1)
}

pub fn infer_nthread_pileup(gs: &global_settings) -> i32 {
    if gs.tp_ntry == 0 {
        return gs.mthread;
    }
    if gs.tp_ntry == 1 {
        let n0 = 3;
        let n = files_per_job(gs);
        let mut m = gs.tp_max_open.saturating_sub(n0) / n;
        if m >= gs.mthread {
            m = gs.mthread.saturating_sub(1);
        }
        if m < 1 {
            m = 1;
        }
        return m;
    }
    if gs.nthread > 1 {
        gs.nthread - 1
    } else {
        1
    }
}
pub fn infer_nthread_fetch(gs: &global_settings) -> i32 {
    if gs.tp_ntry == 0 {
        return gs.mthread;
    }
    if gs.tp_ntry == 1 {
        let n0 = 3;
        let n = files_per_job(gs);
        let mut m = gs.tp_max_open.saturating_sub(n0) / n;
        if m >= gs.mthread {
            m = gs.mthread.saturating_sub(1);
        }
        if m < 1 {
            m = 1;
        }
        return m;
    }
    if gs.nthread > 1 {
        gs.nthread - 1
    } else {
        1
    }
}

pub fn infer_nthread(gs: &global_settings) -> i32 {
    infer_nthread_fetch(gs)
}

pub fn join_path(p1: &str, p2: &str) -> Option<PathBuf> {
    let mut p1: Vec<u8> = p1
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let p2: Vec<u8> = p2
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    if p1.is_empty() {
        return None;
    }
    if !p1.ends_with(b"/") {
        p1.push(b'/');
    }
    p1.extend_from_slice(&p2);
    Some(path_from_bytes(&p1))
}
pub fn merge_files(in_fn: &[PathBuf], n: i32, out_fn: &str) -> i32 {
    let out_bytes: Vec<u8> = out_fn
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let out_fn = path_from_bytes(&out_bytes);
    let mut out = match File::create(out_fn) {
        Ok(f) => f,
        Err(_) => return 0,
    };
    let mut merged = 0;
    let mut buf = [0u8; TMP_BUFSIZE];
    for path in in_fn.iter().take(n.max(0) as usize) {
        let path = truncate_nul_path(path);
        let mut input = match File::open(path) {
            Ok(f) => f,
            Err(_) => return merged,
        };
        loop {
            match input.read(&mut buf) {
                Ok(0) => break,
                Ok(m) => {
                    if out.write_all(&buf[..m]).is_err() {
                        return merged;
                    }
                }
                Err(_) => return merged,
            }
        }
        merged += 1;
    }
    merged
}
pub fn remove_file(fn_: &str) -> i32 {
    let bytes: Vec<u8> = fn_
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    match unlink_path(path_from_bytes(&bytes)) {
        Ok(_) => 1,
        Err(e) if e.kind() == ErrorKind::NotFound => 0,
        Err(_) => -1,
    }
}
pub fn remove_files(fn_: &[PathBuf], n: i32) -> i32 {
    if n > fn_.len() as i32 {
        return -1;
    }
    let mut removed = 0;
    for path in fn_.iter().take(n.max(0) as usize) {
        let path_bytes = path_bytes(path);
        let path_len = path_bytes
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(path_bytes.len());
        let path_s: String = path_bytes[..path_len].iter().map(|&b| b as char).collect();
        let ret = remove_file(&path_s);
        if ret < 0 {
            return -1;
        }
        removed += ret;
    }
    removed
}
pub fn csp_sam_hdr_name2id(hdr: &BamHeader, name: &str, s: &mut KString) -> i32 {
    let name: String = name.chars().take_while(|&ch| ch != '\0').collect();
    let name = name.as_str();
    if let Some(i) = hdr.reference_names.iter().position(|n| n == name) {
        return i as i32;
    }
    if let Some(stripped) = name.strip_prefix("chr") {
        if let Some(i) = hdr.reference_names.iter().position(|n| n == stripped) {
            return i as i32;
        }
    } else {
        s.s.push_str("chr");
        s.s.push_str(name);
        if let Some(i) = hdr.reference_names.iter().position(|n| n == &s.s) {
            return i as i32;
        }
    }
    -1
}
pub fn csp_fmt_chr_name<'a>(
    name: &'a str,
    hdr: &'a BamHeader,
    s: &'a mut KString,
) -> Option<&'a str> {
    let tid = csp_sam_hdr_name2id(hdr, name, s);
    if tid < 0 {
        None
    } else {
        hdr.reference_names.get(tid as usize).map(String::as_str)
    }
}
pub fn get_bam_aux_str(b: &BamRecord, tag: [u8; 2]) -> Option<String> {
    b.aux
        .get(&tag)
        .map(|s| s.chars().take_while(|&ch| ch != '\0').collect())
}
fn c_aux_tag2(tag: &str) -> [u8; 2] {
    let mut out = [0_u8; 2];
    for (i, ch) in tag.chars().take_while(|&ch| ch != '\0').take(2).enumerate() {
        out[i] = ch as u8;
    }
    out
}
pub fn gll_set_default(gs: &mut global_settings) {
    *gs = global_settings::default();
    gs.chroms = CSP_CHROM_ALL
        .iter()
        .map(|chrom| chrom.to_string())
        .collect();
    gs.chroms_present = true;
    gs.nchrom = CSP_NCHROM;
    gs.cell_tag = Some(CSP_CELL_TAG.to_string());
    gs.umi_tag = Some(CSP_UMI_TAG.to_string());
    gs.nthread = CSP_NTHREAD;
    gs.mthread = CSP_NTHREAD;
    gs.tp_max_open = TP_MAX_OPEN;
    gs.min_count = CSP_MIN_COUNT;
    gs.min_maf = CSP_MIN_MAF;
    gs.doublet_gl = false;
    gs.min_len = CSP_MIN_LEN;
    gs.min_mapq = CSP_MIN_MAPQ;
    gs.rflag_filter = -1;
    gs.rflag_require = CSP_INCL_FMASK;
    gs.max_depth = CSP_MAX_DEPTH;
    gs.max_pileup = CSP_MAX_PILEUP;
    gs.no_orphan = CSP_NO_ORPHAN != 0;
}
pub fn run_mode1a(gs: &mut global_settings) -> i32 {
    csp_fetch(gs)
}
pub fn run_mode1a_T(gs: &mut global_settings) -> i32 {
    csp_pileup(gs)
}
pub fn run_mode1b(gs: &mut global_settings) -> i32 {
    csp_fetch(gs)
}
pub fn run_mode1b_T(gs: &mut global_settings) -> i32 {
    csp_pileup(gs)
}
pub fn run_mode2a(gs: &mut global_settings) -> i32 {
    csp_pileup(gs)
}
pub fn run_mode2b(gs: &mut global_settings) -> i32 {
    csp_pileup(gs)
}
pub fn print_usage(fp: &mut dyn Write) {
    let tmp_require = bam_flag2str(CSP_INCL_FMASK);
    let tmp_filter_umi = bam_flag2str(CSP_EXCL_FMASK_UMI);
    let tmp_filter_noumi = bam_flag2str(CSP_EXCL_FMASK_NOUMI);
    let text = format!(
        concat!(
        "\n",
        "Version: 1.2.4 (noodles)\n",
        "Usage:   cellsnp-lite [options]\n",
        "\n",
        "Options:\n",
        "  -s, --samFile STR        Indexed BAM/CRAM file(s), comma separated multiple samples.\n",
        "  -S, --samFileList FILE   A file listing BAM/CRAM files, each per line.\n",
        "  -O, --outDir DIR         Output directory for VCF and sparse matrices.\n",
        "  -R, --regionsVCF FILE    A vcf file listing all candidate SNPs, for fetch each variants.\n",
        "  -T, --targetsVCF FILE    Similar as -R, but the next position is accessed by streaming rather\n",
        "                           than indexing/jumping (like -T in samtools/bcftools mpileup).\n",
        "  -b, --barcodeFile FILE   A plain file listing all effective cell barcodes.\n",
        "  -i, --sampleList FILE    A list file containing sample IDs, each per line.\n",
        "  -I, --sampleIDs STR      Comma separated sample IDs.\n",
        "  -V, --version            Print software version and exit.\n",
        "  -h, --help               Show this help message and exit.\n",
        "\n",
        "Optional arguments:\n",
        "  --genotype           If use, do genotyping in addition to counting.\n",
        "  --gzip               If use, the output files will be zipped into BGZF format.\n",
        "  --printSkipSNPs      If use, the SNPs skipped when loading VCF will be printed.\n",
        "  -p, --nproc INT      Number of threads [1]\n",
        "  -f, --refseq FILE    Faidx indexed reference sequence file. If set, the real (genomic)\n",
        "                       ref extracted from this file would be used for Mode 2 or for the\n",
        "                       missing REFs in the input VCF for Mode 1.\n",
        "  --chrom STR          The chromosomes to use, comma separated [1 to 22]\n",
        "  --allContigs         Use all contigs from the first input alignment header.\n",
        "  --cellTAG STR        Tag for cell barcodes, turn off with None [CB]\n",
        "  --UMItag STR         Tag for UMI: UB, Auto, None. For Auto mode, use UB if barcodes are inputted,\n",
        "                       otherwise use None. None mode means no UMI but read counts [Auto]\n",
        "  --minCOUNT INT       Minimum aggragated UMI or read count [20]\n",
        "  --minMAF FLOAT       Minimum minor allele frequency [0.00]\n",
        "\n",
        "Read filtering:\n",
        "  --inclFLAG STR|INT   Required flags: skip reads with all mask bits unset [{}]\n",
        "  --exclFLAG STR|INT   Filter flags: skip reads with any mask bits set [{}\n",
        "                       (when use UMI) or {} (otherwise)]\n",
        "  --minLEN INT         Minimum mapped length for read filtering [30]\n",
        "  --minMAPQ INT        Minimum MAPQ for read filtering [20]\n",
        "  --maxDEPTH INT       At a position, read maximally INT reads per input file, to avoid\n",
        "                       excessive memory usage; 0 means highest possible value [0]\n",
        "  --maxMEM INT         Accepted for compatibility, but has no effect [0]\n",
        "  --countORPHAN        If use, do not skip anomalous read pairs.\n",
        "\n",
        "For details of these options, please checkout the manual at:\n",
        "https://cellsnp-lite.readthedocs.io/en/latest/main/manual.html#full-parameters\n",
        "\n",
        ),
        tmp_require,
        tmp_filter_umi,
        tmp_filter_noumi,
    );
    let _ = write!(fp, "{text}");
}
pub fn cmp_barcodes(x: &str, y: &str) -> i32 {
    c_strcmp(x, y)
}
/// Checks the options and loads the lists they refer to. Returns -1 for wrong
/// usage and -2 for other failures.
pub fn check_args(gs: &mut global_settings) -> i32 {
    match check_args_(gs) {
        Ok(()) => 0,
        Err((code, msg)) => {
            eprintln!("[E::check_args] {msg}");
            code
        }
    }
}

/// Lines of a file, or if there is none, the comma separated items after a `:`.
fn read_hts_lines(path: &Path) -> std::io::Result<Vec<String>> {
    let path = truncate_nul_path(path);
    let name = path_bytes(&path).into_owned();
    let mirror = |b: &[u8]| b.iter().map(|&b| b as char).collect::<String>();
    if let Some(items) = name.strip_prefix(b":").filter(|_| !path.is_file()) {
        return Ok(items.split(|&b| b == b',').map(mirror).collect());
    }
    let mut lines = Vec::new();
    for line in read_hts_text_bytes(&path)?.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if !line.is_empty() {
            lines.push(trim_nul(&mirror(line)).to_owned());
        }
    }
    Ok(lines)
}

fn is_none_tag(tag: &str) -> bool {
    c_strcmp(tag, "None") == 0 || c_strcmp(tag, "none") == 0
}

fn check_args_(gs: &mut global_settings) -> Result<(), (i32, String)> {
    let usage = |msg: &str| (-1, msg.to_string());
    let read_list = |path: &Path| {
        read_hts_lines(path).map_err(|e| (-2, format!("could not read '{}': {e}", path.display())))
    };
    let count = |n: usize| i32::try_from(n).map_err(|_| (-2, "too many items in a list.".into()));

    if let Some(path) = gs.in_fn_file.as_ref() {
        if has_in_fns(gs) {
            return Err(usage(
                "should not specify -s/--samFile and -S/--samFileList options at the same time.",
            ));
        }
        gs.in_fns = read_list(path)?
            .iter()
            .map(|line| path_from_bytes(&mirror_bytes(line)))
            .collect();
        gs.in_fns_present = true;
        gs.nin = count(gs.in_fns.len())?;
        if gs.nin == 0 {
            return Err((-2, "the list of input files is empty.".into()));
        }
    } else if !has_in_fns(gs) {
        return Err(usage(
            "should specify -s/--samFile or -S/--samFileList option.",
        ));
    }
    if usize::try_from(gs.nin) != Ok(gs.in_fns.len()) {
        return Err(usage("the number of input files is inconsistent."));
    }
    for path in &mut gs.in_fns {
        *path = truncate_nul_path(path);
        if !path.exists() {
            return Err((-2, format!("'{}' does not exist.", path.display())));
        }
    }
    let Some(out_dir) = gs.out_dir.as_deref().map(truncate_nul_path) else {
        return Err(usage("should specify -O/--outDir option."));
    };
    if !out_dir.is_dir() {
        let mut new = std::fs::DirBuilder::new();
        #[cfg(unix)]
        std::os::unix::fs::DirBuilderExt::mode(&mut new, 0o775);
        new.create(&out_dir)
            .map_err(|e| (-2, format!("could not create '{}': {e}", out_dir.display())))?;
    }
    gs.out_dir = Some(out_dir);

    if gs.cell_tag.as_deref().is_some_and(is_none_tag) {
        gs.cell_tag = None;
    }
    if use_sid(gs) || gs.sid_list_file.is_some() {
        if gs.barcode_file.is_some() {
            return Err(usage(
                "should not specify barcodes and sample IDs at the same time.",
            ));
        }
        gs.cell_tag = None;
    }
    match (&gs.cell_tag, &gs.barcode_file) {
        (Some(_), Some(path)) => {
            let mut barcodes = read_list(path)?;
            barcodes.sort_by(|a, b| cmp_barcodes(a, b).cmp(&0));
            gs.nbarcode = count(barcodes.len())?;
            if gs.nbarcode == 0 {
                return Err((
                    -2,
                    format!("the barcode file '{}' is empty.", path.display()),
                ));
            }
            gs.barcodes = barcodes;
            gs.barcodes_present = true;
        }
        (None, None) => {
            if let Some(path) = gs.sid_list_file.as_ref() {
                if use_sid(gs) {
                    return Err(usage(
                        "should not specify -i/--sampleList and -I/--sampleIDs options at the same time.",
                    ));
                }
                gs.sample_ids = read_list(path)?;
            } else if !use_sid(gs) {
                gs.sample_ids = (0..gs.nin).map(|i| format!("Sample_{i}")).collect();
            }
            gs.sample_ids_present = true;
            gs.nsid = count(gs.sample_ids.len())?;
            if gs.nin != gs.nsid {
                return Err((
                    -2,
                    format!(
                        "num of sample IDs ({}) is not equal with num of input bam/sam/cram files ({}).",
                        gs.nsid, gs.nin
                    ),
                ));
            }
        }
        _ => {
            return Err(usage(
                "should not specify barcodes or cell-tag alone (use --cellTAG None for samples without barcodes).",
            ))
        }
    }
    gs.snp_list_file = gs
        .snp_list_file
        .as_deref()
        .map(truncate_nul_path)
        .filter(|p| p.as_os_str() != "None" && p.as_os_str() != "none");
    if gs.snp_list_file.is_none() {
        gs.is_target = false;
    }
    if gs.snp_list_file.is_some() {
        gs.chroms.clear();
        gs.chroms_present = false;
        gs.nchrom = 0;
    } else if !has_chroms(gs) {
        return Err(usage("should specify -R/--regionsVCF or --chrom option."));
    }
    if let Some(tag) = gs.umi_tag.as_deref() {
        if c_strcmp(tag, "Auto") == 0 {
            gs.umi_tag = has_barcodes(gs).then(|| "UB".to_string());
        } else if is_none_tag(tag) {
            gs.umi_tag = None;
        }
    }
    if gs.rflag_filter < 0 {
        gs.rflag_filter = if use_umi(gs) {
            CSP_EXCL_FMASK_UMI
        } else {
            CSP_EXCL_FMASK_NOUMI
        };
    }
    gs.tp_max_open = max_open_files(gs.nin > 1)
        .map_err(|e| (-2, format!("could not get the limit of open files: {e}")))?;
    if gs.max_depth <= 0 {
        gs.max_depth = INT_MAX;
        eprintln!("[W::check_args] Max depth set to maximum value ({INT_MAX})");
    }
    if gs.max_pileup <= 0 {
        gs.max_pileup = INT_MAX;
    }
    gs.max_mem_mb = gs.max_mem_mb.max(0);
    Ok(())
}

/// The limit of open files, after raising it as far as allowed if `raise`.
#[cfg(unix)]
#[allow(unsafe_code)]
fn max_open_files(raise: bool) -> std::io::Result<i32> {
    let mut r = libc::rlimit {
        rlim_cur: 0,
        rlim_max: 0,
    };
    // SAFETY: `r` is a valid rlimit that outlives both calls.
    if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut r) } != 0 {
        return Err(std::io::Error::last_os_error());
    }
    if raise && r.rlim_cur != r.rlim_max {
        let wanted = libc::rlimit {
            rlim_cur: r.rlim_max,
            rlim_max: r.rlim_max,
        };
        // SAFETY: as above. Some systems refuse an unlimited value; the old
        // limit then stays in force.
        if unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &wanted) } == 0 {
            r = wanted;
        }
    }
    Ok(i32::try_from(r.rlim_cur).unwrap_or(INT_MAX))
}

#[cfg(not(unix))]
fn max_open_files(_raise: bool) -> std::io::Result<i32> {
    Ok(TP_MAX_OPEN)
}

pub fn output_headers(fs: &mut jfile_t, fm: &str, header: &str, len: usize) -> i32 {
    if jf_open(fs, Some(fm)) <= 0 {
        return -1;
    }
    if jf_puts(header, fs) != len as i32 {
        if jf_isopen(fs) != 0 {
            jf_close(fs);
        }
        return -2;
    }
    if jf_close(fs) < 0 {
        return -3;
    }
    0
}
pub fn format_fn(fn_: &str, is_zip: i32, s: &mut KString) -> Option<String> {
    let fn_: String = fn_.chars().take_while(|&ch| ch != '\0').collect();
    if is_zip != 0 {
        s.s.push_str(&fn_);
        s.s.push_str(".gz");
        Some(s.s.clone())
    } else {
        Some(fn_)
    }
}
pub fn regidx_payload_free() {
    biallele_destroy(biallele_t::default());
}

pub fn c_atoi(v: &str) -> i32 {
    let bytes: Vec<u8> = v
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let mut i = 0usize;
    while i < bytes.len() && is_c_space(bytes[i]) {
        i += 1;
    }
    let mut sign = 1_i64;
    if i < bytes.len() && matches!(bytes[i], b'+' | b'-') {
        if bytes[i] == b'-' {
            sign = -1;
        }
        i += 1;
    }
    let start = i;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i == start {
        return 0;
    }
    let mut n = 0_i64;
    let mut j = start;
    while j < i {
        let d = (bytes[j] - b'0') as i64;
        n = n.saturating_mul(10).saturating_add(d);
        j += 1;
    }
    // Unlike atoi, do not let large numbers wrap around.
    (sign * n).clamp(i32::MIN.into(), i32::MAX.into()) as i32
}

pub fn c_atof(v: &str) -> f64 {
    let bytes: Vec<u8> = v
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let mut i = 0usize;
    while i < bytes.len() && is_c_space(bytes[i]) {
        i += 1;
    }
    let start = i;
    if i < bytes.len() && matches!(bytes[i], b'+' | b'-') {
        i += 1;
    }
    let sign = if start < bytes.len() && bytes[start] == b'-' {
        -1.0
    } else {
        1.0
    };
    let word_start = i;
    let rem = &bytes[word_start..];
    let starts_inf = rem.len() >= 3
        && rem[0].eq_ignore_ascii_case(&b'i')
        && rem[1].eq_ignore_ascii_case(&b'n')
        && rem[2].eq_ignore_ascii_case(&b'f');
    if starts_inf {
        return sign * f64::INFINITY;
    }
    let starts_nan = rem.len() >= 3
        && rem[0].eq_ignore_ascii_case(&b'n')
        && rem[1].eq_ignore_ascii_case(&b'a')
        && rem[2].eq_ignore_ascii_case(&b'n');
    if starts_nan {
        return if sign < 0.0 {
            f64::from_bits(f64::NAN.to_bits() | (1_u64 << 63))
        } else {
            f64::NAN
        };
    }
    if rem.len() >= 2 && rem[0] == b'0' && rem[1].eq_ignore_ascii_case(&b'x') {
        let mut j = word_start + 2;
        let mut value = 0.0_f64;
        let mut digits = 0usize;
        while j < bytes.len() {
            let d = match bytes[j] {
                b'0'..=b'9' => Some(bytes[j] - b'0'),
                b'a'..=b'f' => Some(bytes[j] - b'a' + 10),
                b'A'..=b'F' => Some(bytes[j] - b'A' + 10),
                _ => None,
            };
            let Some(d) = d else {
                break;
            };
            value = value * 16.0 + d as f64;
            digits += 1;
            j += 1;
        }
        if j < bytes.len() && bytes[j] == b'.' {
            j += 1;
            let mut place = 1.0_f64 / 16.0;
            while j < bytes.len() {
                let d = match bytes[j] {
                    b'0'..=b'9' => Some(bytes[j] - b'0'),
                    b'a'..=b'f' => Some(bytes[j] - b'a' + 10),
                    b'A'..=b'F' => Some(bytes[j] - b'A' + 10),
                    _ => None,
                };
                let Some(d) = d else {
                    break;
                };
                value += d as f64 * place;
                place /= 16.0;
                digits += 1;
                j += 1;
            }
        }
        if digits == 0 {
            return 0.0;
        }
        if j < bytes.len() && matches!(bytes[j], b'p' | b'P') {
            let exp_marker = j;
            j += 1;
            let mut exp_sign = 1_i32;
            if j < bytes.len() && matches!(bytes[j], b'+' | b'-') {
                if bytes[j] == b'-' {
                    exp_sign = -1;
                }
                j += 1;
            }
            let exp_start = j;
            let mut exp = 0_i32;
            while j < bytes.len() && bytes[j].is_ascii_digit() {
                exp = exp
                    .saturating_mul(10)
                    .saturating_add((bytes[j] - b'0') as i32);
                j += 1;
            }
            if j != exp_start {
                value *= 2.0_f64.powi(exp_sign.saturating_mul(exp));
            }
        }
        return sign * value;
    }
    let mut mantissa_digits = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        mantissa_digits += 1;
        i += 1;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            mantissa_digits += 1;
            i += 1;
        }
    }
    if mantissa_digits == 0 {
        return 0.0;
    }
    let mantissa_end = i;
    if i < bytes.len() && matches!(bytes[i], b'e' | b'E') {
        let exp_marker = i;
        i += 1;
        if i < bytes.len() && matches!(bytes[i], b'+' | b'-') {
            i += 1;
        }
        let exp_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == exp_start {
            i = exp_marker;
        }
    }
    let end = if i > mantissa_end { i } else { mantissa_end };
    let s: String = bytes[start..end].iter().map(|&b| b as char).collect();
    s.parse::<f64>().unwrap_or(0.0)
}

pub fn cellsnp_main(argc: i32, argv: &[String]) -> i32 {
    if argc <= 1 {
        let mut stderr = std::io::stderr();
        print_usage(&mut stderr);
        return 1;
    }
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    let mut print_skip_snp = 0;
    let mut i = 1usize;
    let long_key = |name: &str| -> Option<&'static str> {
        let key_for = |opt: &str| -> Option<&'static str> {
            Some(match opt {
                "help" => "--help",
                "version" => "--version",
                "samFile" => "--samFile",
                "samfile" => "--samfile",
                "samFileList" => "--samFileList",
                "samfilelist" => "--samfilelist",
                "outDir" => "--outDir",
                "outdir" => "--outdir",
                "regionsVCF" => "--regionsVCF",
                "regionsvcf" => "--regionsvcf",
                "targetsVCF" => "--targetsVCF",
                "targetsvcf" => "--targetsvcf",
                "barcodeFile" => "--barcodeFile",
                "barcodefile" => "--barcodefile",
                "sampleList" => "--sampleList",
                "samplelist" => "--samplelist",
                "sampleIDs" => "--sampleIDs",
                "sampleids" => "--sampleids",
                "nproc" => "--nproc",
                "refseq" => "--refseq",
                "chrom" => "--chrom",
                "allContigs" => "--allContigs",
                "allcontigs" => "--allcontigs",
                "cellTAG" => "--cellTAG",
                "celltag" => "--celltag",
                "UMItag" => "--UMItag",
                "umitag" => "--umitag",
                "minCOUNT" => "--minCOUNT",
                "minCount" => "--minCount",
                "mincount" => "--mincount",
                "minMAF" => "--minMAF",
                "minMaf" => "--minMaf",
                "minmaf" => "--minmaf",
                "doubletGL" => "--doubletGL",
                "doubletGl" => "--doubletGl",
                "doubletgl" => "--doubletgl",
                "minLEN" => "--minLEN",
                "minLen" => "--minLen",
                "minlen" => "--minlen",
                "minMAPQ" => "--minMAPQ",
                "minMapq" => "--minMapq",
                "minmapq" => "--minmapq",
                "genotype" => "--genotype",
                "gzip" => "--gzip",
                "printSkipSNPs" => "--printSkipSNPs",
                "printskipsnps" => "--printskipsnps",
                "inclFLAG" => "--inclFLAG",
                "inclflag" => "--inclflag",
                "exclFLAG" => "--exclFLAG",
                "exclflag" => "--exclflag",
                "countORPHAN" => "--countORPHAN",
                "countorphan" => "--countorphan",
                "maxDEPTH" => "--maxDEPTH",
                "maxDepth" => "--maxDepth",
                "maxdepth" => "--maxdepth",
                "maxMEM" => "--maxMEM",
                "maxMem" => "--maxMem",
                "maxmem" => "--maxmem",
                _ => return None,
            })
        };
        if let Some(opt) = lopts
            .iter()
            .filter_map(|opt| opt.name)
            .find(|opt| *opt == name)
        {
            return key_for(opt);
        }
        // Options come in several spellings, which differ in case only.
        let mut found: Option<&'static str> = None;
        for opt in lopts.iter().filter_map(|opt| opt.name) {
            // `--max` (or `--ma`) has always meant `--maxDEPTH`; `--maxMEM` is not in the original.
            if name.len() <= 3 && opt.eq_ignore_ascii_case("maxMEM") {
                continue;
            }
            if opt.starts_with(name) {
                let key = key_for(opt);
                match (found, key) {
                    (Some(a), Some(b)) if !a.eq_ignore_ascii_case(b) => return None,
                    _ => found = found.or(key),
                }
            }
        }
        found
    };
    macro_rules! c_string_prefix {
        ($v:expr) => {{
            let v = $v;
            v.chars().take_while(|&ch| ch != '\0').collect::<String>()
        }};
    }
    while i < argv.len() {
        let arg_raw = &argv[i];
        let arg_len = arg_raw
            .as_bytes()
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(arg_raw.len());
        let arg = &arg_raw[..arg_len];
        if !arg.starts_with('-') {
            i += 1;
            continue;
        }
        if arg == "-" {
            i += 1;
            continue;
        }
        if arg == "--" {
            break;
        }
        let mut key = arg;
        let mut attached_value = None;
        let mut has_attached_value = false;
        if arg.starts_with("--") {
            if let Some(eq) = arg.find('=') {
                key = long_key(&arg[2..eq]).unwrap_or(&arg[..eq]);
                attached_value = Some(arg[eq + 1..].to_string());
                has_attached_value = true;
            } else if let Some(k) = long_key(&arg[2..]) {
                key = k;
            }
        } else if arg.starts_with('-') && arg.chars().nth(2).is_some() {
            let short_len = arg
                .char_indices()
                .nth(2)
                .map(|(idx, _)| idx)
                .unwrap_or(arg.len());
            let short = &arg[..short_len];
            if matches!(
                short,
                "-s" | "-S" | "-O" | "-R" | "-T" | "-b" | "-i" | "-I" | "-p" | "-f"
            ) {
                key = short;
                attached_value = Some(arg[short_len..].to_string());
                has_attached_value = true;
            } else if matches!(short, "-h" | "-V") {
                key = short;
            }
        }
        let mut next = |i: &mut usize| -> Option<String> {
            if attached_value.is_some() {
                attached_value.take()
            } else {
                *i += 1;
                argv.get(*i).cloned()
            }
        };
        match key {
            "-h" | "--help" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                let mut stdout = std::io::stdout();
                print_usage(&mut stdout);
                return 0;
            }
            "-V" | "--version" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                let _ = writeln!(std::io::stdout(), "cellsnp-lite 1.2.4 (noodles)");
                return 0;
            }
            "-s" | "--samFile" | "--samfile" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.in_fns.clear();
                gs.in_fns_present = false;
                gs.in_fns = v
                    .split(',')
                    .map(|item| {
                        path_from_bytes(&item.chars().map(|ch| ch as u8).collect::<Vec<_>>())
                    })
                    .collect();
                gs.in_fns_present = true;
                gs.nin = gs.in_fns.len() as i32;
            }
            "-S" | "--samFileList" | "--samfilelist" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.in_fn_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-O" | "--outDir" | "--outdir" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.out_dir = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-R" | "--regionsVCF" | "--regionsvcf" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.snp_list_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
                gs.is_target = false;
            }
            "-T" | "--targetsVCF" | "--targetsvcf" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.snp_list_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
                gs.is_target = true;
            }
            "-b" | "--barcodeFile" | "--barcodefile" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.barcode_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-i" | "--sampleList" | "--samplelist" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.sid_list_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-I" | "--sampleIDs" | "--sampleids" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                str_arr_destroy(&mut gs.sample_ids, gs.nsid);
                gs.sample_ids.clear();
                gs.sample_ids_present = false;
                gs.sample_ids = v.split(',').map(ToOwned::to_owned).collect();
                gs.sample_ids_present = true;
                gs.nsid = gs.sample_ids.len() as i32;
            }
            "-p" | "--nproc" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.nthread = c_atoi(&v);
                gs.mthread = gs.nthread;
            }
            "-f" | "--refseq" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.refseq_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "--chrom" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let v = c_string_prefix!(&v);
                str_arr_destroy(&mut gs.chroms, gs.nchrom);
                gs.chroms.clear();
                gs.chroms_present = false;
                gs.nchrom = 0;
                gs.chroms = v.split(',').map(ToOwned::to_owned).collect();
                gs.chroms_present = true;
                gs.nchrom = gs.chroms.len() as i32;
                gs.all_contigs = false;
            }
            "--allContigs" | "--allcontigs" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                gs.all_contigs = true;
            }
            "--cellTAG" | "--celltag" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.cell_tag = Some(c_string_prefix!(&v));
            }
            "--UMItag" | "--umitag" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.umi_tag = Some(c_string_prefix!(&v));
            }
            "--minCOUNT" | "--minCount" | "--mincount" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.min_count = c_atoi(&v);
            }
            "--minMAF" | "--minMaf" | "--minmaf" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.min_maf = c_atof(&v);
            }
            "--doubletGL" | "--doubletGl" | "--doubletgl" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                gs.doublet_gl = true;
            }
            "--minLEN" | "--minLen" | "--minlen" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.min_len = c_atoi(&v);
            }
            "--minMAPQ" | "--minMapq" | "--minmapq" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.min_mapq = c_atoi(&v);
            }
            "--genotype" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                gs.is_genotype = true;
            }
            "--gzip" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                gs.is_out_zip = true;
            }
            "--printSkipSNPs" | "--printskipsnps" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                print_skip_snp = 1;
            }
            "--inclFLAG" | "--inclflag" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let Some(mask) = bam_str2flag(&v).filter(|&m| m >= 0) else {
                    eprintln!(
                        "[E::main] could not parse the flag '{}' of option '{key}'",
                        shown(&v)
                    );
                    return 1;
                };
                gs.rflag_require = mask;
            }
            "--exclFLAG" | "--exclflag" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                let Some(mask) = bam_str2flag(&v).filter(|&m| m >= 0) else {
                    eprintln!(
                        "[E::main] could not parse the flag '{}' of option '{key}'",
                        shown(&v)
                    );
                    return 1;
                };
                gs.rflag_filter = mask;
            }
            "--countORPHAN" | "--countorphan" => {
                if has_attached_value {
                    eprintln!("[E::main] option '{key}' doesn't allow an argument");
                    return 1;
                }
                gs.no_orphan = false;
            }
            "--maxDEPTH" | "--maxDepth" | "--maxdepth" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.max_depth = c_atoi(&v);
            }
            "--maxMEM" | "--maxMem" | "--maxmem" => {
                let Some(v) = next(&mut i) else {
                    eprintln!("[E::main] option \'{key}\' requires an argument");
                    return 1;
                };
                gs.max_mem_mb = c_atoi(&v) as i64;
            }
            _ => {
                eprintln!("Invalid option: '{}'", shown(&arg));
                return 1;
            }
        }
        i += 1;
    }
    let start = std::time::Instant::now();
    let ret = run_main(&mut gs, print_skip_snp);
    gll_setting_free(&mut gs);
    if ret == 0 {
        eprintln!("[I::main] All Done!");
    } else {
        eprintln!("[E::main] Quiting...");
    }
    eprintln!("[I::main] Version: {CSP_VERSION} (Rust)");
    let cmd: Vec<&str> = argv.iter().map(|a| trim_nul(a)).collect();
    eprintln!("[I::main] CMD: {}", shown(&cmd.join(" ")));
    eprintln!(
        "[I::main] time spent: {} seconds.",
        start.elapsed().as_secs()
    );
    ret
}

/// Names of the references of the first input file, leaving out those that
/// have no reads according to its index.
fn all_contigs(gs: &global_settings) -> std::io::Result<Vec<String>> {
    let path = gs.in_fns.first().ok_or(ErrorKind::NotFound)?;
    let refseq = gs.refseq_file.as_deref().map(truncate_nul_path);
    let meta = aln::reader::AlnMeta::load(path, refseq.as_deref())?;
    let names = |used_only: bool| -> Vec<String> {
        (0..)
            .zip(&meta.header.names)
            .filter(|(tid, _)| !used_only || meta.has_data(*tid).unwrap_or(true))
            .map(|(_, name)| name.iter().map(|&b| b as char).collect())
            .collect()
    };
    let all = names(false);
    let used = if gs.nin == 1 { names(true) } else { Vec::new() };
    if used.is_empty() || used.len() == all.len() {
        return Ok(all);
    }
    eprintln!(
        "[I::main] --allContigs: using {} indexed contigs with alignments out of {} header contigs",
        used.len(),
        all.len()
    );
    Ok(used)
}

/// Creates a result file holding `header` and leaves it ready for appending.
fn create_output(gs: &global_settings, name: &str, zip: bool, header: &str) -> Option<jfile_t> {
    let dir: String = path_bytes(gs.out_dir.as_deref()?)
        .iter()
        .map(|&b| b as char)
        .collect();
    let path = join_path(&dir, name)?;
    let mut f = jf_init();
    f.is_zip = zip;
    f.fn_ = Some(if zip {
        aln::reader::with_suffix(&path, ".gz")
    } else {
        path
    });
    f.fm = Some("ab".to_string());
    if output_headers(&mut f, "wb", header, c_strlen(header)) < 0 {
        eprintln!(
            "[E::main] fail to write header to '{}'{}",
            f.fn_.clone().unwrap_or_default().display(),
            jfile::open_error(&f)
        );
        return None;
    }
    Some(f)
}

fn create_outputs(gs: &mut global_settings) -> Option<()> {
    gs.out_mtx_ad = Some(create_output(gs, CSP_OUT_MTX_AD, false, CSP_MTX_HEADER)?);
    gs.out_mtx_dp = Some(create_output(gs, CSP_OUT_MTX_DP, false, CSP_MTX_HEADER)?);
    gs.out_mtx_oth = Some(create_output(gs, CSP_OUT_MTX_OTH, false, CSP_MTX_HEADER)?);
    let names = if use_barcodes(gs) {
        &gs.barcodes
    } else {
        &gs.sample_ids
    };
    let mut samples = String::new();
    let mut columns = String::new();
    for name in names {
        let name = trim_nul(name);
        samples.push_str(name);
        samples.push('\n');
        columns.push('\t');
        columns.push_str(name);
    }
    gs.out_samples = Some(create_output(gs, CSP_OUT_SAMPLES, false, &samples)?);
    let zip = gs.is_out_zip;
    let header = format!(
        "{CSP_VCF_BASE_HEADER}{CSP_VCF_BASE_CONTIG}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    );
    gs.out_vcf_base = Some(create_output(gs, CSP_OUT_VCF_BASE, zip, &header)?);
    if gs.is_genotype {
        let header = format!(
            "{CSP_VCF_CELLS_HEADER}{CSP_VCF_CELLS_CONTIG}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT{columns}\n"
        );
        gs.out_vcf_cells = Some(create_output(gs, CSP_OUT_VCF_CELLS, zip, &header)?);
    }
    Some(())
}

/// Runs the program with parsed options, returning its exit code.
fn run_main(gs: &mut global_settings, print_skip_snp: i32) -> i32 {
    let check_ret = check_args(gs);
    if check_ret < 0 {
        if check_ret == -1 {
            print_usage(&mut std::io::stderr());
        }
        return 1;
    }
    if gs.all_contigs && gs.snp_list_file.is_none() {
        match all_contigs(gs) {
            Ok(names) if !names.is_empty() => {
                gs.chroms = names;
                gs.chroms_present = true;
                gs.nchrom = gs.chroms.len() as i32;
            }
            Ok(_) => {
                eprintln!("[E::main] --allContigs: the input header lists no contigs.");
                return 1;
            }
            Err(e) => {
                eprintln!("[E::main] --allContigs: could not read the input header: {e}");
                return 1;
            }
        }
    }
    eprintln!("[I::main] global settings after checking:");
    gll_setting_print(&mut std::io::stderr(), gs, "\t");
    // First, as the list may be an output file of an earlier run.
    let mut n = 0;
    if let Some(vcf) = gs.snp_list_file.clone() {
        eprintln!("[I::main] loading the VCF file for given SNPs ...");
        let mut ret = 0;
        let vcf_path: String = path_bytes(&vcf).iter().map(|&b| b as char).collect();
        n = get_snplist(&vcf_path, &mut gs.pl, &mut ret, print_skip_snp);
        if n == 0 || ret < 0 {
            if ret >= 0 {
                eprintln!("[E::main] the SNP list has no usable SNPs.");
            }
            eprintln!("[E::main] get SNP list from '{}' failed.", vcf.display());
            return 1;
        }
    }
    if create_outputs(gs).is_none() {
        return 1;
    }
    let cells = has_barcodes(gs);
    let (mode, ret) = if gs.snp_list_file.is_some() {
        if gs.is_target {
            eprintln!("[I::main] pileuping {n} candidate variants ...");
            let targets = Regidx::new(std::mem::take(&mut gs.pl));
            gs.chroms = targets.names().to_vec();
            gs.chroms_present = true;
            gs.nchrom = gs.chroms.len() as i32;
            gs.targets = Some(targets);
            if cells {
                eprintln!(
                    "[I::main] mode 1a(-T): pileup {} whole chromosomes in {} single cells.",
                    gs.nchrom, gs.nbarcode
                );
                ("1a(-T)", run_mode1a_T(gs))
            } else {
                eprintln!(
                    "[I::main] mode 1b(-T): pileup {} whole chromosomes in {} sample(s).",
                    gs.nchrom, gs.nin
                );
                ("1b(-T)", run_mode1b_T(gs))
            }
        } else {
            eprintln!("[I::main] fetching {n} candidate variants ...");
            gs.pl.shrink_to_fit();
            if cells {
                eprintln!(
                    "[I::main] mode 1a: fetch given SNPs in {} single cells.",
                    gs.nbarcode
                );
                ("1a", run_mode1a(gs))
            } else {
                eprintln!(
                    "[I::main] mode 1b: fetch given SNPs in {} bulk samples.",
                    gs.nsid
                );
                ("1b", run_mode1b(gs))
            }
        }
    } else if cells {
        eprintln!(
            "[I::main] mode 2a: pileup {} whole chromosomes in {} single cells.",
            gs.nchrom, gs.nbarcode
        );
        ("2a", run_mode2a(gs))
    } else {
        eprintln!(
            "[I::main] mode 2b: pileup {} whole chromosomes in {} sample(s).",
            gs.nchrom, gs.nin
        );
        ("2b", run_mode2b(gs))
    };
    if ret < 0 {
        eprintln!("[E::main] running mode {mode} failed.");
        return 1;
    }
    0
}
pub fn gll_setting_free(gs: &mut global_settings) {
    gs.in_fn_file = None;
    gs.in_fns.clear();
    gs.in_fns_present = false;
    gs.out_dir = None;
    if let Some(f) = gs.out_vcf_base.take() {
        jf_destroy(f);
    }
    if let Some(f) = gs.out_vcf_cells.take() {
        jf_destroy(f);
    }
    if let Some(f) = gs.out_samples.take() {
        jf_destroy(f);
    }
    if let Some(f) = gs.out_mtx_ad.take() {
        jf_destroy(f);
    }
    if let Some(f) = gs.out_mtx_dp.take() {
        jf_destroy(f);
    }
    if let Some(f) = gs.out_mtx_oth.take() {
        jf_destroy(f);
    }
    gs.snp_list_file = None;
    gs.pl.clear();
    gs.targets = None;
    gs.barcode_file = None;
    str_arr_destroy(&mut gs.barcodes, gs.nbarcode);
    gs.barcodes.clear();
    gs.barcodes_present = false;
    gs.sid_list_file = None;
    str_arr_destroy(&mut gs.sample_ids, gs.nsid);
    gs.sample_ids.clear();
    gs.sample_ids_present = false;
    gs.refseq_file = None;
    str_arr_destroy(&mut gs.chroms, gs.nchrom);
    gs.chroms.clear();
    gs.chroms_present = false;
    gs.cell_tag = None;
    gs.umi_tag = None;
    if let Some(tp) = gs.tp.take() {
        thpool_destroy(tp);
    }
}
pub fn gll_setting_print(fp: &mut dyn Write, gs: &global_settings, prefix: &str) {
    let prefix: Vec<u8> = prefix
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "num of input files = {}", gs.nin);
    let _ = fp.write_all(&prefix);
    let _ = fp.write_all(b"out_dir = ");
    if let Some(p) = gs.out_dir.as_ref() {
        let bytes = path_bytes(p);
        let n = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        let _ = fp.write_all(&bytes[..n]);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b"\n");
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "is_out_zip = {}, is_genotype = {}",
        gs.is_out_zip as i32, gs.is_genotype as i32
    );
    let npos = if gs.is_target {
        gs.targets.as_ref().map(|r| r.nregs).unwrap_or(0)
    } else {
        gs.pl.len()
    };
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "is_target = {}, num_of_pos = {}",
        gs.is_target as i32,
        format_c_ld_usize(npos)
    );
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "num_of_barcodes = {}, num_of_samples = {}",
        gs.nbarcode, gs.nsid
    );
    let _ = fp.write_all(&prefix);
    let _ = fp.write_all(b"refseq file = ");
    if let Some(p) = gs.refseq_file.as_ref() {
        let bytes = path_bytes(p);
        let n = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        let _ = fp.write_all(&bytes[..n]);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b"\n");
    let _ = fp.write_all(&prefix);
    let _ = write!(fp, "{} chroms: ", gs.nchrom);
    for chrom in gs.chroms.iter().take(gs.nchrom.max(0) as usize) {
        let bytes: Vec<u8> = chrom
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&bytes);
        let _ = fp.write_all(b" ");
    }
    let _ = writeln!(fp);
    let _ = fp.write_all(&prefix);
    let _ = fp.write_all(b"cell-tag = ");
    if let Some(s) = gs.cell_tag.as_ref() {
        let bytes: Vec<u8> = s
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&bytes);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b", umi-tag = ");
    if let Some(s) = gs.umi_tag.as_ref() {
        let bytes: Vec<u8> = s
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&bytes);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b"\n");
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "nthreads = {}, tp_max_open = {}",
        gs.nthread, gs.tp_max_open
    );
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "mthreads = {}, tp_errno = {}, tp_ntry = {}",
        gs.mthread,
        gs.tp_errno.load(Ordering::SeqCst),
        gs.tp_ntry
    );
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "min_count = {}, min_maf = {}, doublet_gl = {}",
        gs.min_count,
        format_c_f64(gs.min_maf, "%.2f"),
        gs.doublet_gl as i32
    );
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "min_len = {}, min_mapq = {}", gs.min_len, gs.min_mapq);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "rflag_filter = {}, rflag_require = {}",
        gs.rflag_filter, gs.rflag_require
    );
    let _ = fp.write_all(&prefix);
    let _ = writeln!(
        fp,
        "max_depth = {}, max_pileup = {}, max_mem_mb = {}, no_orphan = {}",
        gs.max_depth, gs.max_pileup, gs.max_mem_mb, gs.no_orphan as i32
    );
}
pub fn thdata_init() -> thread_data {
    thread_data::default()
}
pub fn thdata_destroy(p: thread_data) {
    drop(p)
}
pub fn thdata_print(fp: &mut dyn Write, p: &thread_data) {
    let _ = writeln!(
        fp,
        "\tm = {}, n = {}",
        format_c_ld_usize(p.m),
        format_c_ld_usize(p.n)
    );
    let _ = writeln!(fp, "\ti = {}, ret = {}", p.i, p.ret);
}
pub fn create_tmp_fs(fs: &jfile_t, idx: i32, is_zip: i32, s: &mut KString) -> jfile_t {
    let mut t = jf_init();
    if let Some(base) = fs.fn_.as_ref() {
        let bytes = path_bytes(base);
        let n = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        s.s.extend(bytes[..n].iter().map(|&b| b as char));
    }
    s.s.push_str(&format!(".{idx}"));
    let path_bytes: Vec<u8> = s.s.chars().map(|ch| ch as u8).collect();
    t.fn_ = Some(path_from_bytes(&path_bytes));
    t.fm = Some("wb".to_string());
    t.is_zip = is_zip != 0;
    t.is_tmp = true;
    // The BGZF layer buffers as well.
    jf_set_bufsize(&mut t, 64 * 1024);
    t
}
pub fn create_tmp_files(fs: &jfile_t, n: i32, is_zip: i32) -> Vec<jfile_t> {
    let mut out = Vec::new();
    if n < 0 {
        jf_destroy(jfile_t::default());
        return out;
    }
    let mut ks = KString::default();
    for i in 0..n.max(0) {
        out.push(create_tmp_fs(fs, i, is_zip, &mut ks));
        ks.s.clear();
    }
    out
}
pub fn destroy_tmp_files(fs: Vec<jfile_t>, n: i32) -> i32 {
    let mut fs = fs;
    let m = jf_remove_all(&mut fs, n);
    for f in fs {
        jf_destroy(f);
    }
    m
}
/// Concatenates tmp matrices, adding the SNP numbers. `ret` is 0 on success;
/// `ns` and `nr` receive the numbers of SNPs and records.
pub fn merge_mtx(
    out: &mut jfile_t,
    in_: &mut [jfile_t],
    n: i32,
    ns: &mut usize,
    nr: &mut usize,
    ret: &mut i32,
) -> i32 {
    *ret = -2;
    let Some(in_) = in_.get_mut(..n.max(0) as usize) else {
        return 0;
    };
    if jf_open(out, None) < 0 {
        return 0;
    }
    let (mut k, mut m) = (1usize, 0usize);
    let mut processed = 0;
    let mut line = Vec::new();
    let mut prefix = b"1\t".to_vec();
    for input in in_ {
        if jf_open(input, Some("rb")) <= 0 {
            return processed;
        }
        loop {
            match jfile::read_line(input, &mut line) {
                Ok(true) => {}
                Ok(false) => break,
                Err(_) => {
                    jf_close(input);
                    return processed;
                }
            }
            if line.is_empty() {
                k += 1;
                prefix.clear();
                put_uint(&mut prefix, k);
                prefix.push(b'\t');
            } else {
                out.buf.extend_from_slice(&prefix);
                out.buf.extend_from_slice(&line);
                if !jfile::put_bytes(out, b"\n") {
                    jf_close(input);
                    return processed;
                }
                m += 1;
            }
        }
        jf_close(input);
        processed += 1;
    }
    *ns = k - 1;
    *nr = m;
    *ret = 0;
    processed
}

/// Concatenates tmp VCF files. `ret` is 0 on success.
pub fn merge_vcf(out: &mut jfile_t, in_: &mut [jfile_t], n: i32, ret: &mut i32) -> i32 {
    merge_lines(out, in_, n, ret).0
}

/// Returns the number of files that were merged and that of their lines.
pub(crate) fn merge_lines(
    out: &mut jfile_t,
    in_: &mut [jfile_t],
    n: i32,
    ret: &mut i32,
) -> (i32, usize) {
    let mut lines = 0;
    *ret = -2;
    let Some(in_) = in_.get_mut(..n.max(0) as usize) else {
        return (0, 0);
    };
    if jf_open(out, None) < 0 {
        return (0, 0);
    }
    let mut processed = 0;
    let mut buf = vec![0u8; 64 * 1024];
    for input in in_ {
        if jf_open(input, Some("rb")) <= 0 {
            return (processed, lines);
        }
        loop {
            let len = buf.len();
            let lr = jf_read(input, &mut buf, len);
            if lr == 0 {
                break;
            }
            if lr > 0 {
                let new = &buf[..lr as usize];
                lines += new.iter().filter(|b| **b == b'\n').count();
            }
            if lr < 0 || jf_write(out, &buf, lr as usize) != lr as i32 {
                jf_close(input);
                return (processed, lines);
            }
        }
        jf_close(input);
        processed += 1;
    }
    *ret = 0;
    (processed, lines)
}

/// Replaces the size line of a matrix file. Returns 0 on success, 1 if the file
/// has no records although `nr` is not 0, and -1 on failure.
pub fn rewrite_mtx(fs: &mut jfile_t, ns: usize, nsmp: i32, nr: usize) -> i32 {
    let mut new = create_tmp_fs(fs, 0, fs.is_zip as i32, &mut KString::default());
    let mut ret = -1;
    if jf_open(fs, Some("rb")) > 0 && jf_open(&mut new, Some("wb")) > 0 {
        ret = rewrite_mtx_body(fs, &mut new, ns, nsmp, nr);
    }
    jf_close(fs);
    if jf_close(&mut new) < 0 {
        ret = -1;
    }
    if ret == 0 {
        if let (Some(from), Some(to)) = (&new.fn_, &fs.fn_) {
            if std::fs::rename(from, truncate_nul_path(to)).is_ok() {
                return 0;
            }
        }
        ret = -1;
    }
    jf_remove(&mut new);
    ret
}

fn rewrite_mtx_body(fs: &mut jfile_t, new: &mut jfile_t, ns: usize, nsmp: i32, nr: usize) -> i32 {
    let mut line = Vec::new();
    let more = loop {
        match jfile::read_line(fs, &mut line) {
            Ok(true) if line.starts_with(b"%") => {
                line.push(b'\n');
                jfile::put_bytes(new, &line);
            }
            Ok(more) => break more && !line.is_empty(),
            Err(_) => return -1,
        }
    };
    if !more && nr != 0 {
        return 1;
    }
    jf_puts(&format!("{ns}\t{nsmp}\t{nr}\n"), new);
    if nr == 0 {
        return 0;
    }
    line.push(b'\n');
    jfile::put_bytes(new, &line);
    let mut buf = vec![0u8; 64 * 1024];
    loop {
        let len = buf.len();
        match jf_read(fs, &mut buf, len) {
            0 => return 0,
            n if n < 0 => return -1,
            n => jf_write(new, &buf, n as usize),
        };
    }
}
pub fn snp_init() -> snp_t {
    snp_t::default()
}
pub fn snp_destroy(p: snp_t) {
    drop(p)
}
pub fn snp_reset(p: &mut snp_t) {
    *p = snp_t::default();
}
/// Loads the biallelic SNPs of a BCF file.
fn snplist_from_bcf(
    input: impl std::io::BufRead,
    pl: &mut snplist_t,
    print_skip: i32,
) -> std::io::Result<usize> {
    let mut sites = aln::bcf::BcfSites::new(input)?;
    let mut n = 0;
    let mut ordinal = 0;
    while let Some(site) = sites.next()? {
        ordinal += 1;
        let why = match &site.alleles[..] {
            [r, ..] if r.len() > 1 => "ref_len > 1",
            [_, a] if a.len() > 1 => "alt_len > 1",
            [_, _, _, ..] => "n_allele > 2",
            alleles => {
                let base = |i: usize| {
                    let a: Option<&&[u8]> = alleles.get(i);
                    a.and_then(|a| a.first()).map_or(0, |&b| b as i8)
                };
                pl.push(snp_t {
                    chr: Some(site.chrom.iter().map(|&b| b as char).collect()),
                    pos: site.pos,
                    ref_: base(0),
                    alt: base(1),
                });
                n += 1;
                continue;
            }
        };
        if print_skip != 0 {
            eprintln!("[W::get_snplist_from_vcf] skip No.{ordinal} SNP: {why}.");
        }
    }
    Ok(n)
}

pub fn get_snplist_from_vcf(
    fn_: &str,
    pl: &mut snplist_t,
    ret: &mut i32,
    print_skip: i32,
) -> usize {
    *ret = -1;
    if fn_.is_empty() {
        return 0;
    }
    let fn_bytes: Vec<u8> = fn_
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let fn_path = path_from_bytes(&fn_bytes);
    let fn_ = fn_path.display();
    // The file is opened once only, as it may be a pipe.
    let opened =
        aln::sam::open_text(&fn_path).and_then(|r| aln::sam::peek(r, aln::bcf::MAGIC.len()));
    let (magic, mut input) = match opened {
        Ok(x) => x,
        Err(e) => {
            eprintln!("[E::get_snplist_from_vcf] could not open '{fn_}': {e}");
            return 0;
        }
    };
    if magic == aln::bcf::MAGIC {
        return match snplist_from_bcf(input, pl, print_skip) {
            Ok(n) => {
                *ret = 0;
                n
            }
            Err(e) => {
                eprintln!("[E::get_snplist_from_vcf] error when parsing '{fn_}': {e}");
                0
            }
        };
    }
    let mut n = 0usize;
    let mut ordinal = 1usize;
    let mut line_buf = Vec::new();
    // Set by the header.
    let mut is_vcf = false;
    loop {
        match aln::sam::read_line(&mut input, &mut line_buf) {
            Ok(true) => {}
            Ok(false) => break,
            Err(e) => {
                eprintln!("[E::get_snplist_from_vcf] failed to read '{fn_}': {e}");
                return n;
            }
        }
        let line = &line_buf[..];
        if line.is_empty() || line[0] == b'#' {
            is_vcf |= line.starts_with(b"##fileformat=VCF") || line.starts_with(b"#CHROM\tPOS\t");
            continue;
        }
        // Only the first five columns matter.
        let fields: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').take(5).collect();
        let too_large = |f: &&[u8]| {
            // Blanks and a sign are allowed.
            let digits = f
                .iter()
                .skip_while(|b| b.is_ascii_whitespace() || matches!(b, b'+' | b'-'))
                .take_while(|b| b.is_ascii_digit());
            digits.count() > 18
        };
        if !is_vcf {
            // As in C. Other formats, e.g. BED, count positions differently.
            eprintln!(
                "[E::get_snplist_from_vcf] '{fn_}' is not a VCF or BCF file: it has no VCF header"
            );
            return n;
        }
        if fields.len() < 2 || Some(&fields[1]).is_some_and(too_large) {
            eprintln!(
                "[E::get_snplist_from_vcf] error when parsing '{fn_}': malformed record No.{ordinal}{}",
                if fields.len() < 2 {
                    ": columns must be separated by tabs"
                } else {
                    ""
                }
            );
            return n;
        }
        let mut snp = snp_init();
        snp.pos = if fields.len() < 2 {
            0
        } else {
            let pos_field = fields[1];
            let mut pos_i = 0usize;
            while pos_i < pos_field.len() && pos_field[pos_i].is_ascii_whitespace() {
                pos_i += 1;
            }
            let mut pos_sign = 1_i64;
            if pos_i < pos_field.len() && matches!(pos_field[pos_i], b'+' | b'-') {
                if pos_field[pos_i] == b'-' {
                    pos_sign = -1;
                }
                pos_i += 1;
            }
            let pos_start = pos_i;
            let mut pos_value = 0_i64;
            while pos_i < pos_field.len() && pos_field[pos_i].is_ascii_digit() {
                pos_value = pos_value
                    .saturating_mul(10)
                    .saturating_add((pos_field[pos_i] - b'0') as i64);
                pos_i += 1;
            }
            if pos_i == pos_start {
                -1
            } else {
                let pos1 = pos_sign.saturating_mul(pos_value) as hts_pos_t;
                if pos1 <= 0 {
                    -1
                } else {
                    pos1 - 1
                }
            }
        };
        let chr_len = fields[0]
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(fields[0].len());
        snp.chr = Some(fields[0][..chr_len].iter().map(|&b| b as char).collect());
        if fields.len() >= 4 {
            let ref_allele = if fields[3].is_empty() {
                b".".as_slice()
            } else {
                fields[3]
            };
            let ref_len = ref_allele
                .iter()
                .position(|&b| b == 0)
                .unwrap_or(ref_allele.len());
            if ref_len == 1 {
                snp.ref_ = ref_allele[0] as i8;
            } else if ref_len > 1 {
                if print_skip != 0 {
                    eprintln!("[W::get_snplist_from_vcf] skip No.{ordinal} SNP: ref_len > 1.");
                }
                ordinal += 1;
                snp_destroy(snp);
                continue;
            }
        }
        if fields.len() >= 5 {
            let alt_field = if fields[4].is_empty() {
                b".".as_slice()
            } else {
                fields[4]
            };
            let alt_len = alt_field
                .iter()
                .position(|&b| b == 0)
                .unwrap_or(alt_field.len());
            let alt_field = &alt_field[..alt_len];
            let alts: Vec<&[u8]> = alt_field.split(|&b| b == b',').collect();
            if alts.len() == 1 {
                let alt_len = alts[0]
                    .iter()
                    .position(|&b| b == 0)
                    .unwrap_or(alts[0].len());
                if alt_len == 1 {
                    snp.alt = alts[0][0] as i8;
                } else if alt_len > 1 {
                    if print_skip != 0 {
                        eprintln!("[W::get_snplist_from_vcf] skip No.{ordinal} SNP: alt_len > 1.");
                    }
                    ordinal += 1;
                    snp_destroy(snp);
                    continue;
                }
            } else if alts.len() > 1 {
                if print_skip != 0 {
                    eprintln!("[W::get_snplist_from_vcf] skip No.{ordinal} SNP: n_allele > 2.");
                }
                ordinal += 1;
                snp_destroy(snp);
                continue;
            }
        }
        pl.push(snp);
        n += 1;
        ordinal += 1;
    }
    *ret = 0;
    n
}
pub fn biallele_init() -> biallele_t {
    biallele_t::default()
}
pub fn biallele_destroy(p: biallele_t) {
    drop(p)
}
pub fn biallele_reset(_p: &mut biallele_t) {}
pub fn csp_pileup_init() -> csp_pileup_t {
    csp_pileup_t {
        b: Some(BamRecord::default()),
        ..csp_pileup_t::default()
    }
}
pub fn csp_pileup_destroy(p: csp_pileup_t) {
    drop(p)
}
pub fn csp_pileup_reset(p: &mut csp_pileup_t) -> i32 {
    *p = csp_pileup_t {
        b: Some(BamRecord::default()),
        ..csp_pileup_t::default()
    };
    0
}
pub fn csp_pileup_reset_(p: &mut csp_pileup_t) {}
pub fn csp_pileup_print(fp: &mut dyn Write, p: &csp_pileup_t) {
    let _ = writeln!(fp, "qpos = {}", p.qpos);
    let _ = fp.write_all(b"base = ");
    let _ = fp.write_all(&[p.base as u8]);
    let _ = writeln!(fp, ", qual = {}", p.qual);
    let _ = writeln!(
        fp,
        "is_refskip = {}, is_del = {}",
        p.is_refskip as i32, p.is_del as i32
    );
    let _ = fp.write_all(b"umi = ");
    if let Some(umi) = &p.umi {
        let bytes: Vec<u8> = umi
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&bytes);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b", cb = ");
    if let Some(cb) = &p.cb {
        let bytes: Vec<u8> = cb
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&bytes);
    } else {
        let _ = fp.write_all(b"(null)");
    }
    let _ = fp.write_all(b"\n");
    let _ = writeln!(fp, "len_aln = {}", p.laln);
}
pub fn umi_unit_init() -> umi_unit_t {
    umi_unit_t::default()
}
pub fn umi_unit_destroy(p: umi_unit_t) {
    drop(p)
}
pub fn list_uu_init() -> list_uu_t {
    Vec::new()
}
pub fn get_qual_vector(qual: f64, cap_bq: f64, min_bq: f64, rv: &mut [f64]) -> i32 {
    if rv.len() < 4 {
        return -1;
    }
    let bq = cap_bq.min(qual).max(min_bq);
    let p = 0.1_f64.powf(bq / 10.0);
    rv[0] = (1.0 - p).ln();
    rv[1] = (0.75 - 2.0 / 3.0 * p).ln();
    rv[2] = (0.5 - 1.0 / 3.0 * p).ln();
    rv[3] = p.ln();
    0
}
pub fn qual_matrix_to_geno(
    qm: &[[f64; 4]; 5],
    bc: &[usize; 5],
    ref_idx: i8,
    alt_idx: i8,
    db: i32,
    gl: &mut [f64],
    n: &mut i32,
) -> i32 {
    if gl.len() < 5 {
        return -1;
    }
    let ref_idx = ref_idx as usize;
    let alt_idx = alt_idx as usize;
    if ref_idx >= 5 || alt_idx >= 5 {
        return -1;
    }
    let mut other_idx = Vec::new();
    for i in 0..5 {
        if i != ref_idx && i != alt_idx {
            other_idx.push(i);
        }
    }
    let ref_read = bc[ref_idx] as f64;
    let alt_read = bc[alt_idx] as f64;
    let ref_qual = &qm[ref_idx];
    let alt_qual = &qm[alt_idx];
    let mut oth_qual = 0.0;
    let mut tmp_qual = 0.0;
    for i in other_idx {
        oth_qual += qm[i][3];
        tmp_qual += bc[i] as f64;
    }
    oth_qual += (2.0_f64 / 3.0).ln() * tmp_qual;
    gl[0] = oth_qual + ref_qual[0] + alt_qual[3] + (1.0_f64 / 3.0).ln() * alt_read;
    gl[1] = oth_qual + ref_qual[2] + alt_qual[2];
    gl[2] = oth_qual + ref_qual[3] + alt_qual[0] + (1.0_f64 / 3.0).ln() * ref_read;
    if db != 0 {
        gl[3] = oth_qual + ref_qual[1] + (1.0_f64 / 4.0).ln() * alt_read;
        gl[4] = oth_qual + alt_qual[1] + (1.0_f64 / 4.0).ln() * ref_read;
        *n = 5;
    } else {
        *n = 3;
    }
    0
}
pub fn infer_allele(bc: &[usize; 5], ref_idx: &mut i8, alt_idx: &mut i8) {
    let (mut m1, mut m2, mut k1, mut k2) = if bc[0] < bc[1] {
        (bc[1], bc[0], 1_i8, 0_i8)
    } else {
        (bc[0], bc[1], 0_i8, 1_i8)
    };
    for i in 2..5 {
        if bc[i] > m1 {
            m2 = m1;
            k2 = k1;
            m1 = bc[i];
            k1 = i as i8;
        } else if bc[i] > m2 {
            m2 = bc[i];
            k2 = i as i8;
        }
    }
    *ref_idx = k1;
    *alt_idx = k2;
}
pub fn infer_alt(bc: &[usize; 5], ref_idx: i8, alt_idx: &mut i8) {
    let mut k = -1_i8;
    let mut m = 0_usize;
    for i in 0..5 {
        if ref_idx == i as i8 {
            continue;
        }
        if bc[i] > m {
            k = i as i8;
            m = bc[i];
        }
    }
    *alt_idx = if k == -1 {
        if ref_idx == 0 {
            1
        } else {
            0
        }
    } else {
        k
    };
}
pub fn mtx_value_AD(mplp: &mut csp_mplp_t, plp: &mut csp_plp_t) -> mtx_value_t {
    plp.ad
}
pub fn mtx_value_DP(mplp: &mut csp_mplp_t, plp: &mut csp_plp_t) -> mtx_value_t {
    plp.dp
}
pub fn mtx_value_OTH(mplp: &mut csp_mplp_t, plp: &mut csp_plp_t) -> mtx_value_t {
    plp.oth
}

pub static mtx_ntags: mtx_iter_t = 3;
pub static mtx_tags: [&str; 3] = ["AD", "DP", "OTH"];
pub static mtx_value_funcs: [mtx_value_func_t; 3] = [mtx_value_AD, mtx_value_DP, mtx_value_OTH];

pub fn csp_get_mtx_fn(tag: &str) -> String {
    let tag: String = tag.chars().take_while(|&ch| ch != '\0').collect();
    format!("cellSNP.tag.{tag}.mtx")
}
pub fn csp_get_mtx_idx(tag: &str) -> mtx_iter_t {
    for i in 0..mtx_ntags {
        if c_strcmp(tag, mtx_tags[i as usize]) == 0 {
            return i;
        }
    }
    -1
}
pub fn csp_get_mtx_value_func(i: mtx_iter_t) -> Option<mtx_value_func_t> {
    mtx_value_funcs.get(usize::try_from(i).ok()?).copied()
}
pub fn mtx_tag_fs_init() -> mtx_tag_fs {
    mtx_tag_fs::default()
}
pub fn mtx_tag_fs_destroy(p: mtx_tag_fs) {
    drop(p)
}

pub fn umi_unit_reset(_p: &mut umi_unit_t) {}

pub fn list_uu_destroy(v: list_uu_t) {
    drop(v)
}

pub fn pool_str_free(s: String) {
    drop(s)
}

pub fn pool_str_reset(s: &mut String) {
    s.clear();
}

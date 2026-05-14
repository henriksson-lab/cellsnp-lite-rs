#![allow(
    dead_code,
    non_camel_case_types,
    non_snake_case,
    non_upper_case_globals,
    unused_variables
)]

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::fs::{remove_file as unlink_path, File, OpenOptions};
use std::io::{BufReader, Cursor, ErrorKind, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicI32, Ordering};
use std::sync::Arc;

use flate2::read::MultiGzDecoder;

pub mod htslib_mini_rs;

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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AlignmentFormat {
    Bam,
    Cram,
    Sam,
}

fn append_path_suffix(path: &PathBuf, suffix: &[u8]) -> PathBuf {
    let mut bytes = path_bytes(path).into_owned();
    bytes.extend_from_slice(suffix);
    path_from_bytes(&bytes)
}

fn indexed_bam_sidecar_exists(path: &PathBuf) -> bool {
    if append_path_suffix(path, b".bai").exists() || append_path_suffix(path, b".csi").exists() {
        return true;
    }
    if path.extension().is_some_and(|ext| ext == "bam") {
        let mut bai = path.clone();
        bai.set_extension("bai");
        if bai.exists() {
            return true;
        }
    }
    false
}

fn detect_alignment_format(path: &PathBuf) -> AlignmentFormat {
    if let Ok(mut file) = File::open(path) {
        let mut magic = [0; 4];
        if file.read_exact(&mut magic).is_ok() && magic == *b"CRAM" {
            return AlignmentFormat::Cram;
        }
    }
    if let Ok(file) = File::open(path) {
        let mut reader = noodles::bgzf::io::Reader::new(file);
        let mut magic = [0; 4];
        if reader.read_exact(&mut magic).is_ok() && magic == *b"BAM\x01" {
            return AlignmentFormat::Bam;
        }
    }
    AlignmentFormat::Sam
}

fn is_bcf_file(path: &PathBuf) -> bool {
    if let Ok(mut file) = File::open(path) {
        let mut magic = [0; 3];
        if file.read_exact(&mut magic).is_ok() && magic == *b"BCF" {
            return true;
        }
    }
    if let Ok(file) = File::open(path) {
        let mut reader = noodles::bgzf::io::Reader::new(file);
        let mut magic = [0; 3];
        if reader.read_exact(&mut magic).is_ok() && magic == *b"BCF" {
            return true;
        }
    }
    false
}

fn is_gzip_or_bgzf_file(path: &PathBuf, _path_bytes: &[u8]) -> bool {
    if let Ok(mut file) = File::open(path) {
        let mut magic = [0; 2];
        if file.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b] {
            return true;
        }
    }
    false
}

fn read_hts_text_bytes(path: &PathBuf, path_bytes: &[u8]) -> Result<Vec<u8>, ()> {
    if is_gzip_or_bgzf_file(path, path_bytes) {
        let file = File::open(path).map_err(|_| ())?;
        let mut reader = noodles::bgzf::io::Reader::new(file);
        let mut bytes = Vec::new();
        if reader.read_to_end(&mut bytes).is_err() {
            bytes.clear();
            let file = File::open(path).map_err(|_| ())?;
            let mut reader = MultiGzDecoder::new(file);
            reader.read_to_end(&mut bytes).map_err(|_| ())?;
        }
        Ok(bytes)
    } else {
        std::fs::read(path).map_err(|_| ())
    }
}

fn alignment_reference_names(path: &PathBuf, gs: &global_settings) -> Result<Vec<String>, ()> {
    let path = truncate_nul_path(path);
    let mut names = Vec::new();
    macro_rules! collect_ref_names {
        ($refs:expr) => {{
            let refs = $refs;
            for i in 0..refs.len() {
                if let Some((name, _)) = refs.get_index(i) {
                    names.push(name.iter().map(|&b| b as char).collect());
                }
            }
        }};
    }
    match detect_alignment_format(&path) {
        AlignmentFormat::Bam => {
            let file = File::open(&path).map_err(|_| ())?;
            let mut reader = noodles::bam::io::Reader::new(file);
            let header = reader.read_header().map_err(|_| ())?;
            collect_ref_names!(header.reference_sequences());
        }
        AlignmentFormat::Cram => {
            let mut builder = noodles::cram::io::reader::Builder::default();
            if let Some(refseq) = gs.refseq_file.as_ref() {
                let refseq = truncate_nul_path(refseq);
                let indexed_reader = noodles::fasta::io::indexed_reader::Builder::default()
                    .build_from_path(&refseq)
                    .map_err(|_| ())?;
                let repository = noodles::fasta::Repository::new(
                    noodles::fasta::repository::adapters::IndexedReader::new(indexed_reader),
                );
                builder = builder.set_reference_sequence_repository(repository);
            }
            let mut reader = builder.build_from_path(&path).map_err(|_| ())?;
            let header = reader.read_header().map_err(|_| ())?;
            collect_ref_names!(header.reference_sequences());
        }
        AlignmentFormat::Sam => {
            let bytes = read_hts_text_bytes(&path, &path_bytes(&path))?;
            let mut reader = noodles::sam::io::Reader::new(BufReader::new(Cursor::new(bytes)));
            let header = reader.read_header().map_err(|_| ())?;
            collect_ref_names!(header.reference_sequences());
        }
    }
    Ok(names)
}

fn indexed_bam_nonempty_reference_names(
    path: &PathBuf,
    reference_names: &[String],
) -> Option<Vec<String>> {
    if !matches!(detect_alignment_format(path), AlignmentFormat::Bam)
        || !indexed_bam_sidecar_exists(path)
    {
        return None;
    }

    let path_c = std::ffi::CString::new(path_bytes(path).as_ref()).ok()?;
    let mode_c = std::ffi::CString::new("r").unwrap();
    let fp = unsafe { htslib_mini_rs::hts_open(path_c.as_ptr(), mode_c.as_ptr()) };
    if fp.is_null() {
        return None;
    }

    let hdr = unsafe { htslib_mini_rs::sam_hdr_read(fp) };
    if hdr.is_null() {
        unsafe {
            htslib_mini_rs::hts_close(fp);
        }
        return None;
    }

    let idx = unsafe { htslib_mini_rs::sam_index_load(fp, path_c.as_ptr()) };
    if idx.is_null() {
        unsafe {
            htslib_mini_rs::sam_hdr_destroy(hdr);
            htslib_mini_rs::hts_close(fp);
        }
        return None;
    }

    let mut filtered = Vec::with_capacity(reference_names.len());
    let mut complete = true;
    for name in reference_names {
        let name: String = name.chars().take_while(|&ch| ch != '\0').collect();
        let Ok(name_c) = std::ffi::CString::new(name.as_bytes()) else {
            complete = false;
            break;
        };
        let tid = unsafe { htslib_mini_rs::sam_hdr_name2tid(hdr, name_c.as_ptr()) };
        if tid < 0 {
            complete = false;
            break;
        }
        let target_len = unsafe { htslib_mini_rs::sam_hdr_tid2len(hdr, tid) };
        if target_len <= 0 {
            continue;
        }
        let itr = unsafe { htslib_mini_rs::sam_itr_queryi(idx, tid, 0, target_len) };
        if itr.is_null() {
            complete = false;
            break;
        }
        let has_index_chunks = unsafe { (*itr).n_off > 0 };
        unsafe {
            htslib_mini_rs::hts_itr_destroy(itr);
        }
        if has_index_chunks {
            filtered.push(name);
        }
    }

    unsafe {
        htslib_mini_rs::hts_idx_destroy(idx);
        htslib_mini_rs::sam_hdr_destroy(hdr);
        htslib_mini_rs::hts_close(fp);
    }

    if complete {
        Some(filtered)
    } else {
        None
    }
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
pub static threads_keepalive: AtomicI32 = AtomicI32::new(0);
pub static threads_on_hold: AtomicI32 = AtomicI32::new(0);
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
pub const seq_nt16_int: [i8; 16] = [4, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, 4];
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
    csp_nt5_str[i as usize] as i8
}

pub fn bam_seq_idx2base(i: i32) -> i8 {
    seq_nt16_str[i as usize] as i8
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

pub fn bam_str2flag(v: &str) -> Option<i32> {
    let v: String = v.chars().take_while(|&ch| ch != '\0').collect();
    let bytes: Vec<u8> = v.chars().map(|ch| ch as u8).collect();
    let mut start = 0usize;
    while start < bytes.len() && bytes[start].is_ascii_whitespace() {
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
        return Some(if sign < 0 {
            if value >= (1_u128 << 63) {
                i64::MIN as i32
            } else {
                (-(value as i64)) as i32
            }
        } else if value > i64::MAX as u128 {
            i64::MAX as i32
        } else {
            value as i64 as i32
        });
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
    for i in 0..n.max(0) as usize {
        sum = sum.wrapping_add(a[i]);
    }
    sum
}

pub fn get_sum_of_arr_usize(a: &[usize], n: i32) -> usize {
    let mut sum = 0usize;
    for i in 0..n.max(0) as usize {
        sum = sum.wrapping_add(a[i]);
    }
    sum
}

pub fn get_sum_of_arr_f64(a: &[f64], n: i32) -> f64 {
    let mut sum = 0.0;
    for i in 0..n.max(0) as usize {
        sum += a[i];
    }
    sum
}

pub fn get_idx_of_max_i32(a: &[i32], n: i32) -> i32 {
    let mut j = 0usize;
    let mut max = a[0];
    for i in 1..n.max(0) as usize {
        if a[i] > max {
            max = a[i];
            j = i;
        }
    }
    j as i32
}

pub fn get_idx_of_max_usize(a: &[usize], n: i32) -> i32 {
    let mut j = 0usize;
    let mut max = a[0];
    for i in 1..n.max(0) as usize {
        if a[i] > max {
            max = a[i];
            j = i;
        }
    }
    j as i32
}

pub fn get_idx_of_max_f64(a: &[f64], n: i32) -> i32 {
    let mut j = 0usize;
    let mut max = a[0];
    for i in 1..n.max(0) as usize {
        if a[i] > max {
            max = a[i];
            j = i;
        }
    }
    j as i32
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

pub fn kv_roundup32(mut x: usize) -> usize {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

pub fn kv_init<T>(v: &mut KVec<T>) {
    v.n = 0;
    v.m = 0;
    v.a.clear();
}

pub fn kv_destroy<T>(v: &mut KVec<T>) {
    v.n = 0;
    v.m = 0;
    v.a.clear();
}

pub fn kv_size<T>(v: &KVec<T>) -> usize {
    v.n
}

pub fn kv_max<T>(v: &KVec<T>) -> usize {
    v.m
}

pub fn kv_resize<T: Default + Clone>(v: &mut KVec<T>, s: usize) {
    v.m = s;
    if v.a.len() < v.m {
        v.a.resize(v.m, T::default());
    } else {
        v.a.truncate(v.m);
    }
}

pub fn kv_copy<T: Default + Clone>(v1: &mut KVec<T>, v0: &KVec<T>) {
    if v1.m < v0.n {
        kv_resize(v1, v0.n);
    }
    v1.n = v0.n;
    for i in 0..v0.n {
        v1.a[i] = v0.a[i].clone();
    }
}

pub fn kv_push<T: Default + Clone>(v: &mut KVec<T>, x: T) {
    if v.n == v.m {
        v.m = if v.m != 0 { v.m << 1 } else { 2 };
        if v.a.len() < v.m {
            v.a.resize(v.m, T::default());
        }
    }
    v.a[v.n] = x;
    v.n += 1;
}

pub fn kv_pushp<T: Default + Clone>(v: &mut KVec<T>) -> &mut T {
    if v.n == v.m {
        v.m = if v.m != 0 { v.m << 1 } else { 2 };
        if v.a.len() < v.m {
            v.a.resize(v.m, T::default());
        }
    }
    let i = v.n;
    v.n += 1;
    &mut v.a[i]
}

pub fn kv_pop<T: Clone>(v: &mut KVec<T>) -> T {
    v.n = v.n.wrapping_sub(1);
    v.a[v.n].clone()
}

pub fn kv_A<T>(v: &KVec<T>, i: usize) -> &T {
    &v.a[i]
}

pub fn kv_A_mut<T>(v: &mut KVec<T>, i: usize) -> &mut T {
    &mut v.a[i]
}

pub fn kv_a<T: Default + Clone>(v: &mut KVec<T>, i: usize) -> &mut T {
    if v.m <= i {
        v.m = i + 1;
        v.n = i + 1;
        v.m = kv_roundup32(v.m);
        if v.a.len() < v.m {
            v.a.resize(v.m, T::default());
        }
    } else if v.n <= i {
        v.n = i + 1;
    }
    &mut v.a[i]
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
    for i in 0..n.saturating_sub(1).max(0) as usize {
        s.s.push_str(&format_one(&a[i], fmt));
        s.s.push((c as u8) as char);
    }
    if n >= 1 {
        s.s.push_str(&format_one(&a[(n - 1) as usize], fmt));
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
        format_fixed(precision)
    } else {
        format!("{v}")
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct KString {
    pub s: String,
}

#[derive(Debug, Clone, Default)]
pub struct KVec<T> {
    pub n: usize,
    pub m: usize,
    pub a: Vec<T>,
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
pub struct HtsFile {
    pub path: Option<PathBuf>,
}

#[derive(Debug, Clone, Default)]
pub struct HtsIndex;

#[derive(Debug, Clone, Default)]
pub struct HtsIterator;

pub struct BamFetchCache {
    pub path: PathBuf,
    pub reader: noodles::bam::io::Reader<noodles::bgzf::io::Reader<File>>,
    pub header: noodles::sam::Header,
    pub index: noodles::bam::bai::Index,
    pub reference_names: Vec<String>,
    pub window_chrom: Option<String>,
    pub window_start: hts_pos_t,
    pub window_end: hts_pos_t,
    pub window_records: Vec<CachedBamRecord>,
}

pub struct CachedBamRecord {
    pub start: hts_pos_t,
    pub end: hts_pos_t,
    pub record: noodles::bam::Record,
}

#[derive(Debug, Clone, Default)]
pub struct BamPileup1 {
    pub b: Arc<BamRecord>,
    pub qpos: i32,
    pub is_refskip: bool,
    pub is_del: bool,
}

#[derive(Debug, Clone, Default)]
pub struct Faidx;

#[derive(Debug, Clone, Default)]
pub struct RegidxRecord {
    pub chrom: String,
    pub pos: hts_pos_t,
    pub ref_: i8,
    pub alt: i8,
}

#[derive(Debug, Clone, Default)]
pub struct Regidx {
    pub nregs: usize,
    pub records: Vec<RegidxRecord>,
}

fn regidx_overlap(targets: &Regidx, chrom: &str, beg: hts_pos_t, end: hts_pos_t) -> bool {
    targets
        .records
        .iter()
        .any(|rec| rec.chrom == chrom && rec.pos >= beg && rec.pos <= end)
}

#[derive(Debug, Default)]
pub struct jfile_t {
    pub fn_: Option<PathBuf>,
    pub fm: Option<String>,
    pub file: Option<File>,
    pub is_zip: bool,
    pub is_tmp: bool,
    pub is_open: bool,
    pub ks: KString,
    pub buf: KString,
    pub write_buf: Vec<u8>,
    pub bufsize: usize,
    pub read_cache: Vec<u8>,
    pub read_pos: usize,
    pub read_loaded: bool,
}

pub type JF_ZFILE = jfile_t;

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
pub type list_qu_t = Vec<qual_t>;
pub type map_ug_t = HashSet<String>;
pub type map_sg_t = HashMap<String, csp_plp_t>;
pub type pool_uu_t = JMemPool<umi_unit_t>;
pub type pool_ul_t = JMemPool<list_uu_t>;
pub type pool_str_t = JMemPool<String>;
pub type pool_ps_t = pool_str_t;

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
}

#[derive(Debug, Clone, Default)]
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
    pub hsg_iter: Vec<String>,
    pub hsg_index: HashMap<String, usize>,
    pub touched_sg: Vec<String>,
    pub nsg: i32,
    pub pu: pool_uu_t,
    pub pl: pool_ul_t,
    pub su: pool_ps_t,
    pub qvec: [f64; 4],
    pub fai: Option<Faidx>,
}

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
    pub tp_errno: i32,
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

#[derive(Debug, Clone, Default)]
pub struct csp_bam_fs {
    pub fp: Option<HtsFile>,
    pub hdr: Option<BamHeader>,
    pub idx: Option<HtsIndex>,
}

#[derive(Debug, Default)]
pub struct thread_data {
    pub gs: Option<global_settings>,
    pub bfs: Vec<csp_bam_fs>,
    pub nfs: i32,
    pub iter: Vec<Vec<HtsIterator>>,
    pub niter: i32,
    pub nitr: i32,
    pub m: usize,
    pub n: usize,
    pub i: i32,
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

#[derive(Debug, Default)]
pub struct mp_aux_t {
    pub fp: Option<HtsFile>,
    pub itr: Option<HtsIterator>,
    pub chrom: Option<String>,
    pub gs: Option<global_settings>,
}

#[derive(Debug, Clone, Default)]
pub struct pair {
    pub a: i32,
    pub b: i32,
}

#[derive(Debug, Clone, Default)]
pub struct JMemPool<T> {
    pub l: usize,
    pub n: usize,
    pub m: usize,
    pub a: Vec<T>,
    pub is_reset: bool,
}

pub type threadpool = thpool_;

#[derive(Debug, Clone, Default)]
pub struct pthread_mutex_t;

#[derive(Debug, Clone, Default)]
pub struct pthread_cond_t;

#[derive(Debug, Clone, Default)]
pub struct pthread_t;

#[derive(Debug, Clone, Default)]
pub struct bsem {
    pub mutex: pthread_mutex_t,
    pub cond: pthread_cond_t,
    pub v: i32,
}

#[derive(Debug, Clone, Default)]
pub struct job {
    pub prev: *mut job,
    pub function: Option<fn(usize)>,
    pub arg: *mut std::ffi::c_void,
}

#[derive(Debug, Clone, Default)]
pub struct jobqueue {
    pub front: *mut job,
    pub rear: *mut job,
    pub rwmutex: pthread_mutex_t,
    pub len: i32,
    pub has_jobs: bsem,
    pub jobs: VecDeque<job>,
}

#[derive(Debug, Clone, Default)]
pub struct thread {
    pub id: i32,
    pub pthread: pthread_t,
    pub thpool_p: *mut thpool_,
}

#[derive(Debug, Clone, Default)]
pub struct thpool_ {
    pub threads: Vec<thread>,
    pub jobqueue: jobqueue,
    pub num_threads_alive: i32,
    pub num_threads_working: i32,
    pub thcount_lock: pthread_mutex_t,
    pub threads_all_idle: pthread_cond_t,
    pub keepalive: bool,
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

pub fn cli_main() -> anyhow::Result<()> {
    let argv: Vec<String> = std::env::args_os()
        .map(|arg| {
            path_bytes(Path::new(&arg))
                .iter()
                .map(|&b| b as char)
                .collect()
        })
        .collect();
    let code = cellsnp_main(argv.len() as i32, &argv);
    if code == 0 {
        Ok(())
    } else {
        std::process::exit(code);
    }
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
    let n_usize = n as usize;
    for i in 0..n_usize.saturating_sub(1) {
        s.s.extend(a[i].chars().take_while(|&ch| ch != '\0'));
        s.s.push((c as u8) as char);
    }
    s.s.extend(a[n_usize - 1].chars().take_while(|&ch| ch != '\0'));
    n as i32
}
pub fn mp_aux_init() -> mp_aux_t {
    mp_aux_t::default()
}
pub fn mp_aux_destroy(p: mp_aux_t) {
    drop(p)
}
pub fn mp_aux_reset(p: &mut mp_aux_t) {}
pub fn mp_func(data: &mut mp_aux_t, b: &mut BamRecord) -> i32 {
    let Some(gs) = data.gs.as_ref() else {
        return -1;
    };
    if b.tid < 0 || (b.flag & BAM_FUNMAP) != 0 {
        return -1;
    }
    if b.mapq < gs.min_mapq {
        return -1;
    }
    if gs.rflag_filter != 0 && (gs.rflag_filter & b.flag) != 0 {
        return -1;
    }
    if gs.rflag_require != 0 && (gs.rflag_require & b.flag) == 0 {
        return -1;
    }
    if gs.no_orphan && (b.flag & BAM_FPAIRED) != 0 && (b.flag & BAM_FPROPER_PAIR) == 0 {
        return -1;
    }
    if use_target(gs) {
        let (Some(targets), Some(chrom)) = (gs.targets.as_ref(), data.chrom.as_deref()) else {
            return -1;
        };
        let ref_len = b
            .cigar
            .iter()
            .filter_map(|&(op, l)| {
                (op == BAM_CMATCH
                    || op == BAM_CEQUAL
                    || op == BAM_CDIFF
                    || op == BAM_CDEL
                    || op == BAM_CREF_SKIP)
                    .then_some(l.max(0) as hts_pos_t)
            })
            .sum::<hts_pos_t>();
        let end = b.pos + ref_len - 1;
        if !regidx_overlap(targets, chrom, b.pos, end) {
            return -1;
        }
    }
    0
}
pub fn pileup_read(
    pos: hts_pos_t,
    bp: &BamPileup1,
    p: &mut csp_pileup_t,
    gs: &global_settings,
) -> i32 {
    p.b = Some(bp.b.as_ref().clone());
    if use_umi(gs) {
        p.umi = None;
        let tag = c_aux_tag2(gs.umi_tag.as_ref().unwrap());
        p.umi = get_bam_aux_str(&bp.b, tag);
        if p.umi.is_none() {
            return 1;
        }
    }
    if use_barcodes(gs) {
        p.cb = None;
        let tag = c_aux_tag2(gs.cell_tag.as_ref().unwrap());
        p.cb = get_bam_aux_str(&bp.b, tag);
        if p.cb.is_none() {
            return 1;
        }
    }
    if bp.b.pos > pos {
        return -1;
    }
    if bp.is_del {
        return 2;
    }
    if bp.is_refskip {
        return 2;
    }
    if gs.min_len > 0 {
        let mut laln = 0u32;
        for &(op, l) in &bp.b.cigar {
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                laln += l.max(0) as u32;
            }
        }
        if laln < gs.min_len.max(0) as u32 {
            return 2;
        }
        p.laln = laln;
    }
    p.qpos = bp.qpos;
    p.is_del = bp.is_del;
    p.is_refskip = bp.is_refskip;
    if p.qpos >= 0 && (p.qpos as usize) < bp.b.seq.len() {
        p.base = bp.b.seq[p.qpos as usize];
        p.qual = bp.b.qual.get(p.qpos as usize).copied().unwrap_or(0);
    } else {
        p.base = 15;
        p.qual = 0;
    }
    0
}

pub fn pileup_snp(
    pos: hts_pos_t,
    mp_n: &mut [i32],
    mp_plp: &[Vec<BamPileup1>],
    nfs: i32,
    pileup: &mut csp_pileup_t,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
) -> i32 {
    let nfs_count = nfs.max(0) as usize;
    if nfs_count > mp_n.len() || nfs_count > mp_plp.len() {
        return -1;
    }
    for sid in 0..nfs_count {
        let n = mp_n[sid].max(0) as usize;
        if n > mp_plp[sid].len() {
            return -1;
        }
        let mut npush1 = 0usize;
        let max_depth = if gs.max_depth < 0 {
            usize::MAX
        } else {
            gs.max_depth as usize
        };
        for bp in mp_plp[sid].iter().take(n) {
            if npush1 >= max_depth {
                break;
            }
            let r = pileup_read(pos, bp, pileup, gs);
            if r < 0 {
                return r;
            }
            if r == 0 {
                let push_sid = if use_barcodes(gs) {
                    -1
                } else if use_sid(gs) {
                    sid as i32
                } else {
                    return -1;
                };
                let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                if pr < 0 {
                    return pr;
                } else if pr == 0 {
                    npush1 += 1;
                }
            }
        }
    }
    mplp.pos = pos;
    let ret = csp_mplp_stat(mplp, gs);
    let mut debug_sink = std::io::sink();
    csp_mplp_print_(&mut debug_sink, mplp, "");
    ret
}
pub fn csp_pileup_core(args: &mut thread_data) -> i32 {
    let Some(gs) = args.gs.as_ref() else {
        args.ret = -1;
        return -1;
    };
    args.ret = -1;
    args.ns = 0;
    args.nr_ad = 0;
    args.nr_dp = 0;
    args.nr_oth = 0;
    let mut debug_sink = std::io::sink();
    thdata_print(&mut debug_sink, args);
    let mut mp_aux = mp_aux_init();
    mp_aux_reset(&mut mp_aux);
    if gs.tp_errno != 0 {
        args.ret = 1;
        mp_aux_destroy(mp_aux);
        return 0;
    }

    macro_rules! close_pileup_outputs {
        () => {{
            if let Some(f) = args.out_mtx_ad.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_mtx_dp.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_mtx_oth.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_vcf_base.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_vcf_cells.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
        }};
    }

    if args
        .out_mtx_ad
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        return 0;
    }
    if args
        .out_mtx_dp
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        return 0;
    }
    if args
        .out_mtx_oth
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        return 0;
    }
    if args
        .out_vcf_base
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        return 0;
    }
    if gs.is_genotype
        && args
            .out_vcf_cells
            .as_mut()
            .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        return 0;
    }

    let mut mplp = csp_mplp_init();
    if csp_mplp_prepare(&mut mplp, gs) < 0 {
        args.ret = -1;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        csp_mplp_destroy(mplp);
        return 0;
    }
    let mut pileup = csp_pileup_init();
    if gs.is_target && gs.targets.is_none() {
        args.ret = -1;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        csp_pileup_destroy(pileup);
        csp_mplp_destroy(mplp);
        return 0;
    }
    let chrom_count = gs.chroms.len();
    if args.n > chrom_count || (args.m > 0 && args.n.saturating_add(args.m) > chrom_count) {
        args.ret = -1;
        close_pileup_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        mp_aux_destroy(mp_aux);
        csp_pileup_destroy(pileup);
        csp_mplp_destroy(mplp);
        return 0;
    }
    let start = args.n;
    let len = if args.m == 0 {
        chrom_count - start
    } else {
        args.m
    };
    let nfs = if args.nfs > 0 { args.nfs } else { gs.nin };
    let nfs_usize = nfs.max(0) as usize;
    let mut paths = Vec::new();
    for bam_fs in args.bfs.iter().take(nfs_usize) {
        if let Some(path) = bam_fs.fp.as_ref().and_then(|f| f.path.clone()) {
            paths.push(path);
        }
    }
    if paths.is_empty() {
        paths.extend(gs.in_fns.iter().take(nfs_usize).cloned());
    }
    let mut n = 0i32;
    let mut failed = false;

    macro_rules! fail_pileup_io {
        () => {{
            args.ret = -2;
            close_pileup_outputs!();
            if let Some(gs) = args.gs.as_mut() {
                gs.tp_errno |= TP_EUNDEF;
            }
            mp_aux_destroy(mp_aux);
            csp_pileup_destroy(pileup);
            csp_mplp_destroy(mplp);
            return n;
        }};
    }

    if paths.len() < nfs_usize {
        fail_pileup_io!();
    }

    if !gs.is_target
        && nfs_usize == 1
        && !gs.is_genotype
        && matches!(detect_alignment_format(&paths[0]), AlignmentFormat::Bam)
        && indexed_bam_sidecar_exists(&paths[0])
    {
        let raw_umi_tag = if use_umi(gs) {
            let tag = c_aux_tag2(gs.umi_tag.as_ref().unwrap());
            match std::ffi::CString::new(tag.to_vec()) {
                Ok(tag) => Some(tag),
                Err(_) => fail_pileup_io!(),
            }
        } else {
            None
        };
        let raw_cell_tag = if use_barcodes(gs) {
            let tag = c_aux_tag2(gs.cell_tag.as_ref().unwrap());
            match std::ffi::CString::new(tag.to_vec()) {
                Ok(tag) => Some(tag),
                Err(_) => fail_pileup_io!(),
            }
        } else {
            None
        };
        let path_c = match std::ffi::CString::new(path_bytes(&paths[0]).as_ref()) {
            Ok(path) => path,
            Err(_) => fail_pileup_io!(),
        };
        let mode_c = std::ffi::CString::new("r").unwrap();
        let fp = unsafe { htslib_mini_rs::hts_open(path_c.as_ptr(), mode_c.as_ptr()) };
        if fp.is_null() {
            fail_pileup_io!();
        }
        let hdr = unsafe { htslib_mini_rs::sam_hdr_read(fp) };
        if hdr.is_null() {
            unsafe {
                htslib_mini_rs::hts_close(fp);
            }
            fail_pileup_io!();
        }
        let idx = unsafe { htslib_mini_rs::sam_index_load(fp, path_c.as_ptr()) };
        if idx.is_null() {
            unsafe {
                htslib_mini_rs::sam_hdr_destroy(hdr);
                htslib_mini_rs::hts_close(fp);
            }
            fail_pileup_io!();
        }

        'raw_chroms: for chrom in gs.chroms[start..start + len].iter() {
            let chrom: String = chrom.chars().take_while(|&ch| ch != '\0').collect();
            let chrom_bytes: Vec<u8> = chrom.chars().map(|ch| ch as u8).collect();
            let chrom_alias_bytes: Vec<u8> = if c_strncmp(&chrom, "chr", 3) == 0 {
                chrom[3..].chars().map(|ch| ch as u8).collect()
            } else {
                let mut bytes = b"chr".to_vec();
                bytes.extend(chrom.chars().map(|ch| ch as u8));
                bytes
            };
            let chrom_c = match std::ffi::CString::new(chrom_bytes.as_slice()) {
                Ok(name) => name,
                Err(_) => {
                    failed = true;
                    break 'raw_chroms;
                }
            };
            let alias_c = match std::ffi::CString::new(chrom_alias_bytes.as_slice()) {
                Ok(name) => name,
                Err(_) => {
                    failed = true;
                    break 'raw_chroms;
                }
            };
            let mut tid = unsafe { htslib_mini_rs::sam_hdr_name2tid(hdr, chrom_c.as_ptr()) };
            if tid < 0 {
                tid = unsafe { htslib_mini_rs::sam_hdr_name2tid(hdr, alias_c.as_ptr()) };
            }
            if tid < 0 {
                args.ret = -2;
                failed = true;
                break 'raw_chroms;
            }
            let target_len = unsafe { htslib_mini_rs::sam_hdr_tid2len(hdr, tid) };
            if target_len <= 0 {
                n += 1;
                continue;
            }
            let itr = unsafe { htslib_mini_rs::sam_itr_queryi(idx, tid, 0, target_len) };
            if itr.is_null() {
                args.ret = -2;
                failed = true;
                break 'raw_chroms;
            }
            let mut aux = RawPileupAux { fp, itr, gs };
            let plp_iter = unsafe {
                htslib_mini_rs::bam_plp_init(
                    Some(raw_pileup_read),
                    (&mut aux as *mut RawPileupAux<'_>).cast(),
                )
            };
            if plp_iter.is_null() {
                unsafe {
                    htslib_mini_rs::hts_itr_destroy(itr);
                }
                args.ret = -2;
                failed = true;
                break 'raw_chroms;
            }
            if gs.max_pileup > 0 {
                unsafe {
                    htslib_mini_rs::bam_plp_set_maxcnt(plp_iter, gs.max_pileup);
                }
            }
            mplp.chrom = Some(chrom.clone());
            let mut chrom_failed = false;
            'raw_positions: loop {
                let mut pileup_tid = 0;
                let mut pos = 0;
                let mut depth = 0;
                let plp_ptr = unsafe {
                    htslib_mini_rs::bam_plp_auto(plp_iter, &mut pileup_tid, &mut pos, &mut depth)
                };
                if plp_ptr.is_null() {
                    break;
                }
                csp_mplp_reset_touched(&mut mplp);
                mplp.chrom = Some(chrom.clone());
                mplp.pos = pos as hts_pos_t;
                mplp.ref_idx = -1;
                mplp.alt_idx = -1;
                let plps = unsafe { std::slice::from_raw_parts(plp_ptr, depth.max(0) as usize) };
                let mut pushed = 0usize;
                for bp in plps {
                    if pushed >= gs.max_depth as usize {
                        break;
                    }
                    if unsafe { htslib_mini_rs::bam_pileup1_is_del(bp) } != 0
                        || unsafe { htslib_mini_rs::bam_pileup1_is_refskip(bp) } != 0
                    {
                        continue;
                    }
                    let record = bp.b;
                    if record.is_null() {
                        args.ret = -1;
                        failed = true;
                        chrom_failed = true;
                        break 'raw_positions;
                    }
                    let core = unsafe { &(*record).core };
                    let mini_record = record.cast::<htslib_mini_rs::bam1_t>();
                    if gs.min_len > 0 {
                        let laln = unsafe { raw_bam_mapped_match_len(mini_record) };
                        if laln < gs.min_len as u32 {
                            continue;
                        }
                    }
                    let cb = if let Some(tag) = raw_cell_tag.as_ref() {
                        match unsafe { raw_bam_aux_str(mini_record, tag.as_ptr()) } {
                            Some(cb) => {
                                if !mplp.hsg.contains_key(trim_nul(cb)) {
                                    continue;
                                }
                                Some(cb)
                            }
                            None => continue,
                        }
                    } else {
                        None
                    };
                    let umi = if let Some(tag) = raw_umi_tag.as_ref() {
                        match unsafe { raw_bam_aux_str(mini_record, tag.as_ptr()) } {
                            Some(umi) => Some(umi),
                            None => continue,
                        }
                    } else {
                        None
                    };
                    let qpos = bp.qpos;
                    let (base, qual) = if qpos >= 0 && qpos < core.l_qseq {
                        unsafe {
                            (
                                htslib_mini_rs::bam_seqi(
                                    htslib_mini_rs::bam_get_seq(mini_record),
                                    qpos as usize,
                                ) as i8,
                                *htslib_mini_rs::bam_get_qual(mini_record).add(qpos as usize) as i8,
                            )
                        }
                    } else {
                        (seq_nt16_char2idx('N' as i32) as i8, 0)
                    };
                    let r = csp_mplp_push_values(base, qual, umi, cb, &mut mplp, 0, gs);
                    if r < 0 {
                        args.ret = -1;
                        failed = true;
                        chrom_failed = true;
                        break 'raw_positions;
                    }
                    if r == 0 {
                        pushed += 1;
                    }
                }
                let r = csp_mplp_stat_touched(&mut mplp, gs);
                if r < 0 {
                    args.ret = -1;
                    failed = true;
                    chrom_failed = true;
                    break 'raw_positions;
                }
                if r > 0 {
                    continue;
                }
                args.ns += 1;
                args.nr_ad += mplp.nr_ad;
                args.nr_dp += mplp.nr_dp;
                args.nr_oth += mplp.nr_oth;
                let hsg_index = &mplp.hsg_index;
                mplp.touched_sg.sort_unstable_by_key(|name| {
                    hsg_index.get(name).copied().unwrap_or(usize::MAX)
                });
                if let (Some(ad), Some(dp), Some(oth)) = (
                    args.out_mtx_ad.as_mut(),
                    args.out_mtx_dp.as_mut(),
                    args.out_mtx_oth.as_mut(),
                ) {
                    csp_mplp_to_mtx_touched(&mplp, ad, dp, oth, args.ns);
                }
                let ref_base = seq_nt16_int2char(mplp.ref_idx as i32) as u8 as char;
                let alt_base = seq_nt16_int2char(mplp.alt_idx as i32) as u8 as char;
                let rec = format!(
                    "{chrom}\t{}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tAD={};DP={};OTH={}",
                    (pos as hts_pos_t) + 1,
                    format_c_ld_usize(mplp.ad),
                    format_c_ld_usize(mplp.dp),
                    format_c_ld_usize(mplp.oth)
                );
                if let Some(vcf) = args.out_vcf_base.as_mut() {
                    jf_puts(&rec, vcf);
                    jf_putc('\n' as i32, vcf);
                }
            }
            unsafe {
                htslib_mini_rs::bam_plp_destroy(plp_iter);
                htslib_mini_rs::hts_itr_destroy(itr);
            }
            if chrom_failed {
                break 'raw_chroms;
            }
            n += 1;
            csp_mplp_reset_touched(&mut mplp);
        }

        unsafe {
            htslib_mini_rs::hts_idx_destroy(idx);
            htslib_mini_rs::sam_hdr_destroy(hdr);
            htslib_mini_rs::hts_close(fp);
        }
        args.ret = if failed {
            if args.ret == 0 {
                -1
            } else {
                args.ret
            }
        } else {
            0
        };
        if args.ret < 0 {
            if let Some(gs) = args.gs.as_mut() {
                gs.tp_errno |= TP_EUNDEF;
            }
        }
        close_pileup_outputs!();
        mp_aux_destroy(mp_aux);
        csp_pileup_destroy(pileup);
        csp_mplp_destroy(mplp);
        return n;
    }

    'chroms: for chrom in gs.chroms[start..start + len].iter() {
        let chrom: String = chrom.chars().take_while(|&ch| ch != '\0').collect();
        let chrom_bytes: Vec<u8> = chrom.chars().map(|ch| ch as u8).collect();
        let chrom_alias_bytes: Vec<u8> = if c_strncmp(&chrom, "chr", 3) == 0 {
            chrom[3..].chars().map(|ch| ch as u8).collect()
        } else {
            let mut bytes = b"chr".to_vec();
            bytes.extend(chrom.chars().map(|ch| ch as u8));
            bytes
        };
        mplp.chrom = Some(chrom.clone());
        let mut mp_pos: BTreeMap<hts_pos_t, Vec<Vec<BamPileup1>>> = BTreeMap::new();
        let max_cache_bytes = if gs.max_mem_mb > 0 {
            (gs.max_mem_mb as usize).saturating_mul(1024 * 1024)
        } else {
            usize::MAX
        };
        let mut pileup_cache_bytes = 0usize;

        macro_rules! record_cache_bytes {
            ($record:expr) => {{
                std::mem::size_of::<BamRecord>()
                    .saturating_add(
                        $record
                            .cigar
                            .capacity()
                            .saturating_mul(std::mem::size_of::<(i32, i32)>()),
                    )
                    .saturating_add($record.seq.capacity())
                    .saturating_add($record.qual.capacity())
            }};
        }

        macro_rules! reserve_pileup_cache {
            ($bytes:expr) => {{
                pileup_cache_bytes = pileup_cache_bytes.saturating_add($bytes);
                if pileup_cache_bytes > max_cache_bytes {
                    eprintln!(
                        "[E::csp_pileup_core] in-memory pileup cache exceeded --maxMEM {} MB at {} (estimated {} MB)",
                        gs.max_mem_mb,
                        chrom,
                        pileup_cache_bytes / (1024 * 1024)
                    );
                    fail_pileup_io!();
                }
            }};
        }

        macro_rules! push_pileup_entry {
            ($entry:expr, $sid:expr, $record:expr, $qpos:expr, $is_refskip:expr, $is_del:expr) => {{
                let entry = $entry;
                let sid = $sid;
                if sid < entry.len() {
                    entry[sid].push(BamPileup1 {
                        b: Arc::clone(&$record),
                        qpos: $qpos,
                        is_refskip: $is_refskip,
                        is_del: $is_del,
                    });
                }
            }};
        }

        macro_rules! push_record_to_pileup {
            ($record:expr, $refs:expr, $sid:expr) => {{
                let record = $record;
                let refs = $refs;
                let sid = $sid;
                let Some(tid) = record.reference_sequence_id() else {
                    continue;
                };
                let Some((name, _)) = refs.get_index(tid) else {
                    continue;
                };
                if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                    continue;
                }
                if record.flags().bits() as i32 & BAM_FUNMAP != 0 {
                    continue;
                }
                if record
                    .mapping_quality()
                    .map(|q| q.get() as i32)
                    .unwrap_or(255)
                    < gs.min_mapq
                {
                    continue;
                }
                let flags = record.flags().bits() as i32;
                if gs.rflag_filter != 0 && (gs.rflag_filter & flags) != 0 {
                    continue;
                }
                if gs.rflag_require != 0 && (gs.rflag_require & flags) == 0 {
                    continue;
                }
                if gs.no_orphan && (flags & BAM_FPAIRED) != 0 && (flags & BAM_FPROPER_PAIR) == 0 {
                    continue;
                }
                let Some(start) = record.alignment_start() else {
                    continue;
                };
                let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                let mut cigar = Vec::new();
                for op in record.cigar().as_ref() {
                    let op_code = match op.kind() {
                        noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                        noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                        noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                        noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                        noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                            BAM_CSOFT_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                            BAM_CHARD_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                            BAM_CEQUAL
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                            BAM_CDIFF
                        }
                    };
                    cigar.push((op_code, op.len() as i32));
                }
                if let Some(targets) = gs.targets.as_ref().filter(|_| use_target(gs)) {
                    let ref_len = cigar
                        .iter()
                        .filter_map(|&(op, l)| {
                            (op == BAM_CMATCH
                                || op == BAM_CEQUAL
                                || op == BAM_CDIFF
                                || op == BAM_CDEL
                                || op == BAM_CREF_SKIP)
                                .then_some(l.max(0) as hts_pos_t)
                        })
                        .sum::<hts_pos_t>();
                    let end = pos + ref_len - 1;
                    if !regidx_overlap(targets, &chrom, pos, end) {
                        continue;
                    }
                }
                let mut aux = HashMap::new();
                for (tag, value) in record.data().iter() {
                    let tag: [u8; 2] = tag.into();
                    let value = match value {
                        noodles::sam::alignment::record_buf::data::field::Value::String(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        noodles::sam::alignment::record_buf::data::field::Value::Hex(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        _ => continue,
                    };
                    aux.insert(tag, value);
                }
                let seq = record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(|b| seq_nt16_table[*b as usize])
                    .collect();
                let qual = record
                    .quality_scores()
                    .as_ref()
                    .iter()
                    .map(|q| *q as i8)
                    .collect();
                let bam_record = BamRecord {
                    tid: tid as i32,
                    flag: flags,
                    mapq: record
                        .mapping_quality()
                        .map(|q| q.get() as i32)
                        .unwrap_or(255),
                    pos,
                    cigar,
                    seq,
                    qual,
                    aux,
                };
                reserve_pileup_cache!(record_cache_bytes!(bam_record));
                let bam_record = Arc::new(bam_record);
                let mut ref_pos = pos;
                let mut read_pos = 0i32;
                for &(op, l) in &bam_record.cigar {
                    if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                        for off in 0..l.max(0) {
                            let entry = mp_pos
                                .entry(ref_pos + off as hts_pos_t)
                                .or_insert_with(|| vec![Vec::new(); nfs_usize]);
                            push_pileup_entry!(entry, sid, bam_record, read_pos + off, false, false);
                        }
                        ref_pos += l.max(0) as hts_pos_t;
                        read_pos += l.max(0);
                    } else if op == BAM_CDEL || op == BAM_CREF_SKIP {
                        for off in 0..l.max(0) {
                            let entry = mp_pos
                                .entry(ref_pos + off as hts_pos_t)
                                .or_insert_with(|| vec![Vec::new(); nfs_usize]);
                            push_pileup_entry!(
                                entry,
                                sid,
                                bam_record,
                                read_pos,
                                op == BAM_CREF_SKIP,
                                true
                            );
                        }
                        ref_pos += l.max(0) as hts_pos_t;
                    } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
                        read_pos += l.max(0);
                    }
                }
            }};
        }

        macro_rules! push_bam_record_to_pileup {
            ($record:expr, $refs:expr, $sid:expr) => {{
                let record = $record;
                let refs = $refs;
                let sid = $sid;
                let Some(tid_result) = record.reference_sequence_id() else {
                    continue;
                };
                let Ok(tid) = tid_result else {
                    fail_pileup_io!();
                };
                let Some((name, _)) = refs.get_index(tid) else {
                    continue;
                };
                if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                    continue;
                }
                if record.flags().bits() as i32 & BAM_FUNMAP != 0 {
                    continue;
                }
                if record
                    .mapping_quality()
                    .map(|q| q.get() as i32)
                    .unwrap_or(255)
                    < gs.min_mapq
                {
                    continue;
                }
                let flags = record.flags().bits() as i32;
                if gs.rflag_filter != 0 && (gs.rflag_filter & flags) != 0 {
                    continue;
                }
                if gs.rflag_require != 0 && (gs.rflag_require & flags) == 0 {
                    continue;
                }
                if gs.no_orphan && (flags & BAM_FPAIRED) != 0 && (flags & BAM_FPROPER_PAIR) == 0 {
                    continue;
                }
                let Some(start_result) = record.alignment_start() else {
                    continue;
                };
                let Ok(start) = start_result else {
                    fail_pileup_io!();
                };
                let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                let mut cigar = Vec::new();
                for result in record.cigar().iter() {
                    let Ok(op) = result else {
                        fail_pileup_io!();
                    };
                    let op_code = match op.kind() {
                        noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                        noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                        noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                        noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                        noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                            BAM_CSOFT_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                            BAM_CHARD_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                            BAM_CEQUAL
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                            BAM_CDIFF
                        }
                    };
                    cigar.push((op_code, op.len() as i32));
                }
                if let Some(targets) = gs.targets.as_ref().filter(|_| use_target(gs)) {
                    let ref_len = cigar
                        .iter()
                        .filter_map(|&(op, l)| {
                            (op == BAM_CMATCH
                                || op == BAM_CEQUAL
                                || op == BAM_CDIFF
                                || op == BAM_CDEL
                                || op == BAM_CREF_SKIP)
                                .then_some(l.max(0) as hts_pos_t)
                        })
                        .sum::<hts_pos_t>();
                    let end = pos + ref_len - 1;
                    if !regidx_overlap(targets, &chrom, pos, end) {
                        continue;
                    }
                }
                let mut aux = HashMap::new();
                for result in record.data().iter() {
                    let Ok((tag, value)) = result else {
                        fail_pileup_io!();
                    };
                    let tag: [u8; 2] = tag.into();
                    let value = match value {
                        noodles::sam::alignment::record::data::field::Value::String(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        noodles::sam::alignment::record::data::field::Value::Hex(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        _ => continue,
                    };
                    aux.insert(tag, value);
                }
                let seq = record
                    .sequence()
                    .iter()
                    .map(|b| seq_nt16_table[b as usize])
                    .collect();
                let qual = record.quality_scores().iter().map(|q| q as i8).collect();
                let bam_record = BamRecord {
                    tid: tid as i32,
                    flag: flags,
                    mapq: record
                        .mapping_quality()
                        .map(|q| q.get() as i32)
                        .unwrap_or(255),
                    pos,
                    cigar,
                    seq,
                    qual,
                    aux,
                };
                reserve_pileup_cache!(record_cache_bytes!(bam_record));
                let bam_record = Arc::new(bam_record);
                let mut ref_pos = pos;
                let mut read_pos = 0i32;
                for &(op, l) in &bam_record.cigar {
                    if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                        for off in 0..l.max(0) {
                            let entry = mp_pos
                                .entry(ref_pos + off as hts_pos_t)
                                .or_insert_with(|| vec![Vec::new(); nfs_usize]);
                            push_pileup_entry!(entry, sid, bam_record, read_pos + off, false, false);
                        }
                        ref_pos += l.max(0) as hts_pos_t;
                        read_pos += l.max(0);
                    } else if op == BAM_CDEL || op == BAM_CREF_SKIP {
                        for off in 0..l.max(0) {
                            let entry = mp_pos
                                .entry(ref_pos + off as hts_pos_t)
                                .or_insert_with(|| vec![Vec::new(); nfs_usize]);
                            push_pileup_entry!(
                                entry,
                                sid,
                                bam_record,
                                read_pos,
                                op == BAM_CREF_SKIP,
                                true
                            );
                        }
                        ref_pos += l.max(0) as hts_pos_t;
                    } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
                        read_pos += l.max(0);
                    }
                }
            }};
        }

        for (sid, path) in paths.iter().take(nfs_usize).enumerate() {
            let path = truncate_nul_path(path);
            let alignment_format = detect_alignment_format(&path);
            if alignment_format == AlignmentFormat::Bam {
                let Ok(file) = File::open(&path) else {
                    fail_pileup_io!();
                };
                let mut reader = noodles::bam::io::Reader::new(file);
                let Ok(header) = reader.read_header() else {
                    fail_pileup_io!();
                };
                let refs = header.reference_sequences();
                let bai_bam = append_path_suffix(&path, b".bai");
                let bai_plain = path.with_extension("bai");
                let index = noodles::bam::bai::fs::read(&bai_bam)
                    .or_else(|_| noodles::bam::bai::fs::read(&bai_plain));
                if let Ok(index) = index {
                    let mut query_chrom = chrom.to_string();
                    if refs.get(chrom_bytes.as_slice()).is_none()
                        && refs.get(chrom_alias_bytes.as_slice()).is_some()
                    {
                        query_chrom = if c_strncmp(&chrom, "chr", 3) == 0 {
                            chrom[3..].to_string()
                        } else {
                            format!("chr{chrom}")
                        };
                    }
                    let region = noodles::core::Region::new(query_chrom, ..);
                    let Ok(query) = reader.query(&header, &index, &region) else {
                        fail_pileup_io!();
                    };
                    for result in query.records() {
                        let Ok(record) = result else {
                            fail_pileup_io!();
                        };
                        push_bam_record_to_pileup!(&record, refs, sid);
                    }
                    continue;
                }
                let csi_bam = append_path_suffix(&path, b".csi");
                let csi_plain = path.with_extension("csi");
                let index = noodles::csi::fs::read(&csi_bam)
                    .or_else(|_| noodles::csi::fs::read(&csi_plain));
                if let Ok(index) = index {
                    let mut query_chrom = chrom.to_string();
                    if refs.get(chrom_bytes.as_slice()).is_none()
                        && refs.get(chrom_alias_bytes.as_slice()).is_some()
                    {
                        query_chrom = if c_strncmp(&chrom, "chr", 3) == 0 {
                            chrom[3..].to_string()
                        } else {
                            format!("chr{chrom}")
                        };
                    }
                    let region = noodles::core::Region::new(query_chrom, ..);
                    let Ok(query) = reader.query(&header, &index, &region) else {
                        fail_pileup_io!();
                    };
                    for result in query.records() {
                        let Ok(record) = result else {
                            fail_pileup_io!();
                        };
                        push_bam_record_to_pileup!(&record, refs, sid);
                    }
                    continue;
                }
                for result in reader.record_bufs(&header) {
                    let Ok(record) = result else {
                        fail_pileup_io!();
                    };
                    push_record_to_pileup!(&record, refs, sid);
                }
            } else if alignment_format == AlignmentFormat::Cram {
                let mut builder = noodles::cram::io::reader::Builder::default();
                if let Some(refseq) = gs.refseq_file.as_ref() {
                    let refseq = truncate_nul_path(refseq);
                    let Ok(indexed_reader) = noodles::fasta::io::indexed_reader::Builder::default()
                        .build_from_path(&refseq)
                    else {
                        fail_pileup_io!();
                    };
                    let repository = noodles::fasta::Repository::new(
                        noodles::fasta::repository::adapters::IndexedReader::new(indexed_reader),
                    );
                    builder = builder.set_reference_sequence_repository(repository);
                }
                let Ok(mut reader) = builder.build_from_path(&path) else {
                    fail_pileup_io!();
                };
                let Ok(header) = reader.read_header() else {
                    fail_pileup_io!();
                };
                let refs = header.reference_sequences();
                let crai = append_path_suffix(&path, b".crai");
                let crai_plain = path.with_extension("crai");
                let index = noodles::cram::crai::fs::read(&crai)
                    .or_else(|_| noodles::cram::crai::fs::read(&crai_plain));
                if let Ok(index) = index {
                    let mut query_chrom = chrom.to_string();
                    if refs.get(chrom_bytes.as_slice()).is_none()
                        && refs.get(chrom_alias_bytes.as_slice()).is_some()
                    {
                        query_chrom = if c_strncmp(&chrom, "chr", 3) == 0 {
                            chrom[3..].to_string()
                        } else {
                            format!("chr{chrom}")
                        };
                    }
                    let region = noodles::core::Region::new(query_chrom, ..);
                    let Ok(query) = reader.query(&header, &index, &region) else {
                        fail_pileup_io!();
                    };
                    for result in query {
                        let Ok(record) = result else {
                            fail_pileup_io!();
                        };
                        push_record_to_pileup!(&record, refs, sid);
                    }
                    continue;
                }
                for result in reader.records(&header) {
                    let Ok(record) = result else {
                        fail_pileup_io!();
                    };
                    push_record_to_pileup!(&record, refs, sid);
                }
            } else {
                let path_bytes = path_bytes(&path);
                let Ok(bytes) = read_hts_text_bytes(&path, &path_bytes) else {
                    fail_pileup_io!();
                };
                let mut reader = noodles::sam::io::Reader::new(BufReader::new(Cursor::new(bytes)));
                let Ok(header) = reader.read_header() else {
                    fail_pileup_io!();
                };
                let refs = header.reference_sequences();
                for result in reader.record_bufs(&header) {
                    let Ok(record) = result else {
                        fail_pileup_io!();
                    };
                    push_record_to_pileup!(&record, refs, sid);
                }
            }
        }

        let mut target_positions = Vec::new();
        if gs.is_target {
            if let Some(targets) = gs.targets.as_ref() {
                for rec in &targets.records {
                    if rec.chrom == chrom {
                        target_positions.push((
                            rec.pos,
                            if rec.ref_ == 0 {
                                -1
                            } else {
                                csp_mplp_base2int(rec.ref_)
                            },
                            if rec.alt == 0 {
                                -1
                            } else {
                                csp_mplp_base2int(rec.alt)
                            },
                        ));
                    }
                }
            }
            target_positions.sort_by_key(|(pos, _, _)| *pos);
            target_positions.dedup_by_key(|(pos, _, _)| *pos);
        } else {
            for pos in mp_pos.keys() {
                target_positions.push((*pos, -1, -1));
            }
            target_positions.sort_by_key(|(pos, _, _)| *pos);
        }

        for (pos, ref_idx, alt_idx) in target_positions {
            let Some(plps) = mp_pos.get(&pos) else {
                continue;
            };
            let mut mp_n: Vec<i32> = plps.iter().map(|v| v.len() as i32).collect();
            mplp.chrom = Some(chrom.to_string());
            mplp.ref_idx = ref_idx;
            mplp.alt_idx = alt_idx;
            let r = pileup_snp(pos, &mut mp_n, &plps, nfs, &mut pileup, &mut mplp, gs);
            if r < 0 {
                args.ret = -1;
                failed = true;
                break 'chroms;
            }
            if r > 0 {
                csp_mplp_reset(&mut mplp);
                continue;
            }
            args.ns += 1;
            args.nr_ad += mplp.nr_ad;
            args.nr_dp += mplp.nr_dp;
            args.nr_oth += mplp.nr_oth;
            if let (Some(ad), Some(dp), Some(oth)) = (
                args.out_mtx_ad.as_mut(),
                args.out_mtx_dp.as_mut(),
                args.out_mtx_oth.as_mut(),
            ) {
                csp_mplp_to_mtx(&mplp, ad, dp, oth, args.ns);
            }
            let ref_base = seq_nt16_int2char(mplp.ref_idx as i32) as u8 as char;
            let alt_base = seq_nt16_int2char(mplp.alt_idx as i32) as u8 as char;
            let rec = format!(
                "{chrom}\t{}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tAD={};DP={};OTH={}",
                pos + 1,
                format_c_ld_usize(mplp.ad),
                format_c_ld_usize(mplp.dp),
                format_c_ld_usize(mplp.oth)
            );
            if let Some(vcf) = args.out_vcf_base.as_mut() {
                jf_puts(&rec, vcf);
                jf_putc('\n' as i32, vcf);
            }
            if gs.is_genotype {
                if let Some(vcf) = args.out_vcf_cells.as_mut() {
                    jf_puts(&rec, vcf);
                    jf_puts("\tGT:AD:DP:OTH:PL:ALL", vcf);
                    csp_mplp_to_vcf(&mplp, vcf);
                    jf_putc('\n' as i32, vcf);
                }
            }
            csp_mplp_reset(&mut mplp);
        }
        n += 1;
        csp_mplp_reset(&mut mplp);
    }

    args.ret = if failed { -1 } else { 0 };
    if args.ret < 0 {
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
    }
    if let Some(f) = args.out_mtx_ad.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_mtx_dp.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_mtx_oth.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_vcf_base.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_vcf_cells.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    mp_aux_destroy(mp_aux);
    csp_pileup_destroy(pileup);
    csp_mplp_destroy(mplp);
    n
}
pub fn infer_nthread_pileup(gs: &global_settings) -> i32 {
    if gs.tp_ntry == 0 {
        return gs.mthread;
    }
    if gs.tp_ntry == 1 {
        let n0 = 3;
        let n = gs.nin + 4 + gs.is_genotype as i32 + gs.refseq_file.is_some() as i32;
        let mut m = (gs.tp_max_open - n0) / n;
        if m >= gs.mthread {
            m = gs.mthread - 1;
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
        let n = gs.nin + 4 + gs.is_genotype as i32 + gs.refseq_file.is_some() as i32;
        let mut m = (gs.tp_max_open - n0) / n;
        if m >= gs.mthread {
            m = gs.mthread - 1;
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

pub fn csp_pileup(gs: &mut global_settings) -> i32 {
    if gs.nin <= 0 || gs.nchrom <= 0 || gs.out_dir.is_none() {
        return -1;
    }
    if gs.nin > gs.in_fns.len() as i32 || gs.nchrom > gs.chroms.len() as i32 {
        return -1;
    }
    if use_barcodes(gs) {
        if gs.nbarcode <= 0 || gs.nbarcode > gs.barcodes.len() as i32 {
            return -1;
        }
    } else if use_sid(gs) && gs.nsid > gs.sample_ids.len() as i32 {
        return -1;
    }
    let nsample = if use_barcodes(gs) {
        gs.nbarcode
    } else {
        gs.nin
    };
    let mut gs_owned = std::mem::take(gs);
    let mut out_mtx_ad = gs_owned.out_mtx_ad.take();
    let mut out_mtx_dp = gs_owned.out_mtx_dp.take();
    let mut out_mtx_oth = gs_owned.out_mtx_oth.take();
    let Some(out_mtx_ad_ref) = out_mtx_ad.as_ref() else {
        *gs = gs_owned;
        return -1;
    };
    let Some(out_mtx_dp_ref) = out_mtx_dp.as_ref() else {
        gs_owned.out_mtx_ad = out_mtx_ad;
        *gs = gs_owned;
        return -1;
    };
    let Some(out_mtx_oth_ref) = out_mtx_oth.as_ref() else {
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        *gs = gs_owned;
        return -1;
    };
    if out_mtx_ad_ref.fn_.is_none()
        || out_mtx_dp_ref.fn_.is_none()
        || out_mtx_oth_ref.fn_.is_none()
        || gs_owned
            .out_vcf_base
            .as_ref()
            .map_or(true, |f| f.fn_.is_none())
        || (gs_owned.is_genotype
            && gs_owned
                .out_vcf_cells
                .as_ref()
                .map_or(true, |f| f.fn_.is_none()))
    {
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        gs_owned.out_mtx_oth = out_mtx_oth;
        *gs = gs_owned;
        return -1;
    }
    let nchrom = gs_owned.nchrom as usize;
    let mtd = if gs_owned.nthread > 1 { nchrom } else { 1 };
    let mpos = nchrom / mtd;
    let rpos = nchrom - mpos * mtd;
    let n_tmp = mtd as i32;
    let mut out_tmp_mtx_ad = create_tmp_files(out_mtx_ad_ref, n_tmp, 1);
    let mut out_tmp_mtx_dp = create_tmp_files(out_mtx_dp_ref, n_tmp, 1);
    let mut out_tmp_mtx_oth = create_tmp_files(out_mtx_oth_ref, n_tmp, 1);
    let use_tmp_vcf = mtd > 1;
    let mut out_vcf_base = gs_owned.out_vcf_base.take();
    let mut out_vcf_cells = gs_owned.out_vcf_cells.take();
    let mut out_tmp_vcf_base = if use_tmp_vcf {
        if let Some(f) = out_vcf_base.as_ref() {
            create_tmp_files(f, n_tmp, 1)
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };
    let mut out_tmp_vcf_cells = if use_tmp_vcf && gs_owned.is_genotype {
        if let Some(f) = out_vcf_cells.as_ref() {
            create_tmp_files(f, n_tmp, 1)
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };
    let bfs_template: Vec<csp_bam_fs> = gs_owned
        .in_fns
        .iter()
        .take(gs_owned.nin.max(0) as usize)
        .map(|path| csp_bam_fs {
            fp: Some(HtsFile {
                path: Some(path.clone()),
            }),
            ..csp_bam_fs_init()
        })
        .collect();
    let mut chr_buf = KString::default();
    let chroms_to_validate: Vec<String> = gs_owned
        .chroms
        .iter()
        .take(gs_owned.nchrom.max(0) as usize)
        .cloned()
        .collect();
    for path in gs_owned.in_fns.iter().take(gs_owned.nin.max(0) as usize) {
        let Ok(reference_names) = alignment_reference_names(path, &gs_owned) else {
            *gs = gs_owned;
            return -1;
        };
        let hdr = BamHeader { reference_names };
        for chrom in &chroms_to_validate {
            if csp_fmt_chr_name(chrom, &hdr, &mut chr_buf).is_none() {
                *gs = gs_owned;
                return -1;
            }
            chr_buf.s.clear();
        }
    }
    macro_rules! thread_gs {
        () => {
            global_settings {
                in_fn_file: gs_owned.in_fn_file.clone(),
                nin: gs_owned.nin,
                in_fns: gs_owned.in_fns.clone(),
                in_fns_present: gs_owned.in_fns_present,
                out_dir: gs_owned.out_dir.clone(),
                out_vcf_cells: None,
                out_vcf_base: None,
                out_samples: None,
                out_mtx_ad: None,
                out_mtx_dp: None,
                out_mtx_oth: None,
                is_out_zip: gs_owned.is_out_zip,
                is_genotype: gs_owned.is_genotype,
                snp_list_file: gs_owned.snp_list_file.clone(),
                pl: gs_owned.pl.clone(),
                is_target: gs_owned.is_target,
                targets: gs_owned.targets.clone(),
                barcode_file: gs_owned.barcode_file.clone(),
                barcodes: gs_owned.barcodes.clone(),
                barcodes_present: gs_owned.barcodes_present,
                nbarcode: gs_owned.nbarcode,
                sid_list_file: gs_owned.sid_list_file.clone(),
                sample_ids: gs_owned.sample_ids.clone(),
                sample_ids_present: gs_owned.sample_ids_present,
                nsid: gs_owned.nsid,
                refseq_file: gs_owned.refseq_file.clone(),
                chroms: gs_owned.chroms.clone(),
                chroms_present: gs_owned.chroms_present,
                nchrom: gs_owned.nchrom,
                all_contigs: gs_owned.all_contigs,
                cell_tag: gs_owned.cell_tag.clone(),
                umi_tag: gs_owned.umi_tag.clone(),
                nthread: gs_owned.nthread,
                tp: None,
                mthread: gs_owned.mthread,
                tp_errno: gs_owned.tp_errno,
                tp_ntry: gs_owned.tp_ntry,
                tp_max_open: gs_owned.tp_max_open,
                min_count: gs_owned.min_count,
                min_maf: gs_owned.min_maf,
                doublet_gl: gs_owned.doublet_gl,
                min_len: gs_owned.min_len,
                min_mapq: gs_owned.min_mapq,
                rflag_filter: gs_owned.rflag_filter,
                rflag_require: gs_owned.rflag_require,
                max_depth: gs_owned.max_depth,
                max_pileup: gs_owned.max_pileup,
                max_mem_mb: gs_owned.max_mem_mb,
                no_orphan: gs_owned.no_orphan,
            }
        };
    }

    let mut tds = Vec::with_capacity(mtd);
    let mut npos = 0usize;
    for i in 0..mtd {
        let tpos = if i < rpos { mpos + 1 } else { mpos };
        let mut td = thdata_init();
        td.i = i as i32;
        td.n = npos;
        td.m = tpos;
        td.nfs = gs_owned.nin;
        td.niter = tpos as i32;
        td.nitr = gs_owned.nin;
        td.bfs = bfs_template.clone();
        td.iter = (0..tpos)
            .map(|_| {
                (0..gs_owned.nin.max(0) as usize)
                    .map(|_| HtsIterator)
                    .collect()
            })
            .collect();
        td.gs = Some(thread_gs!());
        td.out_mtx_ad = Some(std::mem::take(&mut out_tmp_mtx_ad[i]));
        td.out_mtx_dp = Some(std::mem::take(&mut out_tmp_mtx_dp[i]));
        td.out_mtx_oth = Some(std::mem::take(&mut out_tmp_mtx_oth[i]));
        td.out_vcf_base = if use_tmp_vcf {
            Some(std::mem::take(&mut out_tmp_vcf_base[i]))
        } else {
            out_vcf_base.take()
        };
        td.out_vcf_cells = if use_tmp_vcf && gs_owned.is_genotype {
            Some(std::mem::take(&mut out_tmp_vcf_cells[i]))
        } else {
            out_vcf_cells.take()
        };
        npos += tpos;
        tds.push(td);
    }

    if mtd > 1 {
        if gs_owned.tp.is_none() {
            gs_owned.tp = Some(thpool_init(gs_owned.nthread));
        }
        let mut tp = gs_owned.tp.take().unwrap_or_else(|| thpool_init(1));
        for td in tds.iter_mut() {
            if thpool_add_work(&mut tp, csp_pileup_core, td) < 0 {
                td.ret = -1;
            }
        }
        thpool_wait(&mut tp);
        gs_owned.tp = Some(tp);
    } else {
        let _ = csp_pileup_core(&mut tds[0]);
    }

    let mut ns = 0usize;
    let mut nr_ad = 0usize;
    let mut nr_dp = 0usize;
    let mut nr_oth = 0usize;
    let mut failed = false;
    for (i, td) in tds.iter_mut().enumerate() {
        ns += td.ns;
        nr_ad += td.nr_ad;
        nr_dp += td.nr_dp;
        nr_oth += td.nr_oth;
        failed |= td.ret < 0;
        if let Some(thread_gs) = td.gs.as_ref() {
            gs_owned.tp_errno |= thread_gs.tp_errno;
        }
        if let Some(f) = td.out_mtx_ad.take() {
            out_tmp_mtx_ad[i] = f;
        }
        if let Some(f) = td.out_mtx_dp.take() {
            out_tmp_mtx_dp[i] = f;
        }
        if let Some(f) = td.out_mtx_oth.take() {
            out_tmp_mtx_oth[i] = f;
        }
        if let Some(f) = td.out_vcf_base.take() {
            if use_tmp_vcf {
                out_tmp_vcf_base[i] = f;
            } else {
                out_vcf_base = Some(f);
            }
        }
        if let Some(f) = td.out_vcf_cells.take() {
            if use_tmp_vcf && gs_owned.is_genotype {
                out_tmp_vcf_cells[i] = f;
            } else {
                out_vcf_cells = Some(f);
            }
        }
    }
    for td in tds.iter_mut() {
        let _ = td.gs.take();
        for bfs in td.bfs.drain(..) {
            csp_bam_fs_destroy(bfs);
        }
    }
    if failed {
        let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
        let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
        let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
        if use_tmp_vcf {
            let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
            if gs_owned.is_genotype {
                let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
            }
        }
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        gs_owned.out_mtx_oth = out_mtx_oth;
        gs_owned.out_vcf_base = out_vcf_base;
        gs_owned.out_vcf_cells = out_vcf_cells;
        if (gs_owned.tp_errno & TP_EMFILE) != 0
            && (gs_owned.tp_errno & TP_EUNDEF) == 0
            && gs_owned.nthread > 1
        {
            if let Some(tp) = gs_owned.tp.take() {
                thpool_destroy(tp);
            }
            gs_owned.tp_ntry += 1;
            let _ = infer_nthread_fetch(&gs_owned);
            gs_owned.nthread = infer_nthread_pileup(&gs_owned);
            gs_owned.tp_errno = 0;
            *gs = gs_owned;
            return csp_pileup(gs);
        }
        *gs = gs_owned;
        return -1;
    }
    let mut gs_back = gs_owned;
    macro_rules! clean_merge_tmp {
        () => {{
            let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
            let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
            let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
            if use_tmp_vcf {
                let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
                if gs_back.is_genotype {
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                }
            }
        }};
    }
    let mut ret = -1;
    let mut ns_merge = 0usize;
    let mut nr_merge = 0usize;
    if let Some(f) = out_mtx_ad.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_ad)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_ad,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_ad {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    ret = -1;
    ns_merge = 0;
    nr_merge = 0;
    if let Some(f) = out_mtx_dp.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_dp)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_dp,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_dp {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    ret = -1;
    ns_merge = 0;
    nr_merge = 0;
    if let Some(f) = out_mtx_oth.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_oth)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_oth,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_oth {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
    let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
    let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
    if use_tmp_vcf {
        let mut vcf_ret = -1;
        if let Some(f) = out_vcf_base.as_mut() {
            merge_vcf(f, &mut out_tmp_vcf_base, n_tmp, &mut vcf_ret);
            if vcf_ret < 0 {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
                let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
                if gs_back.is_genotype {
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                }
                gs_back.out_mtx_ad = out_mtx_ad;
                gs_back.out_mtx_dp = out_mtx_dp;
                gs_back.out_mtx_oth = out_mtx_oth;
                gs_back.out_vcf_base = out_vcf_base;
                gs_back.out_vcf_cells = out_vcf_cells;
                *gs = gs_back;
                return -1;
            }
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
        }
        if gs_back.is_genotype {
            vcf_ret = -1;
            if let Some(f) = out_vcf_cells.as_mut() {
                merge_vcf(f, &mut out_tmp_vcf_cells, n_tmp, &mut vcf_ret);
                if vcf_ret < 0 {
                    if jf_isopen(f) != 0 {
                        jf_close(f);
                    }
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                    gs_back.out_mtx_ad = out_mtx_ad;
                    gs_back.out_mtx_dp = out_mtx_dp;
                    gs_back.out_mtx_oth = out_mtx_oth;
                    gs_back.out_vcf_base = out_vcf_base;
                    gs_back.out_vcf_cells = out_vcf_cells;
                    *gs = gs_back;
                    return -1;
                }
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
        }
        let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
        if gs_back.is_genotype {
            let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
        }
    }
    gs_back.out_mtx_ad = out_mtx_ad;
    gs_back.out_mtx_dp = out_mtx_dp;
    gs_back.out_mtx_oth = out_mtx_oth;
    gs_back.out_vcf_base = out_vcf_base;
    gs_back.out_vcf_cells = out_vcf_cells;
    for td in tds {
        thdata_destroy(td);
    }
    *gs = gs_back;
    0
}
pub fn jf_gzgets(buf: &mut [u8], len: i32, fp: &mut dyn Read) -> Option<String> {
    if len <= 0 {
        return None;
    }
    let n = len.max(0) as usize;
    let n = n.min(buf.len());
    if n == 0 {
        return None;
    }
    let mut used = 0;
    while used + 1 < n {
        let mut byte = [0u8; 1];
        match fp.read(&mut byte) {
            Ok(0) => break,
            Ok(_) => {
                buf[used] = byte[0];
                used += 1;
                if byte[0] == b'\n' {
                    break;
                }
            }
            Err(_) => return None,
        }
    }
    if used == 0 {
        None
    } else {
        if used < n {
            buf[used] = 0;
        }
        Some(buf[..used].iter().map(|&b| b as char).collect())
    }
}
pub fn jf_bgzf_gets(fp: &mut dyn Read, s: &mut KString) -> i32 {
    let mut saw = false;
    loop {
        let mut byte = [0u8; 1];
        match fp.read(&mut byte) {
            Ok(0) => return if saw { 0 } else { EOF },
            Ok(_) => {
                saw = true;
                if byte[0] == b'\n' {
                    return 0;
                }
                s.s.push(byte[0] as char);
            }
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
pub fn jf_destroy(p: jfile_t) {
    drop(p)
}
pub fn jf_set_bufsize(p: &mut jfile_t, bufsize: usize) {
    p.bufsize = bufsize;
}
pub fn jf_isopen(p: &jfile_t) -> i32 {
    p.is_open as i32
}
pub fn jf_open(p: &mut jfile_t, mode: Option<&str>) -> i32 {
    if p.is_open {
        return 0;
    }
    let Some(path) = p.fn_.as_ref() else {
        return -1;
    };
    let path = truncate_nul_path(path);
    let fm = mode.or(p.fm.as_deref()).unwrap_or("r");
    let fm: String = fm.chars().take_while(|&ch| ch != '\0').collect();
    let mut opts = OpenOptions::new();
    let update = fm.contains('+');
    match fm.as_bytes().first().copied() {
        Some(b'r') => {
            opts.read(true);
            if update {
                opts.write(true);
            }
        }
        Some(b'w') => {
            opts.write(true);
            if update {
                opts.read(true);
            }
            if fm.contains('x') {
                opts.create_new(true);
            } else {
                opts.create(true).truncate(true);
            }
        }
        Some(b'a') => {
            opts.append(true);
            if fm.contains('x') {
                opts.create_new(true);
            } else {
                opts.create(true);
            }
            if update {
                opts.read(true);
            }
        }
        _ => return -1,
    }
    match opts.open(path) {
        Ok(file) => {
            p.file = Some(file);
            p.is_open = true;
            p.read_cache.clear();
            p.read_pos = 0;
            p.read_loaded = false;
            1
        }
        Err(_) => -1,
    }
}

pub fn jf_zopen(fn_: &str, fm: &str) -> JF_ZFILE {
    let mut p = jf_init();
    let fn_: String = fn_.chars().take_while(|&ch| ch != '\0').collect();
    let path_bytes: Vec<u8> = fn_.chars().map(|ch| ch as u8).collect();
    p.fn_ = Some(path_from_bytes(&path_bytes));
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

pub fn jf_read(p: &mut jfile_t, buf: &mut [u8], len: usize) -> isize {
    let n = len.min(buf.len());
    if p.is_zip {
        if !p.read_loaded {
            let Some(file) = p.file.as_mut() else {
                return -1;
            };
            p.read_cache.clear();
            p.read_pos = 0;
            let mut reader = noodles::bgzf::io::Reader::new(file);
            if reader.read_to_end(&mut p.read_cache).is_err() {
                return -1;
            }
            p.read_loaded = true;
        }
        let remaining = p.read_cache.len().saturating_sub(p.read_pos);
        let n = n.min(remaining);
        if n == 0 {
            return 0;
        }
        buf[..n].copy_from_slice(&p.read_cache[p.read_pos..p.read_pos + n]);
        p.read_pos += n;
        return n as isize;
    }
    let Some(file) = p.file.as_mut() else {
        return -1;
    };
    match file.read(&mut buf[..n]) {
        Ok(n) => n as isize,
        Err(_) => -1,
    }
}
pub fn jf_getln(p: &mut jfile_t, s: &mut KString) -> i32 {
    if p.is_zip {
        let mut saw = false;
        loop {
            let mut byte = [0u8; 1];
            if !p.read_loaded {
                let Some(file) = p.file.as_mut() else {
                    return EOF;
                };
                p.read_cache.clear();
                p.read_pos = 0;
                let mut reader = noodles::bgzf::io::Reader::new(file);
                if reader.read_to_end(&mut p.read_cache).is_err() {
                    return EOF;
                }
                p.read_loaded = true;
            }
            if p.read_pos >= p.read_cache.len() {
                return if saw { 0 } else { EOF };
            }
            byte[0] = p.read_cache[p.read_pos];
            p.read_pos += 1;
            saw = true;
            if byte[0] == b'\n' {
                return 0;
            }
            s.s.push(byte[0] as char);
        }
    } else {
        let Some(file) = p.file.as_mut() else {
            return EOF;
        };
        let mut saw = false;
        loop {
            let mut byte = [0u8; 1];
            match file.read(&mut byte) {
                Ok(0) => return if saw { 0 } else { EOF },
                Ok(_) => {
                    saw = true;
                    if byte[0] == b'\n' {
                        return 0;
                    }
                    s.s.push(byte[0] as char);
                }
                Err(_) => return EOF,
            }
        }
    }
}
pub fn jf_flush(p: &mut jfile_t) -> i32 {
    let pending: Vec<u8> = p.buf.s.chars().map(|c| c as u8).collect();
    let l0 = pending.len();
    let ok = if p.is_zip {
        if let Some(file) = p.file.as_mut() {
            let mut writer = noodles::bgzf::io::Writer::new(file);
            writer
                .write_all(&pending)
                .and_then(|_| writer.try_finish())
                .is_ok()
        } else {
            false
        }
    } else if let Some(file) = p.file.as_mut() {
        file.write_all(&pending).is_ok()
    } else {
        false
    };
    p.buf.s.clear();
    p.write_buf.clear();
    if ok || l0 == 0 {
        0
    } else {
        EOF
    }
}
pub fn jf_printf(p: &mut jfile_t, fmt: &str) -> i32 {
    let prefix: String = fmt.chars().take_while(|&c| c != '\0').collect();
    let raw: Vec<u8> = prefix.chars().map(|c| c as u8).collect();
    p.buf.s.push_str(&prefix);
    p.write_buf.extend_from_slice(&raw);
    let l = raw.len() as i32;
    if p.buf.s.chars().count() >= p.bufsize && jf_flush(p) < 0 {
        EOF
    } else {
        l
    }
}
pub fn jf_putc(c: i32, p: &mut jfile_t) -> i32 {
    let b = c as u8;
    if b.is_ascii() {
        p.buf.s.push(b as char);
    } else {
        p.buf.s.push(b as char);
    }
    p.write_buf.push(b);
    if p.buf.s.chars().count() >= p.bufsize && jf_flush(p) < 0 {
        EOF
    } else {
        b as i32
    }
}
pub fn jf_putc_(c: i32, p: &mut jfile_t) -> i32 {
    let b = (c as u8) as char;
    if b == '\0' {
        p.buf.s.push('\0');
    } else {
        p.buf.s.push(b);
    }
    p.write_buf.push(c as u8);
    if p.buf.s.chars().count() >= p.bufsize && jf_flush(p) < 0 {
        EOF
    } else {
        1
    }
}
pub fn jf_puts(s: &str, p: &mut jfile_t) -> i32 {
    let prefix: String = s.chars().take_while(|&c| c != '\0').collect();
    let raw: Vec<u8> = prefix.chars().map(|c| c as u8).collect();
    p.buf.s.push_str(&prefix);
    p.write_buf.extend_from_slice(&raw);
    if p.buf.s.chars().count() >= p.bufsize && jf_flush(p) < 0 {
        EOF
    } else {
        raw.len() as i32
    }
}
pub fn jf_write(p: &mut jfile_t, buf: &[u8], len: usize) -> i32 {
    let n = len.min(buf.len());
    p.write_buf.extend_from_slice(&buf[..n]);
    p.buf.s.extend(buf[..n].iter().map(|&b| b as char));
    if p.buf.s.chars().count() >= p.bufsize && jf_flush(p) < 0 {
        EOF
    } else {
        n as i32
    }
}
pub fn jf_close(p: &mut jfile_t) -> i32 {
    let mut ret = 0;
    if p.is_open {
        if !p.buf.s.is_empty() && jf_flush(p) < 0 {
            ret = EOF;
        }
        p.file = None;
        p.is_open = false;
    }
    ret
}
pub fn jf_remove(p: &mut jfile_t) -> i32 {
    let Some(path) = p.fn_.as_ref() else {
        return -1;
    };
    let path = truncate_nul_path(path);
    match unlink_path(path) {
        Ok(_) => 1,
        Err(e) if e.kind() == ErrorKind::NotFound => 0,
        Err(_) => -1,
    }
}
pub fn jf_remove_all(fs: &mut [jfile_t], n: i32) -> i32 {
    if n > fs.len() as i32 {
        return -1;
    }
    let mut removed = 0;
    for f in fs.iter_mut().take(n.max(0) as usize) {
        let ret = jf_remove(f);
        if ret < 0 {
            return -1;
        }
        removed += ret;
    }
    removed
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
pub fn thpool_init(num_threads: i32) -> threadpool {
    threads_on_hold.store(0, Ordering::SeqCst);
    threads_keepalive.store(1, Ordering::SeqCst);
    let n = num_threads.max(0);
    let mut thpool_p = threadpool {
        num_threads_alive: n,
        keepalive: true,
        ..threadpool::default()
    };
    thpool_p.num_threads_alive = 0;
    if jobqueue_init(&mut thpool_p.jobqueue) == -1 {
        jobqueue_destroy(std::mem::take(&mut thpool_p.jobqueue));
        return thpool_p;
    }
    for id in 0..n {
        let mut thread_p = thread::default();
        thread_init(&mut thpool_p, &mut thread_p, id);
    }
    thpool_p
}
pub fn thpool_add_work<F, R>(
    thpool_p: &mut threadpool,
    function_p: F,
    arg_p: &mut thread_data,
) -> i32
where
    F: FnOnce(&mut thread_data) -> R,
{
    let mut newjob = job::default();
    newjob.arg = arg_p as *mut thread_data as *mut std::ffi::c_void;
    jobqueue_push(&mut thpool_p.jobqueue, newjob);
    bsem_wait(&mut thpool_p.jobqueue.has_jobs);
    let _ = jobqueue_pull(&mut thpool_p.jobqueue);
    thpool_p.num_threads_working += 1;
    function_p(arg_p);
    thpool_p.num_threads_working -= 1;
    0
}
pub fn thpool_wait(thpool_p: &mut threadpool) {
    while thpool_p.jobqueue.len > 0 || thpool_p.num_threads_working > 0 {
        if thpool_p.jobqueue.len > 0 {
            bsem_wait(&mut thpool_p.jobqueue.has_jobs);
            thpool_p.num_threads_working += 1;
            if let Some(job_p) = jobqueue_pull(&mut thpool_p.jobqueue) {
                if let Some(func_buff) = job_p.function {
                    func_buff(job_p.arg as usize);
                }
            }
            thpool_p.num_threads_working -= 1;
        } else {
            thpool_p.num_threads_working = 0;
        }
    }
}
pub fn thpool_destroy(mut thpool_p: threadpool) {
    let threads_total = thpool_p.num_threads_alive;
    thpool_p.keepalive = false;
    threads_keepalive.store(0, Ordering::SeqCst);
    while thpool_p.num_threads_alive > 0 {
        bsem_post_all(&mut thpool_p.jobqueue.has_jobs);
        thpool_p.num_threads_alive -= 1;
    }
    jobqueue_destroy(std::mem::take(&mut thpool_p.jobqueue));
    for _ in 0..threads_total.max(0) {
        if let Some(thread_p) = thpool_p.threads.pop() {
            thread_destroy(thread_p);
        }
    }
}
pub fn thpool_pause(thpool_p: &mut threadpool) {
    let _ = thpool_p;
    threads_on_hold.store(1, Ordering::SeqCst);
}
pub fn thpool_resume(thpool_p: &mut threadpool) {
    let _ = thpool_p;
    threads_on_hold.store(0, Ordering::SeqCst);
}
pub fn thpool_num_threads_working(thpool_p: &threadpool) -> i32 {
    thpool_p.num_threads_working
}
pub fn thread_init(thpool_p: &mut threadpool, thread_p: &mut thread, id: i32) -> i32 {
    *thread_p = thread {
        id,
        thpool_p: thpool_p as *mut threadpool,
        ..thread::default()
    };
    thpool_p.threads.push(thread_p.clone());
    thpool_p.num_threads_alive += 1;
    0
}
pub fn thread_hold(sig_id: i32) {
    let _ = sig_id;
    threads_on_hold.store(1, Ordering::SeqCst);
}
pub fn thread_do(thread_p: &mut thread) {
    let thread_name = format!("thread-pool-{}", thread_p.id);
    let _ = thread_name;
    if thread_p.thpool_p.is_null() {
        return;
    }
    let thpool_p = unsafe { &mut *thread_p.thpool_p };
    while threads_on_hold.load(Ordering::SeqCst) != 0 {
        threads_on_hold.store(0, Ordering::SeqCst);
    }
    while threads_keepalive.load(Ordering::SeqCst) != 0 && thpool_p.jobqueue.len > 0 {
        bsem_wait(&mut thpool_p.jobqueue.has_jobs);
        if threads_keepalive.load(Ordering::SeqCst) != 0 {
            thpool_p.num_threads_working += 1;
            if let Some(job_p) = jobqueue_pull(&mut thpool_p.jobqueue) {
                if let Some(func_buff) = job_p.function {
                    func_buff(job_p.arg as usize);
                }
            }
            thpool_p.num_threads_working -= 1;
        }
    }
    if threads_keepalive.load(Ordering::SeqCst) == 0 && thpool_p.num_threads_alive > 0 {
        thpool_p.num_threads_alive -= 1;
    }
}
pub fn thread_destroy(thread_p: thread) {
    drop(thread_p)
}
pub fn jobqueue_init(jobqueue_p: &mut jobqueue) -> i32 {
    *jobqueue_p = jobqueue::default();
    bsem_init(&mut jobqueue_p.has_jobs, 0);
    0
}
pub fn jobqueue_clear(jobqueue_p: &mut jobqueue) {
    while jobqueue_p.len > 0 {
        let _ = jobqueue_pull(jobqueue_p);
    }
    jobqueue_p.front = std::ptr::null_mut();
    jobqueue_p.rear = std::ptr::null_mut();
    bsem_reset(&mut jobqueue_p.has_jobs);
    jobqueue_p.len = 0;
}
pub fn jobqueue_push(jobqueue_p: &mut jobqueue, mut newjob: job) {
    newjob.prev = std::ptr::null_mut();
    if jobqueue_p.front.is_null() {
        jobqueue_p.front = std::ptr::NonNull::<job>::dangling().as_ptr();
    }
    jobqueue_p.rear = std::ptr::NonNull::<job>::dangling().as_ptr();
    jobqueue_p.jobs.push_back(newjob);
    jobqueue_p.len += 1;
    bsem_post(&mut jobqueue_p.has_jobs);
}
pub fn jobqueue_pull(jobqueue_p: &mut jobqueue) -> Option<job> {
    if jobqueue_p.len == 0 {
        return None;
    }
    let job_p = jobqueue_p.jobs.pop_front();
    jobqueue_p.len -= 1;
    if jobqueue_p.len == 0 {
        jobqueue_p.front = std::ptr::null_mut();
        jobqueue_p.rear = std::ptr::null_mut();
    } else {
        jobqueue_p.front = std::ptr::NonNull::<job>::dangling().as_ptr();
        bsem_post(&mut jobqueue_p.has_jobs);
    }
    job_p
}
pub fn jobqueue_destroy(mut jobqueue_p: jobqueue) {
    jobqueue_clear(&mut jobqueue_p);
    drop(jobqueue_p)
}
pub fn bsem_init(bsem_p: &mut bsem, value: i32) {
    assert!(value == 0 || value == 1);
    bsem_p.v = value;
}
pub fn bsem_reset(bsem_p: &mut bsem) {
    bsem_init(bsem_p, 0);
}
pub fn bsem_post(bsem_p: &mut bsem) {
    bsem_p.v = 1;
}
pub fn bsem_post_all(bsem_p: &mut bsem) {
    bsem_p.v = 1;
}
pub fn bsem_wait(bsem_p: &mut bsem) {
    bsem_p.v = 0;
}
pub fn csp_sam_hdr_name2id(hdr: &BamHeader, name: &str, s: &mut KString) -> i32 {
    let name: String = name.chars().take_while(|&ch| ch != '\0').collect();
    let name = name.as_str();
    if let Some(i) = hdr.reference_names.iter().position(|n| n == name) {
        return i as i32;
    }
    if c_strncmp(name, "chr", 3) == 0 {
        let stripped = &name[3..];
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
        "  --maxMEM INT         Maximum in-memory pileup cache size in MB; 0 means unlimited [0]\n",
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
pub fn check_args(gs: &mut global_settings) -> i32 {
    let read_hts_lines = |path: &PathBuf| -> Result<Vec<String>, ()> {
        let path_bytes = path_bytes(path);
        let path_len = path_bytes
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(path_bytes.len());
        let path_bytes = &path_bytes[..path_len];
        if let Some(s) = path_bytes.strip_prefix(b":") {
            return Ok(s
                .split(|&b| b == b',')
                .map(|v| v.iter().map(|&b| b as char).collect())
                .collect());
        }
        let path = path_from_bytes(path_bytes);
        let bytes = read_hts_text_bytes(&path, path_bytes)?;
        Ok(bytes
            .split(|&b| b == b'\n')
            .filter_map(|s| {
                let s = s.strip_suffix(b"\r").unwrap_or(s);
                if s.is_empty() {
                    return None;
                }
                let n = s.iter().position(|&b| b == 0).unwrap_or(s.len());
                Some(s[..n].iter().map(|&b| b as char).collect())
            })
            .collect())
    };
    if gs.in_fn_file.is_some() {
        if has_in_fns(gs) {
            return -1;
        }
        let path = gs.in_fn_file.as_ref().unwrap();
        let Ok(lines) = read_hts_lines(path) else {
            return -2;
        };
        gs.in_fns = lines
            .into_iter()
            .map(|line| path_from_bytes(&line.chars().map(|ch| ch as u8).collect::<Vec<_>>()))
            .collect();
        gs.in_fns_present = true;
        gs.nin = gs.in_fns.len() as i32;
        if gs.nin <= 0 {
            return -2;
        }
    } else if !has_in_fns(gs) {
        return -1;
    }
    for path in &mut gs.in_fns {
        let path_trunc = truncate_nul_path(path);
        if !path_trunc.exists() {
            return -2;
        }
        *path = path_trunc;
    }
    let Some(out_dir) = gs.out_dir.as_ref() else {
        return -1;
    };
    let out_dir = truncate_nul_path(out_dir);
    if !out_dir.exists() && std::fs::create_dir(&out_dir).is_err() {
        return -2;
    }
    gs.out_dir = Some(out_dir);
    if let Some(tag) = gs.cell_tag.as_ref() {
        if c_strcmp(tag, "None") == 0 || c_strcmp(tag, "none") == 0 {
            gs.cell_tag = None;
        }
    }
    if (use_sid(gs) || gs.sid_list_file.is_some()) && gs.barcode_file.is_some() {
        return -1;
    } else if (use_sid(gs) || gs.sid_list_file.is_some()) && gs.cell_tag.is_some() {
        gs.cell_tag = None;
    }
    if gs.cell_tag.is_some() && gs.barcode_file.is_some() {
        let path = gs.barcode_file.as_ref().unwrap();
        let Ok(lines) = read_hts_lines(path) else {
            return -2;
        };
        gs.barcodes = lines;
        gs.barcodes_present = true;
        gs.barcodes.sort_by(|a, b| cmp_barcodes(a, b).cmp(&0));
        gs.nbarcode = gs.barcodes.len() as i32;
    } else if gs.cell_tag.is_some() ^ gs.barcode_file.is_some() {
        return -1;
    } else {
        if !use_sid(gs) {
            if let Some(path) = gs.sid_list_file.as_ref() {
                let Ok(lines) = read_hts_lines(path) else {
                    return -2;
                };
                gs.sample_ids = lines;
                gs.sample_ids_present = true;
                gs.nsid = gs.sample_ids.len() as i32;
            } else {
                gs.sample_ids = (0..gs.nin).map(|i| format!("Sample_{i}")).collect();
                gs.sample_ids_present = true;
                gs.nsid = gs.sample_ids.len() as i32;
            }
        } else if gs.sid_list_file.is_some() {
            return -1;
        }
        if gs.nin != gs.nsid {
            return -2;
        }
    }
    if let Some(path) = gs.snp_list_file.as_ref() {
        let path_bytes = path_bytes(path);
        let path_len = path_bytes
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(path_bytes.len());
        let path_bytes = &path_bytes[..path_len];
        if matches!(path_bytes, b"None" | b"none") {
            gs.snp_list_file = None;
        } else {
            gs.snp_list_file = Some(path_from_bytes(path_bytes));
        }
    }
    if gs.snp_list_file.is_some() {
        str_arr_destroy(&mut gs.chroms, gs.nchrom);
        gs.chroms.clear();
        gs.chroms_present = false;
        gs.nchrom = 0;
    } else if !has_chroms(gs) {
        return -1;
    }
    if let Some(tag) = gs.umi_tag.clone() {
        if c_strcmp(&tag, "Auto") == 0 {
            gs.umi_tag = if has_barcodes(gs) {
                Some("UB".to_string())
            } else {
                None
            };
        } else if c_strcmp(&tag, "None") == 0 || c_strcmp(&tag, "none") == 0 {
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
    #[cfg(unix)]
    {
        let mut r = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut r) } < 0 {
            return -2;
        }
        if gs.nin > 1 {
            r.rlim_cur = r.rlim_max;
            if unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &r) } < 0 {
                return -2;
            }
            if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut r) } < 0 {
                return -2;
            }
        }
        gs.tp_max_open = r.rlim_cur as i32;
    }
    #[cfg(not(unix))]
    {
        gs.tp_max_open = TP_MAX_OPEN.min(1024);
    }
    if gs.max_depth <= 0 {
        gs.max_depth = INT_MAX;
    }
    if gs.max_pileup <= 0 {
        gs.max_pileup = INT_MAX;
    }
    if gs.max_mem_mb < 0 {
        gs.max_mem_mb = 0;
    }
    0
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
    while i < bytes.len() && bytes[i].is_ascii_whitespace() {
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
    let mut overflow = false;
    let mut j = start;
    while j < i {
        let d = (bytes[j] - b'0') as i64;
        if let Some(v) = n.checked_mul(10).and_then(|v| v.checked_add(d)) {
            n = v;
        } else {
            overflow = true;
            n = i64::MAX;
        }
        j += 1;
    }
    if overflow {
        if sign < 0 {
            i64::MIN as i32
        } else {
            i64::MAX as i32
        }
    } else {
        sign.saturating_mul(n) as i32
    }
}

pub fn c_atof(v: &str) -> f64 {
    let bytes: Vec<u8> = v
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let mut i = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_whitespace() {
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
        let mut found = None;
        for opt in lopts.iter().filter_map(|opt| opt.name) {
            if opt.starts_with(name) {
                if found.is_some() {
                    return None;
                }
                found = key_for(opt);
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
                    return 1;
                }
                let mut stdout = std::io::stdout();
                print_usage(&mut stdout);
                return 0;
            }
            "-V" | "--version" => {
                if has_attached_value {
                    return 1;
                }
                println!("cellsnp-lite 1.2.4 (noodles)");
                return 0;
            }
            "-s" | "--samFile" | "--samfile" => {
                let Some(v) = next(&mut i) else {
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
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.in_fn_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-O" | "--outDir" | "--outdir" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.out_dir = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-R" | "--regionsVCF" | "--regionsvcf" => {
                let Some(v) = next(&mut i) else {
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
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.barcode_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-i" | "--sampleList" | "--samplelist" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.sid_list_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "-I" | "--sampleIDs" | "--sampleids" => {
                let Some(v) = next(&mut i) else {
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
                    return 1;
                };
                gs.nthread = c_atoi(&v);
                gs.mthread = gs.nthread;
            }
            "-f" | "--refseq" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                let v = c_string_prefix!(&v);
                gs.refseq_file = Some(path_from_bytes(
                    &v.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
                ));
            }
            "--chrom" => {
                let Some(v) = next(&mut i) else {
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
                    return 1;
                }
                gs.all_contigs = true;
            }
            "--cellTAG" | "--celltag" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.cell_tag = Some(c_string_prefix!(&v));
            }
            "--UMItag" | "--umitag" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.umi_tag = Some(c_string_prefix!(&v));
            }
            "--minCOUNT" | "--minCount" | "--mincount" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.min_count = c_atoi(&v);
            }
            "--minMAF" | "--minMaf" | "--minmaf" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.min_maf = c_atof(&v);
            }
            "--doubletGL" | "--doubletGl" | "--doubletgl" => {
                if has_attached_value {
                    return 1;
                }
                gs.doublet_gl = true;
            }
            "--minLEN" | "--minLen" | "--minlen" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.min_len = c_atoi(&v);
            }
            "--minMAPQ" | "--minMapq" | "--minmapq" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.min_mapq = c_atoi(&v);
            }
            "--genotype" => {
                if has_attached_value {
                    return 1;
                }
                gs.is_genotype = true;
            }
            "--gzip" => {
                if has_attached_value {
                    return 1;
                }
                gs.is_out_zip = true;
            }
            "--printSkipSNPs" | "--printskipsnps" => {
                if has_attached_value {
                    return 1;
                }
                print_skip_snp = 1;
            }
            "--inclFLAG" | "--inclflag" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                let Some(mask) = bam_str2flag(&v) else {
                    return 1;
                };
                if mask < 0 {
                    return 1;
                }
                gs.rflag_require = mask;
            }
            "--exclFLAG" | "--exclflag" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                let Some(mask) = bam_str2flag(&v) else {
                    return 1;
                };
                if mask < 0 {
                    return 1;
                }
                gs.rflag_filter = mask;
            }
            "--countORPHAN" | "--countorphan" => {
                if has_attached_value {
                    return 1;
                }
                gs.no_orphan = false;
            }
            "--maxDEPTH" | "--maxDepth" | "--maxdepth" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.max_depth = c_atoi(&v);
            }
            "--maxMEM" | "--maxMem" | "--maxmem" => {
                let Some(v) = next(&mut i) else {
                    return 1;
                };
                gs.max_mem_mb = c_atoi(&v) as i64;
            }
            _ => {
                eprintln!("Invalid option: '{arg}'");
                return 1;
            }
        }
        i += 1;
    }
    let check_ret = check_args(&mut gs);
    if check_ret < 0 {
        if check_ret == -1 {
            let mut stderr = std::io::stderr();
            print_usage(&mut stderr);
        }
        gll_setting_free(&mut gs);
        return 1;
    }
    if gs.all_contigs && gs.snp_list_file.is_none() {
        let Some(path) = gs.in_fns.first().cloned() else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Ok(mut reference_names) = alignment_reference_names(&path, &gs) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        if reference_names.is_empty() {
            gll_setting_free(&mut gs);
            return 1;
        }
        if gs.nin == 1 {
            if let Some(nonempty_reference_names) =
                indexed_bam_nonempty_reference_names(&path, &reference_names)
            {
                if !nonempty_reference_names.is_empty()
                    && nonempty_reference_names.len() < reference_names.len()
                {
                    eprintln!(
                        "[I::main] --allContigs: using {} indexed contigs with alignments out of {} header contigs",
                        nonempty_reference_names.len(),
                        reference_names.len()
                    );
                    reference_names = nonempty_reference_names;
                }
            }
        }
        str_arr_destroy(&mut gs.chroms, gs.nchrom);
        gs.chroms = reference_names;
        gs.chroms_present = true;
        gs.nchrom = gs.chroms.len() as i32;
    }
    {
        let mut stderr = std::io::stderr();
        let _ = writeln!(stderr, "[I::main] global settings after checking:");
        gll_setting_print(&mut stderr, &gs, "\t");
    }
    let Some(out_dir) = gs.out_dir.clone() else {
        gll_setting_free(&mut gs);
        return 1;
    };
    let out_dir_str: String = path_bytes(&out_dir).iter().map(|&b| b as char).collect();
    macro_rules! mirror_from_path {
        ($path:expr) => {{
            path_bytes(&$path)
                .iter()
                .map(|&b| b as char)
                .collect::<String>()
        }};
    }
    macro_rules! pathbuf_from_mirror {
        ($path:expr) => {{
            path_from_bytes(&$path.chars().map(|ch| ch as u8).collect::<Vec<_>>())
        }};
    }
    let mut path_buf = KString::default();
    gs.out_mtx_ad = Some(jf_init());
    gs.out_mtx_dp = Some(jf_init());
    gs.out_mtx_oth = Some(jf_init());
    gs.out_samples = Some(jf_init());
    gs.out_vcf_base = Some(jf_init());
    if gs.is_genotype {
        gs.out_vcf_cells = Some(jf_init());
    }
    if let Some(f) = gs.out_mtx_ad.as_mut() {
        let Some(path) = join_path(&out_dir_str, CSP_OUT_MTX_AD) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("ab".to_string());
        f.is_zip = false;
        f.is_tmp = false;
        if output_headers(f, "wb", CSP_MTX_HEADER, CSP_MTX_HEADER.len()) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    if let Some(f) = gs.out_mtx_dp.as_mut() {
        let Some(path) = join_path(&out_dir_str, CSP_OUT_MTX_DP) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("ab".to_string());
        f.is_zip = false;
        f.is_tmp = false;
        if output_headers(f, "wb", CSP_MTX_HEADER, CSP_MTX_HEADER.len()) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    if let Some(f) = gs.out_mtx_oth.as_mut() {
        let Some(path) = join_path(&out_dir_str, CSP_OUT_MTX_OTH) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("ab".to_string());
        f.is_zip = false;
        f.is_tmp = false;
        if output_headers(f, "wb", CSP_MTX_HEADER, CSP_MTX_HEADER.len()) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    let output_uses_barcodes = use_barcodes(&gs);
    let output_has_barcodes = has_barcodes(&gs);
    let output_uses_sid = use_sid(&gs);
    if let Some(f) = gs.out_samples.as_mut() {
        let Some(path) = join_path(&out_dir_str, CSP_OUT_SAMPLES) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("wb".to_string());
        f.is_zip = false;
        f.is_tmp = false;
        let (names, name_count) = if output_uses_barcodes {
            (&gs.barcodes, gs.nbarcode)
        } else {
            (&gs.sample_ids, gs.nsid)
        };
        if name_count > names.len() as i32 {
            gll_setting_free(&mut gs);
            return 1;
        }
        let mut text = String::new();
        for name in names.iter().take(name_count.max(0) as usize) {
            text.extend(name.chars().take_while(|&ch| ch != '\0'));
            text.push('\n');
        }
        let text_len = text.chars().take_while(|&ch| ch != '\0').count();
        if output_headers(f, "wb", &text, text_len) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    if let Some(f) = gs.out_vcf_base.as_mut() {
        f.is_zip = gs.is_out_zip;
        f.is_tmp = false;
        let Some(path) = join_path(&out_dir_str, CSP_OUT_VCF_BASE) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("ab".to_string());
        let header = format!(
            "{CSP_VCF_BASE_HEADER}{CSP_VCF_BASE_CONTIG}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
        if output_headers(f, "wb", &header, header.len()) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    if let Some(f) = gs.out_vcf_cells.as_mut() {
        f.is_zip = gs.is_out_zip;
        f.is_tmp = false;
        let Some(path) = join_path(&out_dir_str, CSP_OUT_VCF_CELLS) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        let Some(path) = format_fn(&mirror_from_path!(path), f.is_zip as i32, &mut path_buf) else {
            gll_setting_free(&mut gs);
            return 1;
        };
        f.fn_ = Some(pathbuf_from_mirror!(path));
        path_buf.s.clear();
        f.fm = Some("ab".to_string());
        let mut header = format!("{CSP_VCF_CELLS_HEADER}{CSP_VCF_CELLS_CONTIG}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        let (names, name_count) = if output_uses_barcodes && output_has_barcodes {
            (&gs.barcodes, gs.nbarcode)
        } else if output_uses_sid {
            (&gs.sample_ids, gs.nsid)
        } else {
            gll_setting_free(&mut gs);
            return 1;
        };
        if name_count > names.len() as i32 {
            gll_setting_free(&mut gs);
            return 1;
        }
        for name in names.iter().take(name_count.max(0) as usize) {
            header.push('\t');
            header.extend(name.chars().take_while(|&ch| ch != '\0'));
        }
        header.push('\n');
        let header_len = header.chars().take_while(|&ch| ch != '\0').count();
        if output_headers(f, "wb", &header, header_len) < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
    }
    let ret = if let Some(vcf) = gs.snp_list_file.clone() {
        let mut ret = 0;
        let vcf_path: String = path_bytes(&vcf).iter().map(|&b| b as char).collect();
        let n = get_snplist(&vcf_path, &mut gs.pl, &mut ret, print_skip_snp);
        if n == 0 || ret < 0 {
            gll_setting_free(&mut gs);
            return 1;
        }
        if gs.is_target {
            gs.chroms.clear();
            gs.chroms_present = false;
            let mut target_records = Vec::with_capacity(gs.pl.len());
            for snp in &gs.pl {
                let _ale = biallele_init();
                let Some(chr) = snp.chr.as_ref() else {
                    continue;
                };
                let chr: String = chr.chars().take_while(|&ch| ch != '\0').collect();
                if !gs.chroms.iter().any(|c| c == &chr) {
                    gs.chroms.push(chr);
                }
                target_records.push(RegidxRecord {
                    chrom: snp
                        .chr
                        .as_deref()
                        .unwrap_or_default()
                        .chars()
                        .take_while(|&ch| ch != '\0')
                        .collect(),
                    pos: snp.pos,
                    ref_: snp.ref_,
                    alt: snp.alt,
                });
            }
            gs.targets = Some(Regidx {
                nregs: target_records.len(),
                records: target_records,
            });
            snplist_destroy(&mut gs.pl);
            gs.chroms_present = true;
            gs.nchrom = gs.chroms.len() as i32;
            if has_barcodes(&gs) {
                run_mode1a_T(&mut gs)
            } else {
                run_mode1b_T(&mut gs)
            }
        } else if has_barcodes(&gs) {
            run_mode1a(&mut gs)
        } else {
            run_mode1b(&mut gs)
        }
    } else if has_barcodes(&gs) {
        run_mode2a(&mut gs)
    } else {
        run_mode2b(&mut gs)
    };
    let exit_code = if ret < 0 { 1 } else { 0 };
    gll_setting_free(&mut gs);
    exit_code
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
        gs.mthread, gs.tp_errno, gs.tp_ntry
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
pub fn csp_mplp_prepare(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    mplp.hsg.clear();
    mplp.hsg_iter.clear();
    mplp.nsg = 0;
    if use_umi(gs) {
        mplp.su = jmempool_init_str();
        mplp.pu = jmempool_init_umi_unit();
        mplp.pl = jmempool_init_list_umiunit();
    }
    let (sgnames, nsg) = if use_barcodes(gs) {
        (&gs.barcodes, gs.nbarcode)
    } else if use_sid(gs) {
        (&gs.sample_ids, gs.nsid)
    } else {
        return -1;
    };
    let r = csp_mplp_set_sg(mplp, sgnames, nsg);
    if r < 0 {
        return -1;
    }
    if nsg < 0 || nsg as usize > mplp.hsg_iter.len() {
        return -1;
    }
    for name in mplp.hsg_iter.iter().take(nsg as usize).cloned() {
        if let Some(plp) = mplp.hsg.get_mut(&name) {
            *plp = csp_plp_init();
            plp.hug_is_init = use_umi(gs);
        } else {
            let mut plp = csp_plp_init();
            plp.hug_is_init = use_umi(gs);
            mplp.hsg.insert(name, plp);
        }
    }
    if let Some(path) = gs.refseq_file.as_ref() {
        let path = truncate_nul_path(path);
        if File::open(path).is_err() {
            return -1;
        }
        mplp.fai = Some(Faidx);
    }
    0
}
pub fn csp_mplp_base2int(c: i8) -> i8 {
    let mut i = seq_nt16_char2int(c as i32);
    if !(0..=4).contains(&i) {
        i = -1;
    }
    if i == 4 && c != b'N' as i8 {
        i = -1;
    }
    i
}

pub fn csp_mplp_get_ref(
    mplp: &mut csp_mplp_t,
    len: &mut hts_pos_t,
    gs: &global_settings,
) -> Option<String> {
    let Some(chrom) = mplp.chrom.as_ref() else {
        *len = -1;
        return None;
    };
    let chrom: String = chrom.chars().take_while(|&ch| ch != '\0').collect();
    if gs.refseq_file.is_none() {
        *len = -1;
        return None;
    }
    let Some(path) = gs.refseq_file.as_ref() else {
        *len = -1;
        return None;
    };
    let path = truncate_nul_path(path);
    let Ok(text) = std::fs::read(path) else {
        *len = -1;
        return None;
    };
    macro_rules! fetch_record_base {
        ($target_name:expr) => {{
            let mut in_record = false;
            let mut seen_record = false;
            let mut offset = 0usize;
            let target = mplp.pos as usize;
            let mut found = None;
            for line in text.split(|&b| b == b'\n') {
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                if let Some(rest) = line.strip_prefix(b">") {
                    if in_record {
                        break;
                    }
                    let name_end = rest
                        .iter()
                        .position(|&b| b == 0 || b.is_ascii_whitespace())
                        .unwrap_or(rest.len());
                    let name: String = rest[..name_end].iter().map(|&b| b as char).collect();
                    in_record = name.as_str() == $target_name;
                    seen_record |= in_record;
                } else if in_record {
                    let s: Vec<u8> = line
                        .iter()
                        .copied()
                        .filter(|b| !b.is_ascii_whitespace())
                        .collect();
                    if target < offset + s.len() {
                        found = Some((s[target - offset] as char).to_string());
                        break;
                    }
                    offset += s.len();
                }
            }
            (seen_record, found)
        }};
    }
    let (seen_exact, exact) = fetch_record_base!(chrom.as_str());
    if let Some(base) = exact {
        *len = 1;
        return Some(base);
    }
    if seen_exact {
        *len = -1;
        return None;
    }
    let alt_chrom = if c_strncmp(&chrom, "chr", 3) == 0 {
        chrom[3..].to_string()
    } else {
        format!("chr{chrom}")
    };
    let (seen_alt, alt) = fetch_record_base!(alt_chrom.as_str());
    if let Some(base) = alt {
        *len = 1;
        return Some(base);
    }
    let _ = seen_alt;
    *len = -1;
    None
}
pub fn csp_mplp_push(
    pileup: &csp_pileup_t,
    mplp: &mut csp_mplp_t,
    sid: i32,
    gs: &global_settings,
) -> i32 {
    csp_mplp_push_values(
        pileup.base,
        pileup.qual,
        pileup.umi.as_deref(),
        pileup.cb.as_deref(),
        mplp,
        sid,
        gs,
    )
}

#[inline]
fn trim_nul(s: &str) -> &str {
    s.split('\0').next().unwrap_or("")
}

fn csp_mplp_push_values(
    base: i8,
    qual: i8,
    umi: Option<&str>,
    cb: Option<&str>,
    mplp: &mut csp_mplp_t,
    sid: i32,
    gs: &global_settings,
) -> i32 {
    let plp = if use_barcodes(gs) {
        let Some(cb) = cb else {
            return 1;
        };
        let cb_key = trim_nul(cb);
        let Some(is_new_site_sample) = mplp.hsg.get(cb_key).map(csp_plp_is_empty_for_site) else {
            return 1;
        };
        if is_new_site_sample {
            mplp.touched_sg.push(cb_key.to_owned());
        }
        let plp = mplp.hsg.get_mut(cb_key).unwrap();
        plp
    } else if use_sid(gs) {
        if sid < 0 {
            return -1;
        }
        let Some(name) = mplp.hsg_iter.get(sid as usize) else {
            return -1;
        };
        let Some(is_new_site_sample) = mplp.hsg.get(name).map(csp_plp_is_empty_for_site) else {
            return -1;
        };
        if is_new_site_sample {
            mplp.touched_sg.push(name.clone());
        }
        let plp = mplp.hsg.get_mut(name).unwrap();
        plp
    } else {
        return -1;
    };
    if use_umi(gs) {
        let Some(umi) = umi else {
            return 1;
        };
        plp.hug_is_init = true;
        let umi_key = trim_nul(umi);
        if plp.hug.contains(umi_key) {
            return 2;
        }
        plp.hug.insert(umi_key.to_owned());
        *jmempool_get_str(&mut mplp.su) = umi_key.to_owned();
    }
    let idx = match base {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        0 | 3 | 5 | 6 | 7 | 9 | 10 | 11 | 12 | 13 | 14 | 15 => 4,
        _ => return -1,
    };
    if idx >= 5 {
        return -1;
    }
    plp.bc[idx] += 1;
    plp.qu[idx].push(qual);
    0
}

#[inline]
fn csp_plp_is_empty_for_site(plp: &csp_plp_t) -> bool {
    plp.tc == 0 && plp.bc.iter().all(|&v| v == 0) && plp.hug.is_empty()
}

struct DirectPileupRead {
    base: i8,
    qual: i8,
    umi: Option<String>,
    cb: Option<String>,
}

struct RawPileupAux<'a> {
    fp: *mut htslib_mini_rs::htsFile,
    itr: *mut htslib_mini_rs::hts_itr_t,
    gs: &'a global_settings,
}

unsafe extern "C" fn raw_pileup_read(
    data: *mut std::os::raw::c_void,
    b: *mut htslib_mini_rs::bam1_t,
) -> std::os::raw::c_int {
    let aux = &mut *(data as *mut RawPileupAux<'_>);
    loop {
        let ret = htslib_mini_rs::sam_itr_next(aux.fp, aux.itr, b);
        if ret < 0 {
            return ret;
        }
        let core = &(*b).core;
        let flags = core.flag as i32;
        if core.tid < 0 || (flags & BAM_FUNMAP) != 0 {
            continue;
        }
        if (core.qual as i32) < aux.gs.min_mapq {
            continue;
        }
        if aux.gs.rflag_filter != 0 && (aux.gs.rflag_filter & flags) != 0 {
            continue;
        }
        if aux.gs.rflag_require != 0 && (aux.gs.rflag_require & flags) == 0 {
            continue;
        }
        if aux.gs.no_orphan && (flags & BAM_FPAIRED) != 0 && (flags & BAM_FPROPER_PAIR) == 0 {
            continue;
        }
        return ret;
    }
}

#[inline]
unsafe fn raw_bam_mapped_match_len(record: *const htslib_mini_rs::bam1_t) -> u32 {
    let cigar = htslib_mini_rs::bam_get_cigar(record);
    let mut len = 0u32;
    for i in 0..(*record).core.n_cigar as usize {
        let c = *cigar.add(i);
        let op = htslib_mini_rs::bam_cigar_op(c);
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            len = len.saturating_add(htslib_mini_rs::bam_cigar_oplen(c));
        }
    }
    len
}

unsafe fn raw_bam_aux_string(
    record: *const htslib_mini_rs::bam1_t,
    tag: *const std::os::raw::c_char,
) -> Option<String> {
    raw_bam_aux_str(record, tag).map(str::to_owned)
}

unsafe fn raw_bam_aux_str<'a>(
    record: *const htslib_mini_rs::bam1_t,
    tag: *const std::os::raw::c_char,
) -> Option<&'a str> {
    let aux = htslib_mini_rs::bam_aux_get(record, tag);
    if aux.is_null() {
        return None;
    }
    let aux_type = htslib_mini_rs::bam_aux_type(aux) as u8;
    if aux_type != b'Z' && aux_type != b'H' {
        return None;
    }
    let value = htslib_mini_rs::bam_aux2Z(aux);
    if value.is_null() {
        return None;
    }
    std::ffi::CStr::from_ptr(value).to_str().ok()
}

const BAM_FETCH_WINDOW: hts_pos_t = 64 * 1024;

fn csp_mplp_push_direct(
    read: &DirectPileupRead,
    mplp: &mut csp_mplp_t,
    sid: i32,
    gs: &global_settings,
) -> i32 {
    csp_mplp_push_values(
        read.base,
        read.qual,
        read.umi.as_deref(),
        read.cb.as_deref(),
        mplp,
        sid,
        gs,
    )
}

fn csp_mplp_nsg_count(mplp: &csp_mplp_t) -> Option<usize> {
    if mplp.nsg <= 0 {
        Some(0)
    } else {
        let n = mplp.nsg as usize;
        (n <= mplp.hsg_iter.len()).then_some(n)
    }
}

pub fn csp_mplp_stat(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(mplp) else {
        return -1;
    };
    for name in mplp.hsg_iter.iter().take(nsg) {
        let Some(plp) = mplp.hsg.get_mut(name) else {
            return -1;
        };
        plp.tc += plp.bc.iter().sum::<usize>();
        for j in 0..5 {
            mplp.bc[j] += plp.bc[j];
        }
    }
    mplp.tc += mplp.bc.iter().sum::<usize>();
    if mplp.tc < gs.min_count as usize {
        return 1;
    }
    infer_allele(&mplp.bc, &mut mplp.inf_rid, &mut mplp.inf_aid);
    if mplp.inf_aid < 0 || (mplp.bc[mplp.inf_aid as usize] as f64) < mplp.tc as f64 * gs.min_maf {
        return 1;
    }
    if mplp.ref_idx < 0 {
        if mplp.fai.is_some() {
            let mut len = 0;
            let Some(ref_base) = csp_mplp_get_ref(mplp, &mut len, gs) else {
                return 1;
            };
            if len != 1 {
                return 1;
            }
            mplp.ref_idx = seq_nt16_char2int(ref_base.chars().next().unwrap_or('\0') as i32);
            infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
        } else {
            mplp.ref_idx = mplp.inf_rid;
            mplp.alt_idx = mplp.inf_aid;
        }
    } else if mplp.alt_idx < 0 {
        infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
    }
    if mplp.ref_idx < 0 || mplp.alt_idx < 0 {
        return 1;
    }
    if mplp.ref_idx >= 5 || mplp.alt_idx >= 5 {
        return -1;
    }
    let ridx = mplp.ref_idx as usize;
    let aidx = mplp.alt_idx as usize;
    mplp.ad = mplp.bc[aidx];
    mplp.dp = mplp.bc[ridx] + mplp.ad;
    mplp.oth = mplp.tc.wrapping_sub(mplp.dp);
    for name in mplp.hsg_iter.iter().take(nsg) {
        let Some(plp) = mplp.hsg.get_mut(name) else {
            return -1;
        };
        plp.ad = plp.bc[aidx];
        if plp.ad != 0 {
            mplp.nr_ad += 1;
        }
        plp.dp = plp.bc[ridx] + plp.ad;
        if plp.dp != 0 {
            mplp.nr_dp += 1;
        }
        plp.oth = plp.tc.wrapping_sub(plp.dp);
        if plp.oth != 0 {
            mplp.nr_oth += 1;
        }
        if gs.is_genotype {
            for j in 0..5 {
                for &q in &plp.qu[j] {
                    if get_qual_vector(q as f64, 45.0, 0.25, &mut mplp.qvec) < 0 {
                        return -1;
                    }
                    for k in 0..4 {
                        plp.qmat[j][k] += mplp.qvec[k];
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

fn csp_mplp_stat_touched(mplp: &mut csp_mplp_t, gs: &global_settings) -> i32 {
    for name in &mplp.touched_sg {
        let Some(plp) = mplp.hsg.get_mut(name) else {
            return -1;
        };
        plp.tc += plp.bc.iter().sum::<usize>();
        for j in 0..5 {
            mplp.bc[j] += plp.bc[j];
        }
    }
    mplp.tc += mplp.bc.iter().sum::<usize>();
    if mplp.tc < gs.min_count as usize {
        return 1;
    }
    infer_allele(&mplp.bc, &mut mplp.inf_rid, &mut mplp.inf_aid);
    if mplp.inf_aid < 0 || (mplp.bc[mplp.inf_aid as usize] as f64) < mplp.tc as f64 * gs.min_maf {
        return 1;
    }
    if mplp.ref_idx < 0 {
        if mplp.fai.is_some() {
            let mut len = 0;
            let Some(ref_base) = csp_mplp_get_ref(mplp, &mut len, gs) else {
                return 1;
            };
            if len != 1 {
                return 1;
            }
            mplp.ref_idx = seq_nt16_char2int(ref_base.chars().next().unwrap_or('\0') as i32);
            infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
        } else {
            mplp.ref_idx = mplp.inf_rid;
            mplp.alt_idx = mplp.inf_aid;
        }
    } else if mplp.alt_idx < 0 {
        infer_alt(&mplp.bc, mplp.ref_idx, &mut mplp.alt_idx);
    }
    if mplp.ref_idx < 0 || mplp.alt_idx < 0 {
        return 1;
    }
    if mplp.ref_idx >= 5 || mplp.alt_idx >= 5 {
        return -1;
    }
    let ridx = mplp.ref_idx as usize;
    let aidx = mplp.alt_idx as usize;
    mplp.ad = mplp.bc[aidx];
    mplp.dp = mplp.bc[ridx] + mplp.ad;
    mplp.oth = mplp.tc.wrapping_sub(mplp.dp);
    for name in &mplp.touched_sg {
        let Some(plp) = mplp.hsg.get_mut(name) else {
            return -1;
        };
        plp.ad = plp.bc[aidx];
        if plp.ad != 0 {
            mplp.nr_ad += 1;
        }
        plp.dp = plp.bc[ridx] + plp.ad;
        if plp.dp != 0 {
            mplp.nr_dp += 1;
        }
        plp.oth = plp.tc.wrapping_sub(plp.dp);
        if plp.oth != 0 {
            mplp.nr_oth += 1;
        }
        if gs.is_genotype {
            for j in 0..5 {
                for &q in &plp.qu[j] {
                    if get_qual_vector(q as f64, 45.0, 0.25, &mut mplp.qvec) < 0 {
                        return -1;
                    }
                    for k in 0..4 {
                        plp.qmat[j][k] += mplp.qvec[k];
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
pub fn csp_bam_fs_init() -> csp_bam_fs {
    csp_bam_fs::default()
}
pub fn csp_bam_fs_destroy(p: csp_bam_fs) {
    drop(p)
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
pub fn merge_mtx(
    out: &mut jfile_t,
    in_: &mut [jfile_t],
    n: i32,
    ns: &mut usize,
    nr: &mut usize,
    ret: &mut i32,
) -> i32 {
    let mut k = 1usize;
    let mut m = 0usize;
    *ret = -1;
    if n > in_.len() as i32 {
        *ret = -2;
        return 0;
    }
    if jf_isopen(out) == 0 && jf_open(out, None) <= 0 {
        *ret = -2;
        return 0;
    }
    let mut processed = 0;
    let mut in_buf = KString::default();
    for input in in_.iter_mut().take(n.max(0) as usize) {
        if jf_open(input, Some("rb")) <= 0 {
            *ret = -2;
            return processed;
        }
        while jf_getln(input, &mut in_buf) >= 0 {
            if in_buf.s.is_empty() {
                k += 1;
            } else {
                jf_printf(out, &format!("{}\t", format_c_ld_usize(k)));
                for ch in in_buf.s.chars() {
                    if ch == '\0' {
                        break;
                    }
                    out.buf.s.push(ch);
                    out.write_buf.push(ch as u8);
                }
                jf_printf(out, "\n");
                m += 1;
                in_buf.s.clear();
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
pub fn merge_vcf(out: &mut jfile_t, in_: &mut [jfile_t], n: i32, ret: &mut i32) -> i32 {
    *ret = -1;
    if n > in_.len() as i32 {
        *ret = -2;
        return 0;
    }
    if jf_isopen(out) == 0 && jf_open(out, None) <= 0 {
        *ret = -2;
        return 0;
    }
    let mut processed = 0;
    let mut buf = [0u8; TMP_BUFSIZE];
    for input in in_.iter_mut().take(n.max(0) as usize) {
        if jf_open(input, Some("rb")) <= 0 {
            *ret = -2;
            return processed;
        }
        loop {
            let lr = jf_read(input, &mut buf, TMP_BUFSIZE);
            if lr <= 0 {
                break;
            }
            let lw = jf_write(out, &buf, lr as usize);
            if lw != lr as i32 {
                *ret = -2;
                if jf_isopen(input) != 0 {
                    jf_close(input);
                }
                return processed;
            }
        }
        jf_close(input);
        processed += 1;
    }
    *ret = 0;
    processed
}
pub fn rewrite_mtx(fs: &mut jfile_t, ns: usize, nsmp: i32, nr: usize) -> i32 {
    let mut ks = KString::default();
    let mut new = create_tmp_fs(fs, 0, fs.is_zip as i32, &mut ks);
    ks.s.clear();
    let mut ret = -1;
    macro_rules! put_kstring_c_bytes {
        ($line:expr, $out:expr) => {{
            if $line.s.chars().any(|ch| ch == '\0' || (ch as u32) > 0x7f) {
                for ch in $line.s.chars() {
                    if ch == '\0' {
                        break;
                    }
                    $out.buf.s.push(ch);
                    $out.write_buf.push(ch as u8);
                }
            } else {
                jf_puts(&$line.s, $out);
            }
        }};
    }

    if jf_open(fs, Some("rb")) <= 0 || jf_open(&mut new, Some("wb")) <= 0 {
        if jf_isopen(fs) != 0 {
            jf_close(fs);
        }
        if jf_isopen(&new) != 0 {
            jf_close(&mut new);
        }
        jf_destroy(new);
        return -1;
    }
    let _ = jf_puts("", &mut new);

    let mut r;
    loop {
        r = jf_getln(fs, &mut ks);
        if r < 0 || ks.s.is_empty() || !ks.s.starts_with('%') {
            break;
        }
        put_kstring_c_bytes!(ks, &mut new);
        jf_putc('\n' as i32, &mut new);
        ks.s.clear();
    }
    if r < 0 || ks.s.is_empty() {
        if nr != 0 {
            ret = 1;
            if jf_isopen(fs) != 0 {
                jf_close(fs);
            }
            if jf_isopen(&new) != 0 {
                jf_close(&mut new);
            }
            jf_destroy(new);
            return ret;
        }
    }
    jf_printf(
        &mut new,
        &format!(
            "{}\t{nsmp}\t{}\n",
            format_c_ld_usize(ns),
            format_c_ld_usize(nr)
        ),
    );
    if nr != 0 {
        put_kstring_c_bytes!(ks, &mut new);
        jf_putc('\n' as i32, &mut new);
        ks.s.clear();
    }

    let mut buf = [0u8; TMP_BUFSIZE];
    loop {
        let lr = jf_read(fs, &mut buf, TMP_BUFSIZE);
        if lr <= 0 {
            break;
        }
        let lw = jf_write(&mut new, &buf, lr as usize);
        if lw != lr as i32 {
            if jf_isopen(fs) != 0 {
                jf_close(fs);
            }
            if jf_isopen(&new) != 0 {
                jf_close(&mut new);
            }
            jf_destroy(new);
            return ret;
        }
    }
    jf_close(fs);
    jf_close(&mut new);
    jf_remove(fs);
    let Some(new_path) = new.fn_.clone() else {
        jf_destroy(new);
        return ret;
    };
    let Some(old_path) = fs.fn_.clone() else {
        jf_destroy(new);
        return ret;
    };
    let old_path = truncate_nul_path(&old_path);
    if std::fs::rename(new_path, old_path).is_err() {
        jf_destroy(new);
        return ret;
    }
    jf_destroy(new);
    0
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
    if is_bcf_file(&fn_path) {
        let mut reader =
            match noodles::bcf::io::reader::Builder::default().build_from_path(&fn_path) {
                Ok(reader) => reader,
                Err(_) => return 0,
            };
        let header = match reader.read_header() {
            Ok(header) => header,
            Err(_) => return 0,
        };
        let mut n = 0usize;
        let mut ordinal = 1usize;
        for result in reader.record_bufs(&header) {
            let record = match result {
                Ok(record) => record,
                Err(_) => return n,
            };
            let Some(start) = record.variant_start() else {
                return n;
            };
            let mut snp = snp_init();
            snp.chr = Some(record.reference_sequence_name().to_string());
            snp.pos = usize::from(start) as hts_pos_t - 1;
            let ref_allele = record.reference_bases();
            if !ref_allele.is_empty() {
                let ref_len = ref_allele
                    .as_bytes()
                    .iter()
                    .position(|&b| b == 0)
                    .unwrap_or(ref_allele.len());
                if ref_len == 1 {
                    snp.ref_ = ref_allele.as_bytes()[0] as i8;
                } else if ref_len > 1 {
                    if print_skip != 0 {
                        eprintln!("[W::get_snplist_from_vcf] skip No.{ordinal} SNP: ref_len > 1.");
                    }
                    ordinal += 1;
                    snp_destroy(snp);
                    continue;
                }
            }
            let alts = record.alternate_bases().as_ref();
            if !alts.is_empty() {
                if alts.len() == 1 {
                    let alt = &alts[0];
                    let alt_len = alt
                        .as_bytes()
                        .iter()
                        .position(|&b| b == 0)
                        .unwrap_or(alt.len());
                    if alt_len == 1 {
                        snp.alt = alt.as_bytes()[0] as i8;
                    } else if alt_len > 1 {
                        if print_skip != 0 {
                            eprintln!(
                                "[W::get_snplist_from_vcf] skip No.{ordinal} SNP: alt_len > 1."
                            );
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
        return n;
    }
    let input = match read_hts_text_bytes(&fn_path, &fn_bytes) {
        Ok(bytes) => bytes,
        Err(_) => return 0,
    };
    let mut n = 0usize;
    let mut ordinal = 1usize;
    for line in input.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let fields: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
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
    for q in &mut p.qu {
        list_qu_reset(q);
    }
    p.qmat = [[0.0; 4]; 5];
    p.ngl = 0;
    map_ug_reset(&mut p.hug);
}
pub fn csp_plp_print(fp: &mut dyn Write, p: &csp_plp_t, prefix: &str) {
    let prefix: Vec<u8> = prefix
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "total read count = {}", format_c_ld_usize(p.tc));
    let _ = fp.write_all(&prefix);
    let _ = write!(fp, "base count (A/C/G/T/N):");
    for v in p.bc {
        let _ = write!(fp, " {}", format_c_ld_usize(v));
    }
    let _ = writeln!(fp);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "qual matrix 5x4:");
    for row in p.qmat {
        let _ = fp.write_all(&prefix);
        let _ = write!(fp, "\t");
        for v in row {
            let _ = write!(fp, " {}", format_c_f64(v, "%.2f"));
        }
        let _ = writeln!(fp);
    }
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "num of geno likelihood = {}", p.ngl);
    if p.ngl != 0 {
        let _ = fp.write_all(&prefix);
        let _ = write!(fp, "geno likelihood:");
        for i in 0..p.ngl.max(0) as usize {
            let _ = write!(fp, " {}", format_c_f64(p.gl[i], "%.2f"));
        }
        let _ = writeln!(fp);
    }
    if p.hug_is_init || !p.hug.is_empty() {
        let _ = fp.write_all(&prefix);
        let _ = writeln!(fp, "size of the map_ug = {}", p.hug.len());
        if !p.hug.is_empty() {
            let _ = fp.write_all(&prefix);
            for key in p.hug.iter() {
                let bytes: Vec<u8> = key
                    .chars()
                    .take_while(|&ch| ch != '\0')
                    .map(|ch| ch as u8)
                    .collect();
                let _ = fp.write_all(b" ");
                let _ = fp.write_all(&bytes);
            }
            let _ = writeln!(fp);
        }
    }
}
pub fn csp_plp_str_vcf(p: &csp_plp_t, s: &mut KString) -> i32 {
    if p.tc == 0 {
        s.s.push_str(".:.:.:.:.:.");
        return 0;
    }
    if p.ngl > p.gl.len() as i32 {
        return -1;
    }
    let mut m = 0;
    for i in 1..3 {
        if p.gl[i] > p.gl[m] {
            m = i;
        }
    }
    s.s.push_str(csp_plp_gt[m]);
    s.s.push_str(&format!(
        ":{}:{}:{}:",
        format_c_ld_usize(p.ad),
        format_c_ld_usize(p.dp),
        format_c_ld_usize(p.oth)
    ));
    let tmp = -10.0 / 10.0_f64.ln();
    for i in 0..p.ngl.max(0) as usize {
        if i != 0 {
            s.s.push(',');
        }
        s.s.push_str(&format_c_f64(p.gl[i] * tmp, "%.0f"));
    }
    s.s.push(':');
    for i in 0..5 {
        if i != 0 {
            s.s.push(',');
        }
        s.s.push_str(&format_c_ld_usize(p.bc[i]));
    }
    0
}
pub fn csp_plp_to_vcf(p: &csp_plp_t, s: &mut jfile_t) -> i32 {
    if p.tc == 0 {
        jf_puts(".:.:.:.:.:.", s);
        return 0;
    }
    if p.ngl > p.gl.len() as i32 {
        return -1;
    }
    let mut m = 0;
    for i in 1..3 {
        if p.gl[i] > p.gl[m] {
            m = i;
        }
    }
    jf_puts(csp_plp_gt[m], s);
    jf_printf(
        s,
        &format!(
            ":{}:{}:{}:",
            format_c_ld_usize(p.ad),
            format_c_ld_usize(p.dp),
            format_c_ld_usize(p.oth)
        ),
    );
    let tmp = -10.0 / 10.0_f64.ln();
    for i in 0..p.ngl.max(0) as usize {
        if i != 0 {
            jf_putc_(',' as i32, s);
        }
        jf_printf(s, &format_c_f64(p.gl[i] * tmp, "%.0f"));
    }
    jf_putc_(':' as i32, s);
    for i in 0..5 {
        if i != 0 {
            jf_putc_(',' as i32, s);
        }
        jf_printf(s, &format_c_ld_usize(p.bc[i]));
    }
    0
}
pub fn csp_mplp_init() -> csp_mplp_t {
    csp_mplp_t::default()
}
pub fn csp_mplp_destroy(p: csp_mplp_t) {
    drop(p)
}
pub fn csp_mplp_reset(p: &mut csp_mplp_t) {
    p.bc = [0; 5];
    p.tc = 0;
    p.ad = 0;
    p.dp = 0;
    p.oth = 0;
    p.nr_ad = 0;
    p.nr_dp = 0;
    p.nr_oth = 0;
    map_sg_reset_val(&mut p.hsg);
    p.touched_sg.clear();
    jmempool_reset_umi_unit(&mut p.pu);
    jmempool_reset_list_umiunit(&mut p.pl);
    jmempool_reset_str(&mut p.su);
    p.qvec = [0.0; 4];
}

fn csp_mplp_reset_touched(p: &mut csp_mplp_t) {
    p.bc = [0; 5];
    p.tc = 0;
    p.ad = 0;
    p.dp = 0;
    p.oth = 0;
    p.nr_ad = 0;
    p.nr_dp = 0;
    p.nr_oth = 0;
    for name in p.touched_sg.drain(..) {
        if let Some(plp) = p.hsg.get_mut(&name) {
            csp_plp_reset(plp);
        }
    }
    jmempool_reset_umi_unit(&mut p.pu);
    jmempool_reset_list_umiunit(&mut p.pl);
    jmempool_reset_str(&mut p.su);
    p.qvec = [0.0; 4];
}
pub fn csp_mplp_print(fp: &mut dyn Write, p: &csp_mplp_t, prefix: &str) {
    let prefix_s: String = prefix.chars().take_while(|&ch| ch != '\0').collect();
    let prefix: Vec<u8> = prefix_s.chars().map(|ch| ch as u8).collect();
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "ref_idx = {}, alt_idx = {}", p.ref_idx, p.alt_idx);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "inf_rid = {}, inf_aid = {}", p.inf_rid, p.inf_aid);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "total base count = {}", format_c_ld_usize(p.tc));
    let _ = fp.write_all(&prefix);
    let _ = write!(fp, "base count (A/C/G/T/N):");
    for v in p.bc {
        let _ = write!(fp, " {}", format_c_ld_usize(v));
    }
    let _ = writeln!(fp);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "num of sample group = {}", p.nsg);
    for (i, name) in p.hsg_iter.iter().take(p.nsg.max(0) as usize).enumerate() {
        let name_prefix: Vec<u8> = name
            .chars()
            .take_while(|&ch| ch != '\0')
            .map(|ch| ch as u8)
            .collect();
        let _ = fp.write_all(&prefix);
        let _ = write!(fp, "SG-{i} = ");
        let _ = fp.write_all(&name_prefix);
        let _ = writeln!(fp, ":");
        if let Some(plp) = p.hsg.get(name) {
            let child_prefix = format!("{prefix_s}\t");
            csp_plp_print(fp, plp, &child_prefix);
        }
    }
}
pub fn csp_mplp_print_(fp: &mut dyn Write, p: &csp_mplp_t, prefix: &str) {
    let prefix: Vec<u8> = prefix
        .chars()
        .take_while(|&ch| ch != '\0')
        .map(|ch| ch as u8)
        .collect();
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "ref_idx = {}, alt_idx = {}", p.ref_idx, p.alt_idx);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "inf_rid = {}, inf_aid = {}", p.inf_rid, p.inf_aid);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "total base count = {}", format_c_ld_usize(p.tc));
    let _ = fp.write_all(&prefix);
    let _ = write!(fp, "base count (A/C/G/T/N):");
    for v in p.bc {
        let _ = write!(fp, " {}", format_c_ld_usize(v));
    }
    let _ = writeln!(fp);
    let _ = fp.write_all(&prefix);
    let _ = writeln!(fp, "num of sample group = {}", p.nsg);
}
pub fn csp_mplp_set_sg(p: &mut csp_mplp_t, s: &[String], n: i32) -> i32 {
    if n <= 0 || s.len() < n as usize {
        return -1;
    }
    for name in s.iter().take(n as usize) {
        let key: String = name.chars().take_while(|&ch| ch != '\0').collect();
        if p.hsg.contains_key(&key) {
            return -2;
        }
        p.hsg.insert(key, csp_plp_t::default());
    }
    p.hsg_iter = s
        .iter()
        .take(n as usize)
        .map(|name| name.chars().take_while(|&ch| ch != '\0').collect())
        .collect();
    p.hsg_index.clear();
    for (i, name) in p.hsg_iter.iter().enumerate() {
        p.hsg_index.insert(name.clone(), i + 1);
    }
    p.nsg = n;
    0
}
pub fn csp_mplp_str_vcf(p: &csp_mplp_t, s: &mut KString) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(p) else {
        return -1;
    };
    for name in p.hsg_iter.iter().take(nsg) {
        s.s.push('\t');
        let Some(plp) = p.hsg.get(name) else {
            return -1;
        };
        if csp_plp_str_vcf(plp, s) < 0 {
            return -1;
        }
    }
    0
}
pub fn csp_mplp_to_vcf(p: &csp_mplp_t, s: &mut jfile_t) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(p) else {
        return -1;
    };
    for name in p.hsg_iter.iter().take(nsg) {
        jf_putc_('\t' as i32, s);
        let Some(plp) = p.hsg.get(name) else {
            return -1;
        };
        if csp_plp_to_vcf(plp, s) < 0 {
            return -1;
        }
    }
    0
}
pub fn csp_mplp_str_mtx(
    mplp: &csp_mplp_t,
    ks_ad: &mut KString,
    ks_dp: &mut KString,
    ks_oth: &mut KString,
    idx: usize,
) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(mplp) else {
        return -1;
    };
    for (i0, name) in mplp.hsg_iter.iter().take(nsg).enumerate() {
        let i = i0 + 1;
        let Some(plp) = mplp.hsg.get(name) else {
            return -1;
        };
        if plp.ad != 0 {
            ks_ad.s.push_str(&format!(
                "{}\t{i}\t{}\n",
                format_c_ld_usize(idx),
                format_c_ld_usize(plp.ad)
            ));
        }
        if plp.dp != 0 {
            ks_dp.s.push_str(&format!(
                "{}\t{i}\t{}\n",
                format_c_ld_usize(idx),
                format_c_ld_usize(plp.dp)
            ));
        }
        if plp.oth != 0 {
            ks_oth.s.push_str(&format!(
                "{}\t{i}\t{}\n",
                format_c_ld_usize(idx),
                format_c_ld_usize(plp.oth)
            ));
        }
    }
    0
}
pub fn csp_mplp_str_mtx_tmp(
    mplp: &csp_mplp_t,
    ks_ad: &mut KString,
    ks_dp: &mut KString,
    ks_oth: &mut KString,
) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(mplp) else {
        return -1;
    };
    for (i0, name) in mplp.hsg_iter.iter().take(nsg).enumerate() {
        let i = i0 + 1;
        let Some(plp) = mplp.hsg.get(name) else {
            return -1;
        };
        if plp.ad != 0 {
            ks_ad
                .s
                .push_str(&format!("{i}\t{}\n", format_c_ld_usize(plp.ad)));
        }
        if plp.dp != 0 {
            ks_dp
                .s
                .push_str(&format!("{i}\t{}\n", format_c_ld_usize(plp.dp)));
        }
        if plp.oth != 0 {
            ks_oth
                .s
                .push_str(&format!("{i}\t{}\n", format_c_ld_usize(plp.oth)));
        }
    }
    ks_ad.s.push('\n');
    ks_dp.s.push('\n');
    ks_oth.s.push('\n');
    0
}
pub fn csp_mplp_to_mtx(
    mplp: &csp_mplp_t,
    fs_ad: &mut jfile_t,
    fs_dp: &mut jfile_t,
    fs_oth: &mut jfile_t,
    idx: usize,
) -> i32 {
    let Some(nsg) = csp_mplp_nsg_count(mplp) else {
        return -1;
    };
    for (i0, name) in mplp.hsg_iter.iter().take(nsg).enumerate() {
        let i = i0 + 1;
        let Some(plp) = mplp.hsg.get(name) else {
            return -1;
        };
        if plp.ad != 0 {
            if fs_ad.is_tmp {
                jf_printf(fs_ad, &format!("{i}\t{}\n", format_c_ld_usize(plp.ad)));
            } else {
                jf_printf(
                    fs_ad,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.ad)
                    ),
                );
            }
        }
        if plp.dp != 0 {
            if fs_dp.is_tmp {
                jf_printf(fs_dp, &format!("{i}\t{}\n", format_c_ld_usize(plp.dp)));
            } else {
                jf_printf(
                    fs_dp,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.dp)
                    ),
                );
            }
        }
        if plp.oth != 0 {
            if fs_oth.is_tmp {
                jf_printf(fs_oth, &format!("{i}\t{}\n", format_c_ld_usize(plp.oth)));
            } else {
                jf_printf(
                    fs_oth,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.oth)
                    ),
                );
            }
        }
    }
    if fs_ad.is_tmp {
        jf_putc('\n' as i32, fs_ad);
    }
    if fs_dp.is_tmp {
        jf_putc('\n' as i32, fs_dp);
    }
    if fs_oth.is_tmp {
        jf_putc('\n' as i32, fs_oth);
    }
    0
}

fn csp_mplp_to_mtx_touched(
    mplp: &csp_mplp_t,
    fs_ad: &mut jfile_t,
    fs_dp: &mut jfile_t,
    fs_oth: &mut jfile_t,
    idx: usize,
) -> i32 {
    for name in &mplp.touched_sg {
        let Some(&i) = mplp.hsg_index.get(name) else {
            return -1;
        };
        let Some(plp) = mplp.hsg.get(name) else {
            return -1;
        };
        if plp.ad != 0 {
            if fs_ad.is_tmp {
                jf_printf(fs_ad, &format!("{i}\t{}\n", format_c_ld_usize(plp.ad)));
            } else {
                jf_printf(
                    fs_ad,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.ad)
                    ),
                );
            }
        }
        if plp.dp != 0 {
            if fs_dp.is_tmp {
                jf_printf(fs_dp, &format!("{i}\t{}\n", format_c_ld_usize(plp.dp)));
            } else {
                jf_printf(
                    fs_dp,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.dp)
                    ),
                );
            }
        }
        if plp.oth != 0 {
            if fs_oth.is_tmp {
                jf_printf(fs_oth, &format!("{i}\t{}\n", format_c_ld_usize(plp.oth)));
            } else {
                jf_printf(
                    fs_oth,
                    &format!(
                        "{}\t{i}\t{}\n",
                        format_c_ld_usize(idx),
                        format_c_ld_usize(plp.oth)
                    ),
                );
            }
        }
    }
    if fs_ad.is_tmp {
        jf_putc('\n' as i32, fs_ad);
    }
    if fs_dp.is_tmp {
        jf_putc('\n' as i32, fs_dp);
    }
    if fs_oth.is_tmp {
        jf_putc('\n' as i32, fs_oth);
    }
    0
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
pub fn csp_get_mtx_value_func(i: mtx_iter_t) -> mtx_value_func_t {
    mtx_value_funcs[i as usize]
}
pub fn mtx_tag_fs_init() -> mtx_tag_fs {
    mtx_tag_fs::default()
}
pub fn mtx_tag_fs_destroy(p: mtx_tag_fs) {
    drop(p)
}
pub fn fetch_read(pos: hts_pos_t, p: &mut csp_pileup_t, gs: &global_settings) -> i32 {
    let Some(b) = p.b.as_ref() else {
        return -1;
    };
    if use_umi(gs) {
        p.umi = None;
        let tag = c_aux_tag2(gs.umi_tag.as_ref().unwrap());
        p.umi = get_bam_aux_str(b, tag);
        if p.umi.is_none() {
            return 1;
        }
    }
    if use_barcodes(gs) {
        p.cb = None;
        let tag = c_aux_tag2(gs.cell_tag.as_ref().unwrap());
        p.cb = get_bam_aux_str(b, tag);
        if p.cb.is_none() {
            return 1;
        }
    }
    if b.tid < 0 || (b.flag & BAM_FUNMAP) != 0 {
        return 2;
    }
    if b.mapq < gs.min_mapq {
        return 2;
    }
    if gs.rflag_filter != 0 && (gs.rflag_filter & b.flag) != 0 {
        return 2;
    }
    if gs.rflag_require != 0 && (gs.rflag_require & b.flag) == 0 {
        return 2;
    }
    if gs.no_orphan && (b.flag & BAM_FPAIRED) != 0 && (b.flag & BAM_FPROPER_PAIR) == 0 {
        return 2;
    }
    if b.pos > pos {
        return -1;
    }

    p.qpos = 0;
    p.is_refskip = false;
    p.is_del = false;
    let mut x = b.pos;
    let mut y = 0_i32;
    let mut px = x;
    let mut py = y;
    let mut laln = 0_u32;
    let mut found = false;
    let mut found_op = -1;
    let mut found_idx = 0usize;
    for (k, &(op, l)) in b.cigar.iter().enumerate() {
        px = x;
        py = y;
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            x += l as hts_pos_t;
            y += l;
            laln += l.max(0) as u32;
        } else if op == BAM_CDEL || op == BAM_CREF_SKIP {
            x += l as hts_pos_t;
        } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
            y += l;
        }
        if x > pos {
            found = true;
            found_op = op;
            found_idx = k;
            break;
        }
    }
    if !found {
        return -1;
    }
    if found_op == BAM_CMATCH || found_op == BAM_CEQUAL || found_op == BAM_CDIFF {
        p.qpos = py + (pos - px) as i32;
        if p.qpos >= 0 && (p.qpos as usize) < b.seq.len() {
            p.base = b.seq[p.qpos as usize];
            p.qual = b.qual.get(p.qpos as usize).copied().unwrap_or(0);
        } else {
            return -1;
        }
    } else if found_op == BAM_CDEL || found_op == BAM_CREF_SKIP {
        p.is_del = true;
        p.qpos = py;
        p.is_refskip = found_op == BAM_CREF_SKIP;
    }
    if p.is_del {
        return 2;
    }
    if p.is_refskip {
        return 2;
    }

    for &(op, l) in b.cigar.iter().skip(found_idx + 1) {
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            laln += l.max(0) as u32;
        }
    }
    if laln < gs.min_len as u32 {
        return 2;
    }
    p.laln = laln;
    0
}
pub fn fetch_snp(
    snp: &snp_t,
    fs: &mut [csp_bam_fs],
    fp: &mut [HtsFile],
    nfs: i32,
    pileup: &mut csp_pileup_t,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
) -> i32 {
    mplp.ref_idx = csp_mplp_base2int(snp.ref_);
    mplp.alt_idx = csp_mplp_base2int(snp.alt);
    let nfs_count = nfs.max(0) as usize;
    let mut paths = Vec::new();
    for bam_fs in fs.iter().take(nfs_count) {
        if let Some(path) = bam_fs.fp.as_ref().and_then(|f| f.path.clone()) {
            paths.push(path);
        }
    }
    if paths.is_empty() {
        for hts in fp.iter().take(nfs_count) {
            if let Some(path) = hts.path.clone() {
                paths.push(path);
            }
        }
    }
    if paths.is_empty() {
        paths.extend(gs.in_fns.iter().take(nfs_count).cloned());
    }
    if paths.len() < nfs_count {
        return -1;
    }

    let Some(chrom) = snp.chr.as_deref() else {
        return -1;
    };
    let chrom: String = chrom.chars().take_while(|&ch| ch != '\0').collect();
    if snp.pos < 0 {
        return 1;
    }
    let chrom_bytes: Vec<u8> = chrom.chars().map(|ch| ch as u8).collect();
    let chrom_alias_bytes: Vec<u8> = if c_strncmp(&chrom, "chr", 3) == 0 {
        chrom[3..].chars().map(|ch| ch as u8).collect()
    } else {
        let mut bytes = b"chr".to_vec();
        bytes.extend(chrom.chars().map(|ch| ch as u8));
        bytes
    };
    macro_rules! query_chrom_for {
        ($refs:expr) => {{
            let refs = $refs;
            if refs.get(chrom_bytes.as_slice()).is_some() {
                Some(chrom.clone())
            } else if refs.get(chrom_alias_bytes.as_slice()).is_some() {
                Some(if c_strncmp(&chrom, "chr", 3) == 0 {
                    chrom[3..].to_string()
                } else {
                    format!("chr{chrom}")
                })
            } else {
                None
            }
        }};
    }
    let mut sid = 0i32;
    for path in paths.iter().take(nfs_count) {
        let path = truncate_nul_path(path);
        let max_depth = if gs.max_depth < 0 {
            usize::MAX
        } else {
            gs.max_depth as usize
        };
        let Ok(reference_names) = alignment_reference_names(&path, gs) else {
            return -2;
        };
        let hdr = BamHeader { reference_names };
        let mut hdr_lookup = KString::default();
        if csp_sam_hdr_name2id(&hdr, &chrom, &mut hdr_lookup) < 0 {
            return 1;
        }
        let mut npush1 = 0usize;
        let alignment_format = detect_alignment_format(&path);
        if alignment_format == AlignmentFormat::Bam {
            let Ok(file) = File::open(&path) else {
                return -2;
            };
            let mut reader = noodles::bam::io::Reader::new(file);
            let Ok(header) = reader.read_header() else {
                return -2;
            };
            let refs = header.reference_sequences();
            let bai_bam = append_path_suffix(&path, b".bai");
            let bai_plain = path.with_extension("bai");
            let index = noodles::bam::bai::fs::read(&bai_bam)
                .or_else(|_| noodles::bam::bai::fs::read(&bai_plain));
            if let Ok(index) = index {
                let Ok(pos1) = usize::try_from(snp.pos + 1)
                    .ok()
                    .and_then(|p| noodles::core::Position::try_from(p).ok())
                    .ok_or(())
                else {
                    return 1;
                };
                let query_chrom = query_chrom_for!(refs);
                let Some(query_chrom) = query_chrom else {
                    return 1;
                };
                let region = noodles::core::Region::new(query_chrom, pos1..=pos1);
                let Ok(query) = reader.query(&header, &index, &region) else {
                    return -2;
                };
                for result in query.records() {
                    let Ok(record) = result else {
                        return -2;
                    };
                    let Some(tid_result) = record.reference_sequence_id() else {
                        continue;
                    };
                    let Ok(tid) = tid_result else {
                        return -2;
                    };
                    let Some((name, _)) = refs.get_index(tid) else {
                        continue;
                    };
                    if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                        continue;
                    }
                    let Some(start_result) = record.alignment_start() else {
                        continue;
                    };
                    let Ok(start) = start_result else {
                        return -2;
                    };
                    let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                    let mut ref_end = pos;
                    let mut cigar = Vec::new();
                    for result in record.cigar().iter() {
                        let Ok(op) = result else {
                            return -2;
                        };
                        let op_code = match op.kind() {
                            noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                            noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                            noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                            noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                            noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                                BAM_CSOFT_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                                BAM_CHARD_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                                BAM_CEQUAL
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                                BAM_CDIFF
                            }
                        };
                        let len = op.len() as i32;
                        if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                            ref_end += len as hts_pos_t;
                        }
                        cigar.push((op_code, len));
                    }
                    if snp.pos < pos || snp.pos >= ref_end {
                        continue;
                    }
                    let mut aux = HashMap::new();
                    for result in record.data().iter() {
                        let Ok((tag, value)) = result else {
                            return -2;
                        };
                        let tag: [u8; 2] = tag.into();
                        let value = match value {
                            noodles::sam::alignment::record::data::field::Value::String(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            noodles::sam::alignment::record::data::field::Value::Hex(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            _ => continue,
                        };
                        aux.insert(tag, value);
                    }
                    let seq = record
                        .sequence()
                        .iter()
                        .map(|b| seq_nt16_table[b as usize])
                        .collect();
                    let qual = record.quality_scores().iter().map(|q| q as i8).collect();
                    pileup.b = Some(BamRecord {
                        tid: tid as i32,
                        flag: record.flags().bits() as i32,
                        mapq: record
                            .mapping_quality()
                            .map(|q| q.get() as i32)
                            .unwrap_or(255),
                        pos,
                        cigar,
                        seq,
                        qual,
                        aux,
                    });
                    if let Some(b) = pileup.b.as_mut() {
                        b.tid = tid as i32;
                    }
                    if npush1 >= max_depth {
                        break;
                    }

                    let r = fetch_read(snp.pos, pileup, gs);
                    if r < 0 {
                        return r;
                    }
                    if r == 0 {
                        let push_sid = if use_barcodes(gs) {
                            -1
                        } else if use_sid(gs) {
                            sid
                        } else {
                            return -1;
                        };
                        let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                        if pr < 0 {
                            return pr;
                        } else if pr == 0 {
                            npush1 += 1;
                        }
                    }
                }
                sid += 1;
                continue;
            }
            let csi_bam = append_path_suffix(&path, b".csi");
            let csi_plain = path.with_extension("csi");
            let index =
                noodles::csi::fs::read(&csi_bam).or_else(|_| noodles::csi::fs::read(&csi_plain));
            if let Ok(index) = index {
                let Ok(pos1) = usize::try_from(snp.pos + 1)
                    .ok()
                    .and_then(|p| noodles::core::Position::try_from(p).ok())
                    .ok_or(())
                else {
                    return 1;
                };
                let query_chrom = query_chrom_for!(refs);
                let Some(query_chrom) = query_chrom else {
                    return 1;
                };
                let region = noodles::core::Region::new(query_chrom, pos1..=pos1);
                let Ok(query) = reader.query(&header, &index, &region) else {
                    return -2;
                };
                for result in query.records() {
                    let Ok(record) = result else {
                        return -2;
                    };
                    let Some(tid_result) = record.reference_sequence_id() else {
                        continue;
                    };
                    let Ok(tid) = tid_result else {
                        return -2;
                    };
                    let Some((name, _)) = refs.get_index(tid) else {
                        continue;
                    };
                    if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                        continue;
                    }
                    let Some(start_result) = record.alignment_start() else {
                        continue;
                    };
                    let Ok(start) = start_result else {
                        return -2;
                    };
                    let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                    let mut ref_end = pos;
                    let mut cigar = Vec::new();
                    for result in record.cigar().iter() {
                        let Ok(op) = result else {
                            return -2;
                        };
                        let op_code = match op.kind() {
                            noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                            noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                            noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                            noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                            noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                                BAM_CSOFT_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                                BAM_CHARD_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                                BAM_CEQUAL
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                                BAM_CDIFF
                            }
                        };
                        let len = op.len() as i32;
                        if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                            ref_end += len as hts_pos_t;
                        }
                        cigar.push((op_code, len));
                    }
                    if snp.pos < pos || snp.pos >= ref_end {
                        continue;
                    }
                    let mut aux = HashMap::new();
                    for result in record.data().iter() {
                        let Ok((tag, value)) = result else {
                            return -2;
                        };
                        let tag: [u8; 2] = tag.into();
                        let value = match value {
                            noodles::sam::alignment::record::data::field::Value::String(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            noodles::sam::alignment::record::data::field::Value::Hex(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            _ => continue,
                        };
                        aux.insert(tag, value);
                    }
                    let seq = record
                        .sequence()
                        .iter()
                        .map(|b| seq_nt16_table[b as usize])
                        .collect();
                    let qual = record.quality_scores().iter().map(|q| q as i8).collect();
                    pileup.b = Some(BamRecord {
                        tid: tid as i32,
                        flag: record.flags().bits() as i32,
                        mapq: record
                            .mapping_quality()
                            .map(|q| q.get() as i32)
                            .unwrap_or(255),
                        pos,
                        cigar,
                        seq,
                        qual,
                        aux,
                    });
                    if let Some(b) = pileup.b.as_mut() {
                        b.tid = tid as i32;
                    }
                    if npush1 >= max_depth {
                        break;
                    }

                    let r = fetch_read(snp.pos, pileup, gs);
                    if r < 0 {
                        return r;
                    }
                    if r == 0 {
                        let push_sid = if use_barcodes(gs) {
                            -1
                        } else if use_sid(gs) {
                            sid
                        } else {
                            return -1;
                        };
                        let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                        if pr < 0 {
                            return pr;
                        } else if pr == 0 {
                            npush1 += 1;
                        }
                    }
                }
                sid += 1;
                continue;
            }
            for result in reader.record_bufs(&header) {
                let Ok(record) = result else {
                    return -2;
                };
                let Some(tid) = record.reference_sequence_id() else {
                    continue;
                };
                let Some((name, _)) = refs.get_index(tid) else {
                    continue;
                };
                if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                    continue;
                }
                let Some(start) = record.alignment_start() else {
                    continue;
                };
                let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                let mut ref_end = pos;
                let mut cigar = Vec::new();
                for op in record.cigar().as_ref() {
                    let op_code = match op.kind() {
                        noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                        noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                        noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                        noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                        noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                            BAM_CSOFT_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                            BAM_CHARD_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                            BAM_CEQUAL
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                            BAM_CDIFF
                        }
                    };
                    let len = op.len() as i32;
                    if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                        ref_end += len as hts_pos_t;
                    }
                    cigar.push((op_code, len));
                }
                if snp.pos < pos || snp.pos >= ref_end {
                    continue;
                }
                let mut aux = HashMap::new();
                for (tag, value) in record.data().iter() {
                    let tag: [u8; 2] = tag.into();
                    let value = match value {
                        noodles::sam::alignment::record_buf::data::field::Value::String(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        noodles::sam::alignment::record_buf::data::field::Value::Hex(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        _ => continue,
                    };
                    aux.insert(tag, value);
                }
                let seq = record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(|b| seq_nt16_table[*b as usize])
                    .collect();
                let qual = record
                    .quality_scores()
                    .as_ref()
                    .iter()
                    .map(|q| *q as i8)
                    .collect();
                pileup.b = Some(BamRecord {
                    tid: tid as i32,
                    flag: record.flags().bits() as i32,
                    mapq: record
                        .mapping_quality()
                        .map(|q| q.get() as i32)
                        .unwrap_or(255),
                    pos,
                    cigar,
                    seq,
                    qual,
                    aux,
                });
                if let Some(b) = pileup.b.as_mut() {
                    b.tid = tid as i32;
                }
                if npush1 >= max_depth {
                    break;
                }

                let r = fetch_read(snp.pos, pileup, gs);
                if r < 0 {
                    return r;
                }
                if r == 0 {
                    let push_sid = if use_barcodes(gs) {
                        -1
                    } else if use_sid(gs) {
                        sid
                    } else {
                        return -1;
                    };
                    let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                    if pr < 0 {
                        return pr;
                    } else if pr == 0 {
                        npush1 += 1;
                    }
                }
            }
        } else if alignment_format == AlignmentFormat::Cram {
            let mut builder = noodles::cram::io::reader::Builder::default();
            if let Some(refseq) = gs.refseq_file.as_ref() {
                let refseq = truncate_nul_path(refseq);
                let Ok(indexed_reader) =
                    noodles::fasta::io::indexed_reader::Builder::default().build_from_path(&refseq)
                else {
                    return -2;
                };
                let repository = noodles::fasta::Repository::new(
                    noodles::fasta::repository::adapters::IndexedReader::new(indexed_reader),
                );
                builder = builder.set_reference_sequence_repository(repository);
            }
            let Ok(mut reader) = builder.build_from_path(&path) else {
                return -2;
            };
            let Ok(header) = reader.read_header() else {
                return -2;
            };
            let refs = header.reference_sequences();
            let crai = append_path_suffix(&path, b".crai");
            let crai_plain = path.with_extension("crai");
            let index = noodles::cram::crai::fs::read(&crai)
                .or_else(|_| noodles::cram::crai::fs::read(&crai_plain));
            if let Ok(index) = index {
                let Ok(pos1) = usize::try_from(snp.pos + 1)
                    .ok()
                    .and_then(|p| noodles::core::Position::try_from(p).ok())
                    .ok_or(())
                else {
                    return 1;
                };
                let query_chrom = query_chrom_for!(refs);
                let Some(query_chrom) = query_chrom else {
                    return 1;
                };
                let region = noodles::core::Region::new(query_chrom, pos1..=pos1);
                let Ok(query) = reader.query(&header, &index, &region) else {
                    return -2;
                };
                for result in query {
                    let Ok(record) = result else {
                        return -2;
                    };
                    let Some(tid) = record.reference_sequence_id() else {
                        continue;
                    };
                    let Some((name, _)) = refs.get_index(tid) else {
                        continue;
                    };
                    if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                        continue;
                    }
                    let Some(start) = record.alignment_start() else {
                        continue;
                    };
                    let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                    let mut ref_end = pos;
                    let mut cigar = Vec::new();
                    for op in record.cigar().as_ref() {
                        let op_code = match op.kind() {
                            noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                            noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                            noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                            noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                            noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                                BAM_CSOFT_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                                BAM_CHARD_CLIP
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                                BAM_CEQUAL
                            }
                            noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                                BAM_CDIFF
                            }
                        };
                        let len = op.len() as i32;
                        if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                            ref_end += len as hts_pos_t;
                        }
                        cigar.push((op_code, len));
                    }
                    if snp.pos < pos || snp.pos >= ref_end {
                        continue;
                    }
                    let mut aux = HashMap::new();
                    for (tag, value) in record.data().iter() {
                        let tag: [u8; 2] = tag.into();
                        let value = match value {
                            noodles::sam::alignment::record_buf::data::field::Value::String(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            noodles::sam::alignment::record_buf::data::field::Value::Hex(s) => {
                                s.iter().map(|&b| b as char).collect()
                            }
                            _ => continue,
                        };
                        aux.insert(tag, value);
                    }
                    let seq = record
                        .sequence()
                        .as_ref()
                        .iter()
                        .map(|b| seq_nt16_table[*b as usize])
                        .collect();
                    let qual = record
                        .quality_scores()
                        .as_ref()
                        .iter()
                        .map(|q| *q as i8)
                        .collect();
                    pileup.b = Some(BamRecord {
                        tid: tid as i32,
                        flag: record.flags().bits() as i32,
                        mapq: record
                            .mapping_quality()
                            .map(|q| q.get() as i32)
                            .unwrap_or(255),
                        pos,
                        cigar,
                        seq,
                        qual,
                        aux,
                    });
                    if let Some(b) = pileup.b.as_mut() {
                        b.tid = tid as i32;
                    }
                    if npush1 >= max_depth {
                        break;
                    }

                    let r = fetch_read(snp.pos, pileup, gs);
                    if r < 0 {
                        return r;
                    }
                    if r == 0 {
                        let push_sid = if use_barcodes(gs) {
                            -1
                        } else if use_sid(gs) {
                            sid
                        } else {
                            return -1;
                        };
                        let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                        if pr < 0 {
                            return pr;
                        } else if pr == 0 {
                            npush1 += 1;
                        }
                    }
                }
                sid += 1;
                continue;
            }
            for result in reader.records(&header) {
                let Ok(record) = result else {
                    return -2;
                };
                let Some(tid) = record.reference_sequence_id() else {
                    continue;
                };
                let Some((name, _)) = refs.get_index(tid) else {
                    continue;
                };
                if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                    continue;
                }
                let Some(start) = record.alignment_start() else {
                    continue;
                };
                let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                let mut ref_end = pos;
                let mut cigar = Vec::new();
                for op in record.cigar().as_ref() {
                    let op_code = match op.kind() {
                        noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                        noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                        noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                        noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                        noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                            BAM_CSOFT_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                            BAM_CHARD_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                            BAM_CEQUAL
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                            BAM_CDIFF
                        }
                    };
                    let len = op.len() as i32;
                    if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                        ref_end += len as hts_pos_t;
                    }
                    cigar.push((op_code, len));
                }
                if snp.pos < pos || snp.pos >= ref_end {
                    continue;
                }
                let mut aux = HashMap::new();
                for (tag, value) in record.data().iter() {
                    let tag: [u8; 2] = tag.into();
                    let value = match value {
                        noodles::sam::alignment::record_buf::data::field::Value::String(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        noodles::sam::alignment::record_buf::data::field::Value::Hex(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        _ => continue,
                    };
                    aux.insert(tag, value);
                }
                let seq = record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(|b| seq_nt16_table[*b as usize])
                    .collect();
                let qual = record
                    .quality_scores()
                    .as_ref()
                    .iter()
                    .map(|q| *q as i8)
                    .collect();
                pileup.b = Some(BamRecord {
                    tid: tid as i32,
                    flag: record.flags().bits() as i32,
                    mapq: record
                        .mapping_quality()
                        .map(|q| q.get() as i32)
                        .unwrap_or(255),
                    pos,
                    cigar,
                    seq,
                    qual,
                    aux,
                });
                if let Some(b) = pileup.b.as_mut() {
                    b.tid = tid as i32;
                }
                if npush1 >= max_depth {
                    break;
                }

                let r = fetch_read(snp.pos, pileup, gs);
                if r < 0 {
                    return r;
                }
                if r == 0 {
                    let push_sid = if use_barcodes(gs) {
                        -1
                    } else if use_sid(gs) {
                        sid
                    } else {
                        return -1;
                    };
                    let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                    if pr < 0 {
                        return pr;
                    } else if pr == 0 {
                        npush1 += 1;
                    }
                }
            }
        } else {
            let path_bytes = path_bytes(&path);
            let Ok(bytes) = read_hts_text_bytes(&path, &path_bytes) else {
                return -2;
            };
            let mut reader = noodles::sam::io::Reader::new(BufReader::new(Cursor::new(bytes)));
            let Ok(header) = reader.read_header() else {
                return -2;
            };
            let refs = header.reference_sequences();
            for result in reader.record_bufs(&header) {
                let Ok(record) = result else {
                    return -2;
                };
                let Some(tid) = record.reference_sequence_id() else {
                    continue;
                };
                let Some((name, _)) = refs.get_index(tid) else {
                    continue;
                };
                if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                    continue;
                }
                let Some(start) = record.alignment_start() else {
                    continue;
                };
                let pos = usize::from(start).saturating_sub(1) as hts_pos_t;
                let mut ref_end = pos;
                let mut cigar = Vec::new();
                for op in record.cigar().as_ref() {
                    let op_code = match op.kind() {
                        noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
                        noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
                        noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
                        noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
                        noodles::sam::alignment::record::cigar::op::Kind::SoftClip => {
                            BAM_CSOFT_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::HardClip => {
                            BAM_CHARD_CLIP
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => {
                            BAM_CEQUAL
                        }
                        noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => {
                            BAM_CDIFF
                        }
                    };
                    let len = op.len() as i32;
                    if matches!(op_code, 0 | 2 | 3 | 7 | 8) {
                        ref_end += len as hts_pos_t;
                    }
                    cigar.push((op_code, len));
                }
                if snp.pos < pos || snp.pos >= ref_end {
                    continue;
                }
                let mut aux = HashMap::new();
                for (tag, value) in record.data().iter() {
                    let tag: [u8; 2] = tag.into();
                    let value = match value {
                        noodles::sam::alignment::record_buf::data::field::Value::String(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        noodles::sam::alignment::record_buf::data::field::Value::Hex(s) => {
                            s.iter().map(|&b| b as char).collect()
                        }
                        _ => continue,
                    };
                    aux.insert(tag, value);
                }
                let seq = record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(|b| seq_nt16_table[*b as usize])
                    .collect();
                let qual = record
                    .quality_scores()
                    .as_ref()
                    .iter()
                    .map(|q| *q as i8)
                    .collect();
                pileup.b = Some(BamRecord {
                    tid: tid as i32,
                    flag: record.flags().bits() as i32,
                    mapq: record
                        .mapping_quality()
                        .map(|q| q.get() as i32)
                        .unwrap_or(255),
                    pos,
                    cigar,
                    seq,
                    qual,
                    aux,
                });
                if let Some(b) = pileup.b.as_mut() {
                    b.tid = tid as i32;
                }
                if npush1 >= max_depth {
                    break;
                }

                let r = fetch_read(snp.pos, pileup, gs);
                if r < 0 {
                    return r;
                }
                if r == 0 {
                    let push_sid = if use_barcodes(gs) {
                        -1
                    } else if use_sid(gs) {
                        sid
                    } else {
                        return -1;
                    };
                    let pr = csp_mplp_push(pileup, mplp, push_sid, gs);
                    if pr < 0 {
                        return pr;
                    } else if pr == 0 {
                        npush1 += 1;
                    }
                }
            }
        }
        sid += 1;
    }
    mplp.chrom = snp.chr.clone();
    mplp.pos = snp.pos;
    let ret = csp_mplp_stat(mplp, gs);
    let mut debug_sink = std::io::sink();
    csp_mplp_print_(&mut debug_sink, mplp, "");
    if ret > 0 {
        1
    } else {
        ret
    }
}

fn build_bam_fetch_cache(
    path: &PathBuf,
    gs: &global_settings,
) -> Result<Option<BamFetchCache>, ()> {
    let path = truncate_nul_path(path);
    if detect_alignment_format(&path) != AlignmentFormat::Bam {
        return Ok(None);
    }
    let file = File::open(&path).map_err(|_| ())?;
    let mut reader = noodles::bam::io::Reader::new(file);
    let header = reader.read_header().map_err(|_| ())?;
    let bai_bam = append_path_suffix(&path, b".bai");
    let bai_plain = path.with_extension("bai");
    let index = noodles::bam::bai::fs::read(&bai_bam)
        .or_else(|_| noodles::bam::bai::fs::read(&bai_plain))
        .map_err(|_| ())?;
    let reference_names = alignment_reference_names(&path, gs)?;
    Ok(Some(BamFetchCache {
        path,
        reader,
        header,
        index,
        reference_names,
        window_chrom: None,
        window_start: 0,
        window_end: -1,
        window_records: Vec::new(),
    }))
}

fn get_noodles_bam_aux_pair(
    record: &noodles::bam::Record,
    umi_tag: Option<[u8; 2]>,
    cell_tag: Option<[u8; 2]>,
) -> Result<(Option<String>, Option<String>), ()> {
    let mut umi = None;
    let mut cb = None;
    for result in record.data().iter() {
        let Ok((record_tag, value)) = result else {
            return Err(());
        };
        let record_tag: [u8; 2] = record_tag.into();
        if Some(record_tag) != umi_tag && Some(record_tag) != cell_tag {
            continue;
        }
        let value = match value {
            noodles::sam::alignment::record::data::field::Value::String(s) => {
                Some(s.iter().map(|&b| b as char).collect())
            }
            noodles::sam::alignment::record::data::field::Value::Hex(s) => {
                Some(s.iter().map(|&b| b as char).collect())
            }
            _ => None,
        };
        if Some(record_tag) == umi_tag {
            umi = value;
        } else if Some(record_tag) == cell_tag {
            cb = value;
        }
        if (umi_tag.is_none() || umi.is_some()) && (cell_tag.is_none() || cb.is_some()) {
            break;
        }
    }
    Ok((umi, cb))
}

fn noodles_bam_ref_span(
    record: &noodles::bam::Record,
) -> Result<Option<(hts_pos_t, hts_pos_t)>, ()> {
    let Some(start_result) = record.alignment_start() else {
        return Ok(None);
    };
    let Ok(start) = start_result else {
        return Err(());
    };
    let start = usize::from(start).saturating_sub(1) as hts_pos_t;
    let mut len: hts_pos_t = 0;
    for result in record.cigar().iter() {
        let Ok(op) = result else {
            return Err(());
        };
        let consumes_ref = matches!(
            op.kind(),
            noodles::sam::alignment::record::cigar::op::Kind::Match
                | noodles::sam::alignment::record::cigar::op::Kind::Deletion
                | noodles::sam::alignment::record::cigar::op::Kind::Skip
                | noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch
                | noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch
        );
        if consumes_ref {
            len += op.len() as hts_pos_t;
        }
    }
    Ok(Some((start, start + len)))
}

fn fetch_noodles_bam_read(
    record: &noodles::bam::Record,
    pos: hts_pos_t,
    gs: &global_settings,
    umi_tag: Option<[u8; 2]>,
    cell_tag: Option<[u8; 2]>,
) -> Result<Option<DirectPileupRead>, ()> {
    let (umi, cb) = get_noodles_bam_aux_pair(record, umi_tag, cell_tag)?;
    if umi_tag.is_some() && umi.is_none() {
        return Ok(None);
    }
    if cell_tag.is_some() && cb.is_none() {
        return Ok(None);
    }
    let flags = record.flags().bits() as i32;
    if (flags & BAM_FUNMAP) != 0 {
        return Ok(None);
    }
    let mapq = record
        .mapping_quality()
        .map(|q| q.get() as i32)
        .unwrap_or(255);
    if mapq < gs.min_mapq {
        return Ok(None);
    }
    if gs.rflag_filter != 0 && (gs.rflag_filter & flags) != 0 {
        return Ok(None);
    }
    if gs.rflag_require != 0 && (gs.rflag_require & flags) == 0 {
        return Ok(None);
    }
    if gs.no_orphan && (flags & BAM_FPAIRED) != 0 && (flags & BAM_FPROPER_PAIR) == 0 {
        return Ok(None);
    }
    let Some(start_result) = record.alignment_start() else {
        return Ok(None);
    };
    let Ok(start) = start_result else {
        return Err(());
    };
    let read_pos = usize::from(start).saturating_sub(1) as hts_pos_t;
    if read_pos > pos {
        return Ok(None);
    }

    let mut x = read_pos;
    let mut y = 0_i32;
    let mut laln = 0_u32;
    let mut found_op = -1;
    let mut found = false;
    let mut qpos = 0_i32;
    for result in record.cigar().iter() {
        let Ok(op) = result else {
            return Err(());
        };
        let px = x;
        let py = y;
        let op_code = match op.kind() {
            noodles::sam::alignment::record::cigar::op::Kind::Match => BAM_CMATCH,
            noodles::sam::alignment::record::cigar::op::Kind::Insertion => BAM_CINS,
            noodles::sam::alignment::record::cigar::op::Kind::Deletion => BAM_CDEL,
            noodles::sam::alignment::record::cigar::op::Kind::Skip => BAM_CREF_SKIP,
            noodles::sam::alignment::record::cigar::op::Kind::SoftClip => BAM_CSOFT_CLIP,
            noodles::sam::alignment::record::cigar::op::Kind::HardClip => BAM_CHARD_CLIP,
            noodles::sam::alignment::record::cigar::op::Kind::Pad => BAM_CPAD,
            noodles::sam::alignment::record::cigar::op::Kind::SequenceMatch => BAM_CEQUAL,
            noodles::sam::alignment::record::cigar::op::Kind::SequenceMismatch => BAM_CDIFF,
        };
        let len = op.len() as i32;
        if op_code == BAM_CMATCH || op_code == BAM_CEQUAL || op_code == BAM_CDIFF {
            x += len as hts_pos_t;
            y += len;
            laln += len.max(0) as u32;
        } else if op_code == BAM_CDEL || op_code == BAM_CREF_SKIP {
            x += len as hts_pos_t;
        } else if op_code == BAM_CINS || op_code == BAM_CSOFT_CLIP {
            y += len;
        }
        if !found && x > pos {
            found = true;
            found_op = op_code;
            qpos = py + (pos - px) as i32;
        }
    }
    if !found {
        return Ok(None);
    }
    if found_op == BAM_CDEL || found_op == BAM_CREF_SKIP {
        return Ok(None);
    }
    if found_op != BAM_CMATCH && found_op != BAM_CEQUAL && found_op != BAM_CDIFF {
        return Ok(None);
    }
    if laln < gs.min_len as u32 {
        return Ok(None);
    }
    if qpos < 0 {
        return Err(());
    }
    let qpos = qpos as usize;
    let Some(base) = record.sequence().get(qpos) else {
        return Err(());
    };
    let qual = record
        .quality_scores()
        .as_ref()
        .get(qpos)
        .copied()
        .map(|q| q as i8)
        .unwrap_or(0);
    Ok(Some(DirectPileupRead {
        base: seq_nt16_table[base as usize],
        qual,
        umi,
        cb,
    }))
}

fn fetch_snp_cached_bam(
    snp: &snp_t,
    caches: &mut [Option<BamFetchCache>],
    pileup: &mut csp_pileup_t,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
) -> Option<i32> {
    if caches.is_empty() || caches.iter().any(|cache| cache.is_none()) {
        return None;
    }
    mplp.ref_idx = csp_mplp_base2int(snp.ref_);
    mplp.alt_idx = csp_mplp_base2int(snp.alt);
    let chrom = snp.chr.as_deref()?;
    let chrom: String = chrom.chars().take_while(|&ch| ch != '\0').collect();
    if snp.pos < 0 {
        return Some(1);
    }
    let chrom_bytes: Vec<u8> = chrom.chars().map(|ch| ch as u8).collect();
    let chrom_alias_bytes: Vec<u8> = if c_strncmp(&chrom, "chr", 3) == 0 {
        chrom[3..].chars().map(|ch| ch as u8).collect()
    } else {
        let mut bytes = b"chr".to_vec();
        bytes.extend(chrom.chars().map(|ch| ch as u8));
        bytes
    };
    let max_depth = if gs.max_depth < 0 {
        usize::MAX
    } else {
        gs.max_depth as usize
    };
    let umi_tag = if use_umi(gs) {
        gs.umi_tag.as_ref().map(|tag| c_aux_tag2(tag))
    } else {
        None
    };
    let cell_tag = if use_barcodes(gs) {
        gs.cell_tag.as_ref().map(|tag| c_aux_tag2(tag))
    } else {
        None
    };

    for (sid, cache) in caches.iter_mut().enumerate() {
        let cache = cache.as_mut().unwrap();
        let hdr = BamHeader {
            reference_names: cache.reference_names.clone(),
        };
        let mut hdr_lookup = KString::default();
        if csp_sam_hdr_name2id(&hdr, &chrom, &mut hdr_lookup) < 0 {
            return Some(1);
        }
        let refs = cache.header.reference_sequences();
        let query_chrom = if refs.get(chrom_bytes.as_slice()).is_some() {
            Some(chrom.clone())
        } else if refs.get(chrom_alias_bytes.as_slice()).is_some() {
            Some(if c_strncmp(&chrom, "chr", 3) == 0 {
                chrom[3..].to_string()
            } else {
                format!("chr{chrom}")
            })
        } else {
            None
        };
        let Some(query_chrom) = query_chrom else {
            return Some(1);
        };
        let window_start = (snp.pos / BAM_FETCH_WINDOW) * BAM_FETCH_WINDOW;
        let window_end = window_start + BAM_FETCH_WINDOW - 1;
        let cached = cache.window_chrom.as_deref() == Some(query_chrom.as_str())
            && snp.pos >= cache.window_start
            && snp.pos <= cache.window_end;
        if !cached {
            let Ok(start1) = usize::try_from(window_start + 1)
                .ok()
                .and_then(|p| noodles::core::Position::try_from(p).ok())
                .ok_or(())
            else {
                return Some(1);
            };
            let Ok(end1) = usize::try_from(window_end + 1)
                .ok()
                .and_then(|p| noodles::core::Position::try_from(p).ok())
                .ok_or(())
            else {
                return Some(1);
            };
            let region = noodles::core::Region::new(query_chrom.clone(), start1..=end1);
            let Ok(query) = cache.reader.query(&cache.header, &cache.index, &region) else {
                return Some(-2);
            };
            cache.window_records.clear();
            for result in query.records() {
                let Ok(record) = result else {
                    return Some(-2);
                };
                let span = match noodles_bam_ref_span(&record) {
                    Ok(Some(span)) => span,
                    Ok(None) => continue,
                    Err(()) => return Some(-2),
                };
                cache.window_records.push(CachedBamRecord {
                    start: span.0,
                    end: span.1,
                    record,
                });
            }
            cache.window_chrom = Some(query_chrom);
            cache.window_start = window_start;
            cache.window_end = window_end;
        }
        let mut npush1 = 0usize;
        for cached_record in &cache.window_records {
            if cached_record.end <= snp.pos {
                continue;
            }
            if cached_record.start > snp.pos {
                break;
            }
            let record = &cached_record.record;
            let Some(tid_result) = record.reference_sequence_id() else {
                continue;
            };
            let Ok(tid) = tid_result else {
                return Some(-2);
            };
            let Some((name, _)) = refs.get_index(tid) else {
                continue;
            };
            if name != chrom_bytes.as_slice() && name != chrom_alias_bytes.as_slice() {
                continue;
            }
            if npush1 >= max_depth {
                break;
            }
            match fetch_noodles_bam_read(&record, snp.pos, gs, umi_tag, cell_tag) {
                Ok(Some(read)) => {
                    let push_sid = if use_barcodes(gs) {
                        -1
                    } else if use_sid(gs) {
                        sid as i32
                    } else {
                        return Some(-1);
                    };
                    let pr = csp_mplp_push_direct(&read, mplp, push_sid, gs);
                    if pr < 0 {
                        return Some(pr);
                    } else if pr == 0 {
                        npush1 += 1;
                    }
                }
                Ok(None) => {}
                Err(()) => return Some(-2),
            }
        }
    }
    mplp.chrom = snp.chr.clone();
    mplp.pos = snp.pos;
    let ret = csp_mplp_stat(mplp, gs);
    let mut debug_sink = std::io::sink();
    csp_mplp_print_(&mut debug_sink, mplp, "");
    Some(if ret > 0 { 1 } else { ret })
}
pub fn csp_fetch_core(args: &mut thread_data) -> usize {
    let Some(gs) = args.gs.as_ref() else {
        args.ret = -1;
        return 0;
    };
    args.ret = -1;
    args.ns = 0;
    args.nr_ad = 0;
    args.nr_dp = 0;
    args.nr_oth = 0;
    let mut debug_sink = std::io::sink();
    thdata_print(&mut debug_sink, args);
    if gs.tp_errno != 0 {
        args.ret = 1;
        return 0;
    }

    macro_rules! close_fetch_outputs {
        () => {{
            if let Some(f) = args.out_mtx_ad.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_mtx_dp.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_mtx_oth.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_vcf_base.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
            if let Some(f) = args.out_vcf_cells.as_mut() {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
        }};
    }

    if args
        .out_mtx_ad
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        return 0;
    }
    if args
        .out_mtx_dp
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        return 0;
    }
    if args
        .out_mtx_oth
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        return 0;
    }
    if args
        .out_vcf_base
        .as_mut()
        .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        return 0;
    }
    if gs.is_genotype
        && args
            .out_vcf_cells
            .as_mut()
            .is_some_and(|f| jf_open(f, None) <= 0)
    {
        args.ret = -2;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        return 0;
    }

    let mut mplp = csp_mplp_init();
    if csp_mplp_prepare(&mut mplp, gs) < 0 {
        args.ret = -1;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        csp_mplp_destroy(mplp);
        return 0;
    }
    let mut pileup = csp_pileup_init();
    let snp_count = gs.pl.len();
    if args.n > snp_count || (args.m > 0 && args.n.saturating_add(args.m) > snp_count) {
        args.ret = -1;
        close_fetch_outputs!();
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
        csp_pileup_destroy(pileup);
        csp_mplp_destroy(mplp);
        return 0;
    }
    let start = args.n;
    let len = if args.m == 0 {
        snp_count - start
    } else {
        args.m
    };
    let mut processed = 0usize;
    let mut bfs = args.bfs.clone();
    let mut fps: Vec<HtsFile> = bfs.iter().filter_map(|b| b.fp.clone()).collect();
    let nfs = if args.nfs > 0 { args.nfs } else { gs.nin };
    let mut bam_caches: Vec<Option<BamFetchCache>> = Vec::new();
    if nfs > 0 {
        let nfs_count = nfs as usize;
        let mut cache_build_failed = false;
        for i in 0..nfs_count {
            let path = bfs
                .get(i)
                .and_then(|b| b.fp.as_ref())
                .and_then(|f| f.path.as_ref())
                .or_else(|| fps.get(i).and_then(|f| f.path.as_ref()))
                .or_else(|| gs.in_fns.get(i));
            let Some(path) = path else {
                cache_build_failed = true;
                break;
            };
            match build_bam_fetch_cache(path, gs) {
                Ok(cache) => bam_caches.push(cache),
                Err(()) => {
                    cache_build_failed = true;
                    break;
                }
            }
        }
        if cache_build_failed || bam_caches.iter().any(|cache| cache.is_none()) {
            bam_caches.clear();
        }
    }
    let mut failed = false;
    for snp in gs.pl[start..start + len].iter() {
        let ret = fetch_snp_cached_bam(snp, &mut bam_caches, &mut pileup, &mut mplp, gs)
            .unwrap_or_else(|| fetch_snp(snp, &mut bfs, &mut fps, nfs, &mut pileup, &mut mplp, gs));
        if ret < 0 {
            args.ret = -1;
            failed = true;
            break;
        }
        processed += 1;
        if ret > 0 {
            csp_mplp_reset(&mut mplp);
            continue;
        }
        args.ns += 1;
        args.nr_ad += mplp.nr_ad;
        args.nr_dp += mplp.nr_dp;
        args.nr_oth += mplp.nr_oth;
        if let (Some(ad), Some(dp), Some(oth)) = (
            args.out_mtx_ad.as_mut(),
            args.out_mtx_dp.as_mut(),
            args.out_mtx_oth.as_mut(),
        ) {
            csp_mplp_to_mtx(&mplp, ad, dp, oth, args.ns);
        }
        let chrom: String = snp
            .chr
            .as_deref()
            .unwrap_or(".")
            .chars()
            .take_while(|&ch| ch != '\0')
            .collect();
        let ref_base = seq_nt16_int2char(mplp.ref_idx as i32) as u8 as char;
        let alt_base = seq_nt16_int2char(mplp.alt_idx as i32) as u8 as char;
        let rec = format!(
            "{chrom}\t{}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tAD={};DP={};OTH={}",
            snp.pos + 1,
            format_c_ld_usize(mplp.ad),
            format_c_ld_usize(mplp.dp),
            format_c_ld_usize(mplp.oth)
        );
        if let Some(vcf) = args.out_vcf_base.as_mut() {
            jf_puts(&rec, vcf);
            jf_putc('\n' as i32, vcf);
        }
        if gs.is_genotype {
            if let Some(vcf) = args.out_vcf_cells.as_mut() {
                jf_puts(&rec, vcf);
                jf_puts("\tGT:AD:DP:OTH:PL:ALL", vcf);
                csp_mplp_to_vcf(&mplp, vcf);
                jf_putc('\n' as i32, vcf);
            }
        }
        csp_mplp_reset(&mut mplp);
    }

    if !failed {
        args.ret = 0;
    }
    if args.ret < 0 {
        if let Some(gs) = args.gs.as_mut() {
            gs.tp_errno |= TP_EUNDEF;
        }
    }
    if let Some(f) = args.out_mtx_ad.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_mtx_dp.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_mtx_oth.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_vcf_base.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    if let Some(f) = args.out_vcf_cells.as_mut() {
        if jf_isopen(f) != 0 {
            jf_close(f);
        }
    }
    csp_pileup_destroy(pileup);
    csp_mplp_destroy(mplp);
    processed
}
pub fn csp_fetch(gs: &mut global_settings) -> i32 {
    if gs.nin <= 0 || (gs.nbarcode <= 0 && gs.nsid <= 0) || gs.pl.is_empty() || gs.out_dir.is_none()
    {
        return -1;
    }
    if gs.nin > gs.in_fns.len() as i32 {
        return -1;
    }
    if use_barcodes(gs) {
        if gs.nbarcode <= 0 || gs.nbarcode > gs.barcodes.len() as i32 {
            return -1;
        }
    } else if gs.nsid <= 0 || gs.nsid > gs.sample_ids.len() as i32 {
        return -1;
    }
    let nsample = if use_barcodes(gs) {
        gs.nbarcode
    } else {
        gs.nsid
    };
    let mut gs_owned = std::mem::take(gs);
    let mut out_mtx_ad = gs_owned.out_mtx_ad.take();
    let mut out_mtx_dp = gs_owned.out_mtx_dp.take();
    let mut out_mtx_oth = gs_owned.out_mtx_oth.take();
    let Some(out_mtx_ad_ref) = out_mtx_ad.as_ref() else {
        *gs = gs_owned;
        return -1;
    };
    let Some(out_mtx_dp_ref) = out_mtx_dp.as_ref() else {
        gs_owned.out_mtx_ad = out_mtx_ad;
        *gs = gs_owned;
        return -1;
    };
    let Some(out_mtx_oth_ref) = out_mtx_oth.as_ref() else {
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        *gs = gs_owned;
        return -1;
    };
    if out_mtx_ad_ref.fn_.is_none()
        || out_mtx_dp_ref.fn_.is_none()
        || out_mtx_oth_ref.fn_.is_none()
        || gs_owned
            .out_vcf_base
            .as_ref()
            .map_or(true, |f| f.fn_.is_none())
        || (gs_owned.is_genotype
            && gs_owned
                .out_vcf_cells
                .as_ref()
                .map_or(true, |f| f.fn_.is_none()))
    {
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        gs_owned.out_mtx_oth = out_mtx_oth;
        *gs = gs_owned;
        return -1;
    }
    let mtd = gs_owned
        .pl
        .len()
        .min(gs_owned.nthread.max(1) as usize)
        .max(1);
    let mpos = gs_owned.pl.len() / mtd;
    let rpos = gs_owned.pl.len() - mpos * mtd;
    let n_tmp = mtd as i32;
    let mut out_tmp_mtx_ad = create_tmp_files(out_mtx_ad_ref, n_tmp, 1);
    let mut out_tmp_mtx_dp = create_tmp_files(out_mtx_dp_ref, n_tmp, 1);
    let mut out_tmp_mtx_oth = create_tmp_files(out_mtx_oth_ref, n_tmp, 1);
    let use_tmp_vcf = mtd > 1;
    let mut out_vcf_base = gs_owned.out_vcf_base.take();
    let mut out_vcf_cells = gs_owned.out_vcf_cells.take();
    let mut out_tmp_vcf_base = if use_tmp_vcf {
        if let Some(f) = out_vcf_base.as_ref() {
            create_tmp_files(f, n_tmp, 1)
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };
    let mut out_tmp_vcf_cells = if use_tmp_vcf && gs_owned.is_genotype {
        if let Some(f) = out_vcf_cells.as_ref() {
            create_tmp_files(f, n_tmp, 1)
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };
    let bfs_template: Vec<csp_bam_fs> = gs_owned
        .in_fns
        .iter()
        .take(gs_owned.nin.max(0) as usize)
        .map(|path| csp_bam_fs {
            fp: Some(HtsFile {
                path: Some(path.clone()),
            }),
            ..csp_bam_fs_init()
        })
        .collect();

    macro_rules! thread_gs {
        () => {
            global_settings {
                in_fn_file: gs_owned.in_fn_file.clone(),
                nin: gs_owned.nin,
                in_fns: gs_owned.in_fns.clone(),
                in_fns_present: gs_owned.in_fns_present,
                out_dir: gs_owned.out_dir.clone(),
                out_vcf_cells: None,
                out_vcf_base: None,
                out_samples: None,
                out_mtx_ad: None,
                out_mtx_dp: None,
                out_mtx_oth: None,
                is_out_zip: gs_owned.is_out_zip,
                is_genotype: gs_owned.is_genotype,
                snp_list_file: gs_owned.snp_list_file.clone(),
                pl: gs_owned.pl.clone(),
                is_target: gs_owned.is_target,
                targets: gs_owned.targets.clone(),
                barcode_file: gs_owned.barcode_file.clone(),
                barcodes: gs_owned.barcodes.clone(),
                barcodes_present: gs_owned.barcodes_present,
                nbarcode: gs_owned.nbarcode,
                sid_list_file: gs_owned.sid_list_file.clone(),
                sample_ids: gs_owned.sample_ids.clone(),
                sample_ids_present: gs_owned.sample_ids_present,
                nsid: gs_owned.nsid,
                refseq_file: gs_owned.refseq_file.clone(),
                chroms: gs_owned.chroms.clone(),
                chroms_present: gs_owned.chroms_present,
                nchrom: gs_owned.nchrom,
                all_contigs: gs_owned.all_contigs,
                cell_tag: gs_owned.cell_tag.clone(),
                umi_tag: gs_owned.umi_tag.clone(),
                nthread: gs_owned.nthread,
                tp: None,
                mthread: gs_owned.mthread,
                tp_errno: gs_owned.tp_errno,
                tp_ntry: gs_owned.tp_ntry,
                tp_max_open: gs_owned.tp_max_open,
                min_count: gs_owned.min_count,
                min_maf: gs_owned.min_maf,
                doublet_gl: gs_owned.doublet_gl,
                min_len: gs_owned.min_len,
                min_mapq: gs_owned.min_mapq,
                rflag_filter: gs_owned.rflag_filter,
                rflag_require: gs_owned.rflag_require,
                max_depth: gs_owned.max_depth,
                max_pileup: gs_owned.max_pileup,
                max_mem_mb: gs_owned.max_mem_mb,
                no_orphan: gs_owned.no_orphan,
            }
        };
    }

    let mut tds = Vec::with_capacity(mtd);
    let mut npos = 0usize;
    for i in 0..mtd {
        let tpos = if i < rpos { mpos + 1 } else { mpos };
        let mut td = thdata_init();
        td.i = i as i32;
        td.n = npos;
        td.m = tpos;
        td.nfs = gs_owned.nin;
        td.bfs = bfs_template.clone();
        td.gs = Some(thread_gs!());
        td.out_mtx_ad = Some(std::mem::take(&mut out_tmp_mtx_ad[i]));
        td.out_mtx_dp = Some(std::mem::take(&mut out_tmp_mtx_dp[i]));
        td.out_mtx_oth = Some(std::mem::take(&mut out_tmp_mtx_oth[i]));
        td.out_vcf_base = if use_tmp_vcf {
            Some(std::mem::take(&mut out_tmp_vcf_base[i]))
        } else {
            out_vcf_base.take()
        };
        td.out_vcf_cells = if use_tmp_vcf && gs_owned.is_genotype {
            Some(std::mem::take(&mut out_tmp_vcf_cells[i]))
        } else {
            out_vcf_cells.take()
        };
        npos += tpos;
        tds.push(td);
    }

    if mtd > 1 {
        if gs_owned.tp.is_none() {
            gs_owned.tp = Some(thpool_init(gs_owned.nthread));
        }
        let mut tp = gs_owned.tp.take().unwrap_or_else(|| thpool_init(1));
        for td in tds.iter_mut() {
            if thpool_add_work(&mut tp, csp_fetch_core, td) < 0 {
                td.ret = -1;
            }
        }
        thpool_wait(&mut tp);
        gs_owned.tp = Some(tp);
    } else {
        let _ = csp_fetch_core(&mut tds[0]);
    }

    let mut ns = 0usize;
    let mut nr_ad = 0usize;
    let mut nr_dp = 0usize;
    let mut nr_oth = 0usize;
    let mut failed = false;
    for (i, td) in tds.iter_mut().enumerate() {
        ns += td.ns;
        nr_ad += td.nr_ad;
        nr_dp += td.nr_dp;
        nr_oth += td.nr_oth;
        failed |= td.ret < 0;
        if let Some(thread_gs) = td.gs.as_ref() {
            gs_owned.tp_errno |= thread_gs.tp_errno;
        }
        if let Some(f) = td.out_mtx_ad.take() {
            out_tmp_mtx_ad[i] = f;
        }
        if let Some(f) = td.out_mtx_dp.take() {
            out_tmp_mtx_dp[i] = f;
        }
        if let Some(f) = td.out_mtx_oth.take() {
            out_tmp_mtx_oth[i] = f;
        }
        if let Some(f) = td.out_vcf_base.take() {
            if use_tmp_vcf {
                out_tmp_vcf_base[i] = f;
            } else {
                out_vcf_base = Some(f);
            }
        }
        if let Some(f) = td.out_vcf_cells.take() {
            if use_tmp_vcf && gs_owned.is_genotype {
                out_tmp_vcf_cells[i] = f;
            } else {
                out_vcf_cells = Some(f);
            }
        }
    }
    for td in tds.iter_mut() {
        let _ = td.gs.take();
        for bfs in td.bfs.drain(..) {
            csp_bam_fs_destroy(bfs);
        }
    }
    if failed {
        let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
        let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
        let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
        if use_tmp_vcf {
            let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
            if gs_owned.is_genotype {
                let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
            }
        }
        gs_owned.out_mtx_ad = out_mtx_ad;
        gs_owned.out_mtx_dp = out_mtx_dp;
        gs_owned.out_mtx_oth = out_mtx_oth;
        gs_owned.out_vcf_base = out_vcf_base;
        gs_owned.out_vcf_cells = out_vcf_cells;
        if (gs_owned.tp_errno & TP_EMFILE) != 0
            && (gs_owned.tp_errno & TP_EUNDEF) == 0
            && gs_owned.nthread > 1
        {
            if let Some(tp) = gs_owned.tp.take() {
                thpool_destroy(tp);
            }
            gs_owned.tp_ntry += 1;
            gs_owned.nthread = infer_nthread_fetch(&gs_owned);
            let _ = infer_nthread_pileup(&gs_owned);
            gs_owned.tp_errno = 0;
            *gs = gs_owned;
            return csp_fetch(gs);
        }
        *gs = gs_owned;
        return -1;
    }
    let mut gs_back = gs_owned;
    macro_rules! clean_merge_tmp {
        () => {{
            let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
            let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
            let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
            if use_tmp_vcf {
                let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
                if gs_back.is_genotype {
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                }
            }
        }};
    }
    let mut ret = -1;
    let mut ns_merge = 0usize;
    let mut nr_merge = 0usize;
    if let Some(f) = out_mtx_ad.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_ad)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_ad,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_ad {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    ret = -1;
    ns_merge = 0;
    nr_merge = 0;
    if let Some(f) = out_mtx_dp.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_dp)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_dp,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_dp {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    ret = -1;
    ns_merge = 0;
    nr_merge = 0;
    if let Some(f) = out_mtx_oth.as_mut() {
        if jf_open(f, None) < 0 {
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_printf(
            f,
            &format!(
                "{}\t{nsample}\t{}\n",
                format_c_ld_usize(ns),
                format_c_ld_usize(nr_oth)
            ),
        );
        merge_mtx(
            f,
            &mut out_tmp_mtx_oth,
            n_tmp,
            &mut ns_merge,
            &mut nr_merge,
            &mut ret,
        );
        if ret < 0 || ns_merge != ns || nr_merge != nr_oth {
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
            clean_merge_tmp!();
            gs_back.out_mtx_ad = out_mtx_ad;
            gs_back.out_mtx_dp = out_mtx_dp;
            gs_back.out_mtx_oth = out_mtx_oth;
            *gs = gs_back;
            return -1;
        }
        jf_close(f);
    }
    let _ = destroy_tmp_files(out_tmp_mtx_ad, n_tmp);
    let _ = destroy_tmp_files(out_tmp_mtx_dp, n_tmp);
    let _ = destroy_tmp_files(out_tmp_mtx_oth, n_tmp);
    if use_tmp_vcf {
        let mut vcf_ret = -1;
        if let Some(f) = out_vcf_base.as_mut() {
            merge_vcf(f, &mut out_tmp_vcf_base, n_tmp, &mut vcf_ret);
            if vcf_ret < 0 {
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
                let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
                if gs_back.is_genotype {
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                }
                gs_back.out_mtx_ad = out_mtx_ad;
                gs_back.out_mtx_dp = out_mtx_dp;
                gs_back.out_mtx_oth = out_mtx_oth;
                gs_back.out_vcf_base = out_vcf_base;
                gs_back.out_vcf_cells = out_vcf_cells;
                *gs = gs_back;
                return -1;
            }
            if jf_isopen(f) != 0 {
                jf_close(f);
            }
        }
        if gs_back.is_genotype {
            vcf_ret = -1;
            if let Some(f) = out_vcf_cells.as_mut() {
                merge_vcf(f, &mut out_tmp_vcf_cells, n_tmp, &mut vcf_ret);
                if vcf_ret < 0 {
                    if jf_isopen(f) != 0 {
                        jf_close(f);
                    }
                    let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
                    gs_back.out_mtx_ad = out_mtx_ad;
                    gs_back.out_mtx_dp = out_mtx_dp;
                    gs_back.out_mtx_oth = out_mtx_oth;
                    gs_back.out_vcf_base = out_vcf_base;
                    gs_back.out_vcf_cells = out_vcf_cells;
                    *gs = gs_back;
                    return -1;
                }
                if jf_isopen(f) != 0 {
                    jf_close(f);
                }
            }
        }
        let _ = destroy_tmp_files(out_tmp_vcf_base, n_tmp);
        if gs_back.is_genotype {
            let _ = destroy_tmp_files(out_tmp_vcf_cells, n_tmp);
        }
    }
    gs_back.out_mtx_ad = out_mtx_ad;
    gs_back.out_mtx_dp = out_mtx_dp;
    gs_back.out_mtx_oth = out_mtx_oth;
    gs_back.out_vcf_base = out_vcf_base;
    gs_back.out_vcf_cells = out_vcf_cells;
    for td in tds {
        thdata_destroy(td);
    }
    *gs = gs_back;
    0
}
pub fn reset_pair(p: &mut pair) {
    p.a = -1;
    p.b = -1;
}

pub fn free_pair(p: pair) {
    drop(p)
}

pub type jmempool_pair_t = JMemPool<pair>;

pub fn jmempool_init_pair() -> jmempool_pair_t {
    jmempool_pair_t::default()
}

pub fn jmempool_destroy_pair(p: jmempool_pair_t) {
    drop(p)
}

pub fn jmempool_get_pair(p: &mut jmempool_pair_t) -> &mut pair {
    if p.l < p.n {
        let i = p.l;
        p.l += 1;
        if p.is_reset {
            reset_pair(&mut p.a[i]);
        }
        return &mut p.a[i];
    }
    if p.n >= p.m {
        if p.m != 0 {
            p.m += 1;
            p.m = kv_roundup32(p.m);
        } else {
            p.m = 16;
        }
        if p.a.len() < p.m {
            p.a.resize(p.m, pair::default());
        }
    }
    p.a[p.n] = pair::default();
    p.n += 1;
    let i = p.l;
    p.l += 1;
    &mut p.a[i]
}

pub fn jmempool_reset_pair(p: &mut jmempool_pair_t) {
    p.l = 0;
    p.is_reset = true;
}

pub fn jmempool_size_pair(p: &jmempool_pair_t) -> usize {
    p.n
}

pub fn jmempool_max_pair(p: &jmempool_pair_t) -> usize {
    p.m
}

pub fn jmempool_used_pair(p: &jmempool_pair_t) -> usize {
    p.l
}

pub fn jmempool_A_pair(p: &jmempool_pair_t, i: usize) -> &pair {
    &p.a[i]
}

pub fn jmempool_A_pair_mut(p: &mut jmempool_pair_t, i: usize) -> &mut pair {
    &mut p.a[i]
}

pub type jmempool_umi_unit_t = JMemPool<umi_unit_t>;
pub type jmempool_list_umiunit_t = JMemPool<list_uu_t>;
pub type jmempool_str_t = JMemPool<String>;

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

pub fn jmempool_init_umi_unit() -> jmempool_umi_unit_t {
    jmempool_umi_unit_t::default()
}

pub fn jmempool_destroy_umi_unit(p: jmempool_umi_unit_t) {
    drop(p)
}

pub fn jmempool_get_umi_unit(p: &mut jmempool_umi_unit_t) -> &mut umi_unit_t {
    if p.l < p.n {
        let i = p.l;
        p.l += 1;
        if p.is_reset {
            umi_unit_reset(&mut p.a[i]);
        }
        return &mut p.a[i];
    }
    if p.n >= p.m {
        if p.m != 0 {
            p.m += 1;
            p.m = kv_roundup32(p.m);
        } else {
            p.m = 16;
        }
        if p.a.len() < p.m {
            p.a.resize(p.m, umi_unit_t::default());
        }
    }
    p.a[p.n] = umi_unit_t::default();
    p.n += 1;
    let i = p.l;
    p.l += 1;
    &mut p.a[i]
}

pub fn jmempool_reset_umi_unit(p: &mut jmempool_umi_unit_t) {
    p.l = 0;
    p.is_reset = true;
}

pub fn jmempool_size_umi_unit(p: &jmempool_umi_unit_t) -> usize {
    p.n
}

pub fn jmempool_max_umi_unit(p: &jmempool_umi_unit_t) -> usize {
    p.m
}

pub fn jmempool_used_umi_unit(p: &jmempool_umi_unit_t) -> usize {
    p.l
}

pub fn jmempool_A_umi_unit(p: &jmempool_umi_unit_t, i: usize) -> &umi_unit_t {
    &p.a[i]
}

pub fn jmempool_init_list_umiunit() -> jmempool_list_umiunit_t {
    jmempool_list_umiunit_t::default()
}

pub fn jmempool_destroy_list_umiunit(p: jmempool_list_umiunit_t) {
    drop(p)
}

pub fn jmempool_get_list_umiunit(p: &mut jmempool_list_umiunit_t) -> &mut list_uu_t {
    if p.l < p.n {
        let i = p.l;
        p.l += 1;
        if p.is_reset {
            list_uu_reset(&mut p.a[i]);
        }
        return &mut p.a[i];
    }
    if p.n >= p.m {
        if p.m != 0 {
            p.m += 1;
            p.m = kv_roundup32(p.m);
        } else {
            p.m = 16;
        }
        if p.a.len() < p.m {
            p.a.resize(p.m, list_uu_t::default());
        }
    }
    p.a[p.n] = list_uu_t::default();
    p.n += 1;
    let i = p.l;
    p.l += 1;
    &mut p.a[i]
}

pub fn jmempool_reset_list_umiunit(p: &mut jmempool_list_umiunit_t) {
    p.l = 0;
    p.is_reset = true;
}

pub fn jmempool_size_list_umiunit(p: &jmempool_list_umiunit_t) -> usize {
    p.n
}

pub fn jmempool_max_list_umiunit(p: &jmempool_list_umiunit_t) -> usize {
    p.m
}

pub fn jmempool_used_list_umiunit(p: &jmempool_list_umiunit_t) -> usize {
    p.l
}

pub fn jmempool_A_list_umiunit(p: &jmempool_list_umiunit_t, i: usize) -> &list_uu_t {
    &p.a[i]
}

pub fn jmempool_init_str() -> jmempool_str_t {
    jmempool_str_t::default()
}

pub fn jmempool_destroy_str(p: jmempool_str_t) {
    drop(p)
}

pub fn jmempool_get_str(p: &mut jmempool_str_t) -> &mut String {
    if p.l < p.n {
        let i = p.l;
        p.l += 1;
        if p.is_reset {
            pool_str_reset(&mut p.a[i]);
        }
        return &mut p.a[i];
    }
    if p.n >= p.m {
        if p.m != 0 {
            p.m += 1;
            p.m = kv_roundup32(p.m);
        } else {
            p.m = 16;
        }
        if p.a.len() < p.m {
            p.a.resize(p.m, String::default());
        }
    }
    p.a[p.n] = String::default();
    p.n += 1;
    let i = p.l;
    p.l += 1;
    &mut p.a[i]
}

pub fn jmempool_reset_str(p: &mut jmempool_str_t) {
    p.l = 0;
    p.is_reset = true;
}

pub fn jmempool_size_str(p: &jmempool_str_t) -> usize {
    p.n
}

pub fn jmempool_max_str(p: &jmempool_str_t) -> usize {
    p.m
}

pub fn jmempool_used_str(p: &jmempool_str_t) -> usize {
    p.l
}

pub fn jmempool_A_str(p: &jmempool_str_t, i: usize) -> &String {
    &p.a[i]
}

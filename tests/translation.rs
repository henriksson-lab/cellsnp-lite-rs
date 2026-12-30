use cellsnp_lite_rs::*;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::io::{Read, Write};
#[cfg(unix)]
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::path::PathBuf;
use std::process::Command;

#[test]
fn get_qual_vector_matches_expected_shape() {
    let mut rv = [0.0; 4];
    assert_eq!(get_qual_vector(30.0, 45.0, 0.25, &mut rv), 0);
    assert!(rv[0] > rv[1]);
    assert!(rv[1] > rv[2]);
    assert!(rv[2] > rv[3]);
}

#[test]
fn csp_mplp_base2int_matches_seq_nt16_filtering() {
    assert_eq!(csp_mplp_base2int(b'A' as i8), 0);
    assert_eq!(csp_mplp_base2int(b'a' as i8), 0);
    assert_eq!(csp_mplp_base2int(b'C' as i8), 1);
    assert_eq!(csp_mplp_base2int(b'c' as i8), 1);
    assert_eq!(csp_mplp_base2int(b'G' as i8), 2);
    assert_eq!(csp_mplp_base2int(b'g' as i8), 2);
    assert_eq!(csp_mplp_base2int(b'T' as i8), 3);
    assert_eq!(csp_mplp_base2int(b't' as i8), 3);
    assert_eq!(csp_mplp_base2int(b'N' as i8), 4);
    assert_eq!(csp_mplp_base2int(b'n' as i8), -1);
    assert_eq!(csp_mplp_base2int(b'M' as i8), -1);
    assert_eq!(csp_mplp_base2int(b'.' as i8), -1);

    for b in 0u8..=255 {
        let mut expected = seq_nt16_char2int(b as i32);
        if !(0..=4).contains(&expected) {
            expected = -1;
        }
        if expected == 4 && b != b'N' {
            expected = -1;
        }
        assert_eq!(csp_mplp_base2int(b as i8), expected, "byte {b}");
    }
}

#[test]
fn str_arr_join_returns_c_count_and_appends_to_existing_string() {
    let values = vec!["A".to_string(), "B".to_string(), "C".to_string()];
    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(str_arr_join(&values, 3, b',' as i32, &mut s), 3);
    assert_eq!(s.s, "prefix:A,B,C");

    let mut s = KString::default();
    assert_eq!(str_arr_join(&values, 0, b',' as i32, &mut s), 0);
    assert_eq!(s.s, "");
    assert_eq!(str_arr_join(&values, -2, b',' as i32, &mut s), -2);
    assert_eq!(s.s, "");

    let values = vec!["A\0tail".to_string(), "B".to_string()];
    assert_eq!(str_arr_join(&values, 2, b',' as i32, &mut s), 2);
    assert_eq!(s.s, "A,B");
}

#[test]
fn str_arr_join_preserves_raw_byte_mirror_and_stops_at_nul_like_c() {
    let raw_a: String = [b'A', 0xff, 0x80, 0, b'x']
        .iter()
        .map(|&b| b as char)
        .collect();
    let raw_b: String = [b'B', 0xfe].iter().map(|&b| b as char).collect();
    let values = vec![raw_a, raw_b];
    let mut s = KString::default();

    assert_eq!(str_arr_join(&values, 2, b'|' as i32, &mut s), 2);
    let mirrored: Vec<u8> = s.s.chars().map(|c| c as u8).collect();
    assert_eq!(mirrored, b"A\xff\x80|B\xfe");
}

#[test]
fn jfile_init_setbuf_and_isopen_match_c_wrapper_state() {
    let mut f = jf_init();
    assert_eq!(f.bufsize, TMP_BUFSIZE);
    assert_eq!(jf_isopen(&f), 0);
    assert!(f.fn_.is_none());
    assert!(f.fm.is_none());
    assert!(!f.is_zip);
    assert!(!f.is_tmp);
    assert!(f.buf.is_empty());

    jf_set_bufsize(&mut f, 17);
    assert_eq!(f.bufsize, 17);
    assert_eq!(jf_open(&mut f, Some("r")), -1);
    assert_eq!(jf_isopen(&f), 0);
}

#[test]
fn translated_config_macros_match_c_headers() {
    assert_eq!(DEBUG, 0);
    assert_eq!(VERBOSE, 1);
    assert_eq!(DEVELOP, 0);
    assert_eq!(CSP_FIT_MULTI_SMP, 1);
    assert_eq!(
        CSP_CHROM_ALL,
        [
            "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16",
            "17", "18", "19", "20", "21", "22"
        ]
    );
    assert_eq!(CSP_NCHROM, 22);
    assert_eq!(CSP_MAX_SAM_FLAG, 4096);
    assert_eq!(CSP_MAX_FLAG_WITH_UMI, CSP_MAX_SAM_FLAG);
    assert_eq!(CSP_MAX_FLAG_WITHOUT_UMI, 255);
    assert_eq!(THPOOL_DEBUG, 0);
    assert_eq!(TMP_BUFSIZE, 1_048_576);
    assert_eq!(no_argument, 0);
    assert_eq!(required_argument, 1);
    assert_eq!(CSP_OUT_VCF_CELLS, "cellSNP.cells.vcf");
    assert_eq!(CSP_OUT_VCF_BASE, "cellSNP.base.vcf");
    assert_eq!(CSP_OUT_SAMPLES, "cellSNP.samples.tsv");
    assert_eq!(CSP_OUT_MTX_AD, "cellSNP.tag.AD.mtx");
    assert_eq!(CSP_OUT_MTX_DP, "cellSNP.tag.DP.mtx");
    assert_eq!(CSP_OUT_MTX_OTH, "cellSNP.tag.OTH.mtx");
    assert_eq!(
        CSP_MTX_HEADER,
        "%%MatrixMarket matrix coordinate integer general\n%\n"
    );
    assert_eq!(csp_plp_gt, ["0/0", "1/0", "1/1"]);
    assert_eq!(CSP_VCF_BASE_CONTIG, CSP_VCF_CONTIG);
    assert_eq!(CSP_VCF_CELLS_CONTIG, CSP_VCF_CONTIG);
    assert!(CSP_VCF_BASE_HEADER.starts_with("##fileformat=VCFv4.2\n##source=cellSNP_v1.2.4\n"));
    assert!(CSP_VCF_CELLS_HEADER
        .contains("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"));
}

#[test]
fn cellsnp_long_option_table_matches_getopt_lopts_shape() {
    assert_eq!(cellsnp_getopt_short_opts, "hVs:S:O:R:T:b:i:I:p:f:");
    assert_eq!(lopts.len(), 59);
    assert_eq!(
        lopts[0],
        option {
            name: Some("help"),
            has_arg: no_argument,
            flag: None,
            val: b'h' as i32,
        }
    );
    assert_eq!(
        lopts[2],
        option {
            name: Some("samFile"),
            has_arg: required_argument,
            flag: None,
            val: b's' as i32,
        }
    );
    assert_eq!(
        lopts[20],
        option {
            name: Some("chrom"),
            has_arg: required_argument,
            flag: None,
            val: 1,
        }
    );
    assert_eq!(
        lopts[33],
        option {
            name: Some("doubletGL"),
            has_arg: no_argument,
            flag: None,
            val: 6,
        }
    );
    assert_eq!(
        lopts[58],
        option {
            name: None,
            has_arg: 0,
            flag: None,
            val: 0,
        }
    );
    assert!(lopts.iter().any(|opt| opt.name == Some("samFileList")
        && opt.has_arg == required_argument
        && opt.val == b'S' as i32));
    assert!(lopts.iter().any(|opt| opt.name == Some("maxdepth")
        && opt.has_arg == required_argument
        && opt.val == 17));
    assert!(lopts.iter().any(|opt| opt.name == Some("maxMEM")
        && opt.has_arg == required_argument
        && opt.val == 18));
    assert!(lopts
        .iter()
        .any(|opt| opt.name == Some("allContigs") && opt.has_arg == no_argument && opt.val == 19));
    assert!(!lopts.iter().any(|opt| opt.name == Some("maxPILEUP")));
}

#[test]
fn safe_strdup_matches_c_null_and_nul_truncation() {
    assert_eq!(safe_strdup(None), None);
    assert_eq!(safe_strdup(Some("abc")), Some("abc".to_string()));
    assert_eq!(safe_strdup(Some("abc\0tail")), Some("abc".to_string()));
}

#[test]
fn c_string_helpers_match_strlen_strcmp_and_strncmp() {
    assert_eq!(c_strlen("abc\0tail"), 3);
    assert_eq!(c_strlen(""), 0);
    assert_eq!(c_strcmp("abc", "abc"), 0);
    assert_eq!(c_strcmp("abc", "abd"), -1);
    assert_eq!(c_strcmp("abd", "abc"), 1);
    assert_eq!(c_strcmp("ab", "abc"), -(b'c' as i32));
    assert_eq!(c_strcmp("abc", "ab"), b'c' as i32);
    assert_eq!(c_strcmp("ab\0z", "ab"), 0);
    assert_eq!(c_strcmp("a\u{00ff}", "a\0"), 255);
    assert_eq!(c_strncmp("abc", "abd", 2), 0);
    assert_eq!(c_strncmp("abc", "abd", 3), -1);
    assert_eq!(c_strncmp("abc", "abd", 0), 0);
    assert_eq!(c_strncmp("ab\0x", "ab\0y", 4), 0);
}

#[test]
fn jfile_zip_macro_wrappers_follow_bgzf_aliases() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-zmacros-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("z.txt.bgz");
    let path_s = path.to_string_lossy();

    let mut z: JF_ZFILE = jf_zopen(&path_s, "wb");
    assert_ne!(jf_isopen(&z), 0);
    assert_eq!(jf_zwrite(&mut z, b"A\nB\n", 4), 4);
    assert_eq!(jf_zclose(&mut z), 0);

    let mut z = jf_zopen(&path_s, "rb");
    let mut line = KString::default();
    assert_eq!(jf_zgetln(&mut z, &mut line), 0);
    assert_eq!(line.s, "A");

    let mut buf = [0u8; 8];
    let n = jf_zread(&mut z, &mut buf, 8);
    assert!(n >= 0);
    assert_eq!(jf_zclose(&mut z), 0);
}

#[test]
fn infer_nthread_matches_original_retry_open_limit_logic() {
    let mut gs = global_settings::default();

    gs.tp_ntry = 0;
    gs.mthread = 8;
    gs.nthread = 8;
    gs.nin = 10;
    gs.tp_max_open = 64;
    assert_eq!(infer_nthread(&gs), 8);
    assert_eq!(infer_nthread_pileup(&gs), 8);
    assert_eq!(infer_nthread_fetch(&gs), 8);

    gs.tp_ntry = 1;
    gs.mthread = 8;
    gs.nin = 2;
    gs.tp_max_open = 63;
    gs.is_genotype = true;
    gs.refseq_file = Some(PathBuf::from("ref.fa"));
    assert_eq!(infer_nthread(&gs), 7);
    assert_eq!(infer_nthread_pileup(&gs), 7);
    assert_eq!(infer_nthread_fetch(&gs), 7);

    gs.tp_max_open = 7;
    assert_eq!(infer_nthread_pileup(&gs), 1);
    assert_eq!(infer_nthread_fetch(&gs), 1);

    gs.tp_ntry = 2;
    gs.nthread = 5;
    assert_eq!(infer_nthread_pileup(&gs), 4);
    assert_eq!(infer_nthread_fetch(&gs), 4);

    gs.nthread = 1;
    assert_eq!(infer_nthread_pileup(&gs), 1);
    assert_eq!(infer_nthread_fetch(&gs), 1);
}

#[test]
fn csp_plp_str_vcf_formats_empty_and_genotyped_records_like_c() {
    let mut s = KString::default();
    let mut plp = csp_plp_t::default();
    assert_eq!(csp_plp_str_vcf(&plp, &mut s), 0);
    assert_eq!(s.s, ".:.:.:.:.:.");

    s.s.clear();
    plp.tc = 10;
    plp.ad = 2;
    plp.dp = 7;
    plp.oth = 3;
    plp.bc = [5, 2, 0, 3, 0];
    plp.gl = [-2.0, -1.0, -3.0, -4.0, -5.0];
    plp.ngl = 3;
    assert_eq!(csp_plp_str_vcf(&plp, &mut s), 0);
    assert_eq!(s.s, "1/0:2:7:3:9,4,13:5,2,0,3,0");

    s.s.clear();
    plp.gl = [
        f64::NAN,
        -1.0,
        f64::from_bits(f64::NAN.to_bits() | (1_u64 << 63)),
        0.0,
        0.0,
    ];
    plp.ngl = 3;
    assert_eq!(csp_plp_str_vcf(&plp, &mut s), 0);
    assert_eq!(s.s, "0/0:2:7:3:nan,4,-nan:5,2,0,3,0");
}

#[test]
fn csp_plp_vcf_helpers_reject_ngl_past_fixed_gl_array() {
    let p = csp_plp_t {
        tc: 1,
        ad: 1,
        dp: 1,
        ngl: 6,
        ..Default::default()
    };

    let mut s = KString {
        s: "prefix".to_string(),
    };
    assert_eq!(csp_plp_str_vcf(&p, &mut s), -1);
    assert_eq!(s.s, "prefix");

    let mut f = jf_init();
    f.buf = b"prefix".to_vec();
    assert_eq!(csp_plp_to_vcf(&p, &mut f), -1);
    assert_eq!(String::from_utf8_lossy(&f.buf), "prefix");
}

#[test]
fn csp_plp_vcf_helpers_negative_ngl_keeps_c_signed_loop_behavior() {
    let p = csp_plp_t {
        tc: 1,
        ad: 2,
        dp: 3,
        oth: 4,
        bc: [1, 2, 3, 4, 5],
        gl: [0.0, -1.0, -2.0, -3.0, -4.0],
        ngl: -1,
        ..Default::default()
    };

    let mut s = KString::default();
    assert_eq!(csp_plp_str_vcf(&p, &mut s), 0);
    assert_eq!(s.s, "0/0:2:3:4::1,2,3,4,5");

    let mut f = jf_init();
    assert_eq!(csp_plp_to_vcf(&p, &mut f), 0);
    assert_eq!(String::from_utf8_lossy(&f.buf), "0/0:2:3:4::1,2,3,4,5");
}

#[test]
fn csp_plp_to_vcf_writes_directly_to_jfile_buffer_like_c() {
    let mut out = jf_init();
    assert_eq!(jf_puts("prefix:", &mut out), 7);

    let empty = csp_plp_t::default();
    assert_eq!(csp_plp_to_vcf(&empty, &mut out), 0);
    assert_eq!(String::from_utf8_lossy(&out.buf), "prefix:.:.:.:.:.:.");

    let plp = csp_plp_t {
        tc: 10,
        ad: 2,
        dp: 7,
        oth: 3,
        bc: [5, 2, 0, 3, 0],
        gl: [-2.0, -1.0, -3.0, -4.0, -5.0],
        ngl: 3,
        ..Default::default()
    };
    assert_eq!(jf_putc('|' as i32, &mut out), '|' as i32);
    assert_eq!(csp_plp_to_vcf(&plp, &mut out), 0);
    assert_eq!(
        String::from_utf8_lossy(&out.buf),
        "prefix:.:.:.:.:.:.|1/0:2:7:3:9,4,13:5,2,0,3,0"
    );

    let plp = csp_plp_t {
        tc: 10,
        ad: 2,
        dp: 7,
        oth: 3,
        bc: [5, 2, 0, 3, 0],
        gl: [
            f64::NAN,
            -1.0,
            f64::from_bits(f64::NAN.to_bits() | (1_u64 << 63)),
            0.0,
            0.0,
        ],
        ngl: 3,
        ..Default::default()
    };
    assert_eq!(jf_putc('|' as i32, &mut out), '|' as i32);
    assert_eq!(csp_plp_to_vcf(&plp, &mut out), 0);
    assert!(out.buf.ends_with(b"|0/0:2:7:3:nan,4,-nan:5,2,0,3,0"));
}

#[test]
fn csp_mplp_to_vcf_writes_sample_groups_directly_like_c() {
    let mut mplp = csp_mplp_init();
    assert_eq!(
        csp_mplp_set_sg(&mut mplp, &["s0".to_string(), "s1".to_string()], 2),
        0
    );
    {
        let p = mplp.hsg.get_mut("s0").unwrap();
        p.tc = 10;
        p.ad = 2;
        p.dp = 7;
        p.oth = 3;
        p.bc = [5, 2, 0, 3, 0];
        p.gl = [-2.0, -1.0, -3.0, -4.0, -5.0];
        p.ngl = 3;
    }

    let mut out = jf_init();
    assert_eq!(jf_puts("site", &mut out), 4);
    assert_eq!(csp_mplp_to_vcf(&mplp, &mut out), 0);
    assert_eq!(
        String::from_utf8_lossy(&out.buf),
        "site\t1/0:2:7:3:9,4,13:5,2,0,3,0\t.:.:.:.:.:."
    );

    mplp.hsg_iter.push("missing".to_string());
    mplp.nsg = 3;
    assert_eq!(csp_mplp_to_vcf(&mplp, &mut out), -1);
}

#[test]
fn qual_matrix_to_geno_sets_three_and_five_likelihoods() {
    let mut qm = [[0.0; 4]; 5];
    qm[0] = [-0.1, -0.2, -0.3, -0.4];
    qm[1] = [-1.1, -1.2, -1.3, -1.4];
    qm[2] = [-2.1, -2.2, -2.3, -2.4];
    qm[3] = [-3.1, -3.2, -3.3, -3.4];
    qm[4] = [-4.1, -4.2, -4.3, -4.4];
    let bc = [5usize, 2, 1, 0, 3];
    let mut gl = [0.0; 5];
    let mut n = 0;

    assert_eq!(qual_matrix_to_geno(&qm, &bc, 0, 1, 0, &mut gl, &mut n), 0);
    assert_eq!(n, 3);
    assert!((gl[0] - -15.519085009768877).abs() < 1e-12);
    assert!((gl[1] - -13.421860432432657).abs() < 1e-12);
    assert!((gl[2] - -18.814921875773205).abs() < 1e-12);

    assert_eq!(qual_matrix_to_geno(&qm, &bc, 0, 1, 1, &mut gl, &mut n), 0);
    assert_eq!(n, 5);
    assert!((gl[3] - -14.794449154672439).abs() < 1e-12);
    assert!((gl[4] - -19.95333223803211).abs() < 1e-12);
}

#[test]
fn infer_allele_and_infer_alt_match_c_tie_rules() {
    let mut ref_idx = -1;
    let mut alt_idx = -1;
    infer_allele(&[5, 5, 4, 3, 2], &mut ref_idx, &mut alt_idx);
    assert_eq!((ref_idx, alt_idx), (0, 1));

    infer_allele(&[1, 9, 9, 8, 0], &mut ref_idx, &mut alt_idx);
    assert_eq!((ref_idx, alt_idx), (1, 2));

    infer_alt(&[0, 0, 0, 0, 0], 0, &mut alt_idx);
    assert_eq!(alt_idx, 1);
    infer_alt(&[0, 0, 0, 0, 0], 3, &mut alt_idx);
    assert_eq!(alt_idx, 0);
    infer_alt(&[3, 7, 7, 2, 1], 1, &mut alt_idx);
    assert_eq!(alt_idx, 2);
}

#[test]
fn csp_pileup_reset_clears_record_and_fields_like_c() {
    let mut pileup = csp_pileup_init();
    pileup.b = Some(BamRecord {
        tid: 7,
        flag: 1024,
        mapq: 60,
        pos: 123,
        cigar: vec![(0, 10)],
        seq: vec![1, 2, 4, 8],
        qual: vec![30, 31, 32, 33],
        aux: std::collections::HashMap::new(),
    });
    pileup.qpos = 3;
    pileup.base = b'A' as i8;
    pileup.qual = 30;
    pileup.is_refskip = true;
    pileup.is_del = true;
    pileup.umi = Some("u0".to_string());
    pileup.cb = Some("c0".to_string());
    pileup.laln = 10;

    assert_eq!(csp_pileup_reset(&mut pileup), 0);
    assert!(pileup.b.is_some());
    assert_eq!(pileup.qpos, 0);
    assert_eq!(pileup.base, 0);
    assert_eq!(pileup.qual, 0);
    assert!(!pileup.is_refskip);
    assert!(!pileup.is_del);
    assert!(pileup.umi.is_none());
    assert!(pileup.cb.is_none());
    assert_eq!(pileup.laln, 0);
}

#[test]
fn csp_pileup_reset_underscore_and_reset_pair_are_c_noop_helpers() {
    let mut pileup = csp_pileup_t {
        qpos: 9,
        base: b'T' as i8,
        qual: 37,
        is_refskip: true,
        is_del: true,
        umi: Some("u".to_string()),
        cb: Some("c".to_string()),
        laln: 22,
        ..Default::default()
    };
    csp_pileup_reset_(&mut pileup);
    assert_eq!(pileup.qpos, 9);
    assert_eq!(pileup.base, b'T' as i8);
    assert_eq!(pileup.qual, 37);
    assert!(pileup.is_refskip);
    assert!(pileup.is_del);
    assert_eq!(pileup.umi.as_deref(), Some("u"));
    assert_eq!(pileup.cb.as_deref(), Some("c"));
    assert_eq!(pileup.laln, 22);
}

#[test]
fn cmp_barcodes_returns_qsort_style_ordering() {
    assert_eq!(cmp_barcodes("AA", "AB"), -1);
    assert_eq!(cmp_barcodes("AB", "AB"), 0);
    assert_eq!(cmp_barcodes("AC", "AB"), 1);
    assert_eq!(cmp_barcodes("AZ", "Aa"), -7);
    assert_eq!(cmp_barcodes("Aa", "AZ"), 7);
    assert_eq!(cmp_barcodes("A", "AB"), -(b'B' as i32));
    assert_eq!(cmp_barcodes("AB", "A"), b'B' as i32);
    assert_eq!(cmp_barcodes("AB\0Z", "AB\0Y"), 0);
    let raw_ff: String = [b'A', 0xff].iter().map(|&b| b as char).collect();
    let raw_80: String = [b'A', 0x80].iter().map(|&b| b as char).collect();
    assert_eq!(cmp_barcodes(&raw_ff, &raw_80), 0x7f);
}

#[test]
fn csp_pileup_print_formats_fields_like_c() {
    let p = csp_pileup_t {
        qpos: 7,
        base: b'A' as i8,
        qual: 31,
        is_refskip: true,
        is_del: false,
        umi: Some("umi0\0ignored".to_string()),
        cb: Some("cell0\0ignored".to_string()),
        laln: 12,
        ..Default::default()
    };
    let mut out = Vec::new();
    csp_pileup_print(&mut out, &p);
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "qpos = 7\nbase = A, qual = 31\nis_refskip = 1, is_del = 0\numi = umi0, cb = cell0\nlen_aln = 12\n"
    );
}

#[test]
fn csp_pileup_print_preserves_raw_bytes_like_fprintf() {
    let raw: String = [b'u', 0xff].iter().map(|&b| b as char).collect();
    let p = csp_pileup_t {
        qpos: 1,
        base: 0xfe_u8 as i8,
        qual: 2,
        umi: Some(format!("{raw}\0ignored")),
        cb: Some(raw.clone()),
        laln: 3,
        ..Default::default()
    };

    let mut out = Vec::new();
    csp_pileup_print(&mut out, &p);
    assert_eq!(
        out,
        b"qpos = 1\nbase = \xfe, qual = 2\nis_refskip = 0, is_del = 0\numi = u\xff, cb = u\xff\nlen_aln = 3\n"
    );
}

#[test]
fn thdata_print_formats_fields_like_c() {
    let data = thread_data {
        m: 9,
        n: 3,
        i: 2,
        ret: -1,
        ..Default::default()
    };
    let mut out = Vec::new();
    thdata_print(&mut out, &data);
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "\tm = 9, n = 3\n\ti = 2, ret = -1\n"
    );

    let data = thread_data {
        m: usize::MAX,
        n: usize::MAX - 1,
        i: 0,
        ret: 0,
        ..Default::default()
    };
    let mut out = Vec::new();
    thdata_print(&mut out, &data);
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "\tm = -1, n = -2\n\ti = 0, ret = 0\n"
    );
}

#[test]
fn csp_plp_print_formats_counts_quality_and_umi_groups_like_c() {
    let mut p = csp_plp_t {
        bc: [1, 2, 3, 4, 5],
        tc: 15,
        ad: 2,
        dp: 3,
        oth: 12,
        qmat: [[0.0; 4]; 5],
        gl: [-1.25, -2.5, -3.75, 0.0, 0.0],
        ngl: 3,
        ..Default::default()
    };
    p.qmat[0] = [1.234, 2.345, 3.456, 4.567];
    p.qmat[1][0] = f64::NAN;
    p.qmat[1][1] = f64::from_bits(f64::NAN.to_bits() | (1_u64 << 63));
    p.gl[3] = f64::NAN;
    p.ngl = 4;
    p.hug.insert("u0\0ignored");

    let mut out = Vec::new();
    csp_plp_print(&mut out, &p, "\t\0ignored");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains("\ttotal read count = 15\n"));
    assert!(text.contains("\tbase count (A/C/G/T/N): 1 2 3 4 5\n"));
    assert!(text.contains("\t\t 1.23 2.35 3.46 4.57\n"));
    assert!(text.contains("\t\t nan -nan 0.00 0.00\n"));
    assert!(text.contains("\tnum of geno likelihood = 4\n"));
    assert!(text.contains("\tgeno likelihood: -1.25 -2.50 -3.75 nan\n"));
    assert!(text.contains("\tsize of the map_ug = 1\n"));
    assert!(text.contains("\t u0\n"));
    assert!(!text.contains("ignored"));
}

#[test]
fn csp_plp_print_shows_initialized_empty_umi_map_like_c_pointer_presence() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["s0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = Some("UB".to_string());

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    let plp = mplp.hsg.get("s0").unwrap();
    assert!(plp.hug_is_init);
    assert!(plp.hug.is_empty());

    let mut out = Vec::new();
    csp_plp_print(&mut out, plp, "\t");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains("\tsize of the map_ug = 0\n"));
    assert!(!text.contains("\t \n"));
}

#[test]
fn csp_plp_print_preserves_raw_prefix_and_umi_key_bytes_like_fprintf() {
    let raw_prefix: String = [b'>', 0xfe].iter().map(|&b| b as char).collect();
    let raw_key: String = [b'u', 0xff].iter().map(|&b| b as char).collect();
    let mut p = csp_plp_t {
        bc: [1, 0, 0, 0, 0],
        tc: 1,
        ..Default::default()
    };
    p.hug.insert(&format!("{raw_key}\0ignored"));

    let mut out = Vec::new();
    csp_plp_print(&mut out, &p, &format!("{raw_prefix}\0ignored"));
    assert!(out
        .windows(b">\xfetotal read count = 1\n".len())
        .any(|w| w == b">\xfetotal read count = 1\n"));
    assert!(out
        .windows(b">\xfe u\xff\n".len())
        .any(|w| w == b">\xfe u\xff\n"));
}

#[test]
fn csp_plp_reset_clears_counts_qualities_genotype_and_umi_map_like_c() {
    let mut p = csp_plp_t {
        bc: [1, 2, 3, 4, 5],
        tc: 15,
        ad: 2,
        dp: 7,
        oth: 8,
        qu: [vec![1, 2], vec![3], vec![4], vec![5], vec![6]],
        qmat: [[1.0; 4]; 5],
        gl: [9.0; 5],
        ngl: 3,
        ..Default::default()
    };
    p.hug.insert("u0");

    csp_plp_reset(&mut p);

    assert_eq!(p.bc, [0; 5]);
    assert_eq!((p.tc, p.ad, p.dp, p.oth), (0, 0, 0, 0));
    assert!(p.qu.iter().all(Vec::is_empty));
    assert_eq!(p.qmat, [[0.0; 4]; 5]);
    assert_eq!(p.ngl, 0);
    assert_eq!(p.gl, [9.0; 5]);
    assert!(p.hug.is_empty());
}

#[test]
fn gll_setting_print_formats_core_fields_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.nin = 2;
    gs.out_dir = Some(std::path::PathBuf::from("/tmp/out"));
    gs.is_out_zip = true;
    gs.is_genotype = true;
    gs.pl = vec![snp_t::default(), snp_t::default()];
    gs.nbarcode = 3;
    gs.nsid = 2;
    gs.refseq_file = Some(std::path::PathBuf::from("ref.fa"));
    gs.chroms = vec![
        "chr1".to_string(),
        "chr2\0tail".to_string(),
        "chr3".to_string(),
    ];
    gs.nchrom = 2;
    gs.cell_tag = Some("CB\0tail".to_string());
    gs.umi_tag = Some("UB\0tail".to_string());
    gs.min_maf = f64::NAN;

    let mut out = Vec::new();
    gll_setting_print(&mut out, &gs, ">\0ignored");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">num of input files = 2\n"));
    assert!(text.contains(">out_dir = /tmp/out\n"));
    assert!(text.contains(">is_out_zip = 1, is_genotype = 1\n"));
    assert!(text.contains(">is_target = 0, num_of_pos = 2\n"));
    assert!(text.contains(">num_of_barcodes = 3, num_of_samples = 2\n"));
    assert!(text.contains(">refseq file = ref.fa\n"));
    assert!(text.contains(">2 chroms: chr1 chr2 \n"));
    assert!(!text.contains("chr3"));
    assert!(text.contains(">cell-tag = CB, umi-tag = UB\n"));
    assert!(!text.contains("tail"));
    assert!(text.contains(">min_count = 20, min_maf = nan, doublet_gl = 0\n"));
    assert!(!text.contains("ignored"));

    gs.is_target = true;
    gs.targets = Some(Regidx::new(vec![snp_t::default(); 7]));
    let mut out = Vec::new();
    gll_setting_print(&mut out, &gs, ">");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">is_target = 1, num_of_pos = 7\n"));

    gs.out_dir = None;
    gs.refseq_file = Some(PathBuf::from("ref.fa\0ignored"));
    let mut out = Vec::new();
    gll_setting_print(&mut out, &gs, ">");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">out_dir = (null)\n"));
    assert!(text.contains(">refseq file = ref.fa\n"));
}

#[test]
fn gll_setting_print_preserves_raw_prefix_chrom_and_tag_bytes_like_fprintf() {
    let raw_prefix: String = [b'>', 0xfe].iter().map(|&b| b as char).collect();
    let raw_chrom: String = [b's', b'q', 0xff].iter().map(|&b| b as char).collect();
    let raw_tag: String = [b'C', 0xfd].iter().map(|&b| b as char).collect();
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.nin = 1;
    gs.chroms = vec![format!("{raw_chrom}\0ignored")];
    gs.nchrom = 1;
    gs.cell_tag = Some(format!("{raw_tag}\0ignored"));
    gs.umi_tag = Some(raw_tag);

    let mut out = Vec::new();
    gll_setting_print(&mut out, &gs, &format!("{raw_prefix}\0ignored"));
    assert!(out
        .windows(b">\xfenum of input files = 1\n".len())
        .any(|w| w == b">\xfenum of input files = 1\n"));
    assert!(out
        .windows(b">\xfe1 chroms: sq\xff \n".len())
        .any(|w| w == b">\xfe1 chroms: sq\xff \n"));
    assert!(out
        .windows(b">\xfecell-tag = C\xfd, umi-tag = C\xfd\n".len())
        .any(|w| w == b">\xfecell-tag = C\xfd, umi-tag = C\xfd\n"));
}

#[test]
fn gll_setting_free_and_str_arr_destroy_clear_owned_fields_like_c() {
    let mut values = vec!["a".to_string(), "b".to_string(), "c".to_string()];
    str_arr_destroy(&mut values, 2);
    assert_eq!(values, vec!["", "", "c"]);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fn_file = Some(PathBuf::from("inputs.txt"));
    gs.in_fns = vec![PathBuf::from("a.bam")];
    gs.in_fns_present = true;
    gs.out_dir = Some(PathBuf::from("out"));
    gs.out_vcf_base = Some(jf_init());
    gs.out_samples = Some(jf_init());
    gs.snp_list_file = Some(PathBuf::from("sites.vcf"));
    gs.pl = vec![snp_t::default()];
    gs.targets = Some(Regidx::new(vec![snp_t::default(); 3]));
    gs.barcode_file = Some(PathBuf::from("barcodes.tsv"));
    gs.barcodes = vec!["cell".to_string()];
    gs.barcodes_present = true;
    gs.sid_list_file = Some(PathBuf::from("samples.tsv"));
    gs.sample_ids = vec!["sample".to_string()];
    gs.sample_ids_present = true;
    gs.refseq_file = Some(PathBuf::from("ref.fa"));
    gs.chroms = vec!["chr1".to_string()];
    gs.chroms_present = true;
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = Some("UB".to_string());
    gs.tp = Some(thpool_init(1).unwrap());

    gll_setting_free(&mut gs);

    assert!(gs.in_fn_file.is_none());
    assert!(gs.in_fns.is_empty());
    assert!(!gs.in_fns_present);
    assert!(gs.out_dir.is_none());
    assert!(gs.out_vcf_base.is_none());
    assert!(gs.out_samples.is_none());
    assert!(gs.snp_list_file.is_none());
    assert!(gs.pl.is_empty());
    assert!(gs.targets.is_none());
    assert!(gs.barcode_file.is_none());
    assert!(gs.barcodes.is_empty());
    assert!(!gs.barcodes_present);
    assert!(gs.sid_list_file.is_none());
    assert!(gs.sample_ids.is_empty());
    assert!(!gs.sample_ids_present);
    assert!(gs.refseq_file.is_none());
    assert!(gs.chroms.is_empty());
    assert!(!gs.chroms_present);
    assert!(gs.cell_tag.is_none());
    assert!(gs.umi_tag.is_none());
    assert!(gs.tp.is_none());
}

#[test]
fn csp_sam_header_helpers_match_chr_alias_and_kstring_append_like_c() {
    let hdr = BamHeader {
        reference_names: vec!["1".to_string(), "chr2".to_string()],
    };

    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(csp_sam_hdr_name2id(&hdr, "chr1", &mut s), 0);
    assert_eq!(s.s, "prefix:");

    assert_eq!(csp_sam_hdr_name2id(&hdr, "2", &mut s), -1);
    assert_eq!(s.s, "prefix:chr2");

    let mut s = KString::default();
    assert_eq!(csp_fmt_chr_name("chr1", &hdr, &mut s), Some("1"));

    let mut s = KString::default();
    assert_eq!(csp_fmt_chr_name("2", &hdr, &mut s), Some("chr2"));
    assert_eq!(s.s, "chr2");

    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(csp_sam_hdr_name2id(&hdr, "chr1\0ignored", &mut s), 0);
    assert_eq!(s.s, "prefix:");

    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(csp_sam_hdr_name2id(&hdr, "2\0ignored", &mut s), -1);
    assert_eq!(s.s, "prefix:chr2");

    let mut s = KString::default();
    assert_eq!(csp_fmt_chr_name("2\0ignored", &hdr, &mut s), Some("chr2"));
}

#[test]
fn csp_sam_hdr_name2id_preserves_raw_name_bytes_before_nul_like_c() {
    let raw: String = [b's', b'q', 0xff].iter().map(|&b| b as char).collect();
    let hdr = BamHeader {
        reference_names: vec![format!("chr{raw}")],
    };
    let mut s = KString::default();

    assert_eq!(
        csp_sam_hdr_name2id(&hdr, &format!("{raw}\0ignored"), &mut s),
        0
    );
    let mirrored: Vec<u8> = s.s.chars().map(|c| c as u8).collect();
    assert_eq!(mirrored, b"chrsq\xff");
}

#[test]
fn csp_mplp_print_formats_summary_and_sample_groups_like_c() {
    let mut mplp = csp_mplp_init();
    assert_eq!(
        csp_mplp_set_sg(&mut mplp, &["s0".to_string(), "s1".to_string()], 2),
        0
    );
    mplp.ref_idx = 0;
    mplp.alt_idx = 1;
    mplp.inf_rid = 2;
    mplp.inf_aid = 3;
    mplp.tc = 7;
    mplp.bc = [1, 2, 3, 0, 1];
    mplp.hsg.get_mut("s0").unwrap().tc = 4;

    let mut out = Vec::new();
    csp_mplp_print_(&mut out, &mplp, ">\0ignored");
    assert_eq!(
        String::from_utf8(out).unwrap(),
        ">ref_idx = 0, alt_idx = 1\n>inf_rid = 2, inf_aid = 3\n>total base count = 7\n>base count (A/C/G/T/N): 1 2 3 0 1\n>num of sample group = 2\n"
    );

    let mut out = Vec::new();
    csp_mplp_print(&mut out, &mplp, ">\0ignored");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">SG-0 = s0:\n"));
    assert!(text.contains(">\ttotal read count = 4\n"));
    assert!(text.contains(">SG-1 = s1:\n"));
    assert!(!text.contains("ignored"));

    mplp.hsg_iter[0] = "s0\0ignored".to_string();
    mplp.hsg.insert("s0\0ignored", csp_plp_t::default());
    let mut out = Vec::new();
    csp_mplp_print(&mut out, &mplp, ">");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">SG-0 = s0:\n"));
    assert!(!text.contains("ignored"));

    mplp.hsg_iter.push("extra".to_string());
    mplp.hsg.insert("extra", csp_plp_t::default());
    mplp.nsg = 1;
    let mut out = Vec::new();
    csp_mplp_print(&mut out, &mplp, ">");
    let text = String::from_utf8(out).unwrap();
    assert!(text.contains(">SG-0 = s0:\n"));
    assert!(!text.contains(">SG-1 = s1:\n"));
    assert!(!text.contains("extra"));
}

#[test]
fn csp_mplp_print_preserves_raw_prefix_and_group_name_bytes_like_fprintf() {
    let raw_prefix: String = [b'>', 0xfe].iter().map(|&b| b as char).collect();
    let raw_name: String = [b's', 0xff].iter().map(|&b| b as char).collect();
    let mut mplp = csp_mplp_init();
    assert_eq!(
        csp_mplp_set_sg(&mut mplp, std::slice::from_ref(&raw_name), 1),
        0
    );
    mplp.hsg.get_mut(&raw_name).unwrap().tc = 5;

    let mut out = Vec::new();
    csp_mplp_print(&mut out, &mplp, &format!("{raw_prefix}\0ignored"));
    assert!(out
        .windows(b">\xferef_idx = 0, alt_idx = 0\n".len())
        .any(|w| w == b">\xferef_idx = 0, alt_idx = 0\n"));
    assert!(out
        .windows(b">\xfeSG-0 = s\xff:\n".len())
        .any(|w| w == b">\xfeSG-0 = s\xff:\n"));
    assert!(out
        .windows(b">\xfe\ttotal read count = 5\n".len())
        .any(|w| w == b">\xfe\ttotal read count = 5\n"));
}

#[test]
fn csp_mplp_str_mtx_formatters_emit_c_matrix_lines() {
    let mut mplp = csp_mplp_init();
    let samples = vec!["s0".to_string(), "s1".to_string()];
    assert_eq!(csp_mplp_set_sg(&mut mplp, &samples, 2), 0);
    {
        let p0 = mplp.hsg.get_mut("s0").unwrap();
        p0.ad = 3;
        p0.dp = 0;
        p0.oth = 9;
    }
    {
        let p1 = mplp.hsg.get_mut("s1").unwrap();
        p1.ad = 0;
        p1.dp = 4;
        p1.oth = 0;
    }

    let mut ad = KString::default();
    let mut dp = KString::default();
    let mut oth = KString::default();
    assert_eq!(csp_mplp_str_mtx(&mplp, &mut ad, &mut dp, &mut oth, 11), 0);
    assert_eq!(ad.s, "11\t1\t3\n");
    assert_eq!(dp.s, "11\t2\t4\n");
    assert_eq!(oth.s, "11\t1\t9\n");

    ad.s.clear();
    dp.s.clear();
    oth.s.clear();
    assert_eq!(csp_mplp_str_mtx(&mplp, &mut ad, &mut dp, &mut oth, 12), 0);
    assert_eq!(ad.s, "12\t1\t3\n");
    assert_eq!(dp.s, "12\t2\t4\n");
    assert_eq!(oth.s, "12\t1\t9\n");

    ad.s.clear();
    dp.s.clear();
    oth.s.clear();
    assert_eq!(csp_mplp_str_mtx_tmp(&mplp, &mut ad, &mut dp, &mut oth), 0);
    assert_eq!(ad.s, "1\t3\n\n");
    assert_eq!(dp.s, "2\t4\n\n");
    assert_eq!(oth.s, "1\t9\n\n");
}

#[test]
fn csp_mplp_helpers_reject_declared_nsg_past_iterator_instead_of_truncating() {
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s0".to_string()], 1), 0);
    mplp.nsg = 2;
    mplp.hsg.get_mut("s0").unwrap().bc[0] = 1;
    mplp.hsg.get_mut("s0").unwrap().ad = 3;

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["s0".to_string()];
    gs.nsid = 1;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), -1);

    let mut s = KString::default();
    assert_eq!(csp_mplp_str_vcf(&mplp, &mut s), -1);
    assert_eq!(s.s, "");

    let mut out = jf_init();
    assert_eq!(csp_mplp_to_vcf(&mplp, &mut out), -1);
    assert_eq!(String::from_utf8_lossy(&out.buf), "");

    let mut ad = KString::default();
    let mut dp = KString::default();
    let mut oth = KString::default();
    assert_eq!(csp_mplp_str_mtx(&mplp, &mut ad, &mut dp, &mut oth, 1), -1);
    assert_eq!(
        (&ad.s, &dp.s, &oth.s),
        (&String::new(), &String::new(), &String::new())
    );
    assert_eq!(csp_mplp_str_mtx_tmp(&mplp, &mut ad, &mut dp, &mut oth), -1);
    assert_eq!(
        (&ad.s, &dp.s, &oth.s),
        (&String::new(), &String::new(), &String::new())
    );

    let mut fs_ad = jf_init();
    let mut fs_dp = jf_init();
    let mut fs_oth = jf_init();
    assert_eq!(
        csp_mplp_to_mtx(&mplp, &mut fs_ad, &mut fs_dp, &mut fs_oth, 1),
        -1
    );
    assert_eq!(
        (&fs_ad.buf[..], &fs_dp.buf[..], &fs_oth.buf[..]),
        (&b""[..], &b""[..], &b""[..])
    );
}

#[test]
fn csp_get_mtx_helpers_use_c_string_prefix_before_nul() {
    assert_eq!(mtx_ntags, 3);
    assert_eq!(mtx_tags, ["AD", "DP", "OTH"]);
    assert_eq!(csp_get_mtx_fn("AD"), CSP_OUT_MTX_AD);
    assert_eq!(csp_get_mtx_fn("DP"), CSP_OUT_MTX_DP);
    assert_eq!(csp_get_mtx_fn("OTH"), CSP_OUT_MTX_OTH);
    assert_eq!(csp_get_mtx_fn("AD\0tail"), CSP_OUT_MTX_AD);
    assert_eq!(csp_get_mtx_idx("AD\0tail"), 0);
    assert_eq!(csp_get_mtx_idx("DP\0tail"), 1);
    assert_eq!(csp_get_mtx_idx("OTH\0tail"), 2);
    assert_eq!(csp_get_mtx_idx("XX\0AD"), -1);
}

#[test]
fn csp_get_mtx_fn_preserves_raw_tag_bytes_before_nul_like_sprintf() {
    let raw_tag: String = [b'A', 0xff].iter().map(|&b| b as char).collect();
    let path = csp_get_mtx_fn(&format!("{raw_tag}\0ignored"));
    assert_eq!(
        path.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
        b"cellSNP.tag.A\xff.mtx"
    );
    assert_eq!(csp_get_mtx_idx(&raw_tag), -1);
}

#[test]
fn csp_get_mtx_value_func_dispatches_valid_tags_like_c() {
    let mut mplp = csp_mplp_init();
    let mut plp = csp_plp_t {
        ad: 3,
        dp: 7,
        oth: 11,
        ..Default::default()
    };

    assert_eq!(mtx_value_funcs[0](&mut mplp, &mut plp), 3);
    assert_eq!(mtx_value_funcs[1](&mut mplp, &mut plp), 7);
    assert_eq!(mtx_value_funcs[2](&mut mplp, &mut plp), 11);
    assert_eq!(csp_get_mtx_value_func(0).unwrap()(&mut mplp, &mut plp), 3);
    assert_eq!(csp_get_mtx_value_func(1).unwrap()(&mut mplp, &mut plp), 7);
    assert_eq!(csp_get_mtx_value_func(2).unwrap()(&mut mplp, &mut plp), 11);
    assert_eq!(
        csp_get_mtx_value_func(0).unwrap() as usize,
        mtx_value_funcs[0] as usize
    );
    assert_eq!(
        csp_get_mtx_value_func(1).unwrap() as usize,
        mtx_value_funcs[1] as usize
    );
    assert_eq!(
        csp_get_mtx_value_func(2).unwrap() as usize,
        mtx_value_funcs[2] as usize
    );
}

#[test]
fn csp_mplp_to_mtx_writes_tmp_and_final_shapes_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-to-mtx-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut mplp = csp_mplp_init();
    let samples = vec!["s0".to_string(), "s1".to_string()];
    assert_eq!(csp_mplp_set_sg(&mut mplp, &samples, 2), 0);
    {
        let p0 = mplp.hsg.get_mut("s0").unwrap();
        p0.ad = 2;
        p0.dp = 5;
        p0.oth = 0;
    }
    {
        let p1 = mplp.hsg.get_mut("s1").unwrap();
        p1.ad = 0;
        p1.dp = 4;
        p1.oth = 1;
    }

    let ad_path = dir.join("ad.mtx");
    let dp_path = dir.join("dp.mtx");
    let oth_path = dir.join("oth.mtx");
    let mut ad = jfile_t {
        fn_: Some(ad_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut dp = jfile_t {
        fn_: Some(dp_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut oth = jfile_t {
        fn_: Some(oth_path.clone()),
        fm: Some("wb".to_string()),
        is_tmp: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut ad, None), 1);
    assert_eq!(jf_open(&mut dp, None), 1);
    assert_eq!(jf_open(&mut oth, None), 1);
    assert_eq!(csp_mplp_to_mtx(&mplp, &mut ad, &mut dp, &mut oth, 7), 0);
    assert_eq!(jf_close(&mut ad), 0);
    assert_eq!(jf_close(&mut dp), 0);
    assert_eq!(jf_close(&mut oth), 0);

    assert_eq!(std::fs::read_to_string(ad_path).unwrap(), "7\t1\t2\n");
    assert_eq!(
        std::fs::read_to_string(dp_path).unwrap(),
        "7\t1\t5\n7\t2\t4\n"
    );
    assert_eq!(std::fs::read_to_string(oth_path).unwrap(), "2\t1\n\n");

    let ad_path = dir.join("ad-max.mtx");
    let dp_path = dir.join("dp-max.mtx");
    let oth_path = dir.join("oth-max.mtx");
    let mut ad = jfile_t {
        fn_: Some(ad_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut dp = jfile_t {
        fn_: Some(dp_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut oth = jfile_t {
        fn_: Some(oth_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut ad, None), 1);
    assert_eq!(jf_open(&mut dp, None), 1);
    assert_eq!(jf_open(&mut oth, None), 1);
    assert_eq!(csp_mplp_to_mtx(&mplp, &mut ad, &mut dp, &mut oth, 12), 0);
    assert_eq!(jf_close(&mut ad), 0);
    assert_eq!(jf_close(&mut dp), 0);
    assert_eq!(jf_close(&mut oth), 0);
    assert_eq!(std::fs::read_to_string(ad_path).unwrap(), "12\t1\t2\n");
    assert_eq!(
        std::fs::read_to_string(dp_path).unwrap(),
        "12\t1\t5\n12\t2\t4\n"
    );
    assert_eq!(std::fs::read_to_string(oth_path).unwrap(), "12\t2\t1\n");
}

#[test]
fn snp_reset_clears_fields_but_biallele_reset_is_noop_like_c() {
    let mut snp = snp_t {
        chr: Some("chr1".to_string()),
        pos: 42,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    snp_reset(&mut snp);
    assert!(snp.chr.is_none());
    assert_eq!(snp.pos, 0);
    assert_eq!(snp.ref_, 0);
    assert_eq!(snp.alt, 0);

    let mut ale = biallele_t {
        ref_: b'C' as i8,
        alt: b'T' as i8,
    };
    biallele_reset(&mut ale);
    assert_eq!(ale.ref_, b'C' as i8);
    assert_eq!(ale.alt, b'T' as i8);
}

#[test]
fn join_path_uses_c_string_concatenation_rules() {
    assert_eq!(join_path("", "x"), None);
    assert_eq!(
        join_path("/tmp/out", "a.vcf").unwrap(),
        std::path::PathBuf::from("/tmp/out/a.vcf")
    );
    assert_eq!(
        join_path("/tmp/out/", "a.vcf").unwrap(),
        std::path::PathBuf::from("/tmp/out/a.vcf")
    );
    assert_eq!(
        join_path("/tmp/out", "/abs.vcf").unwrap(),
        std::path::PathBuf::from("/tmp/out//abs.vcf")
    );
    assert_eq!(
        join_path("/tmp/out", "").unwrap(),
        std::path::PathBuf::from("/tmp/out/")
    );
    assert_eq!(
        join_path("/tmp/out\0ignored", "a.vcf\0ignored").unwrap(),
        std::path::PathBuf::from("/tmp/out/a.vcf")
    );
}

#[test]
#[cfg(unix)]
fn join_path_preserves_raw_non_utf8_bytes_like_c_path_concat() {
    let p1: String = b"/tmp/out_\xff".iter().map(|&b| b as char).collect();
    let p2: String = b"file_\xfe.txt".iter().map(|&b| b as char).collect();
    let joined = join_path(&p1, &format!("{p2}\0ignored")).unwrap();
    assert_eq!(
        joined.as_os_str().as_bytes(),
        b"/tmp/out_\xff/file_\xfe.txt"
    );
}

#[test]
fn format_fn_appends_to_kstring_only_for_zip_like_c() {
    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(
        format_fn("out.vcf", 1, &mut s).as_deref(),
        Some("prefix:out.vcf.gz")
    );
    assert_eq!(s.s, "prefix:out.vcf.gz");

    let mut s = KString {
        s: "unchanged".to_string(),
    };
    assert_eq!(format_fn("out.vcf", 0, &mut s).as_deref(), Some("out.vcf"));
    assert_eq!(s.s, "unchanged");

    let mut s = KString::default();
    assert_eq!(
        format_fn("out.vcf\0ignored", 1, &mut s).as_deref(),
        Some("out.vcf.gz")
    );
    assert_eq!(s.s, "out.vcf.gz");
}

#[test]
fn format_fn_preserves_raw_byte_mirror_before_nul_like_c_sprintf() {
    let raw: String = b"out_\xff.vcf".iter().map(|&b| b as char).collect();
    let mut s = KString {
        s: "prefix:".to_string(),
    };

    let path = format_fn(&format!("{raw}\0ignored"), 1, &mut s).unwrap();
    assert_eq!(
        s.s.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
        b"prefix:out_\xff.vcf.gz"
    );
    assert_eq!(
        path.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
        b"prefix:out_\xff.vcf.gz"
    );
}

#[test]
fn merge_files_returns_number_of_inputs_merged_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-files-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let in0 = dir.join("in0.txt");
    let in1 = dir.join("in1.txt");
    let missing = dir.join("missing.txt");
    let out = dir.join("out.txt");
    std::fs::write(&in0, "A").unwrap();
    std::fs::write(&in1, "B").unwrap();

    assert_eq!(
        merge_files(&[in0.clone(), in1.clone()], 2, &out.to_string_lossy()),
        2
    );
    assert_eq!(std::fs::read_to_string(&out).unwrap(), "AB");

    assert_eq!(
        merge_files(&[in0, missing, in1], 3, &out.to_string_lossy()),
        1
    );
    assert_eq!(std::fs::read_to_string(out).unwrap(), "A");
}

#[test]
fn merge_files_uses_c_string_paths_before_nul_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-files-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let in0 = dir.join("in0.txt");
    let out = dir.join("out.txt");
    std::fs::write(&in0, "A").unwrap();

    let in0_nul = PathBuf::from(format!("{}\0ignored", in0.to_string_lossy()));
    let out_nul = format!("{}\0ignored", out.to_string_lossy());
    assert_eq!(merge_files(&[in0_nul], 1, &out_nul), 1);
    assert_eq!(std::fs::read_to_string(out).unwrap(), "A");
}

#[test]
#[cfg(unix)]
fn merge_files_preserves_raw_non_utf8_paths_like_c_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-files-raw-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let in0 = dir.join(std::ffi::OsString::from_vec(b"in_\xff.txt".to_vec()));
    let out = dir.join(std::ffi::OsString::from_vec(b"out_\xfe.txt".to_vec()));
    std::fs::write(&in0, "A").unwrap();
    let out_raw: String = out
        .as_os_str()
        .as_bytes()
        .iter()
        .map(|&b| b as char)
        .collect();

    assert_eq!(merge_files(&[in0], 1, &out_raw), 1);
    assert_eq!(std::fs::read_to_string(out).unwrap(), "A");
}

#[test]
fn remove_file_and_remove_files_return_removed_count_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-remove-files-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let f0 = dir.join("f0");
    let f1 = dir.join("f1");
    let missing = dir.join("missing");
    std::fs::write(&f0, "x").unwrap();
    std::fs::write(&f1, "y").unwrap();

    assert_eq!(remove_file(&missing.to_string_lossy()), 0);
    assert_eq!(remove_file(&f0.to_string_lossy()), 1);
    assert_eq!(remove_file(&f0.to_string_lossy()), 0);
    assert_eq!(
        remove_files(&[f0.clone(), f1.clone(), missing.clone()], 3),
        1
    );
    assert!(!f1.exists());
    assert_eq!(remove_files(&[missing], -1), 0);
    assert_eq!(remove_files(&[], 1), -1);
}

#[test]
fn remove_file_and_jf_remove_use_c_string_path_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-remove-files-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let f0 = dir.join("f0");
    let f1 = dir.join("f1");
    std::fs::write(&f0, "x").unwrap();
    std::fs::write(&f1, "y").unwrap();

    assert_eq!(
        remove_file(&format!("{}\0ignored", f0.to_string_lossy())),
        1
    );
    assert!(!f0.exists());

    let mut jf = jfile_t {
        fn_: Some(PathBuf::from(format!("{}\0ignored", f1.to_string_lossy()))),
        ..jf_init()
    };
    assert_eq!(jf_remove(&mut jf), 1);
    assert!(!f1.exists());
}

#[test]
#[cfg(unix)]
fn remove_file_and_jf_remove_preserve_raw_non_utf8_paths_like_c_unlink() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-remove-files-raw-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let f0 = dir.join(std::ffi::OsString::from_vec(b"f_\xff".to_vec()));
    let f1 = dir.join(std::ffi::OsString::from_vec(b"g_\xfe".to_vec()));
    std::fs::write(&f0, "x").unwrap();
    std::fs::write(&f1, "y").unwrap();
    let f0_raw: String = f0
        .as_os_str()
        .as_bytes()
        .iter()
        .map(|&b| b as char)
        .collect();

    assert_eq!(remove_file(&f0_raw), 1);
    assert!(!f0.exists());

    let mut jf = jfile_t {
        fn_: Some(f1.clone()),
        ..jf_init()
    };
    assert_eq!(jf_remove(&mut jf), 1);
    assert!(!f1.exists());
}

#[test]
fn jf_remove_all_and_tmp_file_helpers_return_removed_count_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-tmp-files-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let base = dir.join("out.mtx");
    let fs = jfile_t {
        fn_: Some(base.clone()),
        ..jf_init()
    };

    let tmp = create_tmp_files(&fs, 3, 1);
    assert_eq!(tmp.len(), 3);
    for (i, f) in tmp.iter().enumerate() {
        assert_eq!(
            f.fn_.as_ref().unwrap(),
            &PathBuf::from(format!("{}.{}", base.to_string_lossy(), i))
        );
        assert_eq!(f.fm.as_deref(), Some("wb"));
        assert!(f.is_zip);
        assert!(f.is_tmp);
        if i != 1 {
            std::fs::write(f.fn_.as_ref().unwrap(), "x").unwrap();
        }
    }
    assert_eq!(destroy_tmp_files(tmp, 3), 2);

    let f0 = dir.join("f0");
    let f1 = dir.join("f1");
    std::fs::write(&f0, "x").unwrap();
    std::fs::write(&f1, "y").unwrap();
    let mut fs = vec![
        jfile_t {
            fn_: Some(f0.clone()),
            ..jf_init()
        },
        jfile_t {
            fn_: Some(f1.clone()),
            ..jf_init()
        },
    ];
    assert_eq!(jf_remove_all(&mut fs, 1), 1);
    assert!(!f0.exists());
    assert!(f1.exists());
    assert_eq!(jf_remove_all(&mut fs, 3), -1);
}

#[test]
fn output_headers_returns_c_error_codes_and_closes_file() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-output-headers-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let ok_path = dir.join("ok.txt");
    let bad_path = dir.join("bad.txt");

    let mut ok = jfile_t {
        fn_: Some(ok_path.clone()),
        ..jf_init()
    };
    assert_eq!(output_headers(&mut ok, "wb", "abc\n", 4), 0);
    assert_eq!(jf_isopen(&ok), 0);
    assert_eq!(std::fs::read_to_string(ok_path).unwrap(), "abc\n");

    let mut bad = jfile_t {
        fn_: Some(bad_path.clone()),
        ..jf_init()
    };
    assert_eq!(output_headers(&mut bad, "wb", "abc\n", 5), -2);
    assert_eq!(jf_isopen(&bad), 0);

    let raw_path = dir.join("raw.txt");
    let raw: String = [b'h', 0xff, b'\n'].iter().map(|&b| b as char).collect();
    let mut raw_file = jfile_t {
        fn_: Some(raw_path.clone()),
        ..jf_init()
    };
    assert_eq!(output_headers(&mut raw_file, "wb", &raw, 3), 0);
    assert_eq!(std::fs::read(raw_path).unwrap(), b"h\xff\n");
}

#[test]
fn jf_open_returns_zero_when_already_open_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-jf-open-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("open.txt");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("abc", &mut f), 3);
    assert_eq!(jf_open(&mut f, Some("wb")), 0);
    assert_eq!(jf_puts("def", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(path).unwrap(), "abcdef");
}

#[test]
fn jf_open_honors_explicit_mode_over_default_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-mode-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mode.txt");
    std::fs::write(&path, "seed").unwrap();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("rb".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, Some("ab")), 1);
    assert_eq!(jf_puts("tail", &mut f), 4);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(path).unwrap(), "seedtail");
}

#[test]
fn jf_open_plus_modes_allow_c_style_update_access() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-plus-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("plus.txt");
    std::fs::write(&path, "seed").unwrap();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("r+".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("X", &mut f), 1);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "Xeed");

    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("w+".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("new", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(path).unwrap(), "new");
}

#[test]
fn jf_open_x_write_mode_fails_when_file_exists_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-exclusive-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("existing.txt");
    std::fs::write(&path, b"old").unwrap();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wbx".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), -1);
    assert!(!f.is_open);
    assert_eq!(std::fs::read(path).unwrap(), b"old");
}

#[test]
fn jf_open_x_append_mode_fails_when_file_exists_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-append-exclusive-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let existing = dir.join("existing.txt");
    std::fs::write(&existing, b"old").unwrap();
    let mut f = jfile_t {
        fn_: Some(existing.clone()),
        fm: Some("abx".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), -1);
    assert!(!f.is_open);
    assert_eq!(std::fs::read(&existing).unwrap(), b"old");

    let new_path = dir.join("new.txt");
    let mut f = jfile_t {
        fn_: Some(new_path.clone()),
        fm: Some("abx".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("new", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(new_path).unwrap(), b"new");
}

#[test]
fn jf_open_uses_c_string_path_before_nul_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("nul.txt");
    let mut f = jfile_t {
        fn_: Some(PathBuf::from(format!(
            "{}\0ignored",
            path.to_string_lossy()
        ))),
        fm: Some("wb".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("abc", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(path).unwrap(), "abc");
}

#[test]
fn jf_open_uses_c_string_mode_before_nul_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-mode-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let missing = dir.join("missing.txt");
    let mut f = jfile_t {
        fn_: Some(missing.clone()),
        fm: Some("r\0w".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), -1);
    assert!(!missing.exists());

    let path = dir.join("mode.txt");
    std::fs::write(&path, "seed").unwrap();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, Some("w\0a")), 1);
    assert_eq!(jf_puts("x", &mut f), 1);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read_to_string(path).unwrap(), "x");
}

#[test]
fn jf_open_rejects_empty_or_flag_only_modes_like_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-invalid-mode-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mode.txt");
    std::fs::write(&path, "seed").unwrap();

    for mode in ["", "b", "t", "+", "br", "+r"] {
        let mut f = jfile_t {
            fn_: Some(path.clone()),
            fm: Some(mode.to_string()),
            ..jf_init()
        };
        assert_eq!(jf_open(&mut f, None), -1, "mode {mode:?}");
        assert_eq!(jf_isopen(&f), 0);
    }
    assert_eq!(std::fs::read_to_string(path).unwrap(), "seed");
}

#[test]
fn csp_mplp_set_sg_matches_duplicate_and_repeat_call_behavior() {
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &[], 0), -1);
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s0".to_string()], -1), -1);
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["".to_string()], 1), 0);
    assert_eq!(mplp.hsg_iter, vec!["".to_string()]);
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["".to_string()], 1), -2);

    let mut mplp = csp_mplp_init();
    assert_eq!(
        csp_mplp_set_sg(&mut mplp, &["s0".to_string(), "s0".to_string()], 2),
        -2
    );

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s0".to_string()], 1), 0);
    assert_eq!(mplp.nsg, 1);
    assert_eq!(mplp.hsg_iter, vec!["s0".to_string()]);
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s1".to_string()], 1), 0);
    assert_eq!(mplp.nsg, 1);
    assert_eq!(mplp.hsg_iter, vec!["s1".to_string()]);
    assert!(mplp.hsg.contains_key("s0"));
    assert!(mplp.hsg.contains_key("s1"));
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s1".to_string()], 1), -2);

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s0\0tail".to_string()], 1), 0);
    assert_eq!(mplp.hsg_iter, vec!["s0".to_string()]);
    assert!(mplp.hsg.contains_key("s0"));
    assert!(mplp.hsg.contains_key("s0\0tail"));
    assert_eq!(
        csp_mplp_set_sg(&mut mplp, &["s0\0other".to_string()], 1),
        -2
    );

    let mut mplp = csp_mplp_init();
    let raw: String = [b's', 0xff, 0x80, 0, b'x']
        .iter()
        .map(|&b| b as char)
        .collect();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &[raw], 1), 0);
    let key_bytes: Vec<u8> = mplp.hsg_iter[0].chars().map(|c| c as u8).collect();
    assert_eq!(key_bytes, b"s\xff\x80");
    assert!(mplp.hsg.contains_key(&mplp.hsg_iter[0]));
}

#[test]
fn csp_mplp_prepare_rejects_missing_refseq_like_fai_load() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-missing-refseq-{}",
        std::process::id()
    ));
    let missing = dir.join("missing.fa");
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(missing);

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), -1);
}

#[test]
fn csp_mplp_prepare_reinitializes_sample_group_map_like_c_assignment() {
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["old".to_string()], 1), 0);
    mplp.hsg.get_mut("old").unwrap().tc = 9;

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["old".to_string()];
    gs.sample_ids_present = true;
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;

    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(mplp.nsg, 1);
    assert_eq!(mplp.hsg_iter, vec!["old".to_string()]);
    assert_eq!(mplp.hsg.get("old").unwrap().tc, 0);
}

#[test]
fn csp_mplp_get_ref_returns_null_shape_for_missing_chrom_or_position_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-ref-miss-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta = dir.join("ref.fa");
    std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.refseq_file = Some(fasta);

    let mut mplp = csp_mplp_init();
    let mut len = 123;
    assert!(csp_mplp_get_ref(&mut mplp, &mut len).is_none());
    assert_eq!(len, -1);

    mplp.chrom = Some("chr1".to_string());
    mplp.pos = 99;
    len = 123;
    assert!(csp_mplp_get_ref(&mut mplp, &mut len).is_none());
    assert_eq!(len, -1);
}

#[test]
fn csp_mplp_reset_preserves_site_metadata_and_sample_groups_like_c() {
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_set_sg(&mut mplp, &["s0".to_string()], 1), 0);
    mplp.chrom = Some("chr1".to_string());
    mplp.pos = 123;
    mplp.ref_idx = 1;
    mplp.alt_idx = 2;
    mplp.inf_rid = 3;
    mplp.inf_aid = 4;
    mplp.bc = [1, 2, 3, 4, 5];
    mplp.tc = 15;
    mplp.ad = 3;
    mplp.dp = 5;
    mplp.oth = 10;
    mplp.nr_ad = 1;
    mplp.nr_dp = 1;
    mplp.nr_oth = 1;
    mplp.qvec = [1.0, 2.0, 3.0, 4.0];
    {
        let plp = mplp.hsg.get_mut("s0").unwrap();
        plp.bc = [1, 0, 0, 0, 0];
        plp.tc = 1;
        plp.qu[0].push(30);
        plp.qmat[0][0] = 1.0;
        plp.gl[0] = -1.0;
        plp.ngl = 1;
        plp.hug.insert("umi");
    }

    csp_mplp_reset(&mut mplp);
    assert_eq!(mplp.chrom.as_deref(), Some("chr1"));
    assert_eq!(mplp.pos, 123);
    assert_eq!(mplp.ref_idx, 1);
    assert_eq!(mplp.alt_idx, 2);
    assert_eq!(mplp.inf_rid, 3);
    assert_eq!(mplp.inf_aid, 4);
    assert_eq!(mplp.bc, [0; 5]);
    assert_eq!(mplp.tc, 0);
    assert_eq!(mplp.ad, 0);
    assert_eq!(mplp.dp, 0);
    assert_eq!(mplp.oth, 0);
    assert_eq!(mplp.nr_ad, 0);
    assert_eq!(mplp.nr_dp, 0);
    assert_eq!(mplp.nr_oth, 0);
    assert_eq!(mplp.qvec, [0.0; 4]);
    assert_eq!(mplp.hsg_iter, vec!["s0".to_string()]);
    assert_eq!(mplp.nsg, 1);
    let plp = mplp.hsg.get("s0").unwrap();
    assert_eq!(plp.bc, [0; 5]);
    assert_eq!(plp.tc, 0);
    assert!(plp.qu.iter().all(Vec::is_empty));
    assert_eq!(plp.qmat, [[0.0; 4]; 5]);
    assert_eq!(plp.ngl, 0);
    assert!(plp.hug.is_empty());
}

#[test]
fn print_usage_includes_original_optional_sections() {
    let mut buf = Vec::new();
    print_usage(&mut buf);
    let text = String::from_utf8(buf).unwrap();
    assert!(text.contains("Optional arguments:\n"));
    assert!(text.contains("Read filtering:\n"));
    assert!(
        text.contains("  --genotype           If use, do genotyping in addition to counting.\n")
    );
    assert!(text.contains(
        "  --maxDEPTH INT       At a position, read maximally INT reads per input file, to avoid\n"
    ));
    assert!(text.contains(
        "  --inclFLAG STR|INT   Required flags: skip reads with all mask bits unset []\n"
    ));
    assert!(text.contains(
        "  --exclFLAG STR|INT   Filter flags: skip reads with any mask bits set [UNMAP,SECONDARY,QCFAIL\n"
    ));
    assert!(text.contains(
        "https://cellsnp-lite.readthedocs.io/en/latest/main/manual.html#full-parameters\n"
    ));
}

#[test]
fn cli_matches_getopt_no_argument_edge_cases() {
    let argv = vec!["cellsnp-lite".to_string(), "-hignored".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let argv = vec!["cellsnp-lite".to_string(), "-Vignored".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let argv = vec!["cellsnp-lite".to_string(), "--help\0ignored".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let argv = vec!["cellsnp-lite".to_string(), "--gzip=1".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);

    let argv = vec!["cellsnp-lite".to_string(), "--help=1".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);

    let argv = vec!["cellsnp-lite".to_string(), "-".to_string()];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_help_and_version_follow_getopt_parse_order() {
    let argv = vec![
        "cellsnp-lite".to_string(),
        "--bad-option".to_string(),
        "-h".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);

    let argv = vec![
        "cellsnp-lite".to_string(),
        "--bad-option".to_string(),
        "-V".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);

    let argv = vec![
        "cellsnp-lite".to_string(),
        "non-option".to_string(),
        "-h".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let argv = vec![
        "cellsnp-lite".to_string(),
        "--".to_string(),
        "-h".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn merge_mtx_prefixes_site_index_and_counts_records_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-merge-mtx-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.mtx");
    let in0_path = dir.join("part0.mtx");
    let in1_path = dir.join("part1.mtx");
    std::fs::write(&in0_path, "1\t4\n\n2\t5\n").unwrap();
    std::fs::write(&in1_path, "\n3\t6\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut out, None), 1);
    assert_eq!(
        jf_puts(
            "%%MatrixMarket matrix coordinate integer general\n",
            &mut out
        ),
        49
    );
    let mut inputs = vec![
        jfile_t {
            fn_: Some(in0_path),
            ..jf_init()
        },
        jfile_t {
            fn_: Some(in1_path),
            ..jf_init()
        },
    ];
    let mut ns = 0usize;
    let mut nr = 0usize;
    let mut ret = -1;

    assert_eq!(
        merge_mtx(&mut out, &mut inputs, 2, &mut ns, &mut nr, &mut ret),
        2
    );
    assert_eq!(ret, 0);
    assert_eq!(ns, 2);
    assert_eq!(nr, 3);
    assert_eq!(jf_close(&mut out), 0);

    assert_eq!(
        std::fs::read_to_string(out_path).unwrap(),
        "%%MatrixMarket matrix coordinate integer general\n1\t1\t4\n2\t2\t5\n3\t3\t6\n"
    );
}

#[test]
fn merge_mtx_numbers_sites_and_accepts_missing_final_separator() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-mtx-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.mtx");
    let in_path = dir.join("part.mtx");
    std::fs::write(&in_path, b"1\t4\n\n2\t5\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        ..jf_init()
    }];
    let mut ns = 0usize;
    let mut nr = 0usize;
    let mut ret = -1;

    assert_eq!(
        merge_mtx(&mut out, &mut inputs, 1, &mut ns, &mut nr, &mut ret),
        1
    );
    assert_eq!(ret, 0);
    assert_eq!(ns, 1);
    assert_eq!(nr, 2);
    assert_eq!(jf_close(&mut out), 0);
    assert_eq!(std::fs::read(out_path).unwrap(), b"1\t1\t4\n2\t2\t5\n");
}

#[test]
#[cfg(unix)]
fn merge_mtx_preserves_non_utf8_record_bytes_like_printf_percent_s() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-mtx-raw-byte-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.mtx");
    let in_path = dir.join("part.mtx");
    std::fs::write(&in_path, b"1\t\xff\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        ..jf_init()
    }];
    let mut ns = 0usize;
    let mut nr = 0usize;
    let mut ret = -1;

    assert_eq!(
        merge_mtx(&mut out, &mut inputs, 1, &mut ns, &mut nr, &mut ret),
        1
    );
    assert_eq!(ret, 0);
    assert_eq!(ns, 0);
    assert_eq!(nr, 1);
    assert_eq!(jf_close(&mut out), 0);
    assert_eq!(std::fs::read(out_path).unwrap(), b"1\t1\t\xff\n");
}

#[test]
fn merge_mtx_rejects_declared_input_count_past_slice_instead_of_truncating() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-mtx-count-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.mtx");
    let in_path = dir.join("part.mtx");
    std::fs::write(&in_path, "1\t4\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        ..jf_init()
    }];
    let mut ns = 0usize;
    let mut nr = 0usize;
    let mut ret = -1;

    assert_eq!(
        merge_mtx(&mut out, &mut inputs, 2, &mut ns, &mut nr, &mut ret),
        0
    );
    assert_eq!(ret, -2);
    assert_eq!((ns, nr), (0, 0));
    assert_eq!(jf_isopen(&out), 0);
}

#[test]
fn merge_vcf_copies_input_bytes_in_order() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-merge-vcf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.vcf");
    let in0_path = dir.join("part0.vcf");
    let in1_path = dir.join("part1.vcf");
    std::fs::write(&in0_path, "a\nb\n").unwrap();
    std::fs::write(&in1_path, "c\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut out, None), 1);
    let mut inputs = vec![
        jfile_t {
            fn_: Some(in0_path),
            ..jf_init()
        },
        jfile_t {
            fn_: Some(in1_path),
            ..jf_init()
        },
    ];
    let mut ret = -1;

    assert_eq!(merge_vcf(&mut out, &mut inputs, 2, &mut ret), 2);
    assert_eq!(ret, 0);
    assert_eq!(jf_close(&mut out), 0);
    assert_eq!(std::fs::read_to_string(out_path).unwrap(), "a\nb\nc\n");
}

#[test]
fn merge_vcf_rejects_declared_input_count_past_slice_instead_of_truncating() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-vcf-count-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.vcf");
    let in_path = dir.join("part.vcf");
    std::fs::write(&in_path, "a\n").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        ..jf_init()
    }];
    let mut ret = -1;

    assert_eq!(merge_vcf(&mut out, &mut inputs, 2, &mut ret), 0);
    assert_eq!(ret, -2);
    assert_eq!(jf_isopen(&out), 0);
}

#[test]
fn merge_vcf_preserves_binary_bytes_like_jf_write() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-vcf-binary-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.vcf");
    let in0_path = dir.join("part0.vcf");
    let in1_path = dir.join("part1.vcf");
    std::fs::write(&in0_path, b"a\xff\0").unwrap();
    std::fs::write(&in1_path, b"\x80z").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    let mut inputs = vec![
        jfile_t {
            fn_: Some(in0_path),
            ..jf_init()
        },
        jfile_t {
            fn_: Some(in1_path),
            ..jf_init()
        },
    ];
    let mut ret = -1;

    assert_eq!(merge_vcf(&mut out, &mut inputs, 2, &mut ret), 2);
    assert_eq!(ret, 0);
    assert_eq!(jf_close(&mut out), 0);
    assert_eq!(std::fs::read(out_path).unwrap(), b"a\xff\0\x80z".to_vec());
}

#[test]
fn merge_vcf_closes_current_input_on_write_failure_like_c_fail_path() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-vcf-write-fail-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.vcf");
    let in_path = dir.join("part0.vcf");
    std::fs::write(&out_path, b"").unwrap();
    std::fs::write(&in_path, b"abc").unwrap();

    let mut out = jfile_t {
        fn_: Some(out_path),
        fm: Some("rb".to_string()),
        ..jf_init()
    };
    jf_set_bufsize(&mut out, 1);
    assert_eq!(jf_open(&mut out, None), 1);
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        ..jf_init()
    }];
    let mut ret = -1;

    assert_eq!(merge_vcf(&mut out, &mut inputs, 1, &mut ret), 0);
    assert_eq!(ret, -2);
    assert_eq!(jf_isopen(&inputs[0]), 0);
    // The lost data is reported again on closing.
    assert_eq!(jf_close(&mut out), EOF);
}

#[test]
fn merge_vcf_reads_and_writes_bgzf_like_jfile_zread() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-vcf-gz-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.vcf.gz");
    let in0_path = dir.join("part0.vcf.gz");
    let in1_path = dir.join("part1.vcf.gz");
    for (path, text) in [(&in0_path, "a\nb\n"), (&in1_path, "c\n")] {
        let mut f = jfile_t {
            fn_: Some(path.clone()),
            fm: Some("wb".to_string()),
            is_zip: true,
            ..jf_init()
        };
        assert_eq!(jf_open(&mut f, None), 1);
        assert_eq!(jf_puts(text, &mut f), text.len() as i32);
        assert_eq!(jf_close(&mut f), 0);
    }

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        is_zip: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut out, None), 1);
    let mut inputs = vec![
        jfile_t {
            fn_: Some(in0_path),
            is_zip: true,
            ..jf_init()
        },
        jfile_t {
            fn_: Some(in1_path),
            is_zip: true,
            ..jf_init()
        },
    ];
    let mut ret = -1;

    assert_eq!(merge_vcf(&mut out, &mut inputs, 2, &mut ret), 2);
    assert_eq!(ret, 0);
    assert_eq!(jf_close(&mut out), 0);

    let file = std::fs::File::open(out_path).unwrap();
    let mut reader = noodles::bgzf::io::Reader::new(file);
    let mut text = String::new();
    reader.read_to_string(&mut text).unwrap();
    assert_eq!(text, "a\nb\nc\n");
}

#[test]
fn merge_mtx_reads_bgzf_lines_like_jfile_zgetln() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-merge-mtx-gz-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let out_path = dir.join("out.mtx");
    let in_path = dir.join("part0.mtx.gz");
    let mut input = jfile_t {
        fn_: Some(in_path.clone()),
        fm: Some("wb".to_string()),
        is_zip: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut input, None), 1);
    assert_eq!(jf_puts("1\t4\n\n2\t5\n", &mut input), 9);
    assert_eq!(jf_close(&mut input), 0);

    let mut out = jfile_t {
        fn_: Some(out_path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut out, None), 1);
    let mut inputs = vec![jfile_t {
        fn_: Some(in_path),
        is_zip: true,
        ..jf_init()
    }];
    let mut ns = 0usize;
    let mut nr = 0usize;
    let mut ret = -1;

    assert_eq!(
        merge_mtx(&mut out, &mut inputs, 1, &mut ns, &mut nr, &mut ret),
        1
    );
    assert_eq!(ret, 0);
    assert_eq!(ns, 1);
    assert_eq!(nr, 2);
    assert_eq!(jf_close(&mut out), 0);
    assert_eq!(
        std::fs::read_to_string(out_path).unwrap(),
        "1\t1\t4\n2\t2\t5\n"
    );
}

#[test]
fn jfile_bgzf_multiple_flushes_read_back_all_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-multiflush-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("multi.gz");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        is_zip: true,
        ..jf_init()
    };
    jf_set_bufsize(&mut f, 4);
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("abc", &mut f), 3);
    assert_eq!(jf_puts("def", &mut f), 3);
    assert_eq!(jf_puts("ghi", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);

    let mut f = jfile_t {
        fn_: Some(path),
        is_zip: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, Some("rb")), 1);
    let mut buf = [0u8; 16];
    assert_eq!(jf_read(&mut f, &mut buf, 16), 9);
    assert_eq!(&buf[..9], b"abcdefghi");
    assert_eq!(jf_close(&mut f), 0);
}

#[test]
fn create_tmp_fs_appends_to_kstring_and_uses_c_string_path_like_c() {
    let fs = jfile_t {
        fn_: Some(PathBuf::from("base\0ignored")),
        ..jf_init()
    };
    let mut s = KString {
        s: "prefix:".to_string(),
    };

    let tmp = create_tmp_fs(&fs, 7, 1, &mut s);

    assert_eq!(s.s, "prefix:base.7");
    assert_eq!(tmp.fn_.as_ref().unwrap().to_string_lossy(), "prefix:base.7");
    assert_eq!(tmp.fm.as_deref(), Some("wb"));
    assert!(tmp.is_zip);
    assert!(tmp.is_tmp);
}

#[test]
#[cfg(unix)]
fn create_tmp_fs_preserves_raw_non_utf8_base_path_like_c_sprintf() {
    let base = PathBuf::from(std::ffi::OsString::from_vec(b"base_\xff".to_vec()));
    let fs = jfile_t {
        fn_: Some(base),
        ..jf_init()
    };
    let mut s = KString {
        s: "prefix_".to_string(),
    };

    let tmp = create_tmp_fs(&fs, 3, 0, &mut s);

    assert_eq!(
        s.s.chars().map(|ch| ch as u8).collect::<Vec<_>>(),
        b"prefix_base_\xff.3"
    );
    assert_eq!(
        tmp.fn_.as_ref().unwrap().as_os_str().as_bytes(),
        b"prefix_base_\xff.3"
    );
    assert_eq!(tmp.fm.as_deref(), Some("wb"));
    assert!(!tmp.is_zip);
    assert!(tmp.is_tmp);
}

#[test]
#[cfg(unix)]
fn jf_open_preserves_raw_non_utf8_path_like_c_fopen() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jf-open-raw-path-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(std::ffi::OsString::from_vec(b"out_\xff.txt".to_vec()));
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };

    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("raw", &mut f), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"raw");
}

#[test]
fn jf_gzgets_rejects_nonpositive_len_like_gzgets() {
    let mut input: &[u8] = b"abc\n";
    let mut buf = [0u8; 8];
    assert!(jf_gzgets(&mut buf, 0, &mut input).is_none());
    assert!(jf_gzgets(&mut buf, -1, &mut input).is_none());
}

#[test]
fn jf_gzgets_preserves_raw_bytes_in_string_mirror_like_c_buffer() {
    let mut input: &[u8] = b"a\xff\nz";
    let mut buf = [0u8; 8];
    let line = jf_gzgets(&mut buf, 8, &mut input).unwrap();
    let mirrored: Vec<u8> = line.chars().map(|c| c as u8).collect();
    assert_eq!(mirrored, b"a\xff\n");
    assert_eq!(buf[3], 0);
}

#[test]
fn jf_bgzf_gets_appends_to_existing_kstring_like_bgzf_getline() {
    let mut input: &[u8] = b"abc\nlast";
    let mut s = KString {
        s: "pre".to_string(),
    };

    assert_eq!(jf_bgzf_gets(&mut input, &mut s), 0);
    assert_eq!(s.s, "preabc");
    assert_eq!(jf_bgzf_gets(&mut input, &mut s), 0);
    assert_eq!(s.s, "preabclast");
    assert_eq!(jf_bgzf_gets(&mut input, &mut s), EOF);
    assert_eq!(s.s, "preabclast");
}

#[test]
fn jf_getln_plain_appends_to_existing_kstring_like_kgetline() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-getln-append-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("input.txt");
    std::fs::write(&path, b"abc\nlast").unwrap();
    let mut f = jfile_t {
        fn_: Some(path),
        fm: Some("rb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    let mut s = KString {
        s: "pre".to_string(),
    };

    assert_eq!(jf_getln(&mut f, &mut s), 0);
    assert_eq!(s.s, "preabc");
    assert_eq!(jf_getln(&mut f, &mut s), 0);
    assert_eq!(s.s, "preabclast");
    assert_eq!(jf_getln(&mut f, &mut s), EOF);
    assert_eq!(s.s, "preabclast");
}

#[test]
fn jf_getln_bgzf_appends_to_existing_kstring_like_bgzf_getline() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-bgzf-getln-append-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("input.txt.gz");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        is_zip: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("abc\nlast", &mut f), 8);
    assert_eq!(jf_close(&mut f), 0);

    let mut f = jfile_t {
        fn_: Some(path),
        fm: Some("rb".to_string()),
        is_zip: true,
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    let mut s = KString {
        s: "pre".to_string(),
    };

    assert_eq!(jf_getln(&mut f, &mut s), 0);
    assert_eq!(s.s, "preabc");
    assert_eq!(jf_getln(&mut f, &mut s), 0);
    assert_eq!(s.s, "preabclast");
    assert_eq!(jf_getln(&mut f, &mut s), EOF);
    assert_eq!(s.s, "preabclast");
}

#[test]
#[cfg(unix)]
fn jf_write_preserves_non_utf8_bytes_like_kputsn() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-binary-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("binary.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("prefix", &mut f), 6);
    assert_eq!(jf_write(&mut f, &[0xff, 0x00, 0x80, b'\n'], 4), 4);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(
        std::fs::read(path).unwrap(),
        b"prefix\xff\x00\x80\n".to_vec()
    );
}

#[test]
fn jf_write_preserves_raw_bytes_in_kstring_mirror_like_kputsn() {
    let mut f = jf_init();
    assert_eq!(jf_write(&mut f, &[b'a', 0xff, 0x80, 0], 4), 4);
    let mirrored: Vec<u8> = f.buf.clone();
    assert_eq!(mirrored, b"a\xff\x80\0");
}

#[test]
fn jf_write_buffers_before_open_like_kputsn() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-preopen-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("preopen.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_puts("prefix", &mut f), 6);
    assert_eq!(jf_write(&mut f, &[0xff, 0x00, b'\n'], 3), 3);
    assert_eq!(jf_isopen(&f), 0);
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"prefix\xff\x00\n".to_vec());
}

#[test]
fn jf_flush_writes_kstring_buffer_as_source_of_truth_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-direct-buffer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("direct-buffer.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    f.buf.extend_from_slice(b"direct");
    f.buf.push(0xff);
    assert_eq!(jf_flush(&mut f), 0);
    assert!(f.buf.is_empty());
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"direct\xff".to_vec());
}

#[test]
fn jf_close_flushes_kstring_buffer_even_without_write_mirror_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-close-direct-buffer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("close-direct-buffer.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    f.buf.extend_from_slice(b"close");
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"close".to_vec());
}

#[test]
fn jf_putc_auto_flushes_based_on_kstring_buffer_length_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-direct-threshold-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("direct-threshold.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    jf_set_bufsize(&mut f, 4);
    assert_eq!(jf_open(&mut f, None), 1);
    f.buf.extend_from_slice(b"abc");
    assert_eq!(jf_putc(b'D' as i32, &mut f), b'D' as i32);
    assert!(f.buf.is_empty());
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"abcD".to_vec());
}

#[test]
fn jf_putc_counts_raw_mirrored_bytes_not_utf8_width_for_flush_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-raw-threshold-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("raw-threshold.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    jf_set_bufsize(&mut f, 2);
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_putc(0xff, &mut f), 0xff);
    assert_eq!(f.buf.len(), 1);
    assert_eq!(jf_putc(0x80, &mut f), 0x80);
    assert!(f.buf.is_empty());
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"\xff\x80".to_vec());
}

#[test]
fn jf_write_flushes_mixed_buffer_as_raw_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-mixed-flush-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mixed.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    jf_set_bufsize(&mut f, 8);
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("abcdef", &mut f), 6);
    assert_eq!(jf_write(&mut f, &[0xff, 0x80, b'Z'], 3), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"abcdef\xff\x80Z".to_vec());
}

#[test]
fn jf_putc_preserves_single_non_ascii_byte_like_kputc() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-putc-byte-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("putc.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_putc(b'A' as i32, &mut f), b'A' as i32);
    assert_eq!(jf_putc(0xff, &mut f), 0xff);
    assert_eq!(jf_putc_(0x80, &mut f), 1);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), vec![b'A', 0xff, 0x80]);
}

#[test]
fn jf_putc_truncates_int_to_single_byte_like_kputc() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-putc-trunc-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("putc-trunc.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_putc(-1, &mut f), 0xff);
    assert_eq!(jf_putc(0x123, &mut f), 0x23);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), vec![0xff, 0x23]);
}

#[test]
fn jf_puts_stops_at_nul_like_kputs() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-puts-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("puts-nul.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts("ab\0cd", &mut f), 2);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"ab".to_vec());
}

#[test]
fn jf_puts_preserves_raw_byte_mirror_like_kputs() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-puts-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("puts-raw.bin");
    let raw: String = [b'a', 0xff, 0x80, b'b']
        .iter()
        .map(|&b| b as char)
        .collect();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_puts(&format!("{raw}\0tail"), &mut f), 4);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"a\xff\x80b".to_vec());
}

#[test]
fn jf_printf_stops_format_at_nul_like_kvsprintf() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-printf-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("printf-nul.bin");
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_printf(&mut f, "ab\0cd"), 2);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"ab".to_vec());
}

#[test]
fn jf_printf_preserves_raw_byte_mirror_like_kvsprintf() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-jfile-printf-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("printf-raw.bin");
    let raw: String = [b'x', 0xfe, 0x81].iter().map(|&b| b as char).collect();
    let mut f = jfile_t {
        fn_: Some(path.clone()),
        fm: Some("wb".to_string()),
        ..jf_init()
    };
    assert_eq!(jf_open(&mut f, None), 1);
    assert_eq!(jf_printf(&mut f, &format!("{raw}\0tail")), 3);
    assert_eq!(jf_close(&mut f), 0);
    assert_eq!(std::fs::read(path).unwrap(), b"x\xfe\x81".to_vec());
}

#[test]
fn rewrite_mtx_writes_dimensions_after_comments_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-mtx-comments-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("matrix.mtx");
    std::fs::write(
        &path,
        "%%MatrixMarket matrix coordinate integer general\n% comment\n1\t1\t7\n",
    )
    .unwrap();

    let mut fs = jfile_t {
        fn_: Some(path.clone()),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut fs, 3, 2, 1), 0);
    assert_eq!(
        std::fs::read_to_string(path).unwrap(),
        "%%MatrixMarket matrix coordinate integer general\n% comment\n3\t2\t1\n1\t1\t7\n"
    );
}

#[test]
fn rewrite_mtx_preserves_raw_comment_and_first_record_bytes_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-mtx-raw-byte-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("matrix.mtx");
    std::fs::write(&path, b"%%MatrixMarket\xff\n% note\n1\t\x80\n").unwrap();

    let mut fs = jfile_t {
        fn_: Some(path.clone()),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut fs, 3, 2, 1), 0);
    assert_eq!(
        std::fs::read(path).unwrap(),
        b"%%MatrixMarket\xff\n% note\n3\t2\t1\n1\t\x80\n"
    );
}

#[test]
fn rewrite_mtx_uses_c_string_output_path_for_final_rename() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-mtx-nul-path-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("matrix.mtx");
    std::fs::write(
        &path,
        "%%MatrixMarket matrix coordinate integer general\n1\t1\t7\n",
    )
    .unwrap();

    let mut fs = jfile_t {
        fn_: Some(PathBuf::from(format!(
            "{}\0ignored",
            path.to_string_lossy()
        ))),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut fs, 3, 2, 1), 0);
    assert_eq!(
        std::fs::read_to_string(path).unwrap(),
        "%%MatrixMarket matrix coordinate integer general\n3\t2\t1\n1\t1\t7\n"
    );
}

#[test]
fn rewrite_mtx_rejects_empty_input_when_records_expected_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-mtx-empty-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let empty_path = dir.join("empty.mtx");
    let comments_path = dir.join("comments.mtx");
    std::fs::write(&empty_path, "").unwrap();
    std::fs::write(
        &comments_path,
        "%%MatrixMarket matrix coordinate integer general\n% comment\n",
    )
    .unwrap();

    let mut empty = jfile_t {
        fn_: Some(empty_path),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut empty, 1, 1, 1), 1);

    let mut comments = jfile_t {
        fn_: Some(comments_path),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut comments, 1, 1, 1), 1);
}

#[test]
fn rewrite_mtx_with_zero_records_drops_all_records() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-mtx-zero-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("matrix.mtx");
    std::fs::write(
        &path,
        "%%MatrixMarket matrix coordinate integer general\n1\t1\t7\n2\t2\t8\n",
    )
    .unwrap();

    let mut fs = jfile_t {
        fn_: Some(path.clone()),
        ..jf_init()
    };
    assert_eq!(rewrite_mtx(&mut fs, 5, 3, 0), 0);
    assert_eq!(
        std::fs::read_to_string(path).unwrap(),
        "%%MatrixMarket matrix coordinate integer general\n5\t3\t0\n"
    );
}

#[test]
fn reads_bundled_bgzf_vcf_snplist() {
    // Only in the original, which is not a part of this repository.
    if !std::path::Path::new("cellsnp-lite/data").is_dir() {
        skipped("the original program");
        return;
    }
    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(
        "cellsnp-lite/data/csp_mode1.base.chr2.vcf.gz",
        &mut pl,
        &mut ret,
        0,
    );
    assert_eq!(ret, 0);
    assert!(n > 0);
    assert_eq!(n, pl.len());
    assert!(pl.iter().all(|s| s.chr.is_some()));
}

#[test]
fn reads_full_bundled_cellsnp_vcf_snplist_real_data() {
    // Only in the original, which is not a part of this repository.
    if !std::path::Path::new("cellsnp-lite/data").is_dir() {
        skipped("the original program");
        return;
    }
    let mut pl = snplist_t::default();
    let mut ret = -1;
    let n = get_snplist_from_vcf(
        "cellsnp-lite/data/csp_mode1/cellSNP.base.vcf.gz",
        &mut pl,
        &mut ret,
        0,
    );

    assert_eq!(ret, 0);
    assert_eq!(n, 798);
    assert_eq!(pl.len(), 798);
    assert_eq!(pl[0].chr.as_deref(), Some("1"));
    assert_eq!(pl[0].pos, 949607);
    assert_eq!(pl[0].ref_, b'G' as i8);
    assert_eq!(pl[0].alt, b'A' as i8);
    assert_eq!(pl[797].chr.as_deref(), Some("X"));
    assert_eq!(pl[797].pos, 153706263);
    assert_eq!(pl[797].ref_, b'C' as i8);
    assert_eq!(pl[797].alt, b'G' as i8);
}

#[test]
fn rewrite_mtx_on_full_bundled_matrix_keeps_old_dimensions_as_first_record_like_c() {
    // Only in the original, which is not a part of this repository.
    if !std::path::Path::new("cellsnp-lite/data").is_dir() {
        skipped("the original program");
        return;
    }
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-rewrite-real-mtx-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let src = PathBuf::from("cellsnp-lite/data/csp_mode1/cellSNP.tag.AD.mtx");
    let dst = dir.join("cellSNP.tag.AD.mtx");
    std::fs::copy(&src, &dst).unwrap();

    let mut fs = jfile_t {
        fn_: Some(dst.clone()),
        fm: Some("rb".to_string()),
        ..jf_init()
    };

    assert_eq!(rewrite_mtx(&mut fs, 798, 400, 16949), 0);
    let text = std::fs::read_to_string(dst).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("%%MatrixMarket matrix coordinate integer general")
    );
    assert_eq!(lines.next(), Some("%"));
    assert_eq!(lines.next(), Some("798\t400\t16949"));
    assert_eq!(lines.next(), Some("798\t400\t16949"));
    assert_eq!(lines.next(), Some("1\t22\t3"));
    assert_eq!(text.lines().count(), 16953);
}

#[test]
fn reads_plain_gzip_vcf_snplist_like_htslib() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-gzip-vcf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf.gz");
    let file = std::fs::File::create(&vcf_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer
        .write_all(
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
        )
        .unwrap();
    writer.finish().unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
}

#[test]
fn reads_plain_vcf_with_gz_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-plain-vcf-gz-name-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf.gz");
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
}

#[test]
fn reads_plain_gzip_vcf_without_gz_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-gzip-vcf-noext-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.data");
    let file = std::fs::File::create(&vcf_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer
        .write_all(
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
        )
        .unwrap();
    writer.finish().unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
}

#[test]
fn reads_bgzf_vcf_without_gz_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-bgzf-vcf-noext-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.data");
    {
        let file = std::fs::File::create(&vcf_path).unwrap();
        let mut writer = noodles::bgzf::io::Writer::new(file);
        writer
            .write_all(
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
            )
            .unwrap();
        writer.finish().unwrap();
    }

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
}

#[test]
fn get_snplist_from_vcf_uses_c_string_path_before_nul_like_hts_open() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-vcf-nul-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(
        &format!("{}\0ignored", vcf_path.to_string_lossy()),
        &mut pl,
        &mut ret,
        0,
    );
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
}

#[test]
fn get_snplist_macro_wrapper_forwards_to_vcf_loader() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-get-snplist-wrapper-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t11\t.\tC\tT\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = snplist_t::default();
    let mut ret = -1;
    let n = get_snplist(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl.len(), 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 10);
    assert_eq!(pl[0].ref_, b'C' as i8);
    assert_eq!(pl[0].alt, b'T' as i8);
}

#[test]
fn get_snplist_from_vcf_uses_c_string_allele_lengths_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-allele-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\0tail\tG\0,C\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
}

#[test]
fn get_snplist_from_vcf_preserves_raw_chrom_bytes_like_htslib_strings() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-chrom-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq\xff\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    let chr_bytes: Vec<u8> = pl[0]
        .chr
        .as_ref()
        .unwrap()
        .chars()
        .map(|c| c as u8)
        .collect();
    assert_eq!(chr_bytes, b"sq\xff");
}

#[test]
fn reads_bcf_snplist_like_htslib() {
    use noodles::core::Position;
    use noodles::vcf::{
        self,
        header::record::value::{map::Contig, Map},
        variant::io::Write as _,
        variant::record_buf::AlternateBases,
    };

    let dir = temp_dir().join(format!("cellsnp-lite-rs-bcf-vcf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bcf_path = dir.join("sites.bcf");

    let header = vcf::Header::builder()
        .add_contig("sq0", Map::<Contig>::new())
        .build();
    let file = std::fs::File::create(&bcf_path).unwrap();
    let mut writer = noodles::bcf::io::Writer::new(file);
    writer.write_header(&header).unwrap();
    let record = vcf::variant::RecordBuf::builder()
        .set_reference_sequence_name("sq0")
        .set_variant_start(Position::try_from(10).unwrap())
        .set_reference_bases("A")
        .set_alternate_bases(AlternateBases::from(vec![String::from("G")]))
        .build();
    writer.write_variant_record(&header, &record).unwrap();
    writer.try_finish().unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&bcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
}

#[test]
fn reads_bcf_snplist_without_bcf_extension_like_hts_open() {
    use noodles::core::Position;
    use noodles::vcf::{
        self,
        header::record::value::{map::Contig, Map},
        variant::io::Write as _,
        variant::record_buf::AlternateBases,
    };

    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-bcf-renamed-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let bcf_path = dir.join("sites.data");

    let header = vcf::Header::builder()
        .add_contig("sq0", Map::<Contig>::new())
        .build();
    let file = std::fs::File::create(&bcf_path).unwrap();
    let mut writer = noodles::bcf::io::Writer::new(file);
    writer.write_header(&header).unwrap();
    let record = vcf::variant::RecordBuf::builder()
        .set_reference_sequence_name("sq0")
        .set_variant_start(Position::try_from(10).unwrap())
        .set_reference_bases("A")
        .set_alternate_bases(AlternateBases::from(vec![String::from("G")]))
        .build();
    writer.write_variant_record(&header, &record).unwrap();
    writer.try_finish().unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&bcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
}

#[test]
fn reads_plain_vcf_with_bcf_extension_like_hts_open() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-vcf-as-bcf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.bcf");
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
}

#[test]
fn get_snplist_from_vcf_skips_non_snv_records_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-vcf-skip-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "sq0\t10\t.\tA\tG\t.\tPASS\t.\n",
            "sq0\t11\t.\tAT\tG\t.\tPASS\t.\n",
            "sq0\t12\t.\tA\tGA\t.\tPASS\t.\n",
            "sq0\t13\t.\tA\tC,G\t.\tPASS\t.\n",
            "sq0\t14\t.\tA\t.\t.\tPASS\t.\n",
        ),
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 1);
    assert_eq!(ret, 0);
    assert_eq!(n, 2);
    assert_eq!(pl.len(), 2);
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
    assert_eq!(pl[1].pos, 13);
    assert_eq!(pl[1].ref_, b'A' as i8);
    assert_eq!(pl[1].alt, b'.' as i8);
}

#[test]
fn get_snplist_from_vcf_marks_nonnumeric_position_missing_like_htslib() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-malformed-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("bad.vcf");
    std::fs::write(
        &vcf_path,
        concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "sq0\t10\t.\tA\tG\t.\tPASS\t.\n",
            "sq0\tbad\t.\tA\tG\t.\tPASS\t.\n",
        ),
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = 123;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(n, 2);
    assert_eq!(pl.len(), 2);
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[1].pos, -1);
    assert_eq!(ret, 0);
}

#[test]
fn get_snplist_from_vcf_marks_non_ascii_position_missing_without_utf8_decode() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-pos-raw-bad-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("bad-pos.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\nsq0\t\xff\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = 123;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(n, 2);
    assert_eq!(pl.len(), 2);
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[1].pos, -1);
    assert_eq!(ret, 0);
}

#[test]
fn get_snplist_from_vcf_marks_nonpositive_position_missing_like_htslib() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-pos-zero-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("pos-nonpositive.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t0\t.\tA\tG\t.\tPASS\t.\nsq0\t-2\t.\tA\tG\t.\tPASS\t.\nsq0\t\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = 123;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(n, 3);
    assert_eq!(
        pl.iter().map(|s| s.pos).collect::<Vec<_>>(),
        vec![-1, -1, -1]
    );
    assert_eq!(ret, 0);
}

#[test]
fn get_snplist_from_vcf_accepts_crlf_five_column_records_like_htslib() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-crlf-five-col-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\r\n#CHROM\tPOS\tID\tREF\tALT\r\nsq0\t10\t.\tA\tG\r\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl[0].chr.as_deref(), Some("sq0"));
    assert_eq!(pl[0].pos, 9);
    assert_eq!(pl[0].ref_, b'A' as i8);
    assert_eq!(pl[0].alt, b'G' as i8);
}

#[test]
fn get_snplist_from_vcf_normalizes_empty_ref_alt_fields_like_htslib() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-empty-alleles-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nsq0\t10\t.\t\tG\nsq0\t11\t.\tA\t\nsq0\t12\t.\t\t\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 3);
    assert_eq!((pl[0].ref_ as u8, pl[0].alt as u8), (b'.', b'G'));
    assert_eq!((pl[1].ref_ as u8, pl[1].alt as u8), (b'A', b'.'));
    assert_eq!((pl[2].ref_ as u8, pl[2].alt as u8), (b'.', b'.'));
}

#[test]
fn get_snplist_from_vcf_accepts_truncated_records_like_htslib() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-vcf-truncated-records-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nsq0\t10\nsq0\t11\t.\nsq0\t12\t.\tA\nsq0\t13\t.\t\t\n",
    )
    .unwrap();

    let mut pl = Vec::new();
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 4);
    assert_eq!((pl[0].ref_, pl[0].alt), (0, 0));
    assert_eq!((pl[1].ref_, pl[1].alt), (0, 0));
    assert_eq!((pl[2].ref_ as u8, pl[2].alt), (b'A', 0));
    assert_eq!((pl[3].ref_ as u8, pl[3].alt as u8), (b'.', b'.'));
}

#[test]
fn get_snplist_from_vcf_returns_new_count_when_appending_like_c() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-vcf-append-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &vcf_path,
        concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "sq0\t10\t.\tA\tG\t.\tPASS\t.\n",
        ),
    )
    .unwrap();

    let mut pl = vec![snp_t {
        chr: Some("seed".to_string()),
        pos: 0,
        ref_: b'C' as i8,
        alt: b'T' as i8,
    }];
    let mut ret = -1;
    let n = get_snplist_from_vcf(&vcf_path.to_string_lossy(), &mut pl, &mut ret, 0);
    assert_eq!(ret, 0);
    assert_eq!(n, 1);
    assert_eq!(pl.len(), 2);
    assert_eq!(pl[0].chr.as_deref(), Some("seed"));
    assert_eq!(pl[1].chr.as_deref(), Some("sq0"));
}

#[test]
fn csp_mplp_stat_filters_empty_default_count() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 1);
}

#[test]
fn csp_mplp_stat_uses_fractional_min_maf_threshold() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.5;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[0] = 2;
    plp.bc[1] = 1;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 1);
}

#[test]
fn csp_mplp_stat_allows_alt_count_at_fractional_min_maf_threshold() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.5;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[0] = 2;
    plp.bc[1] = 2;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
}

#[test]
fn csp_mplp_stat_treats_negative_min_count_as_zero() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = -1;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[0] = 100;
    plp.bc[1] = 100;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
}

#[test]
fn csp_mplp_stat_accumulates_totals_on_repeat_call_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.ref_idx = -1;
    mplp.alt_idx = -1;
    {
        let plp = mplp.hsg.get_mut("Sample_0").unwrap();
        plp.bc[0] = 2;
        plp.bc[1] = 1;
    }

    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().tc, 3);
    assert_eq!(mplp.tc, 3);

    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().tc, 6);
    assert_eq!(mplp.bc, [4, 2, 0, 0, 0]);
    assert_eq!(mplp.tc, 9);
}

#[test]
fn csp_mplp_stat_counts_reads_once_if_ref_equals_alt() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[0] = 2;

    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
    assert_eq!(mplp.ref_idx, 0);
    assert_eq!(mplp.alt_idx, 0);
    // Not counted twice although REF and ALT are the same.
    assert_eq!(mplp.dp, 2);
    assert_eq!(mplp.oth, 0);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().oth, 0);
}

#[test]
fn csp_mplp_stat_rejects_ref_or_alt_idx_past_fixed_base_arrays() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.ref_idx = 5;
    mplp.alt_idx = 1;
    mplp.hsg.get_mut("Sample_0").unwrap().bc[1] = 2;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), -1);

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.ref_idx = 0;
    mplp.alt_idx = 5;
    mplp.hsg.get_mut("Sample_0").unwrap().bc[1] = 2;
    assert_eq!(csp_mplp_stat(&mut mplp, &gs), -1);
}

#[test]
fn csp_mplp_stat_uses_seq_nt16_for_lowercase_fasta_ref() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-lower-ref-stat-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, ">sq0\nnnnnn\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(fasta_path);
    gs.min_count = 1;
    gs.min_maf = 0.0;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.chrom = Some("sq0".to_string());
    mplp.pos = 2;
    mplp.ref_idx = -1;
    mplp.alt_idx = -1;
    mplp.fai = Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap());
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[4] = 1;

    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
    assert_eq!(mplp.ref_idx, 4);
    assert_eq!(mplp.alt_idx, 0);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn csp_mplp_stat_uses_raw_fasta_ref_byte_for_invalid_base_like_seq_nt16() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-raw-ref-stat-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, b">sq0\n!\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(fasta_path);
    gs.min_count = 1;
    gs.min_maf = 0.0;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.chrom = Some("sq0".to_string());
    mplp.pos = 0;
    mplp.ref_idx = -1;
    mplp.alt_idx = -1;
    mplp.fai = Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap());
    let plp = mplp.hsg.get_mut("Sample_0").unwrap();
    plp.bc[4] = 1;

    assert_eq!(csp_mplp_stat(&mut mplp, &gs), 0);
    assert_eq!(mplp.ref_idx, 4);
    assert_eq!(mplp.alt_idx, 0);
}

#[test]
fn csp_mplp_get_ref_reads_wrapped_fasta_and_chr_alias() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-ref-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, ">chr1 description\nACGT\nTGCA\n>2\nNNNN\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.refseq_file = Some(fasta_path);
    let mut mplp = csp_mplp_t {
        fai: Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap()),
        chrom: Some("1".to_string()),
        pos: 5,
        ..Default::default()
    };
    let mut len = 0;
    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("G"));
    assert_eq!(len, 1);

    mplp.chrom = Some("chr2".to_string());
    mplp.pos = 2;
    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("N"));
    assert_eq!(len, 1);
}

#[test]
fn csp_mplp_get_ref_prefers_exact_name_before_chr_alias_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-ref-exact-first-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, ">chr1\nAAAA\n>1\nCCCC\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.refseq_file = Some(fasta_path);
    let mut mplp = csp_mplp_t {
        fai: Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap()),
        chrom: Some("1".to_string()),
        pos: 2,
        ..Default::default()
    };
    let mut len = 0;

    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("C"));
    assert_eq!(len, 1);
}

#[test]
fn csp_mplp_prepare_and_get_ref_use_c_string_refseq_path_before_nul() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-ref-nul-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, ">chr1\nACGT\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        fasta_path.to_string_lossy()
    )));

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.chrom = Some("chr1".to_string());
    mplp.pos = 2;
    let mut len = 0;
    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("G"));
    assert_eq!(len, 1);
}

#[test]
fn csp_mplp_get_ref_uses_c_string_chrom_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-ref-chrom-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, ">chr1\nACGT\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.refseq_file = Some(fasta_path);
    let mut mplp = csp_mplp_t {
        fai: Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap()),
        chrom: Some("chr1\0tail".to_string()),
        pos: 1,
        ..Default::default()
    };
    let mut len = 0;

    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("C"));
    assert_eq!(len, 1);
}

#[test]
fn csp_mplp_get_ref_preserves_raw_fasta_header_bytes_like_faidx() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-ref-header-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    std::fs::write(&fasta_path, b">sq\xff\nACGT\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.refseq_file = Some(fasta_path);
    let chrom: String = b"sq\xff".iter().map(|&b| b as char).collect();
    let mut mplp = csp_mplp_t {
        fai: Some(Faidx::open(gs.refseq_file.as_ref().unwrap()).unwrap()),
        chrom: Some(chrom),
        pos: 2,
        ..Default::default()
    };
    let mut len = 0;

    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("G"));
    assert_eq!(len, 1);
}

#[test]
fn fasta_lines_with_blanks_are_an_error() {
    let dir = fresh_dir("fasta-blanks");
    let fasta = dir.join("ref.fa");
    // One blank per line, blanks in the last line only, and a single line.
    for bad in [
        ">c1\nACG T\nACG T\n",
        ">c1\nACGTA\nC GT\n",
        ">c1\nACGTACG T",
    ] {
        std::fs::write(&fasta, bad).unwrap();
        let _ = std::fs::remove_file(dir.join("ref.fa.fai"));
        for _ in 0..2 {
            let args = [
                "--minCOUNT",
                "1",
                "--chrom",
                "c1",
                "-f",
                fasta.to_str().unwrap(),
            ];
            assert_eq!(run_bulk(&dir, ONE_READ, &args).0, 1, "{bad}");
        }
    }
    let _ = std::fs::remove_file(dir.join("ref.fa.fai"));
    // Only c1 is unusable; blanks at line ends and missing names do no harm.
    std::fs::write(&fasta, b">\nAC \n>c1\nA C\tGTACGT\n>c2\nACGTAC   \nACGT\n").unwrap();
    let sam = b"@SQ\tSN:c1\tLN:8\n@SQ\tSN:c2\tLN:10\nr1\t0\tc1\t3\t60\t4M\t*\t0\t0\tACGT\tIIII\nr2\t0\tc2\t7\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    for _ in 0..2 {
        // The second time with the index that was saved the first time.
        for (chrom, want) in [("c1", 1), ("c2", 0)] {
            let args = [
                "--minCOUNT",
                "1",
                "--chrom",
                chrom,
                "-f",
                fasta.to_str().unwrap(),
            ];
            let (ret, sites) = run_bulk(&dir, sam, &args);
            assert_eq!(ret, want);
            assert!(ret != 0 || sites.starts_with("c2\t7\t.\tA\t"), "{sites}");
        }
    }
}

#[test]
#[cfg(unix)]
fn csp_mplp_get_ref_uses_raw_non_utf8_refseq_path_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-ref-path-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join(std::ffi::OsString::from_vec(b"ref_\xff.fa".to_vec()));
    std::fs::write(&fasta_path, b">sq0\nACGT\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(fasta_path);
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    mplp.chrom = Some("sq0".to_string());
    mplp.pos = 3;
    let mut len = 0;

    assert_eq!(csp_mplp_get_ref(&mut mplp, &mut len).as_deref(), Some("T"));
    assert_eq!(len, 1);
}

#[test]
fn get_bam_aux_str_returns_c_string_prefix_like_bam_aux2z() {
    let mut aux = std::collections::HashMap::new();
    aux.insert(*b"CB", "cellA\0ignored".to_string());
    aux.insert(*b"UB", "umi\u{ff}\0ignored".to_string());
    let rec = BamRecord {
        aux,
        ..Default::default()
    };

    assert_eq!(get_bam_aux_str(&rec, *b"CB").as_deref(), Some("cellA"));
    let umi = get_bam_aux_str(&rec, *b"UB").unwrap();
    assert_eq!(umi.chars().map(|c| c as u8).collect::<Vec<_>>(), b"umi\xff");
    assert!(get_bam_aux_str(&rec, *b"XX").is_none());
}

#[test]
fn check_args_sample_ids_disable_default_cell_tag() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-samples-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert!(gs.cell_tag.is_none());
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
}

#[test]
fn check_args_treats_present_empty_input_array_as_c_pointer() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-empty-input-pointer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let input_list = dir.join("inputs.txt");
    std::fs::write(&input_list, "ignored.sam\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fn_file = Some(input_list);
    gs.in_fns.clear();
    gs.in_fns_present = true;
    gs.nin = 0;
    gs.out_dir = Some(dir);

    assert_eq!(check_args(&mut gs), -1);
}

#[test]
fn check_args_uses_c_string_paths_before_nul_for_inputs_and_out_dir() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-nul-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![PathBuf::from(format!(
        "{}\0ignored",
        sam_path.to_string_lossy()
    ))];
    gs.nin = 1;
    gs.out_dir = Some(PathBuf::from(format!(
        "{}\0ignored",
        out_dir.to_string_lossy()
    )));
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert!(out_dir.exists());
    assert_eq!(gs.in_fns, vec![sam_path]);
    assert_eq!(gs.out_dir.as_deref(), Some(out_dir.as_path()));
    assert!(gs.cell_tag.is_none());
}

#[test]
#[cfg(unix)]
fn check_args_uses_raw_non_utf8_input_and_out_dir_paths_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join(std::ffi::OsString::from_vec(b"input_\xff.sam".to_vec()));
    let out_dir = dir.join(std::ffi::OsString::from_vec(b"out_\xfe".to_vec()));
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.out_dir = Some(out_dir.clone());
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert!(out_dir.exists());
    assert_eq!(gs.in_fns, vec![sam_path]);
    assert_eq!(gs.out_dir.as_deref(), Some(out_dir.as_path()));
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_uses_c_string_list_paths_before_nul_like_hts_readlist() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-nul-lists-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let list_path = dir.join("inputs.txt");
    let sid_path = dir.join("samples.txt");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(
        &list_path,
        format!("{}\0ignored\n", sam_path.to_string_lossy()),
    )
    .unwrap();
    std::fs::write(&sid_path, "sampleA\0ignored\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fn_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        list_path.to_string_lossy()
    )));
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        sid_path.to_string_lossy()
    )));

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.in_fns, vec![sam_path]);
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
    assert_eq!(gs.nin, 1);
    assert_eq!(gs.nsid, 1);
    assert!(gs.sample_ids_present);
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_treats_present_empty_sample_id_array_as_c_pointer() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-empty-sid-pointer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let barcode_path = dir.join("barcodes.txt");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&barcode_path, "cell0\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(out_dir);
    gs.sample_ids.clear();
    gs.sample_ids_present = true;
    gs.nsid = 0;
    gs.barcode_file = Some(barcode_path);

    assert_eq!(check_args(&mut gs), -1);
}

#[test]
#[cfg(unix)]
fn check_args_uses_raw_non_utf8_list_paths_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-list-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let list_path = dir.join(std::ffi::OsString::from_vec(b"inputs_\xff.txt".to_vec()));
    let sid_path = dir.join(std::ffi::OsString::from_vec(b"samples_\xfe.txt".to_vec()));
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&list_path, format!("{}\n", sam_path.to_string_lossy())).unwrap();
    std::fs::write(&sid_path, "sampleA\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fn_file = Some(list_path);
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.in_fns, vec![sam_path]);
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
    assert_eq!(gs.nin, 1);
    assert_eq!(gs.nsid, 1);
    assert!(gs.cell_tag.is_none());
}

#[test]
#[cfg(unix)]
fn check_args_preserves_raw_non_utf8_input_paths_read_from_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-input-list-lines-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join(std::ffi::OsString::from_vec(b"input_\xff.sam".to_vec()));
    let list_path = dir.join("inputs.txt");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    let mut line = sam_path.as_os_str().as_bytes().to_vec();
    line.push(b'\n');
    std::fs::write(&list_path, line).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fn_file = Some(list_path);
    gs.out_dir = Some(out_dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.in_fns, vec![sam_path]);
    assert_eq!(gs.nin, 1);
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_preserves_raw_bytes_in_list_lines_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-list-lines-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let sid_path = dir.join("samples.txt");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&sid_path, b"sample\xff\0ignored\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(
        gs.sample_ids[0]
            .chars()
            .map(|c| c as u8)
            .collect::<Vec<_>>(),
        b"sample\xff"
    );
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_strips_crlf_list_lines_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-crlf-list-lines-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let sid_path = dir.join("samples.txt");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\r\n").unwrap();
    std::fs::write(&sid_path, b"sampleA\r\n\r\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
    assert_eq!(gs.nsid, 1);
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_reads_gzip_list_without_gz_extension_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-gzip-list-noext-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let sid_path = dir.join("samples.data");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    let file = std::fs::File::create(&sid_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer.write_all(b"sampleA\n").unwrap();
    writer.finish().unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
    assert_eq!(gs.nsid, 1);
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_reads_plain_list_with_gz_extension_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-plain-list-gz-name-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let sid_path = dir.join("samples.tsv.gz");
    let out_dir = dir.join("out");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&sid_path, b"sampleA\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(out_dir);
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.sample_ids, vec!["sampleA"]);
    assert_eq!(gs.nsid, 1);
    assert!(gs.cell_tag.is_none());
}

#[test]
fn check_args_uses_c_string_barcode_path_and_none_region_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-nul-barcode-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&barcode_path, "cellB\0ignored\ncellA\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.barcode_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        barcode_path.to_string_lossy()
    )));
    gs.snp_list_file = Some(PathBuf::from("None\0ignored"));
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.barcodes, vec!["cellA", "cellB"]);
    assert_eq!(gs.nbarcode, 2);
    assert!(gs.barcodes_present);
    assert!(gs.snp_list_file.is_none());
    assert_eq!(gs.umi_tag.as_deref(), Some("UB"));
}

#[test]
#[cfg(unix)]
fn check_args_uses_raw_non_utf8_barcode_path_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-barcode-path-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let barcode_path = dir.join(std::ffi::OsString::from_vec(b"barcodes_\xff.tsv".to_vec()));
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&barcode_path, "cellB\ncellA\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.barcode_file = Some(barcode_path);
    gs.snp_list_file = Some(PathBuf::from("None"));
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.barcodes, vec!["cellA", "cellB"]);
    assert_eq!(gs.nbarcode, 2);
    assert!(gs.barcodes_present);
    assert_eq!(gs.umi_tag.as_deref(), Some("UB"));
}

#[test]
#[cfg(unix)]
fn check_args_sorts_raw_non_utf8_barcodes_like_c_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-raw-barcode-sort-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let barcode_path = dir.join("barcodes.tsv");
    let raw_ff = [b'c', 0xff].iter().map(|&b| b as char).collect::<String>();
    let raw_80 = [b'c', 0x80].iter().map(|&b| b as char).collect::<String>();
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&barcode_path, b"c\xff\nc\x80\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.barcode_file = Some(barcode_path);
    gs.snp_list_file = Some(PathBuf::from("None"));
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.barcodes, vec![raw_80, raw_ff]);
    assert_eq!(gs.nbarcode, 2);
}

#[test]
fn check_args_uses_c_string_tag_sentinels_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-nul-tags-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&barcode_path, "cellA\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.out_dir = Some(dir.join("out1"));
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;
    gs.cell_tag = Some("None\0tail".to_string());
    gs.umi_tag = Some("None\0tail".to_string());

    assert_eq!(check_args(&mut gs), 0);
    assert!(gs.cell_tag.is_none());
    assert!(gs.umi_tag.is_none());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir.join("out2"));
    gs.barcode_file = Some(barcode_path);
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = Some("Auto\0tail".to_string());
    gs.snp_list_file = Some(PathBuf::from("None"));
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.umi_tag.as_deref(), Some("UB"));
}

#[test]
fn check_args_rejects_sample_ids_and_sample_list_together() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-sample-conflict-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let sid_path = dir.join("samples.txt");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&sid_path, "sampleB\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;
    gs.sid_list_file = Some(sid_path);

    assert_eq!(check_args(&mut gs), -1);
}

#[test]
fn check_args_mkdir_fails_for_missing_parent_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-mkdir-parent-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir.join("missing-parent").join("out"));

    assert_eq!(check_args(&mut gs), -2);
    assert!(!dir.join("missing-parent").exists());
}

#[test]
fn check_args_sets_tp_max_open_from_rlimit_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-rlimit-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert!(gs.tp_max_open > 0);
}

#[test]
fn check_args_generates_default_sample_ids_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-default-sids-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam0 = dir.join("input0.sam");
    let sam1 = dir.join("input1.sam");
    std::fs::write(&sam0, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(&sam1, "@HD\tVN:1.6\n").unwrap();
    let out_dir = dir.join("out");

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam0, sam1];
    gs.nin = 2;
    gs.out_dir = Some(out_dir);
    gs.cell_tag = None;

    assert_eq!(check_args(&mut gs), 0);
    assert_eq!(gs.sample_ids, vec!["Sample_0", "Sample_1"]);
    assert_eq!(gs.nsid, 2);
    assert!(gs.umi_tag.is_none());
}

#[test]
fn check_args_regions_vcf_clears_chroms_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-vcf-prefer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t1\t.\tA\tC\t.\tPASS\t.\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;
    gs.snp_list_file = Some(vcf_path);

    assert_eq!(check_args(&mut gs), 0);
    assert!(gs.chroms.is_empty());
    assert!(!gs.chroms_present);
    assert_eq!(gs.nchrom, 0);
}

#[test]
fn check_args_treats_present_empty_chrom_array_as_c_pointer() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-empty-chrom-pointer-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.sample_ids_present = true;
    gs.nsid = 1;
    gs.snp_list_file = None;
    gs.chroms.clear();
    gs.chroms_present = true;
    gs.nchrom = 0;

    assert_eq!(check_args(&mut gs), 0);
    assert!(has_chroms(&gs));
    assert!(gs.chroms.is_empty());
    assert_eq!(gs.nchrom, 0);
}

#[test]
fn check_args_none_regions_clears_snp_list_and_keeps_chroms_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-check-none-regions-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(&sam_path, "@HD\tVN:1.6\n").unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.out_dir = Some(dir);
    gs.sample_ids = vec!["sampleA".to_string()];
    gs.nsid = 1;
    gs.snp_list_file = Some(PathBuf::from("None"));
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    assert_eq!(check_args(&mut gs), 0);
    assert!(gs.snp_list_file.is_none());
    assert_eq!(gs.chroms, vec!["sq0"]);
    assert_eq!(gs.nchrom, 1);
}

#[test]
fn cli_samfile_preserves_empty_comma_fields_like_hts_readlist() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-empty-sam-field-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        format!("{},", sam_path.to_string_lossy()),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0,Sample_1".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn fetch_read_resolves_cigar_match() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_mapq = 20;
    gs.min_len = 3;
    gs.rflag_filter = 0;
    let rec = BamRecord {
        tid: 0,
        flag: 0,
        mapq: 60,
        pos: 10,
        cigar: vec![(0, 5)],
        seq: vec![1, 2, 4, 8, 15],
        qual: vec![30, 31, 32, 33, 34],
        aux: Default::default(),
    };
    let mut pileup = csp_pileup_t {
        b: Some(rec),
        ..Default::default()
    };
    assert_eq!(fetch_read(12, &mut pileup, &gs), 0);
    assert_eq!(pileup.qpos, 2);
    assert_eq!(pileup.base, 4);
    assert_eq!(pileup.qual, 32);
    assert_eq!(pileup.laln, 5);
}

#[test]
fn fetch_read_uses_raw_aux_tag_bytes_from_mirrored_tag_strings() {
    let raw_cell_tag: String = [b'C', 0xff].iter().map(|&b| b as char).collect();
    let raw_umi_tag: String = [b'U', 0xfe].iter().map(|&b| b as char).collect();
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', 0xff], "cellA".to_string());
    aux.insert([b'U', 0xfe], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some(raw_cell_tag);
    gs.umi_tag = Some(raw_umi_tag);
    gs.min_mapq = 0;
    gs.min_len = 1;
    gs.rflag_filter = 0;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        ..Default::default()
    };

    assert_eq!(fetch_read(12, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
}

#[test]
fn fetch_read_uses_c_string_aux_tag_prefix_before_nul() {
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', b'B'], "cellA".to_string());
    aux.insert([b'U', b'B'], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("CB\0ZZ".to_string());
    gs.umi_tag = Some("UB\0ZZ".to_string());
    gs.min_mapq = 0;
    gs.min_len = 1;
    gs.rflag_filter = 0;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        ..Default::default()
    };

    assert_eq!(fetch_read(12, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
}

#[test]
fn fetch_read_pads_one_byte_aux_tags_with_nul_like_c_string_memory() {
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', 0], "cellA".to_string());
    aux.insert([b'U', 0], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("C".to_string());
    gs.umi_tag = Some("U".to_string());
    gs.min_mapq = 0;
    gs.min_len = 1;
    gs.rflag_filter = 0;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        ..Default::default()
    };

    assert_eq!(fetch_read(12, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
}

#[test]
fn fetch_read_filters_deletion_and_short_alignment() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.min_len = 1;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 2), (2, 1), (0, 2)],
            seq: vec![1, 2, 4, 8],
            qual: vec![30, 31, 32, 33],
            aux: Default::default(),
        }),
        ..Default::default()
    };
    assert_eq!(fetch_read(12, &mut pileup, &gs), 2);

    gs.min_len = 10;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux: Default::default(),
        }),
        ..Default::default()
    };
    assert_eq!(fetch_read(12, &mut pileup, &gs), 2);
}

#[test]
fn fetch_read_treats_negative_min_len_as_zero() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.min_len = -1;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux: Default::default(),
        }),
        ..Default::default()
    };
    assert_eq!(fetch_read(12, &mut pileup, &gs), 0);
}

#[test]
fn fetch_read_clears_stale_tags_when_lookup_fails_like_c_assignment() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.umi_tag = Some("U".to_string());
    gs.cell_tag = Some("C".to_string());
    gs.min_mapq = 0;
    gs.min_len = 0;
    gs.rflag_filter = 0;
    let mut pileup = csp_pileup_t {
        b: Some(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux: Default::default(),
        }),
        umi: Some("stale-umi".to_string()),
        cb: Some("stale-cell".to_string()),
        ..Default::default()
    };

    assert_eq!(fetch_read(12, &mut pileup, &gs), 1);
    assert!(pileup.umi.is_none());
    assert!(pileup.cb.is_none());

    gs.umi_tag = None;
    assert_eq!(fetch_read(12, &mut pileup, &gs), 1);
    assert!(pileup.cb.is_none());
}

#[test]
fn pileup_snp_uses_raw_max_depth_comparison_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 0;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux: Default::default(),
        }),
        qpos: 2,
        ..Default::default()
    };
    let mut pileup = csp_pileup_init();
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);

    gs.max_depth = 0;
    assert_eq!(
        pileup_snp(12, &[vec![bp.clone()]], &mut pileup, &mut mplp, &gs),
        1
    );
    assert_eq!(mplp.tc, 0);

    let mut pileup = csp_pileup_init();
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    gs.max_depth = -1;
    assert_eq!(pileup_snp(12, &[vec![bp]], &mut pileup, &mut mplp, &gs), 0);
    assert_eq!(mplp.tc, 1);
}

#[test]
fn csp_mplp_push_maps_bam_nibble_n_to_n_bucket() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    let pileup = csp_pileup_t {
        base: 15,
        qual: 0,
        ..Default::default()
    };
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().bc[4], 1);
}

#[test]
fn csp_mplp_push_maps_bam_base_nibbles_to_acgtn_buckets() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    for base in [1, 2, 4, 8, 15] {
        let pileup = csp_pileup_t {
            base,
            qual: 30,
            ..Default::default()
        };
        assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    }
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().bc, [1, 1, 1, 1, 1]);
}

#[test]
fn csp_mplp_push_maps_ambiguous_bam_nibbles_to_n_bucket() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    for base in [0, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15] {
        let pileup = csp_pileup_t {
            base,
            qual: 30,
            ..Default::default()
        };
        assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    }
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().bc, [0, 0, 0, 0, 12]);
}

#[test]
fn csp_mplp_push_rejects_negative_sid_instead_of_aliasing_first_sample() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    let pileup = csp_pileup_t {
        base: 1,
        qual: 30,
        ..Default::default()
    };
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, -1, &gs), -1);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().bc, [0; 5]);
}

#[test]
fn csp_mplp_push_returns_c_codes_for_missing_group_and_duplicate_umi() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("CB".to_string());
    gs.barcode_file = Some(std::path::PathBuf::from("dummy"));
    gs.barcodes = vec!["cell0".to_string()];
    gs.nbarcode = 1;
    gs.umi_tag = Some("UB".to_string());
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);

    let missing_barcode = csp_pileup_t {
        base: 1,
        qual: 30,
        cb: Some("cell1".to_string()),
        umi: Some("u0".to_string()),
        ..Default::default()
    };
    assert_eq!(csp_mplp_push(&missing_barcode, &mut mplp, 0, &gs), 1);

    let pileup = csp_pileup_t {
        base: 1,
        qual: 30,
        cb: Some("cell0".to_string()),
        umi: Some("u0".to_string()),
        ..Default::default()
    };
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 2);
    assert_eq!(mplp.hsg.get("cell0").unwrap().bc[0], 1);

    let pileup_nul = csp_pileup_t {
        base: 2,
        qual: 30,
        cb: Some("cell0\0tail".to_string()),
        umi: Some("u1\0tail".to_string()),
        ..Default::default()
    };
    assert_eq!(csp_mplp_push(&pileup_nul, &mut mplp, 0, &gs), 0);
    let pileup_nul_dup = csp_pileup_t {
        umi: Some("u1\0other".to_string()),
        ..pileup_nul
    };
    assert_eq!(csp_mplp_push(&pileup_nul_dup, &mut mplp, 0, &gs), 2);
    assert_eq!(mplp.hsg.get("cell0").unwrap().bc[1], 1);
}

#[test]
#[cfg(unix)]
fn csp_mplp_push_uses_raw_barcode_and_umi_prefixes_like_c_strings() {
    let raw_cb: String = [b'c', 0xff, 0x80].iter().map(|&b| b as char).collect();
    let raw_umi: String = [b'u', 0xfe, 0x81].iter().map(|&b| b as char).collect();
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("CB".to_string());
    gs.barcode_file = Some(std::path::PathBuf::from("dummy"));
    gs.barcodes = vec![raw_cb.clone()];
    gs.nbarcode = 1;
    gs.umi_tag = Some("UB".to_string());
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);

    let pileup = csp_pileup_t {
        base: 1,
        qual: 30,
        cb: Some(format!("{raw_cb}\0tail")),
        umi: Some(format!("{raw_umi}\0tail")),
        ..Default::default()
    };
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    let cb_bytes: Vec<u8> = mplp.hsg_iter[0].chars().map(|c| c as u8).collect();
    assert_eq!(cb_bytes, b"c\xff\x80");
    assert!(mplp.hsg.get(&raw_cb).unwrap().hug.contains(&raw_umi));
    assert_eq!(mplp.hsg.get(&raw_cb).unwrap().bc[0], 1);
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 2);
}

#[test]
fn pileup_read_out_of_range_query_base_counts_as_n() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_len = 0;
    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 1)],
            seq: Vec::new(),
            qual: Vec::new(),
            aux: Default::default(),
        }),
        qpos: 0,
        is_del: false,
        is_refskip: false,
    };
    let mut pileup = csp_pileup_init();
    assert_eq!(pileup_read(10, &bp, &mut pileup, &gs), 0);
    assert_eq!(pileup.base, 15);

    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(csp_mplp_push(&pileup, &mut mplp, 0, &gs), 0);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().bc[4], 1);
}

#[test]
fn pileup_read_uses_raw_aux_tag_bytes_from_mirrored_tag_strings() {
    let raw_cell_tag: String = [b'C', 0xff].iter().map(|&b| b as char).collect();
    let raw_umi_tag: String = [b'U', 0xfe].iter().map(|&b| b as char).collect();
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', 0xff], "cellA".to_string());
    aux.insert([b'U', 0xfe], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some(raw_cell_tag);
    gs.umi_tag = Some(raw_umi_tag);
    gs.min_len = 0;
    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        qpos: 2,
        is_del: false,
        is_refskip: false,
    };
    let mut pileup = csp_pileup_init();

    assert_eq!(pileup_read(12, &bp, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
    assert_eq!(pileup.base, 4);
}

#[test]
fn pileup_read_uses_c_string_aux_tag_prefix_before_nul() {
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', b'B'], "cellA".to_string());
    aux.insert([b'U', b'B'], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("CB\0ZZ".to_string());
    gs.umi_tag = Some("UB\0ZZ".to_string());
    gs.min_len = 0;
    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        qpos: 2,
        is_del: false,
        is_refskip: false,
    };
    let mut pileup = csp_pileup_init();

    assert_eq!(pileup_read(12, &bp, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
    assert_eq!(pileup.base, 4);
}

#[test]
fn pileup_read_pads_one_byte_aux_tags_with_nul_like_c_string_memory() {
    let mut aux = std::collections::HashMap::new();
    aux.insert([b'C', 0], "cellA".to_string());
    aux.insert([b'U', 0], "umiA".to_string());
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.cell_tag = Some("C".to_string());
    gs.umi_tag = Some("U".to_string());
    gs.min_len = 0;
    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 5)],
            seq: vec![1, 2, 4, 8, 15],
            qual: vec![30, 31, 32, 33, 34],
            aux,
        }),
        qpos: 2,
        is_del: false,
        is_refskip: false,
    };
    let mut pileup = csp_pileup_init();

    assert_eq!(pileup_read(12, &bp, &mut pileup, &gs), 0);
    assert_eq!(pileup.cb.as_deref(), Some("cellA"));
    assert_eq!(pileup.umi.as_deref(), Some("umiA"));
    assert_eq!(pileup.base, 4);
}

#[test]
fn pileup_read_clears_stale_tags_when_lookup_fails_like_c_assignment() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.umi_tag = Some("U".to_string());
    gs.cell_tag = Some("C".to_string());
    gs.min_len = 0;
    let bp = BamPileup1 {
        b: std::sync::Arc::new(BamRecord {
            tid: 0,
            flag: 0,
            mapq: 60,
            pos: 10,
            cigar: vec![(0, 1)],
            seq: vec![1],
            qual: vec![30],
            aux: Default::default(),
        }),
        qpos: 0,
        is_del: false,
        is_refskip: false,
    };
    let mut pileup = csp_pileup_t {
        umi: Some("stale-umi".to_string()),
        cb: Some("stale-cell".to_string()),
        ..csp_pileup_init()
    };

    assert_eq!(pileup_read(10, &bp, &mut pileup, &gs), 1);
    assert!(pileup.umi.is_none());
    assert!(pileup.cb.is_none());

    gs.umi_tag = None;
    assert_eq!(pileup_read(10, &bp, &mut pileup, &gs), 1);
    assert!(pileup.cb.is_none());
}

#[test]
fn fetch_snp_scans_sam_with_noodles() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("fetch_snp_scans_sam.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cell0\tUB:Z:umi0\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(
        &PathBuf::from(format!("{}\0ignored", sam_path.to_string_lossy())),
        &gs,
    )
    .unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 1);
    assert_eq!(mplp.dp, 1);
    assert_eq!(mplp.oth, 0);
}

#[test]
fn fetch_snp_uses_raw_max_depth_comparison_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-max-depth-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("fetch_snp_max_depth.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&sam_path, &gs).unwrap()];

    gs.max_depth = 0;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 1);
    assert_eq!(mplp.tc, 0);

    gs.max_depth = -1;
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn fetch_snp_finds_no_reads_at_negative_position() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-negative-pos-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("fetch_snp_negative_pos.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: -1,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&sam_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    // No read is there, which passes as min_count is 0.
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.tc, 0);
}

#[test]
fn fetch_snp_uses_c_string_chrom_before_nul_like_htslib_lookup() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-chrom-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("fetch_snp_chrom_nul.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0\0tail".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&sam_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn fetch_snp_uses_bam_csi_index() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-csi-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("input.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["index", "-c"])
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("input.bam.csi").exists());
    std::fs::rename(dir.join("input.bam.csi"), dir.join("input.csi")).unwrap();
    assert!(dir.join("input.csi").exists());
    assert!(!dir.join("input.bam.csi").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&bam_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 1);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn fetch_snp_uses_indexed_cram_with_reference() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-cram-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    let sam_path = dir.join("input.sam");
    let cram_path = dir.join("input.cram");
    std::fs::write(
        &fasta_path,
        ">sq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
    )
    .unwrap();
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .arg("faidx")
        .arg(&fasta_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["view", "-C", "-T"])
        .arg(&fasta_path)
        .args(["-o"])
        .arg(&cram_path)
        .arg(&sam_path)
        .status()
        .unwrap();
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&cram_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("input.cram.crai").exists());
    std::fs::rename(dir.join("input.cram.crai"), dir.join("input.crai")).unwrap();
    assert!(dir.join("input.crai").exists());
    assert!(!dir.join("input.cram.crai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![PathBuf::from(format!(
        "{}\0ignored",
        cram_path.to_string_lossy()
    ))];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        fasta_path.to_string_lossy()
    )));
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(
        &PathBuf::from(format!("{}\0ignored", cram_path.to_string_lossy())),
        &gs,
    )
    .unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 1);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn fetch_snp_detects_cram_content_without_cram_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-renamed-cram-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    let sam_path = dir.join("input.sam");
    let cram_path = dir.join("reads.data");
    std::fs::write(
        &fasta_path,
        ">sq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
    )
    .unwrap();
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .arg("faidx")
        .arg(&fasta_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["view", "-C", "-T"])
        .arg(&fasta_path)
        .args(["-o"])
        .arg(&cram_path)
        .arg(&sam_path)
        .status()
        .unwrap();
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&cram_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("reads.data.crai").exists());
    std::fs::rename(dir.join("reads.data.crai"), dir.join("reads.crai")).unwrap();
    assert!(dir.join("reads.crai").exists());
    assert!(!dir.join("reads.data.crai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![cram_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(fasta_path);
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&cram_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 1);
    assert_eq!(mplp.dp, 1);
}

#[test]
fn csp_fetch_writes_counts_from_sam() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-fetch-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_fetch(&mut gs), 0);
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(ad.contains("1\t1\t1\n"));
    assert!(dp.contains("1\t1\t1\n"));
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn csp_fetch_reuses_indexed_bam_window_for_adjacent_snps() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-bam-window-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("input.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:100\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![
        snp_t {
            chr: Some("sq0".to_string()),
            pos: 9,
            ref_: b'A' as i8,
            alt: b'G' as i8,
        },
        snp_t {
            chr: Some("sq0".to_string()),
            pos: 10,
            ref_: b'C' as i8,
            alt: b'T' as i8,
        },
    ];
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_fetch(&mut gs), 0);
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert!(vcf.contains("sq0\t11\t.\tC\tT\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert_eq!(vcf.lines().filter(|line| !line.starts_with('#')).count(), 2);
}

#[test]
fn csp_fetch_final_merge_failure_removes_tmp_files_like_c_clean_path() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-merge-clean-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let ad_dir = dir.join("cellSNP.tag.AD.mtx");
    std::fs::create_dir(&ad_dir).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(ad_dir.clone()),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });

    assert_eq!(csp_fetch(&mut gs), -1);
    assert!(ad_dir.is_dir());
    assert!(!dir.join("cellSNP.tag.AD.mtx.0").exists());
    assert!(!dir.join("cellSNP.tag.DP.mtx.0").exists());
    assert!(!dir.join("cellSNP.tag.OTH.mtx.0").exists());
}

#[test]
fn csp_fetch_core_keeps_final_snp_error_ret_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-final-error-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("missing.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;
    td.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("ad.tmp")),
        fm: Some("wb".to_string()),
        ..Default::default()
    });
    td.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("dp.tmp")),
        fm: Some("wb".to_string()),
        ..Default::default()
    });
    td.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("oth.tmp")),
        fm: Some("wb".to_string()),
        ..Default::default()
    });
    td.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("base.tmp")),
        fm: Some("wb".to_string()),
        ..Default::default()
    });

    assert_eq!(csp_fetch_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_fetch_core_rejects_declared_chunk_past_snp_vector_instead_of_truncating() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("missing.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 1;
    td.m = 1;

    assert_eq!(csp_fetch_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("missing.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 2;

    assert_eq!(csp_fetch_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_fetch_core_returns_thread_error_when_tp_errno_is_pre_set_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.tp_errno = TP_EUNDEF.into();
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_fetch_core(&mut td), 0);
    assert_eq!(td.ret, 1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_pileup_core_resolves_zero_nfs_from_global_nin_before_path_collection() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-core-nfs-zero-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    for (out, name) in [
        (&mut td.out_mtx_ad, "ad.tmp"),
        (&mut td.out_mtx_dp, "dp.tmp"),
        (&mut td.out_mtx_oth, "oth.tmp"),
        (&mut td.out_vcf_base, "base.tmp"),
    ] {
        *out = Some(jfile_t {
            fn_: Some(dir.join(name)),
            fm: Some("wb".to_string()),
            ..Default::default()
        });
    }
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 1);
    assert_eq!(td.ret, 0);
    assert_eq!(td.ns, 5);
    assert_eq!(td.nr_dp, 5);
}

#[test]
fn csp_pileup_core_empty_target_list_does_not_fall_back_to_whole_pileup() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-empty-target-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.is_target = true;
    gs.targets = Some(Regidx::default());
    gs.pl.clear();

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    for (out, name) in [
        (&mut td.out_mtx_ad, "ad.tmp"),
        (&mut td.out_mtx_dp, "dp.tmp"),
        (&mut td.out_mtx_oth, "oth.tmp"),
        (&mut td.out_vcf_base, "base.tmp"),
    ] {
        *out = Some(jfile_t {
            fn_: Some(dir.join(name)),
            fm: Some("wb".to_string()),
            ..Default::default()
        });
    }
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 1);
    assert_eq!(td.ret, 0);
    assert_eq!(td.ns, 0);
    assert_eq!(td.nr_dp, 0);
}

#[test]
fn csp_pileup_core_requires_target_index_when_target_mode_is_set() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-target-index-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.is_target = true;
    gs.targets = None;
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_pileup_core_returns_zero_processed_on_setup_open_failure_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-core-open-fail-{}",
        std::process::id()
    ));
    let missing_parent = dir.join("missing-parent").join("ad.mtx");

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("unused.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(missing_parent),
        fm: Some("wb".to_string()),
        ..jf_init()
    });

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_pileup_core_returns_zero_processed_on_prepare_failure_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("unused.sam")];
    gs.nin = 1;
    gs.barcodes.clear();
    gs.barcodes_present = true;
    gs.nbarcode = 0;
    gs.sample_ids.clear();
    gs.sample_ids_present = false;
    gs.nsid = 0;
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = None;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_pileup_core_returns_thread_error_when_tp_errno_is_pre_set_like_c() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.tp_errno = TP_EUNDEF.into();
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, 1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_pileup_core_rejects_declared_chunk_past_chrom_vector_instead_of_truncating() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("missing.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 1;
    td.m = 1;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![temp_dir().join("missing.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;

    let mut td = thdata_init();
    td.gs = Some(std::sync::Arc::new(gs));
    td.n = 0;
    td.m = 2;

    assert_eq!(csp_pileup_core(&mut td), 0);
    assert_eq!(td.ret, -1);
    assert_eq!(td.ns, 0);
    assert_eq!(
        td.gs
            .as_ref()
            .unwrap()
            .tp_errno
            .load(std::sync::atomic::Ordering::SeqCst),
        TP_EUNDEF
    );
}

#[test]
fn csp_fetch_rejects_declared_counts_past_backing_vectors_before_truncating() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-top-counts-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 2;
    gs.sample_ids = vec!["Sample_0".to_string(), "Sample_1".to_string()];
    gs.nsid = 2;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    assert_eq!(csp_fetch(&mut gs), -1);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 2;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    assert_eq!(csp_fetch(&mut gs), -1);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 1;
    gs.barcodes = vec!["cell0".to_string()];
    gs.nbarcode = 2;
    gs.sample_ids.clear();
    gs.nsid = 0;
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = None;
    gs.out_dir = Some(dir);
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    assert_eq!(csp_fetch(&mut gs), -1);
}

#[test]
fn csp_pileup_rejects_declared_counts_past_backing_vectors_before_truncating() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-top-counts-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 2;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.out_dir = Some(dir.clone());
    assert_eq!(csp_pileup(&mut gs), -1);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 2;
    gs.out_dir = Some(dir.clone());
    assert_eq!(csp_pileup(&mut gs), -1);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 2;
    gs.cell_tag = None;
    gs.out_dir = Some(dir.clone());
    assert_eq!(csp_pileup(&mut gs), -1);

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![dir.join("input.sam")];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.barcodes = vec!["cell0".to_string()];
    gs.nbarcode = 2;
    gs.sample_ids.clear();
    gs.nsid = 0;
    gs.cell_tag = Some("CB".to_string());
    gs.out_dir = Some(dir);
    assert_eq!(csp_pileup(&mut gs), -1);
}

#[test]
fn csp_fetch_and_pileup_require_vcf_outputs_like_checked_c_setup() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-required-vcf-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();

    let mut fetch_gs = global_settings::default();
    gll_set_default(&mut fetch_gs);
    fetch_gs.in_fns = vec![dir.join("input.sam")];
    fetch_gs.nin = 1;
    fetch_gs.sample_ids = vec!["Sample_0".to_string()];
    fetch_gs.nsid = 1;
    fetch_gs.cell_tag = None;
    fetch_gs.umi_tag = None;
    fetch_gs.out_dir = Some(dir.clone());
    fetch_gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    fetch_gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("fetch.AD.mtx")),
        ..Default::default()
    });
    fetch_gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("fetch.DP.mtx")),
        ..Default::default()
    });
    fetch_gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("fetch.OTH.mtx")),
        ..Default::default()
    });
    assert_eq!(csp_fetch(&mut fetch_gs), -1);

    let mut pileup_gs = global_settings::default();
    gll_set_default(&mut pileup_gs);
    pileup_gs.in_fns = vec![dir.join("input.sam")];
    pileup_gs.nin = 1;
    pileup_gs.chroms = vec!["sq0".to_string()];
    pileup_gs.nchrom = 1;
    pileup_gs.sample_ids = vec!["Sample_0".to_string()];
    pileup_gs.nsid = 1;
    pileup_gs.cell_tag = None;
    pileup_gs.umi_tag = None;
    pileup_gs.out_dir = Some(dir.clone());
    pileup_gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("pileup.AD.mtx")),
        ..Default::default()
    });
    pileup_gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("pileup.DP.mtx")),
        ..Default::default()
    });
    pileup_gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("pileup.OTH.mtx")),
        ..Default::default()
    });
    assert_eq!(csp_pileup(&mut pileup_gs), -1);

    pileup_gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("pileup.base.vcf")),
        ..Default::default()
    });
    pileup_gs.is_genotype = true;
    assert_eq!(csp_pileup(&mut pileup_gs), -1);
}

#[test]
fn csp_fetch_and_pileup_require_output_filenames_like_checked_c_setup() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-required-output-fn-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();

    let mut fetch_gs = global_settings::default();
    gll_set_default(&mut fetch_gs);
    fetch_gs.in_fns = vec![dir.join("input.sam")];
    fetch_gs.nin = 1;
    fetch_gs.sample_ids = vec!["Sample_0".to_string()];
    fetch_gs.nsid = 1;
    fetch_gs.cell_tag = None;
    fetch_gs.umi_tag = None;
    fetch_gs.out_dir = Some(dir.clone());
    fetch_gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    fetch_gs.out_mtx_ad = Some(jfile_t::default());
    fetch_gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("fetch.DP.mtx")),
        ..Default::default()
    });
    fetch_gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("fetch.OTH.mtx")),
        ..Default::default()
    });
    fetch_gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("fetch.base.vcf")),
        ..Default::default()
    });
    assert_eq!(csp_fetch(&mut fetch_gs), -1);

    fetch_gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("fetch.AD.mtx")),
        ..Default::default()
    });
    fetch_gs.out_vcf_base = Some(jfile_t::default());
    assert_eq!(csp_fetch(&mut fetch_gs), -1);

    let mut pileup_gs = global_settings::default();
    gll_set_default(&mut pileup_gs);
    pileup_gs.in_fns = vec![dir.join("input.sam")];
    pileup_gs.nin = 1;
    pileup_gs.chroms = vec!["sq0".to_string()];
    pileup_gs.nchrom = 1;
    pileup_gs.sample_ids = vec!["Sample_0".to_string()];
    pileup_gs.nsid = 1;
    pileup_gs.cell_tag = None;
    pileup_gs.umi_tag = None;
    pileup_gs.out_dir = Some(dir.clone());
    pileup_gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("pileup.AD.mtx")),
        ..Default::default()
    });
    pileup_gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("pileup.DP.mtx")),
        ..Default::default()
    });
    pileup_gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("pileup.OTH.mtx")),
        ..Default::default()
    });
    pileup_gs.out_vcf_base = Some(jfile_t::default());
    assert_eq!(csp_pileup(&mut pileup_gs), -1);

    pileup_gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("pileup.base.vcf")),
        ..Default::default()
    });
    pileup_gs.out_vcf_cells = Some(jfile_t::default());
    pileup_gs.is_genotype = true;
    assert_eq!(csp_pileup(&mut pileup_gs), -1);
}

#[test]
fn cli_gzip_writes_bgzf_vcf_with_noodles() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-cli-gzip-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0\0tail".to_string(),
        "-p".to_string(),
        "2".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
        "--gzip".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let file = std::fs::File::open(dir.join("cellSNP.base.vcf.gz")).unwrap();
    let mut reader = noodles::bgzf::io::Reader::new(file);
    let mut text = String::new();
    reader.read_to_string(&mut text).unwrap();
    assert!(text.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));

    assert!(!dir.join("cellSNP.tag.AD.mtx.gz").exists());
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    assert!(ad.contains("1\t1\t1\n"));
}

#[test]
fn cli_header_write_failure_exits_one_before_partial_outputs_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-header-fail-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::create_dir(dir.join("cellSNP.tag.AD.mtx")).unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "-p".to_string(),
        "2".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
    assert!(!dir.join("cellSNP.tag.DP.mtx").exists());
    assert!(!dir.join("cellSNP.samples.tsv").exists());
}

#[test]
fn cli_mode_failure_maps_negative_run_result_to_main_error_one_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-mode-fail-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "-f".to_string(),
        dir.join("missing.fa").to_string_lossy().into_owned(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_accepts_named_sam_flags() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-cli-flags-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nrdup\t1024\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "dup,secondary".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_skips_unknown_snp_chromosome_even_when_min_count_is_zero() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-fetch-missing-chrom-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nmissing\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!vcf.contains("missing\t10\t.\tA\tG\t.\tPASS\tAD=0;DP=0;OTH=0"));
    assert!(!vcf.lines().any(|line| line.starts_with("missing\t")));
}

#[test]
fn cli_inclflag_requires_named_sam_flag() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-inclflag-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "proper\t99\tsq0\t8\t60\t5M\t=\t8\t5\tACGTA\tIIIII\n",
            "plain\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--inclFLAG".to_string(),
        "PROPER_PAIR".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_flags_match_bam_str2flag_numeric_prefixes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-hex-flag-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nkeep\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\ndup\t1024\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "DUP\0,UNMAP".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_flags_accept_hex_marker_without_digits_like_bam_str2flag() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-hex-empty-flag-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nkeep\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\ndup\t1024\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "+0xg".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=2;DP=2;OTH=0"));
}

#[test]
fn cli_flags_reject_non_htslib_separators() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bad-flag-sep-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--exclFLAG".to_string(),
        "DUP|SECONDARY".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_countorphan_controls_anomalous_pair_filter() {
    let base = temp_dir().join(format!("cellsnp-lite-rs-cli-orphan-{}", std::process::id()));
    let default_dir = base.join("default");
    let count_dir = base.join("count");
    std::fs::create_dir_all(&default_dir).unwrap();
    std::fs::create_dir_all(&count_dir).unwrap();
    let sam_path = base.join("input.sam");
    let vcf_path = base.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\norphan\t1\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let common = [
        "-s",
        sam_path.to_str().unwrap(),
        "-R",
        vcf_path.to_str().unwrap(),
        "-I",
        "Sample_0",
        "--cellTAG",
        "None",
        "--UMItag",
        "None",
        "--minCOUNT",
        "1",
        "--minLEN",
        "1",
        "--minMAPQ",
        "0",
        "--exclFLAG",
        "0",
    ];
    let mut argv = vec!["cellsnp-lite".to_string()];
    argv.extend(common.iter().map(|s| (*s).to_string()));
    argv.extend(["-O".to_string(), default_dir.to_string_lossy().into_owned()]);
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let default_vcf = std::fs::read_to_string(default_dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!default_vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));

    let mut argv = vec!["cellsnp-lite".to_string()];
    argv.extend(common.iter().map(|s| (*s).to_string()));
    argv.extend([
        "-O".to_string(),
        count_dir.to_string_lossy().into_owned(),
        "--countORPHAN".to_string(),
    ]);
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let count_vcf = std::fs::read_to_string(count_dir.join("cellSNP.base.vcf")).unwrap();
    assert!(count_vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_genotype_writes_cells_vcf_sample_columns() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-genotype-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "-p".to_string(),
        "2".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
        "--genotype".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.cells.vcf")).unwrap();
    assert!(vcf.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_0\n"));
    assert!(!vcf.contains("tail"));
    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "Sample_0\n");
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0\tGT:AD:DP:OTH:PL:ALL\t"));
    assert!(vcf.contains(":1:1:0:"));
}

#[test]
fn cli_genotype_doubletgl_writes_five_pl_values() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-doubletgl-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
        "--genotype".to_string(),
        "--doubletGL".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.cells.vcf")).unwrap();
    let record = vcf
        .lines()
        .find(|line| line.starts_with("sq0\t10\t"))
        .unwrap();
    let sample = record.split('\t').nth(9).unwrap();
    let pl = sample.split(':').nth(4).unwrap();
    assert_eq!(pl.split(',').count(), 5);
}

#[test]
fn cli_targets_vcf_limits_pileup_to_target_sites() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-targets-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("targets.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-T".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let records: Vec<_> = vcf.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(records, vec!["sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"]);
}

#[test]
fn cli_targets_vcf_outputs_sites_in_coordinate_order() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-target-order-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("targets.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\nsq0\t8\t.\tA\tT\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-T".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let records: Vec<_> = vcf.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(records.len(), 2);
    assert!(records[0].starts_with("sq0\t8\t"));
    assert!(records[1].starts_with("sq0\t10\t"));
}

#[test]
fn cli_targets_vcf_emits_duplicate_positions_once() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-target-dups-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("targets.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-T".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let records: Vec<_> = vcf.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(records, vec!["sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"]);
}

#[test]
fn cli_fetch_accepts_chr_alias_between_vcf_and_sam_header() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-chr-alias-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50\nr1\t0\tchr1\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("1\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_respects_max_depth_per_input_file() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-max-depth-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--maxDEPTH".to_string(),
        "1".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_counts_multiple_sample_id_inputs() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-multisample-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_a = dir.join("a.sam");
    let sam_b = dir.join("b.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_a,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &sam_b,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        format!("{},{}", sam_a.to_string_lossy(), sam_b.to_string_lossy()),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "A,B".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "A\nB\n");
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let ad_records: Vec<_> = ad.lines().skip(3).collect();
    let dp_records: Vec<_> = dp.lines().skip(3).collect();
    assert_eq!(ad_records, vec!["1\t1\t1"]);
    assert!(dp_records.contains(&"1\t1\t1"));
    assert!(dp_records.contains(&"1\t2\t1"));
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=2;OTH=0"));
}

#[test]
#[cfg(unix)]
fn cli_fetch_preserves_raw_non_utf8_paths_like_c_argv_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-raw-paths-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join(std::ffi::OsString::from_vec(b"input_\xff.sam".to_vec()));
    let vcf_path = dir.join(std::ffi::OsString::from_vec(b"sites_\xfe.vcf".to_vec()));
    let out_dir = dir.join(std::ffi::OsString::from_vec(b"out_\xfd".to_vec()));
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let arg_path = |p: &PathBuf| -> String {
        p.as_os_str()
            .as_bytes()
            .iter()
            .map(|&b| b as char)
            .collect()
    };

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        arg_path(&sam_path),
        "-O".to_string(),
        arg_path(&out_dir),
        "-R".to_string(),
        arg_path(&vcf_path),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(out_dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_sam_file_list() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sam-list-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_a = dir.join("a.sam");
    let sam_b = dir.join("b.sam");
    let list_path = dir.join("inputs.txt");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_a,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &sam_b,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &list_path,
        format!("{}\n{}\n", sam_a.to_string_lossy(), sam_b.to_string_lossy()),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-S".to_string(),
        list_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "sampleA,sampleB".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=2;DP=2;OTH=0"));
    assert_eq!(samples, "sampleA\nsampleB\n");
}

#[test]
fn cli_fetch_treats_plain_sam_with_bam_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sam-as-bam-fetch-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.bam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_treats_plain_sam_with_cram_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sam-as-cram-fetch-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.cram");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_gzip_sam_input_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-gzip-sam-fetch-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam.gz");
    let vcf_path = dir.join("sites.vcf");
    let file = std::fs::File::create(&sam_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer
        .write_all(
            b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        )
        .unwrap();
    writer.finish().unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_bgzf_sam_input_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bgzf-sam-fetch-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam.bgz");
    let vcf_path = dir.join("sites.vcf");
    let file = std::fs::File::create(&sam_path).unwrap();
    let mut writer = noodles::bgzf::io::Writer::new(file);
    writer
        .write_all(
            b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        )
        .unwrap();
    writer.try_finish().unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_bgzf_sam_file_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bgzf-sam-list-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let list_path = dir.join("inputs.txt.gz");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let file = std::fs::File::create(&list_path).unwrap();
    let mut writer = noodles::bgzf::io::Writer::new(file);
    writer
        .write_all(format!("{}\n", sam_path.to_string_lossy()).as_bytes())
        .unwrap();
    writer.try_finish().unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-S".to_string(),
        list_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_detects_bam_content_without_bam_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-renamed-bam-fetch-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("reads.data");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        bam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_plain_gzip_sam_file_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-gzip-sam-list-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let list_path = dir.join("inputs.txt.gz");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let file = std::fs::File::create(&list_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer
        .write_all(format!("{}\n", sam_path.to_string_lossy()).as_bytes())
        .unwrap();
    writer.finish().unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-S".to_string(),
        list_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_sample_id_list() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sample-list-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_a = dir.join("a.sam");
    let sam_b = dir.join("b.sam");
    let sample_list_path = dir.join("samples.txt");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_a,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &sam_b,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(&sample_list_path, "sampleA\nsampleB\n").unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        format!("{},{}", sam_a.to_string_lossy(), sam_b.to_string_lossy()),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-i".to_string(),
        sample_list_path.to_string_lossy().into_owned(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert_eq!(samples, "sampleA\nsampleB\n");
    assert!(dp.lines().skip(3).any(|line| line == "1\t2\t1"));
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=2;OTH=0"));
}

#[test]
fn cli_fetch_accepts_inline_sample_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-inline-samples-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-i".to_string(),
        ":inlineSample".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "inlineSample\n");
}

#[test]
fn cli_fetch_accepts_bgzf_sample_id_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bgzf-samples-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let sample_path = dir.join("samples.tsv.gz");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let file = std::fs::File::create(&sample_path).unwrap();
    let mut writer = noodles::bgzf::io::Writer::new(file);
    writer.write_all(b"sampleA\n").unwrap();
    writer.try_finish().unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-i".to_string(),
        sample_path.to_string_lossy().into_owned(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert_eq!(samples, "sampleA\n");
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_chrom_mode_writes_inferred_sites() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-chrom-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert_eq!(samples, "Sample_0\n");
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_rejects_unknown_chromosome_like_c_iterator_setup() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-missing-chrom-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup_missing_chrom.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "missing".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_pileup_accepts_gzip_sam_input_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-gzip-sam-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam.gz");
    let file = std::fs::File::create(&sam_path).unwrap();
    let mut writer = GzEncoder::new(file, Compression::default());
    writer
        .write_all(
            b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        )
        .unwrap();
    writer.finish().unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_accepts_bgzf_sam_input_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bgzf-sam-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam.bgz");
    let file = std::fs::File::create(&sam_path).unwrap();
    let mut writer = noodles::bgzf::io::Writer::new(file);
    writer
        .write_all(
            b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        )
        .unwrap();
    writer.try_finish().unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_treats_plain_sam_with_bam_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sam-as-bam-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_treats_plain_sam_with_cram_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-sam-as-cram-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.cram");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_detects_bam_content_without_bam_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-renamed-bam-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("reads.data");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        bam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_chrom_uses_c_string_name_before_nul() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-chrom-nul-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let missing_after_nul = dir.join("missing.sam");

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        format!(
            "{}\0,{}",
            sam_path.to_string_lossy(),
            missing_after_nul.to_string_lossy()
        ),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0\0,sq1".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
    assert!(!vcf.contains("tail"));
}

#[test]
fn cli_pileup_chrom_accepts_comma_separated_chromosomes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-multichrom-pileup-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "@SQ\tSN:sq1\tLN:50\n",
            "r0\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "r1\t0\tsq1\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0,sq1".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
    assert!(vcf.contains("sq1\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn cli_pileup_uses_lowercase_fasta_ref_like_seq_nt16() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-lower-ref-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    let fasta_path = dir.join("ref.fa");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(&fasta_path, ">sq0\nnnnnnnnnnnnnnnnnnnnn\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-f".to_string(),
        fasta_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tN\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_counts_barcode_inputs_with_auto_umi() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-barcodes-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\nr2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\tCB:Z:cellB\tUB:Z:u2\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::write(&barcode_path, "cellB\ncellA\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "cellA\ncellB\n");
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let ad_records: Vec<_> = ad.lines().skip(3).collect();
    let dp_records: Vec<_> = dp.lines().skip(3).collect();
    assert_eq!(ad_records, vec!["1\t1\t1"]);
    assert!(dp_records.contains(&"1\t1\t1"));
    assert!(dp_records.contains(&"1\t2\t1"));
}

#[test]
fn cli_fetch_rejects_numeric_barcode_tag_like_bam_aux2z() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-numeric-cb-tag-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:i:1\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::write(&barcode_path, "1\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!vcf.contains("sq0\t10\t"));
}

#[test]
fn cli_fetch_rejects_numeric_umi_tag_like_bam_aux2z() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-numeric-ub-tag-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:i:1\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::write(&barcode_path, "cellA\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!vcf.contains("sq0\t10\t"));
}

#[test]
fn csp_fetch_uses_indexed_bam_when_bai_exists() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-fetch-bam-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("input.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("input.bam.bai").exists());
    std::fs::rename(dir.join("input.bam.bai"), dir.join("input.bai")).unwrap();
    assert!(dir.join("input.bai").exists());
    assert!(!dir.join("input.bam.bai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_fetch(&mut gs), 0);
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(ad.contains("1\t1\t1\n"));
    assert!(dp.contains("1\t1\t1\n"));
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn csp_fetch_reports_no_reads_at_position_zero_like_c() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-bam-negpos-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let bam_path = dir.join("input.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.pl = vec![snp_t {
        chr: Some("sq0".to_string()),
        pos: -1,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }];
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_fetch(&mut gs), 0);
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t0\t.\tA\tG\t.\tPASS\tAD=0;DP=0;OTH=0"));
}

#[test]
fn fetch_snp_uses_cell_and_umi_tags_from_sam() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-tags-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("tagged.sam");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cell0\tUB:Z:umi0\n",
            "r2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cell0\tUB:Z:umi0\n",
            "r3\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cell1\tUB:Z:umi1\n",
        ),
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.barcodes = vec!["cell0".to_string(), "cell1".to_string()];
    gs.nbarcode = 2;
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = Some("UB".to_string());
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&sam_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 2);
    assert_eq!(mplp.dp, 2);
    assert_eq!(mplp.hsg.get("cell0").unwrap().ad, 1);
    assert_eq!(mplp.hsg.get("cell1").unwrap().ad, 1);
}

#[test]
#[cfg(unix)]
fn fetch_snp_uses_raw_non_utf8_sam_path_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-fetch-path-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join(std::ffi::OsString::from_vec(b"input_\xff.sam".to_vec()));
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path.clone()];
    gs.nin = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;

    let snp = snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    };
    let mut bfs = vec![csp_bam_fs::open(&sam_path, &gs).unwrap()];
    let mut mplp = csp_mplp_init();
    assert_eq!(csp_mplp_prepare(&mut mplp, &gs), 0);
    assert_eq!(fetch_snp(&snp, &mut bfs, &mut mplp, &gs), 0);
    assert_eq!(mplp.ad, 1);
    assert_eq!(mplp.dp, 1);
    assert_eq!(mplp.hsg.get("Sample_0").unwrap().ad, 1);
}

#[test]
fn csp_pileup_writes_inferred_sites_from_sam() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-pileup-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(dp.contains("3\t1\t1\n"));
    assert!(ad.contains("5\t1\t0\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
    let positions: Vec<i64> = vcf
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(positions, vec![8, 9, 10, 11, 12]);
}

#[test]
fn csp_pileup_partitions_by_declared_nchrom_like_c_not_chrom_vector_len() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-declared-nchrom-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\n@SQ\tSN:sq1\tLN:50\nr0\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t0\tsq1\t8\t60\t5M\t*\t0\t0\tTTTTT\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string(), "sq1".to_string()];
    gs.nchrom = 1;
    gs.nthread = 2;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t."));
    assert!(!vcf.contains("sq1\t"));
}

#[test]
#[cfg(unix)]
fn csp_pileup_uses_raw_non_utf8_sam_path_like_c_path_bytes() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-path-raw-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join(std::ffi::OsString::from_vec(b"pileup_\xfe.sam".to_vec()));
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
}

#[test]
fn csp_pileup_target_chrom_uses_c_string_before_nul_like_regidx() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-target-nul-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.is_target = true;
    gs.targets = Some(Regidx::new([snp_t {
        chr: Some("sq0".to_string()),
        pos: 9,
        ref_: b'A' as i8,
        alt: b'G' as i8,
    }]));
    gs.pl.clear();
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert_eq!(vcf.lines().filter(|line| !line.starts_with('#')).count(), 1);
}

#[test]
fn csp_pileup_final_merge_failure_removes_tmp_files_like_c_clean_path() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-merge-clean-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let ad_dir = dir.join("cellSNP.tag.AD.mtx");
    std::fs::create_dir(&ad_dir).unwrap();

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![sam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(ad_dir.clone()),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });

    assert_eq!(csp_pileup(&mut gs), -1);
    assert!(ad_dir.is_dir());
    assert!(!dir.join("cellSNP.tag.AD.mtx.0").exists());
    assert!(!dir.join("cellSNP.tag.DP.mtx.0").exists());
    assert!(!dir.join("cellSNP.tag.OTH.mtx.0").exists());
}

#[test]
fn csp_pileup_uses_indexed_bam_when_bai_exists() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-pileup-bam-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    let bam_path = dir.join("pileup.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("pileup.bam.bai").exists());
    std::fs::rename(dir.join("pileup.bam.bai"), dir.join("pileup.bai")).unwrap();
    assert!(dir.join("pileup.bai").exists());
    assert!(!dir.join("pileup.bam.bai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn csp_pileup_indexed_bam_fast_path_counts_barcode_umi_tags() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-bam-tags-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    let bam_path = dir.join("pileup.bam");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
            "r2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
            "r3\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u2\n",
            "r4\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellB\tUB:Z:u3\n",
        ),
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.barcode_file = Some(dir.join("barcodes.tsv"));
    gs.barcodes = vec!["cellA".to_string()];
    gs.barcodes_present = true;
    gs.nbarcode = 1;
    gs.cell_tag = Some("CB".to_string());
    gs.umi_tag = Some("UB".to_string());
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("3\t1\t2\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=2;OTH=0"));
}

#[test]
fn csp_pileup_uses_bam_csi_index_like_sam_index_load() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-pileup-csi-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    let bam_path = dir.join("pileup.bam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .args(["view", "-b", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["index", "-c"])
        .arg(&bam_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("pileup.bam.csi").exists());
    std::fs::rename(dir.join("pileup.bam.csi"), dir.join("pileup.csi")).unwrap();
    assert!(dir.join("pileup.csi").exists());
    assert!(!dir.join("pileup.bam.csi").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![bam_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
}

#[test]
fn csp_pileup_uses_cram_with_reference() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-cram-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    let sam_path = dir.join("pileup.sam");
    let cram_path = dir.join("pileup.cram");
    std::fs::write(
        &fasta_path,
        ">sq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
    )
    .unwrap();
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .arg("faidx")
        .arg(&fasta_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["view", "-C", "-T"])
        .arg(&fasta_path)
        .args(["-o"])
        .arg(&cram_path)
        .arg(&sam_path)
        .status()
        .unwrap();
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&cram_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("pileup.cram.crai").exists());
    std::fs::rename(dir.join("pileup.cram.crai"), dir.join("pileup.crai")).unwrap();
    assert!(dir.join("pileup.crai").exists());
    assert!(!dir.join("pileup.cram.crai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![PathBuf::from(format!(
        "{}\0ignored",
        cram_path.to_string_lossy()
    ))];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(PathBuf::from(format!(
        "{}\0ignored",
        fasta_path.to_string_lossy()
    )));
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tC\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn csp_pileup_detects_cram_content_without_cram_extension_like_hts_open() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-pileup-renamed-cram-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    let sam_path = dir.join("pileup.sam");
    let cram_path = dir.join("pileup.data");
    std::fs::write(
        &fasta_path,
        ">sq0\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
    )
    .unwrap();
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .arg("faidx")
        .arg(&fasta_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["view", "-C", "-T"])
        .arg(&fasta_path)
        .args(["-o"])
        .arg(&cram_path)
        .arg(&sam_path)
        .status()
        .unwrap();
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&cram_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("pileup.data.crai").exists());
    std::fs::rename(dir.join("pileup.data.crai"), dir.join("pileup.crai")).unwrap();
    assert!(dir.join("pileup.crai").exists());
    assert!(!dir.join("pileup.data.crai").exists());

    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.in_fns = vec![cram_path];
    gs.nin = 1;
    gs.chroms = vec!["sq0".to_string()];
    gs.nchrom = 1;
    gs.sample_ids = vec!["Sample_0".to_string()];
    gs.nsid = 1;
    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.refseq_file = Some(fasta_path);
    gs.min_count = 1;
    gs.min_maf = 0.0;
    gs.min_len = 1;
    gs.min_mapq = 0;
    gs.rflag_filter = 0;
    gs.no_orphan = false;
    gs.max_depth = -1;
    gs.out_dir = Some(dir.clone());
    gs.out_mtx_ad = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.AD.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_dp = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.DP.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_mtx_oth = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.tag.OTH.mtx")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    gs.out_vcf_base = Some(jfile_t {
        fn_: Some(dir.join("cellSNP.base.vcf")),
        fm: Some("ab".to_string()),
        ..Default::default()
    });
    output_headers(
        gs.out_mtx_ad.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_dp.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    output_headers(
        gs.out_mtx_oth.as_mut().unwrap(),
        "wb",
        CSP_MTX_HEADER,
        CSP_MTX_HEADER.len(),
    );
    let vcf_header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    output_headers(
        gs.out_vcf_base.as_mut().unwrap(),
        "wb",
        vcf_header,
        vcf_header.len(),
    );

    assert_eq!(csp_pileup(&mut gs), 0);
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(dp.contains("5\t1\t5\n"));
    assert!(vcf.contains("sq0\t10\t.\tC\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_targets_vcf_uses_indexed_cram_chr_alias() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-target-cram-alias-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let fasta_path = dir.join("ref.fa");
    let sam_path = dir.join("input.sam");
    let cram_path = dir.join("input.cram");
    let vcf_path = dir.join("targets.vcf");
    std::fs::write(
        &fasta_path,
        ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n",
    )
    .unwrap();
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50\nr1\t0\tchr1\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let Ok(status) = Command::new(samtools())
        .arg("faidx")
        .arg(&fasta_path)
        .status()
    else {
        skipped("samtools");
        return;
    };
    assert!(status.success());
    let status = Command::new(samtools())
        .args(["view", "-C", "-T"])
        .arg(&fasta_path)
        .args(["-o"])
        .arg(&cram_path)
        .arg(&sam_path)
        .status()
        .unwrap();
    assert!(status.success());
    let status = Command::new(samtools())
        .arg("index")
        .arg(&cram_path)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.join("input.cram.crai").exists());

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        cram_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-T".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-f".to_string(),
        fasta_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("1\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert!(dp.contains("1\t1\t1\n"));
}

#[test]
fn cli_fetch_applies_min_mapq_filter() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-minmapq-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "low\t0\tsq0\t8\t10\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "high\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "20".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert!(dp.contains("1\t1\t1\n"));
}

#[test]
fn cli_fetch_applies_min_len_filter() {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-cli-minlen-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "short\t0\tsq0\t8\t60\t2M\t*\t0\t0\tAC\tII\n",
            "long\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "3".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert!(dp.contains("1\t1\t1\n"));
}

#[test]
fn cli_numeric_options_follow_atoi_prefix_rules() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-atoi-options-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "low\t0\tsq0\t8\t10\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "high\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "abc".to_string(),
        "--minLEN".to_string(),
        "1\0tail".to_string(),
        "--minMAPQ".to_string(),
        "20\0tail".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_numeric_options_clamp_large_numbers() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-atoi-overflow-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "low\t0\tsq0\t8\t10\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "high\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "2147483648".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    // In C the number becomes negative and no read is filtered.
    assert!(!vcf.contains("sq0\t10\t"));
}

#[test]
fn cli_minmaf_uses_c_locale_byte_whitespace_like_atof() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-atof-raw-space-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let min_maf: String = [0xa0, b'0', b'.', b'9']
        .iter()
        .map(|&b| b as char)
        .collect();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        min_maf,
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_minmaf_accepts_inf_prefix_like_atof() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-atof-inf-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "infinitude".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS"));
}

#[test]
fn cli_minmaf_accepts_hex_float_prefix_like_atof() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-atof-hex-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0x1p1tail".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert!(!vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS"));
}

#[test]
fn cli_pileup_chrom_applies_min_mapq_filter() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-pileup-minmapq-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "low\t0\tsq0\t8\t10\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "high\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "20".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
    assert!(dp.contains("3\t1\t1\n"));
}

#[test]
fn cli_accepts_attached_short_option_arguments_like_getopt() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-attached-short-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("attached.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        format!("-s{}", sam_path.to_string_lossy()),
        format!("-O{}", dir.to_string_lossy()),
        "-ISample_0".to_string(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "Sample_0\n");
}

#[test]
fn cli_accepts_equals_long_option_arguments_like_getopt_long() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-long-equals-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("equals.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-".to_string(),
        format!("--samFile={}", sam_path.to_string_lossy()),
        format!("--outDir={}", dir.to_string_lossy()),
        "--sampleIDs=Sample_0".to_string(),
        "--chrom=sq0\0,sq1".to_string(),
        "--cellTAG=None".to_string(),
        "--UMItag=None".to_string(),
        "--minCOUNT=1".to_string(),
        "--minLEN=1".to_string(),
        "--minMAPQ=0".to_string(),
        "--exclFLAG=0".to_string(),
        "--countORPHAN".to_string(),
        "--".to_string(),
        "--bad-option-after-sentinel".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "Sample_0\n");
}

#[test]
fn cli_main_preserves_raw_non_ascii_argv_bytes_like_c_main() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-main-raw-argv-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("rawargv.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let status = Command::new(env!("CARGO_BIN_EXE_cellsnp-lite"))
        .arg(format!("--samFile={}", sam_path.to_string_lossy()))
        .arg(format!("--outDir={}", dir.to_string_lossy()))
        .arg("--sampleIDs=é")
        .arg("--chrom=sq0")
        .arg("--cellTAG=None")
        .arg("--UMItag=None")
        .arg("--minCOUNT=1")
        .arg("--minLEN=1")
        .arg("--minMAPQ=0")
        .arg("--exclFLAG=0")
        .arg("--countORPHAN")
        .status()
        .unwrap();
    assert!(status.success());

    let samples = std::fs::read(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, b"\xc3\xa9\n");
}

#[test]
fn cli_rejects_raw_non_ascii_short_option_without_panicking_like_getopt() {
    let argv = vec!["cellsnp-lite".to_string(), format!("-{}", 0xff_u8 as char)];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_accepts_unambiguous_long_option_abbreviations_like_getopt_long() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-long-abbrev-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("abbrev.sam");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        format!("--samfile={}", sam_path.to_string_lossy()),
        format!("--outD={}", dir.to_string_lossy()),
        "--sampleids=Sample_0".to_string(),
        "--chr".to_string(),
        "sq0".to_string(),
        "--cellT=None".to_string(),
        "--UMI=None".to_string(),
        "--minCO=1".to_string(),
        "--minLE=1".to_string(),
        "--minMap=0".to_string(),
        "--exclF=0".to_string(),
        "--countO".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "Sample_0\n");
}

#[test]
fn cli_rejects_ambiguous_long_option_abbreviations_like_getopt_long() {
    let argv = vec![
        "cellsnp-lite".to_string(),
        "--sam".to_string(),
        "x".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 1);
}

#[test]
fn cli_pileup_chrom_applies_min_len_filter() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-pileup-minlen-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("pileup.sam");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "short\t0\tsq0\t8\t60\t3M\t*\t0\t0\tACG\tIII\n",
            "long\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "--chrom".to_string(),
        "sq0".to_string(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "4".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tG\tA\t.\tPASS\tAD=0;DP=1;OTH=0"));
    assert!(dp.contains("3\t1\t1\n"));
}

#[test]
fn cli_fetch_suppresses_duplicate_umi_per_barcode() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-dup-umi-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "r1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
            "r2\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
            "r3\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u2\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::write(&barcode_path, "cellA\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let ad = std::fs::read_to_string(dir.join("cellSNP.tag.AD.mtx")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=2;DP=2;OTH=0"));
    assert!(ad.contains("1\t1\t2\n"));
    assert!(dp.contains("1\t1\t2\n"));
}

#[test]
fn cli_fetch_accepts_bgzf_barcode_file_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-bgzf-barcodes-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv.gz");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    let file = std::fs::File::create(&barcode_path).unwrap();
    let mut writer = noodles::bgzf::io::Writer::new(file);
    writer.write_all(b"cellA\n").unwrap();
    writer.try_finish().unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    assert_eq!(samples, "cellA\n");
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
}

#[test]
fn cli_fetch_accepts_inline_barcode_list_like_hts_readlines() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-inline-barcodes-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\nr1\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        ":cellA".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let samples = std::fs::read_to_string(dir.join("cellSNP.samples.tsv")).unwrap();
    assert_eq!(samples, "cellA\n");
}

#[test]
fn cli_fetch_default_excludes_duplicate_without_umi() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-default-noumi-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "keep\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
            "dup\t1024\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=1;DP=1;OTH=0"));
    assert!(dp.contains("1\t1\t1\n"));
}

#[test]
fn cli_fetch_default_allows_duplicate_with_umi() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-default-umi-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    let barcode_path = dir.join("barcodes.tsv");
    std::fs::write(
        &sam_path,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:sq0\tLN:50\n",
            "keep\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u1\n",
            "dup\t1024\tsq0\t8\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tCB:Z:cellA\tUB:Z:u2\n",
        ),
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();
    std::fs::write(&barcode_path, "cellA\n").unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-b".to_string(),
        barcode_path.to_string_lossy().into_owned(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let dp = std::fs::read_to_string(dir.join("cellSNP.tag.DP.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=2;DP=2;OTH=0"));
    assert!(dp.contains("1\t1\t2\n"));
}

#[test]
fn cli_fetch_counts_ambiguous_read_base_as_other() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-ambiguous-base-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("sites.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\namb\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACRTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-R".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let oth = std::fs::read_to_string(dir.join("cellSNP.tag.OTH.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=0;DP=0;OTH=1"));
    assert!(oth.contains("1\t1\t1\n"));
}

#[test]
fn cli_targets_pileup_counts_ambiguous_read_base_as_other() {
    let dir = temp_dir().join(format!(
        "cellsnp-lite-rs-cli-target-ambiguous-base-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let sam_path = dir.join("input.sam");
    let vcf_path = dir.join("targets.vcf");
    std::fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:50\namb\t0\tsq0\t8\t60\t5M\t*\t0\t0\tACRTA\tIIIII\n",
    )
    .unwrap();
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nsq0\t10\t.\tA\tG\t.\tPASS\t.\n",
    )
    .unwrap();

    let argv = vec![
        "cellsnp-lite".to_string(),
        "-s".to_string(),
        sam_path.to_string_lossy().into_owned(),
        "-O".to_string(),
        dir.to_string_lossy().into_owned(),
        "-T".to_string(),
        vcf_path.to_string_lossy().into_owned(),
        "-I".to_string(),
        "Sample_0".to_string(),
        "--cellTAG".to_string(),
        "None".to_string(),
        "--UMItag".to_string(),
        "None".to_string(),
        "--minCOUNT".to_string(),
        "1".to_string(),
        "--minMAF".to_string(),
        "0".to_string(),
        "--minLEN".to_string(),
        "1".to_string(),
        "--minMAPQ".to_string(),
        "0".to_string(),
        "--exclFLAG".to_string(),
        "0".to_string(),
        "--countORPHAN".to_string(),
    ];
    assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);

    let vcf = std::fs::read_to_string(dir.join("cellSNP.base.vcf")).unwrap();
    let oth = std::fs::read_to_string(dir.join("cellSNP.tag.OTH.mtx")).unwrap();
    assert!(vcf.contains("sq0\t10\t.\tA\tG\t.\tPASS\tAD=0;DP=0;OTH=1"));
    assert!(oth.contains("1\t1\t1\n"));
}

#[test]
fn header_constants_match_original_c_macros() {
    assert_eq!(CSP_NAME, "cellsnp-lite");
    assert_eq!(CSP_VERSION, "1.2.4");
    assert_eq!(CSP_NCHROM, 22);
    assert_eq!(CSP_CELL_TAG, "CB");
    assert_eq!(CSP_UMI_TAG, "Auto");
    assert_eq!(CSP_NTHREAD, 1);
    assert_eq!(CSP_MIN_COUNT, 20);
    assert_eq!(CSP_MIN_MAF, 0.0);
    assert_eq!(CSP_MIN_LEN, 30);
    assert_eq!(CSP_MIN_MAPQ, 20);
    assert_eq!(
        CSP_EXCL_FMASK_UMI,
        BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL
    );
    assert_eq!(
        CSP_EXCL_FMASK_NOUMI,
        BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP
    );
    assert_eq!(CSP_INCL_FMASK, 0);
    assert_eq!(CSP_MAX_DEPTH, 0);
    assert_eq!(CSP_MAX_PILEUP, 0);
    assert_eq!(CSP_NO_ORPHAN, 1);
    assert_eq!(CSP_TMP_ZIP, 1);
    assert_eq!(TP_EUNDEF, 1);
    assert_eq!(TP_EMFILE, 2);
    assert_eq!(TP_MAX_OPEN, 1024);
    assert_eq!(JF_GZIP, 1);
    assert_eq!(JF_BGZIP, 2);
    assert_eq!(JF_ZIP_TYPE, JF_BGZIP);
    assert_eq!(INT_MAX, i32::MAX);
    assert_eq!(EOF, -1);
    assert_eq!(
        BAM_FLAG_NAMES,
        [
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
        ]
    );
}

#[test]
fn jsam_header_macros_match_htslib_base_and_cigar_rules() {
    assert_eq!(BAM_CMATCH, 0);
    assert_eq!(BAM_CINS, 1);
    assert_eq!(BAM_CDEL, 2);
    assert_eq!(BAM_CREF_SKIP, 3);
    assert_eq!(BAM_CSOFT_CLIP, 4);
    assert_eq!(BAM_CHARD_CLIP, 5);
    assert_eq!(BAM_CPAD, 6);
    assert_eq!(BAM_CEQUAL, 7);
    assert_eq!(BAM_CDIFF, 8);
    assert_eq!(BAM_CBACK, 9);

    let packed = (37 << BAM_CIGAR_SHIFT) | BAM_CDIFF;
    assert_eq!(get_cigar_op(packed), BAM_CDIFF);
    assert_eq!(get_cigar_len(packed), 37);
    assert_eq!(get_cigar_op(-1), BAM_CIGAR_MASK);
    assert_eq!(get_cigar_len(-1), 268_435_455);

    assert_eq!(csp_nt5_str, b"ACGTN");
    assert_eq!(CSP_NT5_STR, csp_nt5_str);
    assert_eq!(seq_nt16_str, b"=ACMGRSVTWYHKDBN");
    assert_eq!(SEQ_NT16_STR, seq_nt16_str);
    assert_eq!(
        seq_nt16_int,
        [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4]
    );
    assert_eq!(seq_nt16_table[b'A' as usize], 1);
    assert_eq!(seq_nt16_table[b'a' as usize], 1);
    assert_eq!(seq_nt16_table[b'M' as usize], 3);
    assert_eq!(seq_nt16_table[b'.' as usize], 15);
    let encoded: Vec<i8> = b"=ACMGRSVTWYHKDBN"
        .iter()
        .map(|&b| seq_nt16_table[b as usize])
        .collect();
    assert_eq!(
        encoded,
        [15, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]
    );

    assert_eq!(seq_nt16_char2idx('A' as i32), 1);
    assert_eq!(seq_nt16_char2idx('m' as i32), 3);
    assert_eq!(seq_nt16_char2idx('N' as i32), 15);
    assert_eq!(seq_nt16_char2idx('.' as i32), 15);
    assert_eq!(seq_nt16_idx2int(1), 0);
    assert_eq!(seq_nt16_idx2int(2), 1);
    assert_eq!(seq_nt16_idx2int(4), 2);
    assert_eq!(seq_nt16_idx2int(8), 3);
    assert_eq!(seq_nt16_idx2int(15), 4);
    assert_eq!(seq_nt16_idx2int(3), 4);
    assert_eq!(seq_nt16_char2int('g' as i32), 2);
    assert_eq!(seq_nt16_char2int('m' as i32), 4);
    assert_eq!(seq_nt16_int2char(3), 'T' as i8);
    assert_eq!(bam_seq_idx2base(4), 'G' as i8);
    assert_eq!(bam_seq_idx2base(15), 'N' as i8);
    assert_eq!(bam_seq_qual2char(30), 63);
    assert_eq!(bam_seq_qual2char(120), -103);
}

#[test]
fn bam_str2flag_matches_htslib_name_and_numeric_forms() {
    assert_eq!(
        bam_str2flag("UNMAP,SECONDARY,QCFAIL"),
        Some(CSP_EXCL_FMASK_UMI)
    );
    assert_eq!(
        bam_str2flag("UNMAP,SECONDARY,QCFAIL,DUP"),
        Some(CSP_EXCL_FMASK_NOUMI)
    );
    assert_eq!(bam_str2flag("dup"), Some(BAM_FDUP));
    assert_eq!(bam_str2flag("DUP\0,UNMAP"), Some(BAM_FDUP));
    assert_eq!(bam_str2flag("0"), Some(0));
    assert_eq!(bam_str2flag("010"), Some(8));
    assert_eq!(bam_str2flag("0x10"), Some(BAM_FREVERSE));
    assert_eq!(bam_str2flag("123xyz"), Some(123));
    assert_eq!(bam_str2flag("2147483648"), None);
    assert_eq!(bam_str2flag("9223372036854775808"), None);
    assert_eq!(bam_str2flag("-9223372036854775808"), None);
    assert_eq!(bam_str2flag("DUP|SECONDARY"), None);
    assert_eq!(bam_str2flag(""), Some(0));
}

#[test]
fn bam_flag2str_matches_htslib_flag_name_order() {
    assert_eq!(bam_flag2str(0), "");
    assert_eq!(bam_flag2str(CSP_EXCL_FMASK_UMI), "UNMAP,SECONDARY,QCFAIL");
    assert_eq!(
        bam_flag2str(CSP_EXCL_FMASK_NOUMI),
        "UNMAP,SECONDARY,QCFAIL,DUP"
    );
    assert_eq!(
        bam_flag2str(BAM_FPAIRED | BAM_FMREVERSE | BAM_FSUPPLEMENTARY),
        "PAIRED,MREVERSE,SUPPLEMENTARY"
    );
}

#[test]
fn c_numeric_helpers_match_atoi_and_atof_prefix_rules() {
    assert_eq!(c_atoi("  -42x"), -42);
    assert_eq!(c_atoi("+17\0tail"), 17);
    assert_eq!(c_atoi("x17"), 0);
    assert_eq!(c_atoi("2147483648"), i32::MAX);
    assert_eq!(c_atoi("-2147483649"), i32::MIN);
    assert_eq!(c_atoi("999999999999999999999999"), i32::MAX);

    assert_eq!(c_atof(" \t3.5x"), 3.5);
    assert_eq!(c_atof(".5"), 0.5);
    assert_eq!(c_atof("0x10"), 16.0);
    assert_eq!(c_atof("0x1.8p1tail"), 3.0);
    assert_eq!(c_atof("1e+"), 1.0);
    assert!(c_atof("-infxyz").is_infinite());
    assert!(c_atof("nan(payload)").is_nan());
    assert!(c_atof("-nan(payload)").is_sign_negative());
    assert_eq!(c_atof("x3.5"), 0.0);
}

#[test]
fn jnumeric_macro_translations_keep_c_loop_and_format_behavior() {
    assert_eq!(min2(7, 3), 3);
    assert_eq!(max2(7, 3), 7);
    assert_eq!(min2(2.5, 2.5), 2.5);
    assert_eq!(max2(2.5, 2.5), 2.5);

    let ints = [3, 6, 6, -2];
    assert_eq!(get_sum_of_arr_i32(&ints, 4), 13);
    assert_eq!(get_sum_of_arr_i32(&ints, 0), 0);
    assert_eq!(get_idx_of_max_i32(&ints, 4), 1);
    assert_eq!(get_idx_of_max_i32(&ints, 1), 0);

    let sizes = [usize::MAX, 2, 3];
    assert_eq!(get_sum_of_arr_usize(&sizes, 3), 4);
    assert_eq!(get_idx_of_max_usize(&sizes, 3), 0);

    let floats = [1.25, f64::NAN, 2.5, 2.5];
    assert_eq!(get_sum_of_arr_f64(&floats[..1], 1), 1.25);
    assert_eq!(get_idx_of_max_f64(&floats, 4), 2);

    let mut s = KString {
        s: "prefix:".to_string(),
    };
    assert_eq!(join_arr_to_str_i32(&ints, 4, ':' as i32, "%d", &mut s), 4);
    assert_eq!(s.s, "prefix:3:6:6:-2");

    s.s.clear();
    assert_eq!(join_arr_to_str_i32(&ints, 0, ':' as i32, "%d", &mut s), 0);
    assert_eq!(s.s, "");
    assert_eq!(join_arr_to_str_i32(&ints, -3, ':' as i32, "%d", &mut s), -3);
    assert_eq!(s.s, "");

    assert_eq!(
        join_arr_to_str_usize(&sizes, 3, ',' as i32, "%zu", &mut s),
        3
    );
    assert_eq!(s.s, "18446744073709551615,2,3");

    s.s.clear();
    assert_eq!(
        join_arr_to_str_usize(&sizes, 3, ',' as i32, "%ld", &mut s),
        3
    );
    assert_eq!(s.s, "-1,2,3");

    s.s.clear();
    assert_eq!(
        join_arr_to_str_usize(&sizes, 3, ',' as i32, "%u", &mut s),
        3
    );
    assert_eq!(s.s, "4294967295,2,3");

    s.s.clear();
    assert_eq!(
        join_arr_to_str_f64(&[1.25, 2.0], 2, '|' as i32, "%.2f", &mut s),
        2
    );
    assert_eq!(s.s, "1.25|2.00");

    s.s.clear();
    assert_eq!(
        join_arr_to_str_f64(
            &[f64::NAN, f64::from_bits(f64::NAN.to_bits() | (1_u64 << 63))],
            2,
            '|' as i32,
            "%.2f",
            &mut s,
        ),
        2
    );
    assert_eq!(s.s, "nan|-nan");
}

#[test]
fn collection_reset_macros_keep_c_names_and_side_effects() {
    let mut snps = vec![
        snp_t {
            chr: Some("chr1".to_string()),
            pos: 1,
            ref_: b'A' as i8,
            alt: b'C' as i8,
        },
        snp_t {
            chr: Some("chr2".to_string()),
            pos: 2,
            ref_: b'G' as i8,
            alt: b'T' as i8,
        },
    ];
    snplist_destroy(&mut snps);
    assert!(snps.is_empty());

    let mut lu = vec![
        umi_unit_t { base: 1, qual: 30 },
        umi_unit_t { base: 2, qual: 31 },
    ];
    list_uu_reset(&mut lu);
    assert!(lu.is_empty());

    let mut lq = vec![10, 20, 30];
    list_qu_reset(&mut lq);
    assert!(lq.is_empty());

    let mut ug = map_ug_t::default();
    ug.insert("umi0");
    map_ug_reset(&mut ug);
    assert!(ug.is_empty());
    map_ug_destroy(ug);

    let mut sg = map_sg_t::default();
    let mut p = csp_plp_t {
        bc: [1, 2, 3, 4, 5],
        tc: 15,
        ad: 2,
        dp: 7,
        oth: 8,
        qu: [vec![1], vec![2], vec![3], vec![4], vec![5]],
        qmat: [[1.0; 4]; 5],
        gl: [9.0; 5],
        ngl: 3,
        ..Default::default()
    };
    p.hug.insert("umi");
    sg.insert("sample", p);
    map_sg_reset_val(&mut sg);
    let p = sg.get("sample").unwrap();
    assert_eq!(p.bc, [0; 5]);
    assert_eq!((p.tc, p.ad, p.dp, p.oth), (0, 0, 0, 0));
    assert!(p.qu.iter().all(Vec::is_empty));
    assert_eq!(p.qmat, [[0.0; 4]; 5]);
    assert_eq!(p.gl, [9.0; 5]);
    assert_eq!(p.ngl, 0);
    assert!(p.hug.is_empty());
    map_sg_destroy(sg);
}

#[test]
fn csp_predicate_macros_use_pointer_presence_like_c() {
    let mut gs = global_settings::default();
    assert!(!use_barcodes(&gs));
    assert!(!has_barcodes(&gs));
    assert!(!use_sid(&gs));
    assert!(!has_chroms(&gs));
    assert!(!has_in_fns(&gs));
    assert!(!use_umi(&gs));
    assert!(!use_target(&gs));

    gs.cell_tag = Some("None".to_string());
    gs.umi_tag = Some("None".to_string());
    gs.barcodes = vec!["cell0".to_string()];
    gs.sample_ids = vec!["s0".to_string()];
    gs.chroms = vec!["sq0".to_string()];
    gs.in_fns = vec![PathBuf::from("input.sam")];
    gs.is_target = true;

    assert!(use_barcodes(&gs));
    assert!(has_barcodes(&gs));
    assert!(use_sid(&gs));
    assert!(has_chroms(&gs));
    assert!(has_in_fns(&gs));
    assert!(use_umi(&gs));
    assert!(use_target(&gs));

    gs.cell_tag = None;
    gs.umi_tag = None;
    gs.barcodes.clear();
    gs.sample_ids.clear();
    gs.chroms.clear();
    gs.in_fns.clear();
    gs.is_target = false;

    assert!(!use_barcodes(&gs));
    assert!(!has_barcodes(&gs));
    assert!(!use_sid(&gs));
    assert!(!has_chroms(&gs));
    assert!(!has_in_fns(&gs));
    assert!(!use_umi(&gs));
    assert!(!use_target(&gs));

    gs.barcodes_present = true;
    assert!(has_barcodes(&gs));
    str_arr_destroy(&mut gs.barcodes, gs.nbarcode);
    gs.barcodes.clear();
    gs.barcodes_present = false;
    assert!(!has_barcodes(&gs));

    gs.sample_ids_present = true;
    assert!(use_sid(&gs));
    str_arr_destroy(&mut gs.sample_ids, gs.nsid);
    gs.sample_ids.clear();
    gs.sample_ids_present = false;
    assert!(!use_sid(&gs));

    gs.chroms_present = true;
    assert!(has_chroms(&gs));
    str_arr_destroy(&mut gs.chroms, gs.nchrom);
    gs.chroms.clear();
    gs.chroms_present = false;
    assert!(!has_chroms(&gs));

    gs.in_fns_present = true;
    assert!(has_in_fns(&gs));
    gs.in_fns.clear();
    gs.in_fns_present = false;
    assert!(!has_in_fns(&gs));
}

fn filter_record() -> BamRecord {
    BamRecord {
        tid: 0,
        flag: 0,
        mapq: 30,
        pos: 10,
        cigar: vec![(BAM_CMATCH, 5)],
        seq: vec![1; 5],
        qual: vec![30; 5],
        ..Default::default()
    }
}

#[test]
fn mp_func_applies_read_filters() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.rflag_filter = BAM_FSECONDARY;
    let check = |gs: &global_settings, f: &dyn Fn(&mut BamRecord)| {
        let mut rec = filter_record();
        f(&mut rec);
        mp_func("1", gs, &rec)
    };
    assert_eq!(check(&gs, &|_| {}), 0);
    assert_eq!(check(&gs, &|r| r.tid = -1), -1);
    assert_eq!(check(&gs, &|r| r.flag = BAM_FUNMAP), -1);
    assert_eq!(check(&gs, &|r| r.flag = BAM_FSECONDARY), -1);
    assert_eq!(check(&gs, &|r| r.mapq = 19), -1);
    assert_eq!(check(&gs, &|r| r.flag = BAM_FPAIRED), -1);
    assert_eq!(check(&gs, &|r| r.flag = BAM_FPAIRED | BAM_FPROPER_PAIR), 0);
    gs.rflag_require = BAM_FREVERSE;
    assert_eq!(check(&gs, &|_| {}), -1);
    assert_eq!(check(&gs, &|r| r.flag = BAM_FREVERSE), 0);
}

#[test]
fn mp_func_applies_target_overlap_filter() {
    let mut gs = global_settings::default();
    gll_set_default(&mut gs);
    gs.rflag_filter = 0;
    gs.is_target = true;
    let snp = |chr: &str, pos| snp_t {
        chr: Some(chr.to_string()),
        pos,
        ..Default::default()
    };
    // The read covers 10..=14.
    for (chr, pos, want) in [
        ("1", 9, -1),
        ("1", 10, 0),
        ("1", 14, 0),
        ("1", 15, -1),
        ("2", 12, -1),
    ] {
        gs.targets = Some(Regidx::new([snp(chr, pos)]));
        assert_eq!(mp_func("1", &gs, &filter_record()), want, "{chr}:{pos}");
    }
    gs.targets = None;
    assert_eq!(mp_func("1", &gs, &filter_record()), -1);
}

#[test]
fn thpool_runs_all_jobs_in_parallel_and_survives_panics() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Barrier};
    let pool = thpool_init(4).unwrap();
    // Passing the barrier needs four jobs to run at the same time.
    let barrier = Arc::new(Barrier::new(4));
    let sum = Arc::new(AtomicUsize::new(0));
    for i in 0..4 {
        let (barrier, sum) = (barrier.clone(), sum.clone());
        thpool_add_work(&pool, move || {
            barrier.wait();
            sum.fetch_add(i, Ordering::SeqCst);
        });
    }
    thpool_add_work(&pool, || panic!("expected by the test"));
    thpool_wait(&pool);
    assert_eq!(sum.load(Ordering::SeqCst), 6);
    assert_eq!(thpool_num_threads_working(&pool), 0);
    thpool_add_work(&pool, {
        let sum = sum.clone();
        move || {
            sum.fetch_add(10, Ordering::SeqCst);
        }
    });
    thpool_destroy(pool);
    assert_eq!(sum.load(Ordering::SeqCst), 16);
}

/// The samtools for tests that need files made by it.
fn samtools() -> &'static str {
    static PATH: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    PATH.get_or_init(|| {
        let local = "/usr/local/bin/samtools";
        std::env::var("SAMTOOLS").unwrap_or_else(|_| {
            let found = std::path::Path::new(local).exists();
            if found { local } else { "samtools" }.to_owned()
        })
    })
}

fn skipped(what: &str) {
    eprintln!("test skipped: {what} is missing or does not work");
}

/// A directory for the files of this run. Those of earlier runs are deleted.
fn temp_dir() -> PathBuf {
    static DIR: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    DIR.get_or_init(|| {
        let root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("translation");
        for old in std::fs::read_dir(&root).into_iter().flatten().flatten() {
            let age = old.metadata().and_then(|m| m.modified());
            let age = age.ok().and_then(|t| t.elapsed().ok());
            // Others may be in use.
            if age.is_some_and(|a| a.as_secs() > 600) {
                let _ = std::fs::remove_dir_all(old.path());
            }
        }
        let dir = root.join(std::process::id().to_string());
        std::fs::create_dir_all(&dir).unwrap();
        dir
    })
    .clone()
}

/// An empty directory for one test.
fn fresh_dir(name: &str) -> PathBuf {
    let dir = temp_dir().join(format!("cellsnp-lite-rs-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Runs the program on one bulk sample, returning its exit code and sites.
fn run_bulk(dir: &std::path::Path, sam: &[u8], args: &[&str]) -> (i32, String) {
    let sam_path = dir.join("in.sam");
    std::fs::write(&sam_path, sam).unwrap();
    let out = dir.join("out");
    let mut argv = vec!["cellsnp-lite", "-s", sam_path.to_str().unwrap()];
    argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
    argv.extend(["--UMItag", "None", "--minMAPQ", "0", "--minLEN", "0"]);
    argv.extend(args);
    let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
    let ret = cellsnp_main(argv.len() as i32, &argv);
    let vcf = std::fs::read_to_string(out.join("cellSNP.base.vcf")).unwrap_or_default();
    let sites = vcf.lines().filter(|l| !l.starts_with('#'));
    (ret, sites.collect::<Vec<_>>().join("\n"))
}

const ONE_READ: &[u8] = b"@SQ\tSN:c1\tLN:50\nr1\t0\tc1\t3\t60\t4M\t*\t0\t0\tACGT\tIIII\n";

#[test]
fn input_without_references_is_an_error() {
    let dir = fresh_dir("noref");
    let vcf = dir.join("s.vcf");
    std::fs::write(&vcf, "#CHROM\tPOS\tID\tREF\tALT\nc1\t3\t.\tA\tG\n").unwrap();
    let args = ["--minCOUNT", "1", "-R", vcf.to_str().unwrap()];
    assert_eq!(run_bulk(&dir, ONE_READ, &args).0, 0);
    for bad in [&b""[..], b"not an alignment file\n", b">c1\nACGT\n"] {
        assert_eq!(run_bulk(&dir, bad, &args).0, 1);
    }
}

#[test]
fn unambiguous_option_abbreviations_are_accepted() {
    let dir = fresh_dir("abbrev");
    let ok = ["--minC", "1", "--chrom", "c1", "--count", "--maxD=9"];
    assert_eq!(run_bulk(&dir, ONE_READ, &ok).1.lines().count(), 4);
    // --max is --maxDEPTH, but --min could be several options.
    for (opt, want) in [("--max", 0), ("--min", 1)] {
        let args = ["--minC", "1", "--chrom", "c1", opt, "9"];
        assert_eq!(run_bulk(&dir, ONE_READ, &args).0, want);
    }
}

#[test]
fn fasta_names_may_follow_a_blank() {
    let dir = fresh_dir("fasta-blank");
    let fasta = dir.join("ref.fa");
    std::fs::write(&fasta, "> c1 text\nNNACGTNNNN\n").unwrap();
    let args = [
        "--minCOUNT",
        "1",
        "--chrom",
        "c1",
        "-f",
        fasta.to_str().unwrap(),
    ];
    let (ret, sites) = run_bulk(&dir, ONE_READ, &args);
    assert_eq!((ret, sites.lines().count()), (0, 4));
    assert!(sites.starts_with("c1\t3\t.\tA\t"), "{sites}");
}

#[test]
fn reads_far_beyond_their_reference_are_an_error() {
    let dir = fresh_dir("overhang");
    let sam = b"@SQ\tSN:c1\tLN:50\nr1\t0\tc1\t3\t60\t2M268435455N2M\t*\t0\t0\tACGT\tIIII\n";
    assert_eq!(run_bulk(&dir, sam, &["--chrom", "c1"]).0, 1);
}

#[test]
fn snp_lists_with_malformed_records_are_an_error() {
    let dir = fresh_dir("badvcf");
    let vcf = dir.join("s.vcf");
    let (mut pl, mut ret) = (Vec::new(), 0);
    for bad in [
        "##fileformat=VCFv4.2\nc1 3 . A G\n",
        "##fileformat=VCFv4.2\nc1\t99999999999999999999\t.\tA\tG\n",
        // No header, BED with alleles, and SAM
        "c1\t3\t.\tA\tG\n",
        "c1\t2\t3\tA\tG\n",
        "c1\t2\t3\n",
        "c1\t2\t3\tsnp1\t0\t+\n",
        "@HD\tVN:1.6\tSO:unsorted\tX\tY\n",
    ] {
        std::fs::write(&vcf, bad).unwrap();
        get_snplist(vcf.to_str().unwrap(), &mut pl, &mut ret, 0);
        assert_eq!(ret, -1);
    }
}

#[test]
fn bcf_lists_need_only_contigs_and_alleles() {
    let dir = fresh_dir("bcf");
    let path = dir.join("s.bcf");
    let header = b"##fileformat=VCFv4.3\n##INFO=<ID=X>\n##contig=<length=9, ID = a, IDX=2 >\n##contig=<note=\"x,ID=z\",ID=b,IDX=1>\n\0";
    let mut data = b"BCF\x02\x02".to_vec();
    data.extend((header.len() as u32).to_le_bytes());
    data.extend(header);
    // Contig, position, alleles; the other fields are not looked at.
    let sites: [(i32, i32, &[&[u8]]); 4] = [
        (2, 9, &[b"A", b"G"]),
        (1, -1, &[b"c"]),
        (1, 7, &[b"A", b"G", b"T"]),
        (0, 5, &[b"A", b"G"]),
    ];
    let mut before_last = 0;
    for (rid, pos, alleles) in sites {
        before_last = data.len();
        let mut shared = Vec::new();
        shared.extend(rid.to_le_bytes());
        shared.extend(pos.to_le_bytes());
        shared.extend([0; 8]);
        shared.extend(((alleles.len() as u32) << 16 | 1).to_le_bytes());
        shared.extend([0; 4]);
        shared.push(0x07);
        for a in alleles {
            shared.push((a.len() as u8) << 4 | 7);
            shared.extend(*a);
        }
        shared.extend(b"unread INFO");
        data.extend((shared.len() as u32).to_le_bytes());
        data.extend(3u32.to_le_bytes());
        data.extend(&shared);
        data.extend(b"xyz");
    }
    // The last contig number is not in the header.
    std::fs::write(&path, &data).unwrap();
    let (mut pl, mut ret) = (Vec::new(), 0);
    get_snplist(path.to_str().unwrap(), &mut pl, &mut ret, 0);
    assert_eq!(ret, -1);
    pl.clear();
    data.truncate(before_last);
    std::fs::write(&path, &data).unwrap();
    assert_eq!(get_snplist(path.to_str().unwrap(), &mut pl, &mut ret, 0), 2);
    assert_eq!(ret, 0);
    let got: Vec<_> = pl
        .iter()
        .map(|s| (s.chr.as_deref().unwrap(), s.pos, s.ref_ as u8, s.alt as u8))
        .collect();
    assert_eq!(got, [("a", 9, b'A', b'G'), ("b", -1, b'c', 0)]);
    // Any truncation inside a record is noticed.
    std::fs::write(&path, &data[..data.len() - 1]).unwrap();
    get_snplist(path.to_str().unwrap(), &mut pl, &mut ret, 0);
    assert_eq!(ret, -1);
}

/// `mixed.cram` was made from `mixed.sam` by samtools 1.3.1. It has duplicate
/// `@PG` lines, unmapped reads next to their mates (for which samtools stores
/// bases as Huffman codes), a read without sequence, clips, a deletion and a
/// read that hangs over the end of its reference.
#[test]
fn cram_gives_the_same_result_as_sam() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let fasta = data.join("mixed.fa");
    let run = |file: &str, name: &str, extra: &[&str]| {
        let out = fresh_dir(name).join("out");
        let input = data.join(file);
        let mut argv = vec!["cellsnp-lite", "-s", input.to_str().unwrap()];
        argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
        argv.extend(["--UMItag", "None", "--minCOUNT", "1", "--genotype"]);
        argv.extend(["-f", fasta.to_str().unwrap()]);
        argv.extend(extra);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
        std::fs::read_to_string(out.join("cellSNP.cells.vcf")).unwrap()
    };
    // Flags 8 and 32 are not stored, but follow from the mates.
    for (i, extra) in [
        &["--chrom", "c1", "--countORPHAN"][..],
        &["--chrom", "c1", "--exclFLAG", "8"],
        &["--chrom", "c1", "--inclFLAG", "16"],
    ]
    .iter()
    .enumerate()
    {
        let sam = run("mixed.sam", &format!("mixed-sam-{i}"), extra);
        assert_eq!(run("mixed.cram", &format!("mixed-cram-{i}"), extra), sam);
        assert!(sam.lines().filter(|l| !l.starts_with('#')).count() > 20);
    }
}

/// `cut.cram` was made from `cut.sam` by samtools 1.3.1 with a FASTA sequence
/// of 200 bases, but the header says 400. The slice claims to end at 200.
#[test]
fn cram_reads_beyond_a_short_reference_are_found() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let dir = fresh_dir("cram-cut");
    let run = |file: &str, fasta: &std::path::Path, snps: &[i32]| {
        let vcf = dir.join("snps.vcf");
        let mut list = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
        for pos in snps {
            list += &format!("c1\t{pos}\t.\tA\tC\n");
        }
        std::fs::write(&vcf, list).unwrap();
        let (input, out) = (data.join(file), dir.join("out"));
        let mut argv = vec!["cellsnp-lite", "-s", input.to_str().unwrap()];
        argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
        argv.extend(["--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(["-R", vcf.to_str().unwrap(), "-f", fasta.to_str().unwrap()]);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        let ret = cellsnp_main(argv.len() as i32, &argv);
        let vcf = std::fs::read_to_string(out.join("cellSNP.base.vcf")).unwrap_or_default();
        let sites = vcf.lines().filter(|l| !l.starts_with('#'));
        let sites = sites.map(|l| l.split('\t').nth(1).unwrap().parse().unwrap());
        (ret, sites.collect::<Vec<i32>>())
    };
    let short = data.join("cut.fa");
    assert_eq!(
        run("cut.sam", &short, &[205, 215, 235]),
        (0, vec![205, 215])
    );
    let sam = std::fs::read_to_string(data.join("cut.sam")).unwrap();
    let last = sam.lines().last().unwrap().split('\t').nth(9).unwrap();
    let mut seq = std::fs::read_to_string(&short)
        .unwrap()
        .trim_end()
        .to_owned();
    seq += &last[11..];
    seq += &"A".repeat(171);
    let whole = dir.join("whole.fa");
    std::fs::write(&whole, seq + "\n").unwrap();
    for fasta in [&short, &whole] {
        for snps in [&[205, 215, 235][..], &[195, 215], &[399]] {
            assert_eq!(run("cut.cram", fasta, snps), run("cut.sam", fasta, snps));
        }
    }
}

/// `fqz.cram` was made from `fqz.sam` by samtools 1.21 as CRAM 3.1, with quality
/// scores that are compressed by fqzcomp. Some reads have the same scores.
/// `names.cram` has read names for which noodles cannot decode the tokens.
#[test]
fn cram_3_1_codecs_give_the_same_result_as_sam() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let run = |name: &str, kind: &str| {
        let out = fresh_dir(&format!("{name}-{kind}")).join("out");
        let input = data.join(format!("{name}.{kind}"));
        let fasta = data.join(format!("{name}.fa"));
        let mut argv = vec!["cellsnp-lite", "-s", input.to_str().unwrap()];
        argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
        argv.extend(["--UMItag", "None", "--minCOUNT", "1", "--genotype"]);
        argv.extend(["--chrom", "c1", "-f", fasta.to_str().unwrap()]);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
        std::fs::read_to_string(out.join("cellSNP.cells.vcf")).unwrap()
    };
    for name in ["fqz", "names"] {
        // The likelihoods depend on the scores.
        let sam = run(name, "sam");
        assert!(sam.lines().count() > 400);
        assert_eq!(run(name, "cram"), sam);
    }
}

/// FASTA indexes as some versions of samtools write them.
#[test]
fn unusual_fasta_indexes_are_accepted() {
    let dir = fresh_dir("fasta-indexes");
    let fasta = dir.join("ref.fa");
    let fai = dir.join("ref.fa.fai");
    let sites = |want: i32| {
        let args = [
            "--minCOUNT",
            "1",
            "--chrom",
            "c1",
            "-f",
            fasta.to_str().unwrap(),
        ];
        let (ret, sites) = run_bulk(&dir, ONE_READ, &args);
        assert_eq!(ret, want);
        sites
    };
    // An empty sequence, by samtools 1.3 and 1.7.
    std::fs::write(&fasta, ">empty\n>c1\nTTACG\nTACGT\n").unwrap();
    std::fs::write(&fai, "empty\t0\t7\t-1\t-1\nc1\t10\t11\t5\t6\n").unwrap();
    assert!(sites(0).starts_with("c1\t3\t.\tA\t"));
    // Only a part of the line, which has no blank, and one that does.
    std::fs::write(&fasta, ">c1\nTTACGTACGT\n").unwrap();
    std::fs::write(&fai, "c1\t8\t4\t10\t11\n").unwrap();
    assert!(sites(0).starts_with("c1\t3\t.\tA\t"));
    std::fs::write(&fasta, ">c1\nT TACGTACGT\n").unwrap();
    sites(1);
    // Other line ends, for which only others can make an index.
    std::fs::write(&fasta, ">c1\rTTACG\rTACGT\r").unwrap();
    std::fs::write(&fai, "c1\t10\t4\t5\t6\n").unwrap();
    assert!(sites(0).starts_with("c1\t3\t.\tA\t"));
    // An index with a wrong start.
    std::fs::write(&fasta, ">c1\nTTACGTACGT\n").unwrap();
    std::fs::write(&fai, "c1\t8\t5\t10\t11\n").unwrap();
    sites(1);
    // An index that was not finished.
    std::fs::write(&fai, "").unwrap();
    sites(1);
    // Lines longer than the buffer, without an index.
    std::fs::rename(&fai, dir.join("old.fai")).unwrap();
    let long = "ACGTTGCA".repeat(50_000);
    let text = format!("> c0 x\r\n{long}\r\n>c1\ty\nTTACGTACGT\n>c2\n{long}");
    std::fs::write(&fasta, text).unwrap();
    assert!(sites(0).starts_with("c1\t3\t.\tA\t"));
    assert_eq!(
        std::fs::read_to_string(&fai).unwrap(),
        "c0\t400000\t8\t400000\t400002\nc1\t10\t400016\t10\t11\nc2\t400000\t400031\t400000\t400000\n"
    );
    // One line that is two lines in the index.
    std::fs::write(&fasta, ">c1\nTTACGTACGT\n").unwrap();
    std::fs::write(&fai, "c1\t10\t4\t2\t3\n").unwrap();
    sites(1);

    // Two bgzip files in one, by samtools 1.7 and 1.9: the index lists the empty
    // block at the end of the first file, and not the block after it.
    let gz = dir.join("two.fa.gz");
    let mut data = Vec::new();
    let mut starts = Vec::new();
    for part in [&b">c0\nACGT\n"[..], b">c1\nTTACGTACGT\n"] {
        let one = dir.join("one.gz");
        let mut f = jf_init();
        f.fn_ = Some(one.clone());
        f.is_zip = true;
        assert_eq!(jf_open(&mut f, Some("wb")), 1);
        jf_puts(std::str::from_utf8(part).unwrap(), &mut f);
        assert_eq!(jf_close(&mut f), 0);
        data.extend(std::fs::read(&one).unwrap());
        starts.push(data.len() as u64 - 28);
    }
    std::fs::write(&gz, &data).unwrap();
    std::fs::write(
        dir.join("two.fa.gz.fai"),
        "c0\t4\t4\t4\t5\nc1\t10\t13\t10\t11\n",
    )
    .unwrap();
    let mut gzi = Vec::new();
    for v in [2, starts[0], 9, starts[1], 24] {
        gzi.extend(v.to_le_bytes());
    }
    std::fs::write(dir.join("two.fa.gz.gzi"), gzi).unwrap();
    let args = [
        "--minCOUNT",
        "1",
        "--chrom",
        "c1",
        "-f",
        gz.to_str().unwrap(),
    ];
    let (ret, got) = run_bulk(&dir, ONE_READ, &args);
    assert_eq!(ret, 0);
    assert!(got.starts_with("c1\t3\t.\tA\t"), "{got}");
}

/// Every block has a checksum, and all kinds of blocks have to be checked.
#[test]
fn any_changed_bit_in_a_cram_file_is_noticed() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let dir = fresh_dir("cram-bits");
    let cram = dir.join("x.cram");
    for name in ["mixed", "cut", "fqz", "names"] {
        let good = std::fs::read(data.join(format!("{name}.cram"))).unwrap();
        std::fs::copy(
            data.join(format!("{name}.cram.crai")),
            dir.join("x.cram.crai"),
        )
        .unwrap();
        let fasta = data.join(format!("{name}.fa"));
        let run = |bytes: &[u8]| {
            std::fs::write(&cram, bytes).unwrap();
            let out = dir.join("out");
            let mut argv = vec!["cellsnp-lite", "-s", cram.to_str().unwrap()];
            argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
            argv.extend(["--UMItag", "None", "--minCOUNT", "1", "--chrom", "c1"]);
            argv.extend(["-f", fasta.to_str().unwrap()]);
            let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
            let ret = cellsnp_main(argv.len() as i32, &argv);
            (ret, std::fs::read(out.join("cellSNP.base.vcf")).ok())
        };
        let want = run(&good);
        assert_eq!(want.0, 0);
        // Not the file definition and the end-of-file container.
        let (mut errors, mut n) = (0, 0);
        for at in (26..good.len() - 38).step_by(7) {
            let mut bytes = good.clone();
            bytes[at] ^= 1 << (at % 8);
            let got = run(&bytes);
            assert!(got.0 != 0 || got == want, "{name} {at}");
            errors += got.0;
            n += 1;
        }
        // The SAM header is padded with bytes that do not matter.
        assert!(errors * 2 > n, "{name}: {errors} of {n}");
    }
}

/// A BAM file (one stored block) with one read per given optional data, all at
/// c2:3-6 of the references c1 and c2, and an index with `nref` references.
fn write_bam(path: &std::path::Path, cigar: &[u32], aux: &[u8], nref: u32) {
    let mut d = b"BAM\x01\x00\x00\x00\x00\x02\x00\x00\x00".to_vec();
    for name in [b"c1\0", b"c2\0"] {
        d.extend(3u32.to_le_bytes());
        d.extend(name);
        d.extend(50u32.to_le_bytes());
    }
    let first = d.len() as u64;
    let mut r = Vec::new();
    r.extend(1i32.to_le_bytes());
    r.extend(2i32.to_le_bytes());
    r.extend([2, 60, 0x49, 0x12, cigar.len() as u8, 0, 0, 0]);
    r.extend(4u32.to_le_bytes());
    r.extend([0xff; 8]);
    r.extend([0; 4]);
    r.extend(b"r\0");
    cigar.iter().for_each(|c| r.extend(c.to_le_bytes()));
    r.extend([0x12, 0x48, 40, 40, 40, 40]);
    r.extend(aux);
    d.extend((r.len() as u32).to_le_bytes());
    d.extend(&r);
    let mut crc = flate2::Crc::new();
    crc.update(&d);
    let n = d.len() as u16;
    let mut out = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0".to_vec();
    out.extend((n + 5 + 25).to_le_bytes());
    out.push(1);
    out.extend(n.to_le_bytes());
    out.extend((!n).to_le_bytes());
    out.extend(&d);
    out.extend(crc.sum().to_le_bytes());
    out.extend(u32::from(n).to_le_bytes());
    let end = (out.len() as u64) << 16;
    out.extend(b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0");
    std::fs::write(path, out).unwrap();
    let mut bai = b"BAI\x01".to_vec();
    bai.extend(nref.to_le_bytes());
    for i in 0..nref {
        bai.extend((i).to_le_bytes());
        if i == 1 {
            bai.extend(4681u32.to_le_bytes());
            bai.extend(1u32.to_le_bytes());
            bai.extend(first.to_le_bytes());
            bai.extend(end.to_le_bytes());
        }
        bai.extend(0u32.to_le_bytes());
    }
    std::fs::write(path.with_extension("bam.bai"), bai).unwrap();
}

fn run_bam(dir: &std::path::Path) -> (i32, usize) {
    let out = dir.join("out");
    let bam = dir.join("x.bam");
    let mut argv = vec!["cellsnp-lite", "-s", bam.to_str().unwrap()];
    argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
    argv.extend(["--UMItag", "None", "--minCOUNT", "1", "--minLEN", "0"]);
    argv.extend(["--chrom", "c2"]);
    let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
    let ret = cellsnp_main(argv.len() as i32, &argv);
    let vcf = std::fs::read_to_string(out.join("cellSNP.base.vcf")).unwrap_or_default();
    (ret, vcf.lines().filter(|l| !l.starts_with('#')).count())
}

#[test]
fn pileup_needs_an_index_that_covers_the_reference() {
    let dir = fresh_dir("old-index");
    let bam = dir.join("x.bam");
    write_bam(&bam, &[4 << 4], b"", 2);
    assert_eq!(run_bam(&dir), (0, 4));
    write_bam(&bam, &[4 << 4], b"", 1);
    assert_eq!(run_bam(&dir).0, 1);
}

#[test]
fn corrupt_long_cigar_tag_is_an_error() {
    let dir = fresh_dir("cg-tag");
    let bam = dir.join("x.bam");
    let placeholder = [4 << 4 | 4, 4 << 4 | 3];
    let real = b"NMC\0CGBI\x02\0\0\0\x20\0\0\0\x20\0\0\0";
    write_bam(&bam, &placeholder, real, 2);
    assert_eq!(run_bam(&dir), (0, 4));
    // Without the tag the bases are clipped; too few bytes for a tag are ignored.
    for aux in [&b""[..], b"NMC\0", b"NMC\0CG"] {
        write_bam(&bam, &placeholder, aux, 2);
        assert_eq!(run_bam(&dir), (0, 0));
    }
    for aux in [&real[..real.len() - 1], b"NMi\0", b"NM?\0"] {
        write_bam(&bam, &placeholder, aux, 2);
        assert_eq!(run_bam(&dir).0, 1);
    }
}

/// The MD5 sum in a CRAM header may be that of another FASTA file than the one
/// used, so it must not overrule the file that the header names.
#[test]
fn cram_uses_the_reference_that_its_header_names() {
    let samtools = samtools();
    let dir = fresh_dir("cram-ur");
    let seq = |k: usize| -> String {
        (0..4000usize)
            .map(|i| char::from(b"ACGT"[(i * i / 7 + i / 3 + usize::from(i % 50 == 9) * k) % 4]))
            .collect()
    };
    let (one, two) = (seq(0), seq(1));
    let (fa1, fa2) = (dir.join("1.fa"), dir.join("2.fa"));
    let fasta = |s: &str| format!(">c1\n{s}\n>c2\n{s}\n");
    std::fs::write(&fa1, fasta(&one)).unwrap();
    std::fs::write(&fa2, fasta(&two)).unwrap();
    use md5::Digest;
    let sum: String = md5::Md5::digest(one.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for c in ["c1", "c2"] {
        sam += &format!("@SQ\tSN:{c}\tLN:4000\tM5:{sum}\n");
    }
    for c in ["c1", "c2"] {
        for p in (0..3900).step_by(50) {
            let s = &one[p..p + 60];
            let q = "I".repeat(60);
            sam += &format!("r\t0\t{c}\t{}\t60\t60M\t*\t0\t0\t{s}\t{q}\n", p + 1);
        }
    }
    let input = dir.join("x.sam");
    std::fs::write(&input, sam).unwrap();
    let cram = dir.join("x.cram");
    // Without a checksum in slices with several references, and with one.
    for opt in ["multi_seq_per_slice=1", "multi_seq_per_slice=0"] {
        let made = Command::new(samtools)
            .args(["view", "-C", "--output-fmt-option", opt, "-T"])
            .arg(format!("/{}", fa2.display())) // `//tmp/...` is a valid path.
            .args([&std::path::PathBuf::from("-o"), &cram, &input])
            .env("REF_PATH", "/nonexistent")
            .status();
        if !made.is_ok_and(|s| s.success()) {
            skipped("samtools");
            return;
        }
        assert!(Command::new(samtools)
            .arg("index")
            .arg(&cram)
            .status()
            .unwrap()
            .success());
        let run = |file: &std::path::Path, more: &[&str]| {
            let out = dir.join("out");
            let vcf = dir.join("s.vcf");
            let mut list = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
            for c in ["c1", "c2"] {
                for p in (0..3900).step_by(5) {
                    list += &format!("{c}\t{}\t.\t{}\tN\n", p + 1, &one[p..=p]);
                }
            }
            std::fs::write(&vcf, list.replace("\tN\n", "\t.\n")).unwrap();
            let mut argv = vec!["cellsnp-lite", "-s", file.to_str().unwrap()];
            argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
            argv.extend(["--UMItag", "None", "--minCOUNT", "1"]);
            argv.extend(["-R", vcf.to_str().unwrap()]);
            argv.extend(more);
            let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
            let ret = cellsnp_main(argv.len() as i32, &argv);
            (
                ret,
                std::fs::read_to_string(out.join("cellSNP.base.vcf")).unwrap(),
            )
        };
        let want = run(&input, &[]);
        assert_eq!(want.0, 0);
        assert!(want.1.lines().count() > 1000);
        assert_eq!(run(&cram, &[]), want);
        assert_eq!(run(&cram, &["-f", fa1.to_str().unwrap()]), want);
        assert_eq!(run(&cram, &["-f", fa2.to_str().unwrap()]), want);
        assert_eq!(run(&cram, &["-f", fa1.to_str().unwrap(), "-p", "3"]), want);
    }
}

#[test]
fn malformed_sam_fields_are_errors() {
    let dir = fresh_dir("sam-fields");
    let run = |line: &str| {
        let sam = format!("@SQ\tSN:c1\tLN:50\n{line}\n");
        run_bulk(&dir, sam.as_bytes(), &["--minCOUNT", "1", "--chrom", "c1"])
    };
    let line = |cigar: &str, mate: &str, qual: &str, aux: &str| {
        format!("r1\t0\tc1\t3\t60\t{cigar}\t*\t{mate}\tACGT\t{qual}{aux}")
    };
    let good = run(&line("4M", "0\t0", "IIII", ""));
    assert_eq!((good.0, good.1.lines().count()), (0, 4));
    for aux in [
        "XA:A:x",
        "XB:B:c",
        "XB:B:c,-1,2",
        "XB:B:f,1.5,1e-3",
        "XB:B:I,4294967295",
        "XF:f:-1.5e3",
        "XF:f:nan",
        "XH:H:1AE3",
        "XH:H:",
        "XI:i:-5",
        "XI:i:+5",
        "XZ:Z:",
        "XZ:Z:a b:c",
        "",
        "NM:i:0\t",
    ] {
        assert_eq!(
            run(&line("4M", "0\t-7", "IIII", &format!("\t{aux}"))),
            good,
            "{aux}"
        );
    }
    // Odd names are fine, as in C.
    for aux in ["9A:i:1", "X_:Z:a"] {
        assert_eq!(run(&line("4M", "0\t0", "IIII", &format!("\t{aux}"))), good);
    }
    for aux in [
        "\tNM:i:0",
        "XZ",
        "XZ:Z",
        "XZ8:Z:a",
        "XZ:Q:a",
        "XI:i:",
        "XI:i:1x",
        "XI:i:4294967296",
        "XF:f:x",
        "XH:H:1AE",
        "XB:B:",
        "XB:B:Z,1",
        "XB:B:c1",
        "XB:B:c,1,,2",
        "XA:A:",
    ] {
        assert_eq!(
            run(&line("4M", "0\t0", "IIII", &format!("\t{aux}"))).0,
            1,
            "{aux}"
        );
    }
    assert_eq!(run(&line("", "0\t0", "IIII", "")).0, 1);
    assert_eq!(run(&line("4M", "0\t0", "", "")).0, 1);
    assert_eq!(run(&line("4M", "x\t0", "IIII", "")).0, 1);
    assert_eq!(run(&line("4M", "0\t1x", "IIII", "")).0, 1);
    assert_eq!(run(&line("4M", "-1\t0", "IIII", "")).0, 1);
    for sq in ["", "\tLN:", "\tLN:-5", "\tLN:5x"] {
        let sam = format!("@SQ\tSN:c1{sq}\n{}\n", line("4M", "0\t0", "IIII", ""));
        assert_eq!(
            run_bulk(&dir, sam.as_bytes(), &["--chrom", "c1"]).0,
            1,
            "{sq}"
        );
    }
}

#[test]
fn positions_with_too_many_digits_are_errors() {
    let dir = fresh_dir("huge-pos");
    let vcf = dir.join("s.vcf");
    for (pos, want) in [
        ("3", 0),
        (" +3", 0),
        ("+99999999999999999999", 1),
        ("99999999999999999999", 1),
    ] {
        let list = format!("#CHROM\tPOS\tID\tREF\tALT\nc1\t{pos}\t.\tA\tG\n");
        std::fs::write(&vcf, list).unwrap();
        let args = ["--minCOUNT", "1", "-R", vcf.to_str().unwrap()];
        assert_eq!(run_bulk(&dir, ONE_READ, &args).0, want, "{pos}");
    }
}

/// A CRAM file with several slices per sequence, some without a checksum, whose
/// `UR` file was replaced. As in C this is an error, whatever slice is read first,
/// also if `-f` has the right one, which is used if there is no `UR` file.
#[test]
fn cram_reference_does_not_depend_on_reading_order() {
    let samtools = samtools();
    let dir = fresh_dir("cram-order");
    let mut x = 7u32;
    let mut random = |n: usize| -> String {
        let mut base = || {
            x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            char::from(b"ACGT"[(x >> 24) as usize % 4])
        };
        (0..n).map(|_| base()).collect()
    };
    let seqs: Vec<String> = [9000, 700, 500, 8000].map(&mut random).to_vec();
    let fasta = |file: &str, seqs: &[String]| {
        let path = dir.join(file);
        let seqs = seqs.iter().enumerate();
        let text: String = seqs.map(|(i, s)| format!(">c{i}\n{s}\n")).collect();
        std::fs::write(&path, text).unwrap();
        path
    };
    let good = fasta("good.fa", &seqs);
    let named = fasta("named.fa", &seqs);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (i, s) in seqs.iter().enumerate() {
        sam += &format!("@SQ\tSN:c{i}\tLN:{}\n", s.len());
    }
    let mut list = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    for (i, s) in seqs.iter().enumerate() {
        for p in (0..s.len() - 60).step_by(10) {
            let (bases, quals) = (&s[p..p + 60], "I".repeat(60));
            sam += &format!(
                "r\t0\tc{i}\t{}\t60\t60M\t*\t0\t0\t{bases}\t{quals}\n",
                p + 1
            );
            list += &format!("c{i}\t{}\t.\t.\t.\n", p + 1);
        }
    }
    let (input, cram, vcf) = (dir.join("x.sam"), dir.join("x.cram"), dir.join("s.vcf"));
    std::fs::write(&input, sam).unwrap();
    // Backwards, so that slices with a checksum come first.
    let mut lines: Vec<&str> = list.lines().collect();
    lines[1..].reverse();
    std::fs::write(&vcf, lines.join("\n")).unwrap();
    let made = Command::new(samtools)
        .args(["view", "-O", "cram,seqs_per_slice=200", "-T"])
        .args([&named, &std::path::PathBuf::from("-o"), &cram, &input])
        .env("REF_PATH", "/nonexistent")
        .status();
    if !made.is_ok_and(|s| s.success()) {
        skipped("samtools");
        return;
    }
    let index = Command::new(samtools).arg("index").arg(&cram).status();
    assert!(index.unwrap().success());
    let changed: Vec<String> = [9000, 700, 500, 8000].map(&mut random).to_vec();
    std::fs::remove_file(dir.join("named.fa.fai")).unwrap();
    fasta("named.fa", &[&seqs[..3], &changed[3..]].concat());
    let run = |file: &std::path::Path, more: &[&str]| {
        let out = dir.join("out");
        let mut argv = vec!["cellsnp-lite", "-s", file.to_str().unwrap()];
        argv.extend(["-O", out.to_str().unwrap(), "--cellTAG", "None"]);
        argv.extend(["--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(["-f", good.to_str().unwrap()]);
        argv.extend(more);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        let ret = cellsnp_main(argv.len() as i32, &argv);
        (
            ret,
            std::fs::read_to_string(out.join("cellSNP.base.vcf")).unwrap(),
        )
    };
    for mode in [["-R", vcf.to_str().unwrap()], ["--chrom", "c3,c2,c1,c0"]] {
        let want = run(&input, &mode);
        assert_eq!(want.0, 0);
        assert!(want.1.lines().count() > 1500);
        for threads in ["1", "2", "4"] {
            let args = [&mode[..], &["-p", threads]].concat();
            assert_eq!(run(&cram, &args).0, 1);
            let away = dir.join("away.fa");
            std::fs::rename(&named, &away).unwrap();
            assert_eq!(run(&cram, &args), want);
            std::fs::rename(&away, &named).unwrap();
        }
    }
}

/// As `samtools view` 1.3 and `minimap2 -L` write long CIGARs.
#[test]
fn long_cigars_in_sam_tags_are_used() {
    let dir = fresh_dir("sam-cg");
    let run = |cigar: &str, aux: &str| {
        let sam =
            format!("@SQ\tSN:c1\tLN:50\nr1\t0\tc1\t3\t60\t{cigar}\t*\t0\t0\tACGT\tIIII{aux}\n");
        run_bulk(&dir, sam.as_bytes(), &["--minCOUNT", "1", "--chrom", "c1"])
    };
    let want = run("2M3D2M", "");
    assert_eq!((want.0, want.1.lines().count()), (0, 4));
    let long = "\tCG:B:I,32,50,32";
    assert_eq!(run("4S7N", &format!("\tNM:i:3{long}\tXZ:Z:a")), want);
    // Not a placeholder, too short a list, another type, or not the first one.
    assert_eq!(run("2M3D2M", long).1, want.1);
    for aux in [
        "\tCG:B:I,64",
        "\tCG:B:i,32,50,32",
        "\tCG:Z:x\tCG:B:I,32,50,32",
        "\tCG:B:I",
    ] {
        assert_eq!(run("4S7N", aux), (0, String::new()), "{aux}");
    }
    assert_eq!(run("4S7N", "\tCG:B:I,32,50,48").0, 1);
}

/// Old versions of `samtools cat` leave end markers in the middle of the file.
#[test]
fn joined_cram_files_are_read_beyond_the_join() {
    let samtools = samtools();
    let dir = fresh_dir("cram-cat");
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let sam = std::fs::read_to_string(data.join("names.sam")).unwrap();
    let (header, reads): (Vec<&str>, Vec<&str>) = sam.lines().partition(|l| l.starts_with('@'));
    let half = reads.len() / 2;
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    let call = |args: &[&str]| {
        let done = Command::new(samtools).args(args).status();
        done.is_ok_and(|s| s.success())
    };
    let fasta = data.join("names.fa");
    let fasta = fasta.to_str().unwrap();
    for (name, part) in [("a", &reads[..half]), ("b", &reads[half..])] {
        let text = [&header[..], part].concat().join("\n") + "\n";
        let (sam, cram) = (path(&format!("{name}.sam")), path(&format!("{name}.cram")));
        std::fs::write(&sam, text).unwrap();
        if !call(&["view", "-C", "-T", fasta, "-o", &cram, &sam]) {
            skipped("samtools");
            return;
        }
    }
    let joined = path("joined.cram");
    assert!(call(&[
        "cat",
        "-o",
        &joined,
        &path("a.cram"),
        &path("b.cram")
    ]));
    assert!(call(&["index", &joined]));
    let run = |input: &str| {
        let out = path("out");
        let mut argv = vec!["cellsnp-lite", "-s", input, "-O", &out, "-f", fasta];
        argv.extend(["--cellTAG", "None", "--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(["--chrom", "c1"]);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
        std::fs::read_to_string(dir.join("out/cellSNP.base.vcf")).unwrap()
    };
    let want = run(data.join("names.sam").to_str().unwrap());
    assert!(want.lines().count() > 20);
    assert_eq!(run(&joined), want);
}

/// Two sorted files joined with `samtools cat` are not sorted, but can be indexed.
#[test]
fn fetch_finds_all_reads_of_an_unsorted_cram() {
    // With one slice in each part, the index does not look unsorted.
    for (i, slices) in ["50", "10000", "20,slices_per_container=3"]
        .iter()
        .enumerate()
    {
        check_unsorted_cram(i, slices);
    }
}

fn check_unsorted_cram(i: usize, slices: &str) {
    let samtools = samtools();
    let dir = fresh_dir(&format!("cram-unsorted-{i}"));
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    let call = |args: &[&str]| {
        let done = Command::new(samtools).args(args).status();
        done.is_ok_and(|s| s.success())
    };
    let fasta = data.join("names.fa");
    let fasta = fasta.to_str().unwrap();
    let sam = data.join("names.sam");
    let (one, two) = (path("one.cram"), path("two.cram"));
    let format = &format!("cram,seqs_per_slice={slices}");
    let view = [
        "view",
        "-O",
        format,
        "-T",
        fasta,
        "-o",
        &one,
        sam.to_str().unwrap(),
    ];
    if !call(&view) {
        skipped("samtools");
        return;
    }
    assert!(call(&["cat", "-o", &two, &one, &one]));
    // samtools 1.21 has no index for such a file.
    if !(call(&["index", &one]) && call(&["index", &two])) {
        skipped("a samtools that can index unsorted CRAM files");
        return;
    }
    let text = std::fs::read_to_string(&sam).unwrap();
    let mut chroms: Vec<&str> = text
        .lines()
        .filter(|l| !l.starts_with('@'))
        .filter_map(|l| l.split('\t').nth(2))
        .collect();
    chroms.dedup();
    let mut vcf =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".to_owned();
    for chrom in chroms.iter().filter(|c| **c != "*") {
        for pos in 1..300 {
            vcf += &format!("{chrom}\t{pos}\t.\tA\tC\t.\t.\t.\n");
        }
    }
    let list = path("snps.vcf");
    std::fs::write(&list, vcf).unwrap();
    let depth = |input: &str| -> usize {
        let out = path("out");
        let mut argv = vec!["cellsnp-lite", "-s", input, "-O", &out, "-f", fasta];
        argv.extend(["--cellTAG", "None", "--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(["-R", &list]);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
        let vcf = std::fs::read_to_string(dir.join("out/cellSNP.base.vcf")).unwrap();
        let sites = vcf.lines().filter_map(|l| l.split_once(";DP="));
        sites
            .map(|(_, rest)| rest.split(';').next().unwrap().parse::<usize>().unwrap())
            .sum()
    };
    let want = 2 * depth(&one);
    assert!(want > 100);
    assert_eq!(depth(&two), want);
}

/// The list may be an output of an earlier run, in the same directory. This also
/// compares `--allContigs` with a list of all chromosomes.
#[test]
fn an_output_file_can_be_the_snp_list_of_the_next_run() {
    let dir = fresh_dir("list-is-output");
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let cram = data.join("mixed.cram");
    let sam = std::fs::read_to_string(data.join("mixed.sam")).unwrap();
    let names: Vec<&str> = sam
        .lines()
        .filter(|l| l.starts_with("@SQ"))
        .filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")))
        .collect();
    let out = dir.join("out");
    let base = out.join("cellSNP.base.vcf");
    let run = |args: &[&str]| {
        let mut argv = vec!["cellsnp-lite", "-s", cram.to_str().unwrap()];
        let fasta = data.join("mixed.fa");
        argv.extend(["-f", fasta.to_str().unwrap(), "-O", out.to_str().unwrap()]);
        argv.extend(["--cellTAG", "None", "--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(args);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0, "{args:?}");
        let vcf = std::fs::read_to_string(&base).unwrap();
        let sites = vcf.lines().filter(|l| !l.starts_with('#'));
        sites.map(str::to_owned).collect::<Vec<_>>()
    };
    let want = run(&["--chrom", &names.join(",")]);
    assert!(want.len() > 20);
    assert_eq!(run(&["--allContigs"]), want);
    assert!(!run(&["-R", base.to_str().unwrap()]).is_empty());
}

/// samtools ends the slices in the index where the FASTA sequence ends, but the
/// reads go on, and more slices can follow.
#[test]
fn short_fasta_does_not_hide_reads_of_an_indexed_cram() {
    let dir = fresh_dir("cram-short-fasta");
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    let mut x = 11u32;
    let mut random = |n: u32| {
        x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (x >> 16) % n
    };
    let seq: String = (0..5000)
        .map(|_| char::from(b"ACGT"[random(4) as usize]))
        .collect();
    let mut starts: Vec<usize> = (0..300).map(|_| random(4900) as usize).collect();
    starts.sort_unstable();
    let mut sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:5000\n".to_owned();
    for (i, &p) in starts.iter().enumerate() {
        let (bases, quals) = (&seq[p..p + 100], "I".repeat(100));
        sam += &format!(
            "r{i}\t0\tc1\t{}\t60\t100M\t*\t0\t0\t{bases}\t{quals}\n",
            p + 1
        );
    }
    let (sam_path, cram, fasta) = (path("x.sam"), path("x.cram"), path("ref.fa"));
    std::fs::write(&sam_path, sam).unwrap();
    std::fs::write(&fasta, format!(">c1\n{}\n", &seq[..4000])).unwrap();
    let call = |args: &[&str]| {
        let done = Command::new(samtools()).args(args).status();
        done.is_ok_and(|s| s.success())
    };
    let format = "cram,seqs_per_slice=20";
    let view = ["view", "-O", format, "-T", &fasta, "-o", &cram, &sam_path];
    if !(call(&view) && call(&["index", &cram])) {
        skipped("samtools");
        return;
    }
    let mut vcf =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".to_owned();
    for pos in (1..5000).step_by(10) {
        vcf += &format!("c1\t{pos}\t.\tA\tC\t.\t.\t.\n");
    }
    let list = path("snps.vcf");
    std::fs::write(&list, vcf).unwrap();
    let run = |input: &str| {
        let out = path("out");
        let mut argv = vec!["cellsnp-lite", "-s", input, "-O", &out, "-f", &fasta];
        argv.extend(["--cellTAG", "None", "--UMItag", "None", "--minCOUNT", "1"]);
        argv.extend(["-R", &list]);
        let argv: Vec<String> = argv.into_iter().map(str::to_owned).collect();
        assert_eq!(cellsnp_main(argv.len() as i32, &argv), 0);
        std::fs::read_to_string(dir.join("out/cellSNP.base.vcf")).unwrap()
    };
    let want = run(&sam_path);
    assert!(want.lines().count() > 300);
    assert_eq!(run(&cram), want);
}

const TAGGED_READS: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n\
    r1\t0\tc1\t101\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNH:i:300\tXA:i:-300\tCB:Z:AA\tUB:Z:C\n\
    r2\t0\tc1\t103\t60\t10M\t*\t0\t0\tGTACGTACGT\tIIIIIIIIII\tNH:i:3\tXA:i:70000\tCB:Z:CC\tUB:Z:G\n\
    r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tCB:Z:AA\n";

/// Runs the program itself, with a limit of open files, on cells `AA` and `CC`.
#[cfg(unix)]
fn run_tagged(dir: &std::path::Path, input: &str, limit: u32, threads: &str) -> String {
    let (barcodes, out) = (dir.join("barcodes"), dir.join("out"));
    std::fs::write(&barcodes, "AA\nCC\n").unwrap();
    let _ = std::fs::remove_dir_all(&out);
    let done = Command::new("sh")
        .arg("-c")
        .arg(format!("ulimit -n {limit} && exec \"$@\""))
        .arg("sh")
        .arg(env!("CARGO_BIN_EXE_cellsnp-lite"))
        .args(["-s", input, "-b", barcodes.to_str().unwrap()])
        .args(["-O", out.to_str().unwrap(), "-p", threads, "--genotype"])
        .args([
            "--chrom",
            "c1,c1,c1,c1,c1,c1",
            "--minCOUNT",
            "1",
            "--minLEN",
            "1",
        ])
        .output()
        .unwrap();
    let messages = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{messages}");
    assert_eq!(messages.contains("re-try"), limit < 20, "{messages}");
    std::fs::read_to_string(out.join("cellSNP.cells.vcf")).unwrap()
}

/// With too many open files, the program tries again with fewer threads.
#[cfg(unix)]
#[test]
fn too_many_open_files_and_tags_of_all_sizes_do_not_change_the_result() {
    let dir = fresh_dir("open-files");
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    let (sam, bam) = (path("in.sam"), path("in.bam"));
    std::fs::write(&sam, TAGGED_READS).unwrap();
    let want = run_tagged(&dir, &sam, 200, "6");
    let sites = want.lines().filter(|l| !l.starts_with('#')).count();
    assert_eq!(sites, 6 * 12);
    assert_eq!(run_tagged(&dir, &sam, 14, "6"), want);
    let view = ["view", "-b", "-o", &bam, &sam];
    let made = Command::new(samtools()).args(view).status();
    if !made.is_ok_and(|s| s.success()) {
        skipped("samtools");
        return;
    }
    assert_eq!(run_tagged(&dir, &bam, 200, "1"), want);
}

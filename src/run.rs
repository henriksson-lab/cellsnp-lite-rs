//! Job setup, output and merging shared by the fetch and pileup modes.

use std::io;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Mutex;

use crate::aln::reader::{AlnMeta, AlnReader, CACHED_BLOCKS};
use crate::*;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stage {
    Fetch,
    Pileup,
}

/// Why a job stopped early.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Failure {
    /// Out of file descriptors: worth another try with fewer threads.
    TooManyFiles,
    /// Another job failed.
    Aborted,
    Other,
}

impl Failure {
    pub(crate) fn io(e: &io::Error) -> Self {
        if aln::is_emfile(e) {
            Self::TooManyFiles
        } else {
            Self::Other
        }
    }
}

/// An input file opened for one job.
#[derive(Debug)]
pub struct csp_bam_fs {
    pub(crate) reader: AlnReader,
}

impl csp_bam_fs {
    /// Opens a BAM, CRAM or SAM file and, if there is one, its index.
    pub fn open(path: &Path, gs: &global_settings) -> io::Result<Self> {
        Self::from_meta(load_meta(path, gs)?, CACHED_BLOCKS)
    }

    fn from_meta(meta: Arc<AlnMeta>, cache: usize) -> io::Result<Self> {
        AlnReader::open(meta, cache).map(|reader| Self { reader })
    }
}

fn load_meta(path: &Path, gs: &global_settings) -> io::Result<Arc<AlnMeta>> {
    let refseq = gs.refseq_file.as_deref().map(truncate_nul_path);
    AlnMeta::load(&truncate_nul_path(path), refseq.as_deref()).map(Arc::new)
}

/// State that a job needs besides its `thread_data`.
pub(crate) struct Context {
    pub(crate) files: Vec<csp_bam_fs>,
    pub(crate) mplp: csp_mplp_t,
}

fn outputs(d: &mut thread_data) -> [(&'static str, &mut Option<jfile_t>); 5] {
    [
        ("mtx AD", &mut d.out_mtx_ad),
        ("mtx DP", &mut d.out_mtx_dp),
        ("mtx OTH", &mut d.out_mtx_oth),
        ("vcf BASE", &mut d.out_vcf_base),
        ("vcf CELLS", &mut d.out_vcf_cells),
    ]
}

/// Opens the files of a job, runs `body`, closes the outputs and records the
/// result in `d` and in the shared error flags.
pub(crate) fn run_core(
    d: &mut thread_data,
    body: impl FnOnce(&mut thread_data, &global_settings, &mut Context) -> Result<(), Failure>,
) {
    d.ret = -1;
    (d.ns, d.nr_ad, d.nr_dp, d.nr_oth) = (0, 0, 0, 0);
    let Some(gs) = d.gs.clone() else {
        return;
    };
    let mut result = run_body(d, &gs, body);
    for (what, f) in outputs(d) {
        if f.as_mut().is_some_and(|f| jf_close(f) < 0) && result.is_ok() {
            eprintln!("[E::csp_core] failed to write the {what} file.");
            result = Err(Failure::Other);
        }
    }
    let flag = match result {
        Ok(()) => {
            d.ret = 0;
            return;
        }
        Err(Failure::Aborted) => {
            d.ret = 1;
            return;
        }
        Err(Failure::TooManyFiles) => {
            d.ret = -2;
            TP_EMFILE
        }
        Err(Failure::Other) => TP_EUNDEF,
    };
    gs.tp_errno.fetch_or(flag, Ordering::SeqCst);
}

fn run_body(
    d: &mut thread_data,
    gs: &global_settings,
    body: impl FnOnce(&mut thread_data, &global_settings, &mut Context) -> Result<(), Failure>,
) -> Result<(), Failure> {
    if gs.tp_errno.load(Ordering::SeqCst) != 0 {
        return Err(Failure::Aborted);
    }
    for (what, f) in outputs(d) {
        let optional = what == "vcf CELLS" && !gs.is_genotype;
        match f {
            Some(f) if !optional => {
                if jf_open(f, None) <= 0 {
                    let name = f.fn_.clone().unwrap_or_default();
                    eprintln!(
                        "[E::csp_core] failed to open the {what} file '{}'{}",
                        name.display(),
                        jfile::open_error(f)
                    );
                    return Err(f.error.as_ref().map_or(Failure::Other, Failure::io));
                }
            }
            None if !optional => return Err(Failure::Other),
            _ => {}
        }
    }
    // csp_run shares headers and indexes; jobs used on their own load them.
    if d.inputs.0.is_empty() {
        let paths = usize::try_from(gs.nin)
            .ok()
            .and_then(|n| gs.in_fns.get(..n))
            .ok_or(Failure::Other)?;
        for path in paths {
            d.inputs.0.push(load_meta(path, gs).map_err(|e| {
                eprintln!("[E::csp_core] failed to open '{}': {e}", path.display());
                Failure::io(&e)
            })?);
        }
    }
    let mut files = Vec::with_capacity(d.inputs.0.len());
    let cache = (CACHED_BLOCKS / d.inputs.0.len().max(1)).max(2);
    for (i, meta) in d.inputs.0.iter().enumerate() {
        files.push(csp_bam_fs::from_meta(meta.clone(), cache).map_err(|e| {
            eprintln!("[E::csp_core] failed to open input file No.{}: {e}", i + 1);
            Failure::io(&e)
        })?);
    }
    let mut mplp = csp_mplp_init();
    match csp_mplp_prepare(&mut mplp, gs) {
        0 => {}
        -2 => return Err(Failure::TooManyFiles),
        _ => return Err(Failure::Other),
    }
    body(d, gs, &mut Context { files, mplp })
}

/// Adds the current position of `mplp` to all outputs of a job.
pub(crate) fn write_snp(
    d: &mut thread_data,
    gs: &global_settings,
    mplp: &csp_mplp_t,
    chrom: &[u8],
    pos: hts_pos_t,
) -> Result<(), Failure> {
    d.ns += 1;
    d.nr_ad += mplp.nr_ad;
    d.nr_dp += mplp.nr_dp;
    d.nr_oth += mplp.nr_oth;
    let (Some(ad), Some(dp), Some(oth), Some(vcf)) = (
        d.out_mtx_ad.as_mut(),
        d.out_mtx_dp.as_mut(),
        d.out_mtx_oth.as_mut(),
        d.out_vcf_base.as_mut(),
    ) else {
        return Err(Failure::Other);
    };
    let mut ok = mplp::to_mtx_touched(mplp, ad, dp, oth) == 0;
    let start = vcf.buf.len();
    let out = &mut vcf.buf;
    out.extend_from_slice(chrom);
    out.push(b'\t');
    mplp::put_uint(out, pos.saturating_add(1) as usize);
    out.extend_from_slice(b"\t.\t");
    out.push(seq_nt16_int2char(mplp.ref_idx.into()) as u8);
    out.push(b'\t');
    out.push(seq_nt16_int2char(mplp.alt_idx.into()) as u8);
    out.extend_from_slice(b"\t.\tPASS\tAD=");
    mplp::put_uint(out, mplp.ad);
    out.extend_from_slice(b";DP=");
    mplp::put_uint(out, mplp.dp);
    out.extend_from_slice(b";OTH=");
    mplp::put_uint(out, mplp.oth);
    if gs.is_genotype {
        let Some(cells) = d.out_vcf_cells.as_mut() else {
            return Err(Failure::Other);
        };
        cells.buf.extend_from_slice(&vcf.buf[start..]);
        cells.buf.extend_from_slice(b"\tGT:AD:DP:OTH:PL:ALL");
        ok &= csp_mplp_to_vcf(mplp, cells) == 0;
        ok &= jfile::put_bytes(cells, b"\n");
    }
    ok &= jfile::put_bytes(vcf, b"\n");
    if ok {
        Ok(())
    } else {
        eprintln!("[E::csp_core] failed to write the results (is the disk full?).");
        Err(Failure::Other)
    }
}

/// Deletes the tmp files of a run, whichever way it ends.
struct TmpFiles(Vec<PathBuf>);

impl Drop for TmpFiles {
    fn drop(&mut self) {
        for p in &self.0 {
            if let Err(e) = std::fs::remove_file(p) {
                if e.kind() != io::ErrorKind::NotFound {
                    eprintln!(
                        "[W::csp_run] failed to remove tmp file '{}': {e}",
                        p.display()
                    );
                }
            }
        }
    }
}

/// The five result files, taken out of the settings while jobs run.
#[derive(Default)]
struct Outputs {
    mtx: [Option<jfile_t>; 3],
    vcf: [Option<jfile_t>; 2],
}

impl Outputs {
    fn take(gs: &mut global_settings) -> Self {
        Self {
            mtx: [
                gs.out_mtx_ad.take(),
                gs.out_mtx_dp.take(),
                gs.out_mtx_oth.take(),
            ],
            vcf: [gs.out_vcf_base.take(), gs.out_vcf_cells.take()],
        }
    }

    fn put_back(self, gs: &mut global_settings) {
        [gs.out_mtx_ad, gs.out_mtx_dp, gs.out_mtx_oth] = self.mtx;
        [gs.out_vcf_base, gs.out_vcf_cells] = self.vcf;
    }
}

pub(crate) fn csp_run(gs: &mut global_settings, stage: Stage) -> i32 {
    loop {
        let mut out = Outputs::take(gs);
        let ok = try_run(gs, stage, &mut out).is_ok();
        for f in out.mtx.iter_mut().chain(&mut out.vcf).flatten() {
            jf_close(f);
        }
        out.put_back(gs);
        if ok {
            return 0;
        }
        let errno = gs.tp_errno.load(Ordering::SeqCst);
        if errno != TP_EMFILE || gs.nthread <= 1 {
            return -1;
        }
        eprintln!(
            "[W::csp_run] Last try (nthreads = {}) failed due to the issue of too many open files.",
            gs.nthread
        );
        if let Some(tp) = gs.tp.take() {
            thpool_destroy(tp);
        }
        gs.tp_ntry += 1;
        gs.nthread = infer_nthread(gs);
        gs.tp_errno = AtomicI32::new(0);
        eprintln!(
            "[W::csp_run] No.{} re-try: set nthread = {} to fix the issue.",
            gs.tp_ntry, gs.nthread
        );
    }
}

/// The numbers of SNPs or chromosomes of the jobs.
///
/// SNPs are split evenly. The sizes of chromosomes vary, so each is one job, but
/// short ones that follow each other share a job: a CRAM slice can have reads of
/// hundreds of them, and every job has to decode it.
fn job_sizes(
    gs: &global_settings,
    stage: Stage,
    nitem: usize,
    header: Option<&aln::reader::Header>,
) -> Vec<usize> {
    let nthread = gs.nthread.max(1) as usize;
    if stage == Stage::Fetch {
        let n = nitem.min(nthread).max(1);
        return (0..n)
            .map(|i| nitem / n + usize::from(i < nitem % n))
            .collect();
    }
    if nthread == 1 || nitem == 0 {
        return vec![nitem];
    }
    let len = |chrom: &String| {
        let header = header?;
        let tid = header.tid_or_alias(&mirror_bytes(chrom))?;
        header.lens.get(usize::try_from(tid).ok()?).copied()
    };
    let lens: Vec<i64> = gs.chroms[..nitem]
        .iter()
        .map(|c| len(c).unwrap_or(0).max(0))
        .collect();
    let total = lens.iter().fold(0i64, |a, &b| a.saturating_add(b));
    let limit = total / (8 * nthread as i64);
    // Most reads may be on short ones, such as spike-ins.
    let most = nitem.div_ceil(8 * nthread);
    let mut sizes: Vec<usize> = Vec::new();
    let mut sum = 0i64;
    for len in lens {
        sum = sum.saturating_add(len);
        match sizes.last_mut() {
            Some(n) if sum <= limit && *n < most => *n += 1,
            _ => {
                sizes.push(1);
                sum = len;
            }
        }
    }
    sizes
}

fn try_run(gs: &mut global_settings, stage: Stage, out: &mut Outputs) -> Result<(), ()> {
    let fail = |msg: &str| eprintln!("[E::csp_run] {msg}");
    let nsample = if use_barcodes(gs) {
        if gs.nbarcode <= 0 || gs.nbarcode as usize > gs.barcodes.len() {
            return Err(fail("no cell barcodes."));
        }
        gs.nbarcode
    } else {
        if gs.nsid != gs.nin || gs.nsid as usize > gs.sample_ids.len() {
            return Err(fail("the numbers of samples and input files differ."));
        }
        gs.nsid
    };
    let cells = gs.is_genotype;
    let named = |f: &Option<jfile_t>| f.as_ref().is_some_and(|f| f.fn_.is_some());
    if !out.mtx.iter().all(named) || !named(&out.vcf[0]) || (cells && !named(&out.vcf[1])) {
        return Err(fail("the output files are not set."));
    }
    let nitem = match stage {
        Stage::Fetch => gs.pl.len(),
        Stage::Pileup => gs.nchrom as usize,
    };
    let (Some(in_fns), true) = (
        gs.in_fns.get(..gs.nin as usize),
        stage == Stage::Fetch || nitem <= gs.chroms.len(),
    ) else {
        return Err(fail("inconsistent settings."));
    };

    // Headers and indexes are loaded once and shared by all jobs.
    let mut inputs = Vec::with_capacity(in_fns.len());
    for path in in_fns {
        let meta = load_meta(path, gs).map_err(|e| {
            fail(&format!("failed to open '{}': {e}", path.display()));
            if aln::is_emfile(&e) {
                gs.tp_errno.fetch_or(TP_EMFILE, Ordering::SeqCst);
            }
        })?;
        if !meta.is_indexed() {
            let why = if meta.is_sam() {
                "SAM files are read without an index; convert to BAM to make this faster"
            } else {
                "no index found"
            };
            eprintln!(
                "[W::csp_run] {why}: all of '{}' is read for every query.",
                path.display()
            );
        }
        if stage == Stage::Pileup {
            for chrom in &gs.chroms[..nitem] {
                if meta.header.tid_or_alias(&mirror_bytes(chrom)).is_none() {
                    return Err(fail(&format!(
                        "could not parse name for chrom {} in '{}'.",
                        crate::shown(chrom),
                        path.display()
                    )));
                }
            }
        }
        inputs.push(meta);
    }

    let sizes = job_sizes(gs, stage, nitem, inputs.first().map(|m| &m.header));
    let mtd = sizes.len();
    let mut tmp = TmpFiles(Vec::new());
    let mut tmp_file = |f: &Option<jfile_t>, i: usize| {
        let t = create_tmp_fs(f.as_ref()?, i as i32, CSP_TMP_ZIP, &mut KString::default());
        tmp.0.extend(t.fn_.clone());
        Some(t)
    };
    let mut tds = Vec::with_capacity(mtd);
    let mut next = 0;
    for (i, &m) in sizes.iter().enumerate() {
        let mut d = thdata_init();
        (d.i, d.n, d.m) = (i as i32, next, m);
        next += m;
        d.inputs.0 = inputs.clone();
        d.out_mtx_ad = tmp_file(&out.mtx[0], i);
        d.out_mtx_dp = tmp_file(&out.mtx[1], i);
        d.out_mtx_oth = tmp_file(&out.mtx[2], i);
        if mtd > 1 {
            d.out_vcf_base = tmp_file(&out.vcf[0], i);
            if cells {
                d.out_vcf_cells = tmp_file(&out.vcf[1], i);
            }
        } else {
            d.out_vcf_base = out.vcf[0].take();
            d.out_vcf_cells = out.vcf[1].take();
        }
        tds.push(d);
    }
    drop(inputs);

    let done = run_jobs(gs, stage, tds)?;
    let mut tds = Vec::with_capacity(mtd);
    let mut ok = done.len() == mtd;
    for d in done {
        match d {
            Some(d) => {
                ok &= d.ret == 0;
                tds.push(d);
            }
            None => {
                gs.tp_errno.fetch_or(TP_EUNDEF, Ordering::SeqCst);
                ok = false;
            }
        }
    }
    if mtd == 1 {
        if let Some(d) = tds.first_mut() {
            out.vcf = [d.out_vcf_base.take(), d.out_vcf_cells.take()];
        }
    }
    if !ok {
        return Err(());
    }

    let ns = tds.iter().map(|d| d.ns).sum::<usize>();
    let nr = [
        tds.iter().map(|d| d.nr_ad).sum::<usize>(),
        tds.iter().map(|d| d.nr_dp).sum(),
        tds.iter().map(|d| d.nr_oth).sum(),
    ];
    for (k, name) in ["AD", "DP", "OTH"].into_iter().enumerate() {
        let mut parts: Vec<jfile_t> = tds
            .iter_mut()
            .filter_map(|d| match k {
                0 => d.out_mtx_ad.take(),
                1 => d.out_mtx_dp.take(),
                _ => d.out_mtx_oth.take(),
            })
            .collect();
        let merged = out.mtx[k].as_mut().is_some_and(|f| {
            if jf_open(f, None) < 0 {
                return false;
            }
            jf_puts(&format!("{ns}\t{nsample}\t{}\n", nr[k]), f);
            let (mut ns_merge, mut nr_merge, mut ret) = (0, 0, -1);
            merge_mtx(
                f,
                &mut parts,
                mtd as i32,
                &mut ns_merge,
                &mut nr_merge,
                &mut ret,
            );
            jf_close(f) == 0 && ret == 0 && ns_merge == ns && nr_merge == nr[k]
        });
        if !merged {
            return Err(fail(&format!("failed to merge mtx {name}.")));
        }
    }
    if mtd > 1 {
        for (k, name) in ["BASE", "CELLS"]
            .into_iter()
            .enumerate()
            .take(1 + usize::from(cells))
        {
            let mut parts: Vec<jfile_t> = tds
                .iter_mut()
                .filter_map(|d| match k {
                    0 => d.out_vcf_base.take(),
                    _ => d.out_vcf_cells.take(),
                })
                .collect();
            let merged = out.vcf[k].as_mut().is_some_and(|f| {
                let mut ret = -1;
                let (_, lines) = merge_lines(f, &mut parts, mtd as i32, &mut ret);
                jf_close(f) == 0 && ret == 0 && lines == ns as usize
            });
            if !merged {
                return Err(fail(&format!("failed to merge vcf {name}.")));
            }
        }
    }
    Ok(())
}

/// Runs the jobs on the thread pool. A job that panicked yields `None`.
fn run_jobs(
    gs: &mut global_settings,
    stage: Stage,
    mut tds: Vec<thread_data>,
) -> Result<Vec<Option<thread_data>>, ()> {
    let core = move |d: &mut thread_data| match stage {
        Stage::Fetch => {
            csp_fetch_core(d);
        }
        Stage::Pileup => {
            csp_pileup_core(d);
        }
    };
    let n = tds.len();
    let pool = match gs.tp.take() {
        Some(tp) if n > 1 => Some(tp),
        _ if n > 1 => Some(thpool_init(gs.nthread.min(n as i32)).map_err(|e| {
            eprintln!("[E::csp_run] could not initialize the thread pool: {e}");
        })?),
        tp => tp,
    };
    // Jobs own a share of the settings; all shares are gone once they are done.
    let shared = Arc::new(std::mem::take(gs));
    for d in &mut tds {
        d.gs = Some(shared.clone());
    }
    let done: Arc<Mutex<Vec<Option<thread_data>>>> =
        Arc::new(Mutex::new((0..n).map(|_| None).collect()));
    match &pool {
        Some(pool) if n > 1 => {
            for (i, mut d) in tds.into_iter().enumerate() {
                let done = done.clone();
                let shared = shared.clone();
                thpool_add_work(pool, move || {
                    let ran = catch_unwind(AssertUnwindSafe(|| core(&mut d)));
                    d.gs = None;
                    if ran.is_ok() {
                        done.lock().unwrap_or_else(|e| e.into_inner())[i] = Some(d);
                    } else {
                        // Make the other jobs stop early.
                        shared.tp_errno.fetch_or(TP_EUNDEF, Ordering::SeqCst);
                    }
                });
            }
            thpool_wait(pool);
        }
        _ => {
            for (i, mut d) in tds.into_iter().enumerate() {
                let ran = catch_unwind(AssertUnwindSafe(|| core(&mut d)));
                d.gs = None;
                if ran.is_ok() {
                    done.lock().unwrap_or_else(|e| e.into_inner())[i] = Some(d);
                }
            }
        }
    }
    let Ok(settings) = Arc::try_unwrap(shared) else {
        eprintln!("[E::csp_run] a job is still running.");
        return Err(());
    };
    *gs = settings;
    gs.tp = pool;
    let mut done = done.lock().unwrap_or_else(|e| e.into_inner());
    Ok(std::mem::take(&mut *done))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jobs_cover_all_items_in_order() {
        let mut gs = global_settings::default();
        let mut header = aln::reader::Header::default();
        let lens = [1000i64, 5, 5, 5, 900, 5, 5, 0, 800];
        for (i, len) in lens.iter().enumerate() {
            header.names.push(format!("c{i}").into_bytes());
            header.lens.push(*len);
            gs.chroms.push(format!("c{i}"));
        }
        for (nthread, stage, want) in [
            (1, Stage::Pileup, vec![9]),
            (4, Stage::Fetch, vec![3, 2, 2, 2]),
            (1, Stage::Fetch, vec![9]),
        ] {
            gs.nthread = nthread;
            assert_eq!(job_sizes(&gs, stage, 9, Some(&header)), want);
        }
        gs.nthread = 4;
        for header in [Some(&header), None] {
            let sizes = job_sizes(&gs, Stage::Pileup, 9, header);
            assert_eq!(sizes.iter().sum::<usize>(), 9);
            assert!(!sizes.contains(&0));
        }
        for i in 9..329 {
            header.names.push(format!("c{i}").into_bytes());
            header.lens.push(1);
            gs.chroms.push(format!("c{i}"));
        }
        let sizes = job_sizes(&gs, Stage::Pileup, 329, Some(&header));
        assert_eq!(sizes.iter().sum::<usize>(), 329);
        assert!(sizes.iter().all(|&n| n <= 11) && sizes.len() < 45);
    }
}

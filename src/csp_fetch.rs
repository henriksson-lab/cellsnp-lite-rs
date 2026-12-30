//! Modes 1a and 1b: jump to each given SNP (`csp_fetch.c`).

use crate::aln::record::BamRec;
use crate::filter::{Filter, Obs};
use crate::run::{csp_run, write_snp, Failure, Stage};
use crate::*;

/// Checks one read against the filters and extracts its base at `pos`.
///
/// Returns 0 if the read is usable, 1 if it lacks a required tag, 2 if it is
/// filtered and -1 if it starts after `pos`.
pub fn fetch_read(pos: hts_pos_t, p: &mut csp_pileup_t, gs: &global_settings) -> i32 {
    let Some(b) = p.b.take() else {
        return -1;
    };
    let mut o = Obs::default();
    let ret = Filter::new(gs).fetch(pos, &b, &mut o);
    crate::csp_pileup::store_obs(p, &o);
    p.b = Some(b);
    ret
}

pub(crate) fn fetch_snp_with(
    snp: &snp_t,
    fs: &mut [csp_bam_fs],
    rec: &mut BamRec,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
    filter: &Filter,
) -> Result<i32, Failure> {
    mplp.ref_idx = csp_mplp_base2int(snp.ref_);
    mplp.alt_idx = csp_mplp_base2int(snp.alt);
    let chrom = mirror_bytes(snp.chr.as_deref().unwrap_or_default());
    let max_depth = depth_limit(gs);
    let by_cell = use_barcodes(gs);
    if !by_cell && !use_sid(gs) {
        return Err(Failure::Other);
    }
    for (i, bs) in fs.iter_mut().enumerate() {
        let reader = &mut bs.reader;
        let Some(tid) = reader.meta().header.tid_or_alias(&chrom) else {
            return Ok(1);
        };
        let mut npush = 0usize;
        let mut read_all = || -> std::io::Result<i32> {
            reader.query(tid, snp.pos, snp.pos.saturating_add(1))?;
            while npush < max_depth && reader.next(rec)? {
                let mut o = Obs::default();
                if filter.fetch(snp.pos, rec, &mut o) != 0 {
                    continue;
                }
                let sid = if by_cell { -1 } else { i as i32 };
                match mplp::push(o.base, o.qual, o.umi, o.cb, mplp, sid) {
                    0 => npush += 1,
                    r if r < 0 => return Ok(r),
                    _ => {}
                }
            }
            Ok(0)
        };
        match read_all() {
            Ok(0) => {}
            Ok(_) => return Err(Failure::Other),
            Err(e) => {
                let e = reader.meta().explain(e);
                eprintln!("[E::fetch_snp] failed to read input file No.{}: {e}", i + 1);
                return Err(Failure::io(&e));
            }
        }
    }
    if mplp.fai.is_some() {
        mplp.chrom.clone_from(&snp.chr);
    }
    mplp.pos = snp.pos;
    match mplp::stat_touched(mplp, gs) {
        ret if ret < 0 => Err(Failure::Other),
        ret => Ok(ret),
    }
}

/// Counts the reads of all input files at one SNP.
///
/// Returns 0 if the SNP passes the filters, 1 if it does not and a negative
/// value on error.
pub fn fetch_snp(
    snp: &snp_t,
    fs: &mut [csp_bam_fs],
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
) -> i32 {
    let mut rec = BamRec::default();
    fetch_snp_with(snp, fs, &mut rec, mplp, gs, &Filter::new(gs)).unwrap_or(-1)
}

/// Processes the SNPs `n..n + m` of one job, returning how many were visited.
pub fn csp_fetch_core(args: &mut thread_data) -> usize {
    let mut n = 0;
    run::run_core(args, |d, gs, ctx| {
        let snps =
            d.n.checked_add(d.m)
                .and_then(|end| gs.pl.get(d.n..end))
                .ok_or(Failure::Other)?;
        let filter = Filter::new(gs);
        let mut rec = BamRec::default();
        let step = snps.len() as f64 / 50.0;
        let mut next_print = step;
        for snp in snps {
            if gs.tp_errno.load(Ordering::Relaxed) != 0 {
                return Err(Failure::Aborted);
            }
            if n as f64 >= next_print {
                eprintln!(
                    "[I::csp_fetch_core][Thread-{}] {:.2}% SNPs processed.",
                    d.i,
                    n as f64 * 100.0 / snps.len() as f64
                );
                next_print += step;
            }
            let ret = fetch_snp_with(snp, &mut ctx.files, &mut rec, &mut ctx.mplp, gs, &filter)
                .map_err(|e| {
                    eprintln!(
                        "[E::csp_fetch_core] failed to pileup snp ({}:{})",
                        crate::shown(snp.chr.as_deref().unwrap_or(".")),
                        snp.pos.saturating_add(1)
                    );
                    e
                })?;
            n += 1;
            if ret == 0 {
                let chrom = mirror_bytes(snp.chr.as_deref().unwrap_or("."));
                write_snp(d, gs, &ctx.mplp, &chrom, snp.pos)?;
            }
            mplp::reset_touched(&mut ctx.mplp);
        }
        Ok(())
    });
    n
}

pub fn csp_fetch(gs: &mut global_settings) -> i32 {
    if gs.nin <= 0 || (gs.nbarcode <= 0 && gs.nsid <= 0) || gs.pl.is_empty() || gs.out_dir.is_none()
    {
        eprintln!("[E::csp_fetch] error options for fetch modes.");
        return -1;
    }
    csp_run(gs, Stage::Fetch)
}

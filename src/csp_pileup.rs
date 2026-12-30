//! Modes 1a/1b with `-T`, 2a and 2b: stream whole chromosomes (`csp_pileup.c`).

use crate::aln::plp::MultiPileup;
use crate::aln::reader::AlnReader;
use crate::aln::record::BamRec;
use crate::filter::{Filter, Obs};
use crate::run::{csp_run, write_snp, Failure, Stage};
use crate::*;

/// SNPs between two progress messages.
const PRINT_UNIT: usize = 200_000;

pub(crate) fn store_obs(p: &mut csp_pileup_t, o: &Obs<'_>) {
    let mirror = |b: &[u8]| b.iter().map(|&b| b as char).collect::<String>();
    p.umi = o.umi.as_deref().map(mirror);
    p.cb = o.cb.as_deref().map(mirror);
    p.qpos = o.qpos as i32;
    p.is_del = o.is_del;
    p.is_refskip = o.is_refskip;
    p.base = o.base;
    p.qual = o.qual;
    p.laln = o.laln as u32;
}

/// Whether a read passes the filters applied before the pileup: 0 to keep it,
/// -1 to skip it.
pub fn mp_func(chrom: &str, gs: &global_settings, b: &BamRecord) -> i32 {
    let mut keep = Filter::new(gs).keep(b);
    if keep && use_target(gs) {
        let len: hts_pos_t = b
            .cigar
            .iter()
            .filter(|c| aln::record::consumes_ref(c.0 as u32))
            .map(|c| hts_pos_t::from(c.1.max(0)))
            .sum();
        keep = gs.targets.as_ref().is_some_and(|t| {
            t.overlap(chrom, b.pos, b.pos.saturating_add(len.max(1) - 1))
                .is_some()
        });
    }
    if keep {
        0
    } else {
        -1
    }
}

/// Extracts the base of a read in a pileup column. Return values are those of
/// [`fetch_read`].
pub fn pileup_read(
    pos: hts_pos_t,
    bp: &BamPileup1,
    p: &mut csp_pileup_t,
    gs: &global_settings,
) -> i32 {
    let mut o = Obs {
        qpos: bp.qpos.into(),
        is_del: bp.is_del,
        is_refskip: bp.is_refskip,
        ..Obs::default()
    };
    let mut ret = Filter::new(gs).pileup(&*bp.b, &mut o);
    if ret != 1 && bp.b.pos > pos {
        ret = -1;
    }
    store_obs(p, &o);
    p.b = Some(bp.b.as_ref().clone());
    ret
}

/// Counts one pileup column given as public records.
pub fn pileup_snp(
    pos: hts_pos_t,
    mp_plp: &[Vec<BamPileup1>],
    pileup: &mut csp_pileup_t,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
) -> i32 {
    for (i, reads) in mp_plp.iter().enumerate() {
        let mut npush = 0;
        for bp in reads {
            if npush >= depth_limit(gs) {
                break;
            }
            match pileup_read(pos, bp, pileup, gs) {
                0 => {}
                r if r < 0 => return -1,
                _ => continue,
            }
            match csp_mplp_push(pileup, mplp, i as i32, gs) {
                0 => npush += 1,
                r if r < 0 => return -1,
                _ => {}
            }
        }
    }
    mplp.pos = pos;
    match csp_mplp_stat(mplp, gs) {
        r if r > 0 => 1,
        r => r,
    }
}

fn pileup_column(
    column: &MultiPileup,
    nfs: usize,
    mplp: &mut csp_mplp_t,
    gs: &global_settings,
    filter: &Filter,
) -> i32 {
    let max_depth = depth_limit(gs);
    let by_cell = use_barcodes(gs);
    for i in 0..nfs {
        let mut npush = 0;
        let sid = if by_cell { -1 } else { i as i32 };
        for e in column.column(i) {
            if npush >= max_depth {
                break;
            }
            let mut o = Obs {
                qpos: e.qpos,
                laln: e.n_aligned,
                is_del: e.is_del,
                is_refskip: e.is_refskip,
                ..Obs::default()
            };
            if filter.pileup(e.rec, &mut o) != 0 {
                continue;
            }
            match mplp::push(o.base, o.qual, o.umi, o.cb, mplp, sid) {
                0 => npush += 1,
                r if r < 0 => return -1,
                _ => {}
            }
        }
    }
    mplp::stat_touched(mplp, gs)
}

/// Processes the chromosomes `n..n + m` of one job, returning how many were
/// completed.
pub fn csp_pileup_core(args: &mut thread_data) -> i32 {
    let mut n = 0;
    run::run_core(args, |d, gs, ctx| {
        let chroms =
            d.n.checked_add(d.m)
                .and_then(|end| gs.chroms.get(d.n..end))
                .ok_or(Failure::Other)?;
        let filter = Filter::new(gs);
        let nfs = ctx.files.len();
        let mut readers: Vec<AlnReader> = ctx.files.drain(..).map(|f| f.reader).collect();
        let mut mpileup = MultiPileup::new(nfs, depth_limit(gs));
        for chrom in chroms {
            eprintln!(
                "[I::csp_pileup_core][Thread-{}] processing chrom {} ...",
                d.i,
                crate::shown(chrom)
            );
            let name = mirror_bytes(chrom);
            let targets = match (&gs.targets, use_target(gs)) {
                (Some(t), true) => Some(t.on_chrom(chrom)),
                (None, true) => return Err(Failure::Other),
                _ => None,
            };
            let failed = |e: std::io::Error| {
                eprintln!(
                    "[E::csp_pileup_core] failed to pileup chrom {}: {e}",
                    crate::shown(chrom)
                );
                Failure::io(&e)
            };
            for r in &mut readers {
                let tid = r.meta().header.tid_or_alias(&name).ok_or_else(|| {
                    eprintln!(
                        "[E::csp_pileup_core] could not parse name for chrom {}.",
                        crate::shown(chrom)
                    );
                    Failure::Other
                })?;
                let ready = r.meta().check_index(tid);
                let ready = ready.and_then(|()| r.query(tid, 0, hts_pos_t::MAX));
                ready.map_err(|e| failed(r.meta().explain(e)))?;
            }
            mpileup.reset();
            ctx.mplp.chrom = Some(chrom.clone());
            let mut keep = |rec: &BamRec| {
                filter.keep(rec)
                    && targets.map_or(true, |t| {
                        first_target(t, rec.pos, rec.end_pos() - 1).is_some()
                    })
            };
            let mut nsnp = 0usize;
            while let Some(pos) = mpileup.next(&mut readers, &mut keep).map_err(failed)? {
                if gs.tp_errno.load(Ordering::Relaxed) != 0 {
                    return Err(Failure::Aborted);
                }
                let mplp = &mut ctx.mplp;
                (mplp.ref_idx, mplp.alt_idx) = match targets {
                    Some(t) => match first_target(t, pos, pos) {
                        Some(t) => (csp_mplp_base2int(t.ref_), csp_mplp_base2int(t.alt)),
                        None => continue,
                    },
                    None => (-1, -1),
                };
                mplp.pos = pos;
                let ret = pileup_column(&mpileup, nfs, mplp, gs, &filter);
                if ret < 0 {
                    eprintln!(
                        "[E::csp_pileup_core] failed to pileup snp for {}:{}",
                        crate::shown(chrom),
                        pos + 1
                    );
                    return Err(Failure::Other);
                }
                if ret == 0 {
                    write_snp(d, gs, mplp, &name, pos)?;
                    nsnp += 1;
                    if nsnp % PRINT_UNIT == 0 {
                        eprintln!(
                            "[I::csp_pileup_core][Thread-{}] has pileup-ed {:.2}M SNPs for chrom {}",
                            d.i,
                            nsnp as f64 / 1e6,
                            crate::shown(chrom)
                        );
                    }
                }
                mplp::reset_touched(mplp);
            }
            eprintln!(
                "[I::csp_pileup_core][Thread-{}] has pileup-ed in total {nsnp} SNPs for chrom {}",
                d.i,
                crate::shown(chrom)
            );
            n += 1;
        }
        Ok(())
    });
    n
}

pub fn csp_pileup(gs: &mut global_settings) -> i32 {
    if gs.nin <= 0 || gs.nchrom <= 0 || gs.out_dir.is_none() {
        eprintln!("[E::csp_pileup] error options for pileup modes.");
        return -1;
    }
    csp_run(gs, Stage::Pileup)
}

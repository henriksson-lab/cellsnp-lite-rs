//! Column-wise pileup over sorted alignments, following `bam_plp_*` and
//! `bam_mplp_*` of HTSlib.

use std::io;

use super::bad_data;
use super::reader::AlnReader;
use super::record::{consumes_ref, is_match, BamRec, CDEL, CINS, CREF_SKIP, CSOFT_CLIP, FUNMAP};

#[derive(Default)]
struct Node {
    rec: BamRec,
    end: i64,
    /// Number of aligned bases.
    n_aligned: i64,
    /// CIGAR operation covering the last visited column, `None` before that.
    op: Option<usize>,
    /// Reference and query position where that operation starts.
    x: i64,
    y: i64,
}

/// A read in a column.
pub(crate) struct Entry<'a> {
    pub(crate) rec: &'a BamRec,
    pub(crate) n_aligned: i64,
    pub(crate) qpos: i64,
    pub(crate) is_del: bool,
    pub(crate) is_refskip: bool,
}

#[derive(Clone, Copy)]
struct Cell {
    node: usize,
    qpos: i64,
    is_del: bool,
    is_refskip: bool,
}

impl Node {
    /// Moves to column `pos`, which must not lie before the last visited one.
    fn resolve(&mut self, pos: i64) -> Option<(i64, bool, bool)> {
        let n = self.rec.n_cigar();
        let mut k = match self.op {
            None => {
                self.x = self.rec.pos;
                self.y = 0;
                self.skip_to_ref_op(0)?
            }
            Some(k) => k,
        };
        while k < n {
            let (op, len) = self.rec.cigar(k);
            if pos - self.x < len {
                self.op = Some(k);
                return Some(if is_match(op) {
                    (self.y + (pos - self.x), false, false)
                } else {
                    (self.y, true, op == CREF_SKIP)
                });
            }
            self.x += len;
            if is_match(op) {
                self.y += len;
            }
            k = self.skip_to_ref_op(k + 1)?;
        }
        None
    }

    fn skip_to_ref_op(&mut self, from: usize) -> Option<usize> {
        for k in from..self.rec.n_cigar() {
            let (op, len) = self.rec.cigar(k);
            if consumes_ref(op) {
                debug_assert!(is_match(op) || op == CDEL || op == CREF_SKIP);
                return Some(k);
            }
            if op == CINS || op == CSOFT_CLIP {
                self.y += len;
            }
        }
        None
    }
}

/// Pileup of a single file over one chromosome.
struct Plp {
    /// Reads overlapping the current column, in input order.
    active: Vec<Box<Node>>,
    free: Vec<Box<Node>>,
    spare: Box<Node>,
    cells: Vec<Cell>,
    /// Next column to report.
    pos: i64,
    /// Start of the last read.
    max_pos: i64,
    eof: bool,
    max_cnt: usize,
}

impl Plp {
    fn new(max_cnt: usize) -> Self {
        Self {
            active: Vec::new(),
            free: Vec::new(),
            spare: Box::default(),
            cells: Vec::new(),
            pos: 0,
            max_pos: -1,
            eof: false,
            max_cnt,
        }
    }

    fn reset(&mut self) {
        self.free.append(&mut self.active);
        self.cells.clear();
        (self.pos, self.max_pos, self.eof) = (0, -1, false);
    }

    /// Computes the next non-empty column that no later read can add to.
    fn next(&mut self) -> io::Result<Option<i64>> {
        while self.eof || self.max_pos > self.pos {
            if self.active.is_empty() && self.eof {
                return Ok(None);
            }
            let pos = self.pos;
            self.cells.clear();
            let mut kept = 0;
            for i in 0..self.active.len() {
                if self.active[i].end <= pos {
                    continue;
                }
                self.active.swap(kept, i);
                let node = &mut self.active[kept];
                if node.rec.pos <= pos {
                    let (qpos, is_del, is_refskip) = node
                        .resolve(pos)
                        .ok_or_else(|| bad_data("CIGAR does not cover the alignment"))?;
                    self.cells.push(Cell {
                        node: kept,
                        qpos,
                        is_del,
                        is_refskip,
                    });
                }
                kept += 1;
            }
            self.free.extend(self.active.drain(kept..));
            self.pos = match self.active.first() {
                Some(first) => first.rec.pos.max(pos + 1),
                // Nothing is pending before the read that comes next.
                None => self.max_pos.max(pos + 1),
            };
            if !self.cells.is_empty() {
                return Ok(Some(pos));
            }
        }
        Ok(None)
    }

    /// Adds the read held in `spare`.
    fn push(&mut self) -> io::Result<()> {
        let rec = &self.spare.rec;
        if rec.tid < 0 || rec.flag & FUNMAP != 0 {
            return Ok(());
        }
        if self.pos == rec.pos && self.active.len() >= self.max_cnt {
            return Ok(());
        }
        if rec.pos < self.max_pos {
            return Err(bad_data("alignments are not sorted by position"));
        }
        self.max_pos = rec.pos;
        let end = rec.pos + rec.ref_len();
        if end > self.pos {
            let next = self.free.pop().unwrap_or_default();
            let mut node = std::mem::replace(&mut self.spare, next);
            node.end = end;
            node.n_aligned = node.rec.n_aligned();
            node.op = None;
            self.active.push(node);
        }
        Ok(())
    }

    fn advance(
        &mut self,
        reader: &mut AlnReader,
        keep: &mut dyn FnMut(&BamRec) -> bool,
    ) -> io::Result<Option<i64>> {
        loop {
            if let Some(pos) = self.next()? {
                return Ok(Some(pos));
            }
            if self.eof {
                return Ok(None);
            }
            loop {
                if !reader.next(&mut self.spare.rec)? {
                    self.eof = true;
                    break;
                }
                if keep(&self.spare.rec) {
                    // Every column up to the end of a read gets visited, which
                    // must not take forever because of one broken CIGAR.
                    let len = reader.ref_len();
                    if len > 0 && self.spare.rec.end_pos() > len.saturating_add(MAX_OVERHANG) {
                        return Err(bad_data(
                            "a read extends far beyond the end of its reference sequence",
                        ));
                    }
                    self.push()?;
                    break;
                }
            }
        }
    }
}

/// Reads may end this far beyond their reference.
const MAX_OVERHANG: i64 = 1 << 20;

/// Pileup of several files over the same chromosome.
///
/// Each file is queried for that chromosome only, so columns are aligned by
/// position alone; reference ids may differ between files.
pub(crate) struct MultiPileup {
    files: Vec<Plp>,
    /// Column each file has reached, `None` once it is used up.
    at: Vec<Option<i64>>,
    column: Option<i64>,
}

impl MultiPileup {
    pub(crate) fn new(n: usize, max_cnt: usize) -> Self {
        Self {
            files: (0..n).map(|_| Plp::new(max_cnt)).collect(),
            at: vec![None; n],
            column: None,
        }
    }

    /// Prepares for the next chromosome, keeping buffers.
    pub(crate) fn reset(&mut self) {
        self.files.iter_mut().for_each(Plp::reset);
        self.at.fill(None);
        self.column = None;
    }

    /// Moves to the next column covered by any file.
    pub(crate) fn next(
        &mut self,
        readers: &mut [AlnReader],
        keep: &mut dyn FnMut(&BamRec) -> bool,
    ) -> io::Result<Option<i64>> {
        for ((plp, at), reader) in self.files.iter_mut().zip(&mut self.at).zip(readers) {
            if *at == self.column {
                *at = if self.column.is_some() || !plp.eof {
                    plp.advance(reader, keep)
                        .map_err(|e| reader.meta().explain(e))?
                } else {
                    None
                };
            }
        }
        self.column = self.at.iter().flatten().min().copied();
        Ok(self.column)
    }

    /// The reads of file `i` in the current column.
    pub(crate) fn column(&self, i: usize) -> impl Iterator<Item = Entry<'_>> {
        let plp = &self.files[i];
        let cells: &[Cell] = if self.at[i].is_some() && self.at[i] == self.column {
            &plp.cells
        } else {
            &[]
        };
        cells.iter().map(|c| Entry {
            rec: &plp.active[c.node].rec,
            n_aligned: plp.active[c.node].n_aligned,
            qpos: c.qpos,
            is_del: c.is_del,
            is_refskip: c.is_refskip,
        })
    }
}

//! Decoder for quality scores that are compressed with fqzcomp (CRAM 3.1).
//!
//! This follows `fqzcomp_qual.c`, `c_simple_model.h` and `c_range_coder.h` of
//! htscodecs, Copyright (c) 2011-2013, 2018-2022 Genome Research Ltd., author
//! James Bonfield, under the 3-clause BSD license.

// The license of htscodecs:
//
// Copyright (c) 2011-2013, 2018-2022 Genome Research Ltd.
// Author(s): James Bonfield
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice,
// this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above
// copyright notice, this list of conditions and the following
// disclaimer in the documentation and/or other materials provided
// with the distribution.
//
// 3. Neither the names Genome Research Ltd and Wellcome Trust Sanger
// Institute nor the names of its contributors may be used to endorse
// or promote products derived from this software without specific
// prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY GENOME RESEARCH LTD AND CONTRIBUTORS "AS
// IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
// TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
// PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL GENOME RESEARCH
// LTD OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

use std::io;

use super::bad_data;
use super::cram_slice::Cur;

const CONTEXTS: usize = 1 << 16;
const STEP: u32 = 16;
const MAX_FREQ: u32 = (1 << 16) - 17;

fn bad() -> io::Error {
    bad_data("corrupt quality scores in CRAM")
}

struct RangeDecoder<'a> {
    src: Cur<'a>,
    range: u32,
    code: u32,
}

impl<'a> RangeDecoder<'a> {
    fn new(mut src: Cur<'a>) -> io::Result<Self> {
        let mut code = 0u32;
        for &b in src.take(5)? {
            code = code << 8 | u32::from(b);
        }
        Ok(Self {
            src,
            range: u32::MAX,
            code,
        })
    }
}

/// Adaptive frequencies; common symbols move to the front.
struct Model {
    total: u32,
    /// Frequency and symbol.
    symbols: Box<[(u16, u8)]>,
}

impl Model {
    fn new(max_symbol: u8) -> Self {
        Self {
            total: u32::from(max_symbol) + 1,
            symbols: (0..=max_symbol).map(|s| (1, s)).collect(),
        }
    }

    #[inline]
    fn decode(&mut self, rc: &mut RangeDecoder) -> io::Result<u8> {
        // The range is at least 2^24 and the total less than 2^16.
        rc.range /= self.total;
        let want = rc.code / rc.range;
        let mut before = 0;
        let mut found = None;
        for (i, &(freq, symbol)) in self.symbols.iter().enumerate() {
            if before + u32::from(freq) > want {
                found = Some((i, u32::from(freq), symbol));
                break;
            }
            before += u32::from(freq);
        }
        let (i, freq, symbol) = found.ok_or_else(bad)?;
        rc.code -= before * rc.range;
        rc.range *= freq;
        while rc.range < 1 << 24 {
            rc.code = rc.code << 8 | u32::from(rc.src.byte()?);
            rc.range <<= 8;
        }
        self.symbols[i].0 = (freq + STEP) as u16;
        self.total += STEP;
        if self.total > MAX_FREQ {
            self.total = 0;
            for (freq, _) in &mut self.symbols {
                *freq -= *freq >> 1;
                self.total += u32::from(*freq);
            }
        }
        if i > 0 && self.symbols[i].0 > self.symbols[i - 1].0 {
            self.symbols.swap(i, i - 1);
        }
        Ok(symbol)
    }
}

/// Reads a table of growing numbers, which has two levels of run lengths.
fn read_table(src: &mut Cur, size: usize) -> io::Result<Vec<u32>> {
    let mut runs = Vec::new();
    let mut last = None;
    let mut total = 0;
    while total < size {
        let run = src.byte()?;
        runs.push(run);
        total += usize::from(run);
        if last == Some(run) {
            let copies = usize::from(src.byte()?);
            total += usize::from(run) * copies;
            runs.resize(runs.len() + copies, run);
        }
        if runs.len() >= 1024 {
            return Err(bad());
        }
        last = Some(run);
    }
    let mut out = Vec::with_capacity(size);
    let mut runs = runs.into_iter();
    let mut value = 0;
    while out.len() < size {
        let mut len = 0;
        loop {
            let part = runs.next().ok_or_else(bad)?;
            len += usize::from(part);
            if part != 255 {
                break;
            }
        }
        out.resize((out.len() + len).min(size), value);
        value += 1;
    }
    Ok(out)
}

struct Params {
    context: u16,
    dedup: bool,
    fixed_len: bool,
    selector: bool,
    max_symbol: u8,
    qual_mask: u32,
    qual_shift: u32,
    qual_loc: u32,
    selector_loc: u32,
    /// Values of the symbols, if they are not the symbols themselves.
    values: Option<Vec<u8>>,
    /// Contribution of a score, the position and the number of changes.
    by_qual: Vec<u32>,
    by_pos: Vec<u32>,
    by_delta: Vec<u32>,
}

impl Params {
    fn read(src: &mut Cur) -> io::Result<Self> {
        let context = u16::from_le_bytes([src.byte()?, src.byte()?]);
        let flags = src.byte()?;
        let max_symbol = src.byte()?;
        let [a, b, c] = [src.byte()?, src.byte()?, src.byte()?];
        let values = if flags & 16 != 0 {
            Some(src.take(max_symbol.into())?.to_vec())
        } else {
            None
        };
        let qual_bits = a >> 4;
        let by_qual = if qual_bits > 0 && flags & 128 != 0 {
            read_table(src, 256)?
        } else {
            (0..256).collect()
        };
        let mut table = |used: bool, size: usize, loc: u8| -> io::Result<Vec<u32>> {
            if !used {
                return Ok(vec![0; size]);
            }
            let mut t = read_table(src, size)?;
            t.iter_mut().for_each(|v| *v <<= loc);
            Ok(t)
        };
        let by_pos = table(flags & 32 != 0, 1024, c >> 4)?;
        let by_delta = table(flags & 64 != 0, 256, c & 15)?;
        Ok(Self {
            context,
            dedup: flags & 2 != 0,
            fixed_len: flags & 4 != 0,
            selector: flags & 8 != 0,
            max_symbol,
            qual_mask: (1 << qual_bits) - 1,
            qual_shift: (a & 15).into(),
            qual_loc: (b >> 4).into(),
            selector_loc: (b & 15).into(),
            values,
            by_qual,
            by_pos,
            by_delta,
        })
    }
}

/// Decodes a block of `size` scores.
pub(super) fn decode(data: &[u8], size: usize) -> io::Result<Vec<u8>> {
    let mut src = Cur(data);
    if src.uint7()? != size || src.byte()? != 5 {
        return Err(bad());
    }
    let flags = src.byte()?;
    let (multi, has_table, reversed) = (flags & 1 != 0, flags & 2 != 0, flags & 4 != 0);
    let n_params = if multi { src.byte()? } else { 1 };
    let mut max_selector = if n_params > 1 { n_params } else { 0 };
    let mut table = None;
    if has_table {
        max_selector = src.byte()?;
        table = Some(read_table(&mut src, 256)?);
    }
    let params = (0..n_params)
        .map(|_| Params::read(&mut src))
        .collect::<io::Result<Vec<_>>>()?;
    let mut param = params.first().ok_or_else(bad)?;
    if max_selector == 0 && params.iter().any(|p| p.selector) {
        return Err(bad());
    }
    let max_symbol = params.iter().map(|p| p.max_symbol).max().unwrap_or(0);

    let mut rc = RangeDecoder::new(src)?;
    // Few of the contexts are used, so these are made when needed.
    let mut qual_models: Vec<Option<Model>> = Vec::new();
    qual_models.resize_with(CONTEXTS, || None);
    let mut len_models = [(); 4].map(|()| Model::new(255));
    let mut reverse_model = Model::new(1);
    let mut dup_model = Model::new(1);
    let mut selector_model = Model::new(max_selector);

    let mut out: Vec<u8> = Vec::new();
    let mut last_len = None;
    let mut reversed_reads = Vec::new();
    while out.len() < size {
        let selector = if param.selector {
            selector_model.decode(&mut rc)?
        } else {
            0
        };
        let i = table
            .as_ref()
            .map_or(selector.into(), |t| t[usize::from(selector)] as usize);
        param = params.get(i).ok_or_else(bad)?;
        let len = match last_len {
            Some(len) if param.fixed_len => len,
            _ => {
                let mut b = [0; 4];
                for (b, m) in b.iter_mut().zip(&mut len_models) {
                    *b = m.decode(&mut rc)?;
                }
                u32::from_le_bytes(b) as usize
            }
        };
        last_len = Some(len);
        if len == 0 || len > size - out.len() {
            return Err(bad());
        }
        let start = out.len();
        let reverse = reversed && reverse_model.decode(&mut rc)? != 0;
        if param.dedup && dup_model.decode(&mut rc)? != 0 {
            // The same scores as those of the read before.
            let from = start.checked_sub(len).ok_or_else(bad)?;
            out.extend_from_within(from..);
        } else {
            let mut context = usize::from(param.context);
            let (mut quals, mut changes, mut last) = (0u32, 0usize, 0u8);
            for left in (0..len).rev() {
                let q = qual_models[context]
                    .get_or_insert_with(|| Model::new(max_symbol))
                    .decode(&mut rc)?;
                out.push(match &param.values {
                    Some(v) => v.get(usize::from(q)).copied().unwrap_or(u8::MAX),
                    None => q,
                });
                quals = (quals << param.qual_shift).wrapping_add(param.by_qual[usize::from(q)]);
                let next = ((quals & param.qual_mask) << param.qual_loc)
                    .wrapping_add(param.by_pos[(left + 1).min(1023)])
                    .wrapping_add(param.by_delta[changes.min(255)])
                    .wrapping_add(u32::from(selector) << param.selector_loc);
                changes += usize::from(q != last);
                last = q;
                context = next as usize & (CONTEXTS - 1);
            }
        }
        if reverse {
            reversed_reads.push(start..out.len());
        }
    }
    for read in reversed_reads {
        out[read].reverse();
    }
    Ok(out)
}

//! The rANS 4x8 codec of CRAM 3.0, for blocks of method 4.
//!
//! Like HTSlib, and unlike noodles, this builds tables only for the contexts
//! that are in use. That matters for files with small slices.

use std::io;

use super::bad_data;

const BITS: u32 = 12;
const TOTAL: usize = 1 << BITS;
/// States are kept at or above this value.
const LOW: u32 = 1 << 23;

/// The symbols that follow a context.
struct Table {
    /// By the low bits of the state.
    symbols: [u8; TOTAL],
    /// Frequency and first slot of each symbol.
    ranges: [(u16, u16); 256],
}

impl Table {
    const EMPTY: Self = Self {
        symbols: [0; TOTAL],
        ranges: [(0, 0); 256],
    };

    /// Decodes a symbol and updates the state.
    #[inline(always)]
    fn step(&self, state: &mut u32) -> u8 {
        let slot = *state & (TOTAL as u32 - 1);
        let symbol = self.symbols[slot as usize];
        let (n, first) = self.ranges[usize::from(symbol)];
        *state = u32::from(n) * (*state >> BITS) + slot - u32::from(first);
        symbol
    }
}

fn corrupt() -> io::Error {
    bad_data("corrupt rANS data in CRAM")
}

struct Src<'a> {
    data: &'a [u8],
    at: usize,
}

impl Src<'_> {
    #[inline(always)]
    fn byte(&mut self) -> io::Result<u8> {
        let b = *self.data.get(self.at).ok_or_else(corrupt)?;
        self.at += 1;
        Ok(b)
    }

    /// Reads bytes until the state is large enough again.
    #[inline(always)]
    fn refill(&mut self, state: &mut u32) -> io::Result<()> {
        while *state < LOW {
            *state = *state << 8 | u32::from(self.byte()?);
        }
        Ok(())
    }

    fn states(&mut self) -> io::Result<[u32; 4]> {
        let mut out = [0; 4];
        for s in &mut out {
            for shift in [0, 8, 16, 24] {
                *s |= u32::from(self.byte()?) << shift;
            }
        }
        Ok(out)
    }

    /// Calls `f` for each symbol of a list: ascending, with runs, and ended by 0.
    fn symbols(&mut self, mut f: impl FnMut(&mut Self, u8) -> io::Result<()>) -> io::Result<()> {
        let mut symbol = self.byte()?;
        let mut run = 0;
        loop {
            f(self, symbol)?;
            if run > 0 {
                run -= 1;
                symbol = symbol.checked_add(1).ok_or_else(corrupt)?;
                continue;
            }
            let next = self.byte()?;
            if next == 0 {
                return Ok(());
            }
            if next <= symbol {
                return Err(corrupt());
            }
            if next == symbol + 1 {
                run = self.byte()?;
            }
            symbol = next;
        }
    }

    fn table(&mut self, out: &mut Table) -> io::Result<()> {
        let mut at = 0;
        let mut last = 0;
        self.symbols(|src, symbol| {
            let mut n = usize::from(src.byte()?);
            if n >= 128 {
                n = (n & 127) << 8 | usize::from(src.byte()?);
            }
            // As in HTSlib.
            if n == 0 {
                n = TOTAL;
            }
            let slots = out.symbols.get_mut(at..at + n).ok_or_else(corrupt)?;
            slots.fill(symbol);
            out.ranges[usize::from(symbol)] = (n as u16, at as u16);
            at += n;
            last = symbol;
            Ok(())
        })?;
        // Some encoders leave out the last slot.
        if at < TOTAL - 1 {
            return Err(corrupt());
        }
        out.symbols[at..].fill(last);
        Ok(())
    }
}

/// Decodes a block to `size` bytes, which must be the size given in the data.
pub(crate) fn decode(data: &[u8], size: usize) -> io::Result<Vec<u8>> {
    let mut src = Src { data, at: 0 };
    let order = src.byte()?;
    // The compressed and the uncompressed size.
    src.at += 8;
    let mut out = vec![0; size];
    match order {
        0 => order_0(&mut src, &mut out)?,
        1 => order_1(&mut src, &mut out)?,
        _ => return Err(corrupt()),
    }
    Ok(out)
}

fn order_0(src: &mut Src, out: &mut [u8]) -> io::Result<()> {
    let mut table = Table::EMPTY;
    src.table(&mut table)?;
    let mut states = src.states()?;
    for part in out.chunks_mut(4) {
        for (b, state) in part.iter_mut().zip(&mut states) {
            *b = table.step(state);
            src.refill(state)?;
        }
    }
    Ok(())
}

fn order_1(src: &mut Src, out: &mut [u8]) -> io::Result<()> {
    // The first one stands for contexts that do not exist.
    let mut tables = vec![Table::EMPTY];
    let mut index = [0u16; 256];
    src.symbols(|src, context| {
        let mut table = Table::EMPTY;
        src.table(&mut table)?;
        index[usize::from(context)] = tables.len() as u16;
        tables.push(table);
        Ok(())
    })?;
    let mut states = src.states()?;
    // Each state decodes a quarter, and the last one also the rest.
    let n = out.len() / 4;
    let (a, rest) = out.split_at_mut(n);
    let (b, rest) = rest.split_at_mut(n);
    let (c, rest) = rest.split_at_mut(n);
    let (d, rest) = rest.split_at_mut(n);
    let mut contexts = [0u8; 4];
    let mut step = |state: &mut u32, context: &mut u8| {
        let i = index[usize::from(*context)];
        if i == 0 {
            return Err(corrupt());
        }
        *context = tables[usize::from(i)].step(state);
        src.refill(state)?;
        Ok(*context)
    };
    for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
        *a = step(&mut states[0], &mut contexts[0])?;
        *b = step(&mut states[1], &mut contexts[1])?;
        *c = step(&mut states[2], &mut contexts[2])?;
        *d = step(&mut states[3], &mut contexts[3])?;
    }
    for d in rest {
        *d = step(&mut states[3], &mut contexts[3])?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All data in the test files that uses this codec was compared with
    /// noodles; these are the cases that valid files do not have.
    #[test]
    fn damaged_data_is_an_error() {
        // One symbol, whose frequency of 4095 or 4096 fills the table.
        let block = |freq: [u8; 2], state: u32| {
            let mut b = vec![0, 0, 0, 0, 0, 0, 0, 0, 0, b'A', freq[0], freq[1], 0];
            b.extend([state.to_le_bytes(); 4].concat());
            b
        };
        let good = block([0x90, 0], LOW);
        assert_eq!(decode(&good, 7).unwrap(), b"AAAAAAA");
        assert_eq!(decode(&block([0x8f, 0xff], LOW), 0).unwrap(), b"");
        assert!(decode(&block([0x88, 0], LOW), 7).is_err());
        assert!(decode(&block([0x90, 1], LOW), 7).is_err());
        assert!(decode(&block([0x90, 0], 0), 7).is_err());
        for n in 0..good.len() {
            assert!(decode(&good[..n], 7).is_err());
        }
        let mut x = 1u32;
        for _ in 0..20_000 {
            let data: Vec<u8> = (0..60)
                .map(|i| {
                    x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    if i == 0 {
                        (x >> 24) as u8 & 1
                    } else {
                        (x >> 24) as u8
                    }
                })
                .collect();
            let _ = decode(&data, 50);
        }
    }
}

//! SAM text input.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use flate2::read::MultiGzDecoder;

use super::bad_data;
use super::reader::Header;
use super::record::{BamRec, RecBuilder, FUNMAP};

/// Opens a text file, decompressing gzip or BGZF data on the fly. As in
/// HTSlib, `-` stands for stdin.
pub(crate) fn open_text(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let file: Box<dyn Read + Send> = if path.as_os_str() == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    let (magic, r) = peek(Box::new(BufReader::with_capacity(64 * 1024, file)), 2)?;
    if magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            64 * 1024,
            MultiGzDecoder::new(r),
        )))
    } else {
        Ok(Box::new(r))
    }
}

/// Reads one line without its terminator; `false` at end of file.
pub(crate) fn read_line<R: BufRead + ?Sized>(r: &mut R, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    if r.read_until(b'\n', line)? == 0 {
        return Ok(false);
    }
    if line.last() == Some(&b'\n') {
        line.pop();
        if line.last() == Some(&b'\r') {
            line.pop();
        }
    }
    Ok(true)
}

/// Whether there was a warning about an unknown reference; one is enough.
static UNKNOWN_REF: AtomicBool = AtomicBool::new(false);

pub(crate) struct SamText {
    src: Box<dyn BufRead + Send>,
    line: Vec<u8>,
    /// `line` holds the first alignment, read while looking for the header end.
    pending: bool,
    cigar: Vec<u32>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    aux: Vec<([u8; 2], u8, Vec<u8>)>,
}

impl SamText {
    /// Opens the file and consumes its header, which is added to `header`.
    pub(crate) fn open(path: &Path, header: Option<&mut Header>) -> io::Result<Self> {
        let mut s = Self {
            src: open_text(path)?,
            line: Vec::new(),
            pending: false,
            cigar: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            aux: Vec::new(),
        };
        let mut sink = Header::default();
        let header = header.unwrap_or(&mut sink);
        let mut alt = Vec::new();
        while read_line(&mut *s.src, &mut s.line)? {
            if s.line.first() != Some(&b'@') {
                s.pending = true;
                break;
            }
            if s.line.starts_with(b"@SQ\t") {
                header.add_sq_line(&s.line)?;
                alt.push(s.line.clone());
            }
        }
        if header.names.is_empty() && alt.is_empty() {
            return Err(bad_data(
                "not a BAM or CRAM file, nor SAM text with @SQ header lines",
            ));
        }
        for line in &alt {
            header.add_alt_names(line);
        }
        Ok(s)
    }

    pub(crate) fn next(&mut self, header: &Header, rec: &mut BamRec) -> io::Result<bool> {
        loop {
            if self.pending {
                self.pending = false;
            } else if !read_line(&mut *self.src, &mut self.line)? {
                return Ok(false);
            }
            if !self.line.is_empty() {
                break;
            }
        }
        self.parse(header, rec)?;
        Ok(true)
    }

    fn parse(&mut self, header: &Header, rec: &mut BamRec) -> io::Result<()> {
        let mut f = self.line.split(|&b| b == b'\t');
        let mut col = || {
            f.next()
                .ok_or_else(|| bad_data("SAM line has too few columns"))
        };
        let _name = col()?;
        let mut flag = col()
            .map(parse_flag)?
            .and_then(|v| u16::try_from(v).ok())
            .ok_or_else(|| bad_data("invalid SAM flag"))?;
        let rname = col()?;
        let tid = if rname == b"*" {
            -1
        } else {
            header.tid(rname).unwrap_or_else(|| {
                if !UNKNOWN_REF.swap(true, Ordering::Relaxed) {
                    eprintln!(
                        "[W::sam_parse] reads on '{}' are treated as unmapped: it is not in the SAM header",
                        String::from_utf8_lossy(rname)
                    );
                }
                -1
            })
        };
        let pos = col()
            .map(parse_dec)?
            .filter(|p| (0..=1 << 60).contains(p))
            .ok_or_else(|| bad_data("invalid SAM position"))?
            - 1;
        let mapq = col()
            .map(parse_dec)?
            .and_then(|v| u8::try_from(v).ok())
            .ok_or_else(|| bad_data("invalid SAM mapping quality"))?;
        let cigar = col()?;
        let _mate_ref = col()?;
        if !col().map(parse_dec)?.is_some_and(|p| p >= 0) {
            return Err(bad_data("invalid SAM mate position"));
        }
        if col().map(parse_dec)?.is_none() {
            return Err(bad_data("invalid SAM template length"));
        }
        let (seq, qual) = (col()?, col()?);
        if cigar.is_empty() || seq.is_empty() || qual.is_empty() {
            return Err(bad_data("SAM line has an empty column"));
        }

        self.cigar.clear();
        let mut query_len = 0usize;
        if cigar != b"*" {
            let mut n = 0u32;
            let mut digits = false;
            for &b in cigar {
                if b.is_ascii_digit() {
                    n = n
                        .checked_mul(10)
                        .and_then(|n| n.checked_add(u32::from(b - b'0')))
                        .filter(|&n| n < 1 << 28)
                        .ok_or_else(|| bad_data("CIGAR length is too large"))?;
                    digits = true;
                    continue;
                }
                let op = b"MIDNSHP=XB"
                    .iter()
                    .position(|&o| o == b)
                    .filter(|_| digits)
                    .ok_or_else(|| bad_data("invalid CIGAR"))? as u32;
                if matches!(op, 0 | 1 | 4 | 7 | 8) {
                    query_len += n as usize;
                }
                self.cigar.push(n << 4 | op);
                (n, digits) = (0, false);
            }
            if digits {
                return Err(bad_data("invalid CIGAR"));
            }
        }
        if self.cigar.is_empty() || pos < 0 || tid < 0 {
            flag |= FUNMAP;
        }
        self.seq.clear();
        if seq != b"*" {
            self.seq.extend(seq.iter().map(|&b| nt16(b)));
            if !self.cigar.is_empty() && query_len != seq.len() {
                return Err(bad_data("CIGAR and sequence lengths differ"));
            }
        }
        self.qual.clear();
        if qual != b"*" {
            if qual.iter().any(|&b| b < 33) {
                return Err(bad_data("invalid SAM base quality"));
            }
            self.qual.extend(qual.iter().map(|&b| b - 33));
        }
        self.aux.clear();
        // As in HTSlib, there may be a tab at the end of the line.
        let mut f = f.peekable();
        while let Some(field) = f.next() {
            if field.is_empty() && f.peek().is_none() {
                break;
            }
            if !is_aux_field(field) {
                return Err(bad_data(format!(
                    "invalid optional field in SAM line: '{}'",
                    String::from_utf8_lossy(&field[..field.len().min(40)])
                )));
            }
            let (ty, value) = match field.strip_prefix(b"CG:B:I") {
                Some(list) => (b'B', encode_list(list)),
                // Of the other types, only strings are of interest.
                None if field[3] == b'B' => (b'A', Vec::new()),
                None => (field[3], field[5..].to_vec()),
            };
            self.aux.push(([field[0], field[1]], ty, value));
        }
        RecBuilder {
            tid,
            pos,
            mapq,
            flag,
            cigar: &self.cigar,
            seq: &self.seq,
            qual: &self.qual,
            aux: &self.aux,
        }
        .build(rec)
    }
}

/// Encodes `,1,2` as in BAM files: type `I`, count and numbers.
fn encode_list(list: &[u8]) -> Vec<u8> {
    let mut out = b"I\0\0\0\0".to_vec();
    let numbers = list.split(|&b| b == b',').filter_map(parse_dec);
    out.extend(numbers.flat_map(|v| (v as u32).to_le_bytes()));
    let n = (out.len() - 5) / 4;
    out[1..5].copy_from_slice(&(n as u32).to_le_bytes());
    out
}

/// Whether this is `TAG:TYPE:VALUE` with a value that fits the type.
fn is_aux_field(field: &[u8]) -> bool {
    if field.len() < 5 || field[2] != b':' || field[4] != b':' {
        return false;
    }
    let value = &field[5..];
    let text = |v| std::str::from_utf8(v).ok();
    let is_int = |v| {
        text(v)
            .and_then(|v| v.parse::<i64>().ok())
            .is_some_and(|v| i64::from(i32::MIN) <= v && v <= i64::from(u32::MAX))
    };
    let is_float = |v| text(v).is_some_and(|v| v.parse::<f64>().is_ok());
    match field[3] {
        b'Z' => true,
        b'i' | b'I' => is_int(value),
        // HTSlib also takes the other one-byte types of BAM for characters.
        b'A' | b'a' | b'c' | b'C' => !value.is_empty(),
        b'f' | b'd' => is_float(value),
        b'H' => value.len() % 2 == 0,
        b'B' => match value.split_first() {
            Some((ty, list)) if b"cCsSiIf".contains(ty) => {
                list.is_empty()
                    || list == b","
                    || list.strip_prefix(b",").is_some_and(|list| {
                        list.split(|&b| b == b',').all(|v| {
                            if *ty == b'f' {
                                is_float(v)
                            } else {
                                is_int(v)
                            }
                        })
                    })
            }
            _ => false,
        },
        _ => false,
    }
}

pub(crate) fn nt16(b: u8) -> u8 {
    crate::seq_nt16_table[usize::from(b)] as u8 & 0xf
}

/// Flags may also be octal numbers, with a leading 0.
fn parse_flag(s: &[u8]) -> Option<i64> {
    match s.strip_prefix(b"0") {
        Some(oct) if !oct.is_empty() && oct.iter().all(|b| (b'0'..=b'7').contains(b)) => {
            i64::from_str_radix(std::str::from_utf8(oct).ok()?, 8).ok()
        }
        _ => parse_int(s),
    }
}

fn parse_dec(s: &[u8]) -> Option<i64> {
    std::str::from_utf8(s).ok()?.parse().ok()
}

/// Decimal, or hexadecimal with a leading `0x`.
pub(crate) fn parse_int(s: &[u8]) -> Option<i64> {
    let s = std::str::from_utf8(s).ok()?;
    match s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        Some(hex) => i64::from_str_radix(hex, 16).ok(),
        None => s.parse().ok(),
    }
}

/// The first `n` bytes (fewer in short files), and a reader that still starts
/// with them.
pub(crate) fn peek(
    mut r: Box<dyn BufRead + Send>,
    n: usize,
) -> io::Result<(Vec<u8>, impl BufRead + Send)> {
    let mut head = Vec::new();
    (&mut r).take(n as u64).read_to_end(&mut head)?;
    Ok((head.clone(), io::Cursor::new(head).chain(r)))
}

/// Reads the first bytes of a file, looking through gzip compression.
pub(crate) fn text_magic(path: &Path) -> io::Result<[u8; 4]> {
    let mut magic = peek(open_text(path)?, 4)?.0;
    magic.resize(4, 0);
    Ok([magic[0], magic[1], magic[2], magic[3]])
}

//! A minimal BCF reader: site positions and alleles only.

use std::collections::HashSet;
use std::io::{self, BufRead, Read};

use super::bad_data;

pub(crate) const MAGIC: &[u8] = b"BCF";

pub(crate) struct BcfSites<R> {
    src: R,
    contigs: Vec<Option<Vec<u8>>>,
    shared: Vec<u8>,
}

/// The parts of a record that matter for a SNP list.
pub(crate) struct Site<'a> {
    pub(crate) chrom: &'a [u8],
    /// 0-based; -1 for `POS` 0.
    pub(crate) pos: i64,
    pub(crate) alleles: Vec<&'a [u8]>,
}

/// Reads exactly `n` bytes without trusting `n` when allocating.
fn read_n(src: &mut impl Read, n: u32, out: &mut Vec<u8>) -> io::Result<()> {
    out.clear();
    if src.take(u64::from(n)).read_to_end(out)? as u64 != u64::from(n) {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(())
}

fn read_u32(src: &mut impl Read) -> io::Result<u32> {
    let mut b = [0; 4];
    src.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

/// The value of `key` in the `<...>` part of a header line, from after the `<`.
///
/// As in HTSlib, blanks around keys and values are ignored, keys may have any
/// case, only a value that starts with a quote is quoted, and other values may
/// have pairs of `<` and `>`.
fn field<'a>(line: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    let mut rest = line;
    loop {
        let eq = rest.iter().position(|b| b",>=".contains(b))?;
        let (name, after) = rest.split_at(eq);
        let mut end = 0;
        if after[0] == b'=' {
            let value = after[1..].trim_ascii_start();
            end = value_len(value);
            if name.trim_ascii().eq_ignore_ascii_case(key) {
                return Some(value[..end].trim_ascii_end());
            }
            rest = value;
        } else {
            rest = after;
        }
        // Go on after the next comma.
        match rest[end..].iter().position(|b| b",>".contains(b)) {
            Some(n) if rest[end + n] == b',' => rest = &rest[end + n + 1..],
            _ => return None,
        }
    }
}

/// The length of a value, including its quotes.
fn value_len(value: &[u8]) -> usize {
    if value.first() == Some(&b'"') {
        let mut escaped = false;
        for (i, &b) in value.iter().enumerate().skip(1) {
            match b {
                b'"' if !escaped => return i + 1,
                b'\\' => escaped = !escaped,
                _ => escaped = false,
            }
        }
        return value.len();
    }
    let mut depth = 0usize;
    for (i, &b) in value.iter().enumerate() {
        match b {
            b'<' => depth += 1,
            b'>' | b',' if depth == 0 => return i,
            b'>' => depth -= 1,
            _ => {}
        }
    }
    value.len()
}

fn parse_contigs(text: &[u8]) -> io::Result<Vec<Option<Vec<u8>>>> {
    let mut out: Vec<Option<Vec<u8>>> = Vec::new();
    let mut seen = HashSet::new();
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let Some(line) = line.strip_prefix(b"##contig=<") else {
            continue;
        };
        let Some(name) = field(line, b"ID") else {
            continue;
        };
        if !seen.insert(name) {
            continue;
        }
        let idx = match field(line, b"IDX") {
            // As in HTSlib.
            Some(b"") => 0,
            Some(v) => std::str::from_utf8(v)
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                // Each contig has a line, so larger numbers make no sense.
                .filter(|&i| i <= text.len())
                .ok_or_else(|| bad_data("invalid IDX in BCF header"))?,
            None => out.len(),
        };
        if idx >= out.len() {
            out.resize(idx + 1, None);
        }
        if out[idx].replace(name.to_vec()).is_some() {
            return Err(bad_data("contigs with the same IDX in BCF header"));
        }
    }
    Ok(out)
}

/// Splits a typed string off the front of `src`.
fn typed_string<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let bad = || bad_data("malformed string in BCF record");
    let mut take = |n: usize| {
        if n > src.len() {
            return Err(bad());
        }
        let (a, b) = src.split_at(n);
        *src = b;
        Ok(a)
    };
    let ty = take(1)?[0];
    let mut len = usize::from(ty >> 4);
    if len == 15 {
        let v = match take(1)?[0] {
            0x11 => i32::from(take(1)?[0] as i8),
            0x12 => {
                let b = take(2)?;
                i32::from(i16::from_le_bytes([b[0], b[1]]))
            }
            0x13 => {
                let b = take(4)?;
                i32::from_le_bytes([b[0], b[1], b[2], b[3]])
            }
            _ => return Err(bad()),
        };
        len = usize::try_from(v).map_err(|_| bad())?;
    }
    // Type 0 is a missing value, 7 a string.
    if ty & 0xf != 7 && !(ty & 0xf == 0 && len == 0) {
        return Err(bad());
    }
    let s = take(len)?;
    Ok(&s[..s.iter().position(|&b| b == 0).unwrap_or(s.len())])
}

impl<R: BufRead> BcfSites<R> {
    /// Reads the header; `src` starts with the magic number.
    pub(crate) fn new(mut src: R) -> io::Result<Self> {
        let mut magic = [0u8; 5];
        src.read_exact(&mut magic)?;
        if magic != *b"BCF\x02\x02" {
            return Err(bad_data("only BCF version 2.2 is supported"));
        }
        let len = read_u32(&mut src)?;
        let mut text = Vec::new();
        read_n(&mut src, len, &mut text)?;
        Ok(Self {
            contigs: parse_contigs(&text)?,
            src,
            shared: Vec::new(),
        })
    }

    pub(crate) fn next(&mut self) -> io::Result<Option<Site<'_>>> {
        if self.src.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let l_shared = read_u32(&mut self.src)?;
        let l_indiv = u64::from(read_u32(&mut self.src)?);
        if l_shared < 24 {
            return Err(bad_data("BCF record is too short"));
        }
        read_n(&mut self.src, l_shared, &mut self.shared)?;
        if io::copy(&mut (&mut self.src).take(l_indiv), &mut io::sink())? != l_indiv {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let int = |at: usize| {
            let b = &self.shared[at..at + 4];
            i32::from_le_bytes([b[0], b[1], b[2], b[3]])
        };
        let n_allele = int(16) as u32 >> 16;
        let mut rest = &self.shared[24..];
        let _id = typed_string(&mut rest)?;
        let mut alleles = Vec::new();
        for _ in 0..n_allele {
            alleles.push(typed_string(&mut rest)?);
        }
        let chrom = usize::try_from(int(0))
            .ok()
            .and_then(|i| self.contigs.get(i)?.as_deref())
            .ok_or_else(|| bad_data("a contig number is not in the BCF header"))?;
        if int(4) < -1 {
            return Err(bad_data("negative position in BCF record"));
        }
        Ok(Some(Site {
            chrom,
            pos: i64::from(int(4)),
            alleles,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::field;

    #[test]
    fn header_fields_are_split_like_in_htslib() {
        for (line, id, idx) in [
            (r#"ID=c,IDX=1>"#, "c", Some("1")),
            (r#" length=3 , id = c , IDX=1 >"#, "c", Some("1")),
            (r#"URL=<ftp://a,ID=x>,ID=c,IDX=1>"#, "c", Some("1")),
            (r#"path="D:\ref\\",ID=c,IDX=1>"#, "c", Some("1")),
            (r#"d="a\",ID=x",ID=c>,IDX=1"#, "c", None),
            (r#"assembly=5"x,ID=c,IDX=1>"#, "c", Some("1")),
            (r#"d="ID=x>",ID=c,x=a=b,IDX=1>"#, "c", Some("1")),
            (r#"foo,ID="c,d",IDX=1>"#, "\"c,d\"", Some("1")),
            (r#"ID=c,d="open,IDX=1>"#, "c", None),
        ] {
            let get = |key: &str| field(line.as_bytes(), key.as_bytes());
            assert_eq!(get("ID"), Some(id.as_bytes()), "{line}");
            assert_eq!(get("IDX"), idx.map(str::as_bytes), "{line}");
        }
        for line in ["", ">", "ID", "ID>", ",", "x=1", "x=<", "x=\""] {
            assert_eq!(field(line.as_bytes(), b"ID"), None, "{line}");
        }
    }
}

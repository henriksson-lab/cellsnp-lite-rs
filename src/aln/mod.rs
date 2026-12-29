//! Alignment, index and reference access in safe, pure Rust.
//!
//! This is the subset of HTSlib that cellsnp-lite relies on. The algorithms
//! (BGZF block cache, binning index queries, the column-wise pileup engine and
//! faidx) follow HTSlib so that results and cost match the original, but every
//! offset that comes from a file is bounds checked and reported as an error.
#![forbid(unsafe_code)]

pub(crate) mod bcf;
pub(crate) mod bgzf;
pub(crate) mod cram;
mod cram_slice;
pub(crate) mod faidx;
mod fqzcomp;
pub(crate) mod index;
pub(crate) mod plp;
mod rans4x8;
pub(crate) mod reader;
pub(crate) mod record;
mod refseq;
pub(crate) mod sam;

use std::io;

pub(crate) fn bad_data<S: Into<String>>(msg: S) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Whether an error means that the process ran out of file descriptors.
pub(crate) fn is_emfile(e: &io::Error) -> bool {
    // EMFILE is 24 on every Unix that Rust supports; ERROR_TOO_MANY_OPEN_FILES
    // is 4 on Windows.
    e.raw_os_error() == Some(if cfg!(windows) { 4 } else { 24 })
}

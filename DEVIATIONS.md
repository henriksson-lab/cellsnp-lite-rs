# Deviations from the original

For valid input the output files are meant to be byte-identical to those of the
C program. Bugs that are left out on purpose are in `UPSTREAM_BUGS.md`; this file
lists the other differences.

## Command line

* `--allContigs` is new: it uses all references of the first input file, without
  those that have no reads according to the index if there is one BAM input.
* `--maxMEM` is new; it is accepted, but memory use is not limited by it.
* Input without an index and SAM text are accepted. The file is then read from
  the start for every query, which is slow, and a warning is printed. This includes
  bgzipped SAM files with an index, which C uses.
* Messages on stderr are similar, but not the same.

## Input

* Alignment files are read by this crate, not by htslib; noodles decompresses
  most data blocks of CRAM files. Only local files can be read, not URLs
  (including `file://`).
* References for CRAM come from the local file in the `UR` header field, as in C,
  or else from `-f`, which C does not use for this: only if the former file does not
  exist, cannot be opened or lacks the sequence. So if the `UR` file was changed since,
  `-f` does not help; move the file away or change the header with `samtools reheader`.
  Nothing is downloaded and `REF_PATH`/`REF_CACHE` are not used.
  As in C, it is an error if the bases do not have the MD5 sum of a slice. Some slices
  have none. For these there is a warning if the sequence does not have the MD5 sum
  that the header gives for it.
* The `.crai` index of samtools 1.3.1 may be wrong about where reads end, so that `-R`
  misses reads, as in C. Make a new index if this matters.
* Only CRAM 3.0 and 3.1 are supported, not 2.1.
* An embedded reference that is corrupt, or that an old version of samtools made for
  slices with several references, is an error.
* A CRAM slice that decodes to more than about 1 GB is an error.
* If a CRAM file was made with a FASTA sequence that is shorter than its header
  says, reads that go on beyond the end are counted. C stops with an error or
  misses reads. If that FASTA file is no longer there, `-R` may still miss some.
* A CRAM index that shows that the reads are not sorted inside a slice is not used,
  as it is not complete.
* The digits 0 to 3 are not bases. C reads them as A, C, G and T in SNP lists,
  FASTA files and SAM text.
* SAM lines with an empty column, or with an optional field whose value does not fit its
  type (e.g. `XX:i:0x5`), are an error. C accepts some of them.
* If a header has the same reference name twice, this is an error.
* A FASTQ file without a `.fai` is not accepted for `-f`.
* A `.fai` that puts the start of a line in the middle of one is an error; C gives wrong
  bases. The index may be older than the file, and samtools 1.3.1 may write such an index
  for bgzipped files with very long lines.
* An empty `.fai` is an error. C goes on without any reference bases.
* If a FASTA file lacks an index (`.fai`, or `.gzi` for a bgzipped file) and none can be
  written, the index is only kept in memory.
* A BAM index with more reference sequences than the BAM file is an error.
* A `.crai` that lacks the end of the file, or a `.bai` whose offsets are not sorted, is an
  error. C reads what the index lists. Other damage to an index may go unnoticed, as in C.
* Malformed files give an error message and exit code 1. This includes BAM and CRAM files
  that are truncated according to their index, for which C sometimes gives
  partial results, and for `-T` and `--chrom` reads ending more than 1 Mb beyond
  their reference.
* A VCF list may also lack the `#CHROM` line if it has a `##fileformat=VCF` line, and sample
  columns are not counted. A position of more than 18 digits is an error.
* These are accepted, while C stops with an error or skips the line: blank lines at the end
  of a `-T` list or of a `.fai`, tabs at the end of the `#CHROM` line, blanks after a name or
  before a position in a VCF list (C may use position 0), and a FASTA file that ends with an
  empty sequence.
* A `#CHROM` line is enough as header of a SNP list. BCF lists are read without looking at
  INFO, FORMAT and most of the header.
* Numbers that are too large for an option are clamped instead of wrapping around;
  for the FLAG options they are an error.

## Implementation

* No C or C++ code is linked in, so there is no htslib, zlib, bzip2 or liblzma.
* Only the samples that have reads at a site are visited, instead of all of them.
* With an index, a query for a later position of the same chromosome starts at the
  first read of the previous one. This makes `-R` much faster for sorted lists.
* Per-quality likelihood terms are looked up in a table; decompressed blocks are
  cached.
* The SNP list is read before the output files are created. If it cannot be used,
  files of an earlier run in the output directory stay as they are; C empties them.
* Tmp files use fast compression. Compressed output has the same content as that
  of the C program, but not the same compressed bytes.
* If there are too many open files, the run is repeated with fewer threads, as in
  C. Other errors when opening files end the run at once.
* Tmp files are named after the output files, as in C, so two runs must not write to
  the same directory at the same time.

## Library

* Functions keep their C names, but report errors by return values instead of
  asserting or panicking.
* Not translated, as Rust has replacements: `kvec.h`, the memory pools, and the
  job queue and semaphores of `thpool`.
* The settings are shared between jobs by `Arc`, with an atomic `tp_errno`.

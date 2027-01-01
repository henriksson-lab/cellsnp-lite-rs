# Deviations from upstream cellsnp-lite

- Format: 1
- Upstream: cellsnp-lite 1.2.4, commit 8e8ba00c2adfe6fc758385f99c61ab5545387838, with its bundled use of HTSlib 1.11
- Audited: 2026-12-30, unknown rounds
- Not covered: unknown

For valid input the output files are meant to be byte-identical to those of the
C program. Bugs that are left out on purpose are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md); this file
lists the other differences.

## Command line

### CELLSNP-D001: New option `--allContigs`
- Reason: feature
- Output: none
- Upstream: does not exist
- Here: uses all references of the first input file, without those that have no reads according to the index if there is one BAM input

### CELLSNP-D002: New option `--maxMEM`
- Reason: feature
- Output: none
- Upstream: does not exist
- Here: accepted, but memory use is not limited by it

### CELLSNP-D003: Input without an index is accepted
- Reason: feature
- Output: content
- Upstream: needs an index
- Here: the file is read from the start for every query, with a warning

This is slow. It applies to SAM text too, including
bgzipped SAM files with an index, which C uses.

### CELLSNP-D004: Messages on stderr are similar, but not the same
- Reason: api
- Output: none
- Upstream: its own messages
- Here: similar ones

## Input

### CELLSNP-D005: Only local files can be read
- Reason: unsupported
- Output: content
- Upstream: URLs too, through HTSlib
- Here: not URLs (including `file://`)

Alignment files are read by this crate, not by HTSlib; noodles decompresses
most data blocks of CRAM files.

### CELLSNP-D006: References for CRAM can also come from `-f`
- Reason: feature
- Output: content
- Upstream: does not use `-f` for this, and can download them or use `REF_PATH`/`REF_CACHE`
- Here: from the local file in the `UR` header field, as in C, or else from `-f`; nothing is downloaded

`-f` is used only if the `UR` file does not
exist, cannot be opened or lacks the sequence. So if the `UR` file was changed since,
`-f` does not help; move the file away or change the header with `samtools reheader`.

As in C, it is an error if the bases do not have the MD5 sum of a slice. Some slices
have none. For these there is a warning if the sequence does not have the MD5 sum
that the header gives for it.

### CELLSNP-D007: CRAM 2.1 is not supported
- Reason: unsupported
- Output: content
- Upstream: supports it
- Here: only CRAM 3.0 and 3.1

### CELLSNP-D008: Some embedded CRAM references are errors
- Reason: safety
- Output: none
- Upstream: unknown
- Here: an error if corrupt, or made by an old version of samtools for slices with several references

### CELLSNP-D009: Very large CRAM slices are errors
- Reason: safety
- Output: none
- Upstream: unknown
- Here: an error if a slice decodes to more than about 1 GB

### CELLSNP-D010: Reads beyond the end of a short FASTA sequence are counted in CRAM files
- Reason: safety
- Output: content
- Upstream: stops with an error or misses reads
- Here: counted

This is for CRAM files made with a FASTA sequence that is shorter than its header
says. If that FASTA file is no longer there, `-R` may still miss some.

### CELLSNP-D011: An incomplete CRAM index is not used
- Reason: safety
- Output: content
- Upstream: uses it
- Here: not used if it shows that the reads are not sorted inside a slice

### CELLSNP-D012: The digits 0 to 3 are not bases
- Reason: safety
- Output: none
- Upstream: reads them as A, C, G and T in SNP lists, FASTA files and SAM text
- Here: not bases

### CELLSNP-D013: Malformed SAM lines are errors
- Reason: safety
- Output: none
- Upstream: accepts some of them
- Here: an error for lines with an empty column, or with an optional field whose value does not fit its type (e.g. `XX:i:0x5`)

### CELLSNP-D014: The same reference name twice in a header is an error
- Reason: safety
- Output: none
- Upstream: unknown
- Here: an error

### CELLSNP-D015: A FASTQ file without a `.fai` is not accepted for `-f`
- Reason: unsupported
- Output: none
- Upstream: unknown
- Here: an error

### CELLSNP-D016: A `.fai` that does not fit its file is an error
- Reason: safety
- Output: none
- Upstream: gives wrong bases
- Here: an error if it puts the start of a line in the middle of one

The index may be older than the file, and samtools 1.3.1 may write such an index
for bgzipped files with very long lines.

### CELLSNP-D017: An empty `.fai` is an error
- Reason: safety
- Output: none
- Upstream: goes on without any reference bases
- Here: an error

### CELLSNP-D018: A FASTA index that cannot be written is kept in memory
- Reason: feature
- Output: none
- Upstream: unknown
- Here: kept in memory only

This is for a missing `.fai`, or `.gzi` for a bgzipped file.

### CELLSNP-D019: A BAM index with more reference sequences than the BAM file is an error
- Reason: safety
- Output: none
- Upstream: unknown
- Here: an error

### CELLSNP-D020: Incomplete or unsorted indexes are errors
- Reason: safety
- Output: none
- Upstream: reads what the index lists
- Here: an error if a `.crai` lacks the end of the file, or the offsets of a `.bai` are not sorted

Other damage to an index may go unnoticed, as in C.

### CELLSNP-D021: Malformed files give an error message and exit code 1
- Reason: safety
- Output: none
- Upstream: sometimes gives partial results
- Here: an error

This includes BAM and CRAM files
that are truncated according to their index, and for `-T` and `--chrom` reads ending more than 1 Mb beyond
their reference.

### CELLSNP-D022: SNP lists are read more leniently
- Reason: feature
- Output: content
- Upstream: needs more of the header, and stops with an error or skips lines
- Here: accepts more

- A VCF list may also lack the `#CHROM` line if it has a `##fileformat=VCF` line, and sample
  columns are not counted. A `#CHROM` line is enough as header.
- BCF lists are read without looking at INFO, FORMAT and most of the header.
- Tabs at the end of the `#CHROM` line, and blanks after a name or
  before a position, are accepted. C may use position 0 for the latter.
- Blank lines at the end of a `-T` list are accepted.

### CELLSNP-D023: Positions of more than 18 digits in a VCF list are an error
- Reason: safety
- Output: none
- Upstream: unknown
- Here: an error

### CELLSNP-D024: Blank lines at the end of a `.fai` and empty last FASTA sequences are accepted
- Reason: feature
- Output: none
- Upstream: stops with an error or skips the line
- Here: accepted

### CELLSNP-D025: Numbers that are too large for an option are clamped
- Reason: safety
- Output: none
- Upstream: wrap around
- Here: clamped; for the FLAG options they are an error

## Implementation

### CELLSNP-D026: No C or C++ code is linked in
- Reason: portability
- Output: none
- Upstream: uses HTSlib, zlib, bzip2 and liblzma
- Here: none of them

### CELLSNP-D027: Less work per site
- Reason: performance
- Output: none
- Upstream: visits all samples at every site
- Here: visits only the samples that have reads there

With an index, a query for a later position of the same chromosome starts at the
first read of the previous one. This makes `-R` much faster for sorted lists.
Per-quality likelihood terms are looked up in a table; decompressed blocks are
cached.

### CELLSNP-D028: Compressed output has other compressed bytes
- Reason: performance
- Output: formatting
- Upstream: compressed by zlib
- Here: the same content, but not the same compressed bytes

Tmp files use fast compression.

### CELLSNP-D029: Most errors when opening files end the run at once
- Reason: safety
- Output: none
- Upstream: unknown
- Here: the run is repeated with fewer threads if there are too many open files, as in C; other errors end it at once

## Library

### CELLSNP-D030: Errors are return values
- Reason: api
- Output: none
- Upstream: asserts
- Here: functions keep their C names, but report errors by return values instead of asserting or panicking

### CELLSNP-D031: Parts with replacements in Rust are not translated
- Reason: api
- Output: none
- Upstream: `kvec.h`, the memory pools, and the job queue and semaphores of `thpool`
- Here: not translated

### CELLSNP-D032: Settings are shared between jobs by `Arc`
- Reason: safety
- Output: none
- Upstream: by pointer
- Here: by `Arc`, with an atomic `tp_errno`

## Same as upstream

* The `.crai` index of samtools 1.3.1 may be wrong about where reads end, so that `-R`
  misses reads, as in C. Make a new index if this matters.
* Tmp files are named after the output files, as in C, so two runs must not write to
  the same directory at the same time.

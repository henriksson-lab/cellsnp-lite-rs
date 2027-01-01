# Bugs found in upstream cellsnp-lite

- Format: 1
- Upstream: cellsnp-lite 1.2.4, commit 8e8ba00c2adfe6fc758385f99c61ab5545387838, with its bundled use of HTSlib 1.11
- Audited: 2026-12-30, unknown rounds
- Not covered: unknown

Found in cellsnp-lite 1.2.4 (commit 8e8ba00) with its bundled use of HTSlib 1.11. Commit d291b4a (2025-10-30) only changes
documentation since. None of them is reproduced by this translation. Entries with evidence `reproduced` were
seen by running the C program; those with `read` were found by reading the code. Locations are in `src/`, or in HTSlib
1.11 where stated. Differences that are not due to bugs are in [DEVIATIONS.md](DEVIATIONS.md).

### CELLSNP-B001: The index is freed before the iterators that use it in pileup of CRAM files
- Type: memory (CWE-416)
- Effect: memory-read
- Trigger: default
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: csp_pileup.c:698-704
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Pileup of CRAM files (`-T`, `--chrom`) can fail, or give missing, repeated or misplaced sites with exit code 0.

Translation: works; the counts equal those from the same data in BAM.

### CELLSNP-B002: Reads after the join are lost in CRAM files joined with `samtools cat`
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib cram/cram_io.c and cram/cram_decode.c, handling of the end marker
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

This concerns files joined with `samtools cat` 1.11 or older. Reads after the join are lost if a chromosome goes on
there, as HTSlib stops at the end marker in the middle.

Translation: all reads are found.

### CELLSNP-B003: `-R` misses reads in indexed CRAM files that are not sorted
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib cram/cram_index.c:364, cram_index_query
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

For example two sorted files joined with `samtools cat`. There is no message.

Translation: `-R` finds all reads, and a warning is printed if the index shows this clearly. The other modes stop with an
error if a chromosome is not sorted.

### CELLSNP-B004: Unpaired reads with FLAG 0x20 are dropped as orphans in CRAM files
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib cram/cram_decode.c:2112-2114
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Reads with FLAG 0x20 but without 0x1 are taken as paired.

Translation: they count, as in BAM files.

### CELLSNP-B005: CRAM fetching with several threads opens files without giving them their index
- Type: logic
- Effect: unknown
- Trigger: option
- Input: user
- Severity: unknown
- Security: no
- Evidence: reproduced
- Location: csp_fetch.c:274-283
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Translation: every thread shares the loaded index.

### CELLSNP-B006: `fetch_read` reads outside the sequence and qualities of reads stored without a sequence
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: csp_fetch.c:77-80, fetch_read
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

These are reads with `*` as sequence. Results differ between equivalent files.

Translation: such reads count as `N` with quality 0, as in the pileup modes.

### CELLSNP-B007: `fetch_read` stops the program with an assertion for some unusual CIGARs
- Type: logic (CWE-617)
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: csp_fetch.c:59,76, fetch_read
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

For example a mapped read with no reference-consuming operation.

Translation: the read is skipped.

### CELLSNP-B008: `resolve_cigar` reads `cigar[-1]` for reads with a single, non-match operation
- Type: memory (CWE-125)
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: HTSlib sam.c:3925, resolve_cigar2
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Reads of only `D` or `N` can so be counted as bases by `-T` and `--chrom`.

Translation: checked; such reads have no bases.

### CELLSNP-B009: Pileup misses a base after zero-length CIGAR operations
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib sam.c:3952-3970, resolve_cigar2
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

For example `3M0N0M3M`, although `-R` counts it.

Translation: counted in all modes.

### CELLSNP-B010: The last base is reported as REF beyond the end of a sequence in the `-f` file
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: csp.c:159-177,246-253, csp_mplp_get_ref
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

This happens for all later positions if a sequence in the `-f` file is shorter than in the alignment header, and for SNPs
beyond the end of a sequence with `-R` and `--minCOUNT 0`.

Translation: those positions are left out.

### CELLSNP-B011: All threads create the index at the same time with `-f` and no `.fai`
- Type: concurrency (CWE-362)
- Effect: false-success
- Trigger: option
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: csp.c:139-141
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

All sites of a chromosome can be lost, with exit code 0. Every thread calls `fai_load`, which writes the index if there
is none, so one thread can read an index that another has not finished.

Measured on 2027-01-01 with upstream 1.2.3 and 8 threads: without a `.fai`, sites of whole chromosomes were lost in 6 of 20
runs, with exit code 0 and messages on stderr. This never happened with the index present, so making the
index beforehand avoids it.

Translation: threads never see a half-written index.

### CELLSNP-B012: FASTA files with blanks inside sequence lines give wrong reference bases
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib faidx.c, fai_build_core
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Translation: an error.

### CELLSNP-B013: `bam_mplp` compares the reference numbers of different files
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: HTSlib sam.c:4616, bam_mplp64_auto; csp_pileup.c:388,397
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

With several inputs this gives wrong sites if headers list references in different orders.

Translation: files are aligned by reference name.

### CELLSNP-B014: Reads are counted twice if REF and ALT are the same base in the SNP list
- Type: logic
- Effect: wrong-result
- Trigger: malformed-file
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: csp.c:261-271
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

OTH then wraps to a negative number.

Translation: reads are counted once.

### CELLSNP-B015: A SNP with POS 0 gives a false site at position 1 with `-T`
- Type: validation
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cellsnp.c:637-645
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Translation: it has no reads, as with `-R`.

### CELLSNP-B016: Mapped reads stored at POS 0 give a site at POS 0 or wrong counts
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: csp_pileup.c, mp_func and csp_pileup_core
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

This is an invalid position. It happens with `-T` and `--chrom`.

Translation: only their bases from position 1 on are counted; if out of order, an error.

### CELLSNP-B017: `-R` with `-p 0` or a negative number crashes
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: cellsnp.c:453; csp_fetch.c:437-439
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

It is a segmentation fault.

Translation: runs with one thread.

### CELLSNP-B018: An indexed bgzipped SAM file with several threads crashes
- Type: memory (CWE-476)
- Effect: crash
- Trigger: option
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: csp_fetch.c:277; csp_pileup.c:313; HTSlib sam.c:959
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

It is a segmentation fault. The other threads never read the header of their own file handle, which HTSlib needs to parse SAM
lines.

Translation: works.

### CELLSNP-B019: A SNP list that is also an output file is emptied before it is read
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cellsnp.c:538-628
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

For example `out/cellSNP.base.vcf` of an earlier run with `-O out`. The list is lost.

Translation: the list is read before the output files are created. The new output then replaces it, also if the run fails later. If the list cannot be used,
files of an earlier run in the output directory stay as they are; C empties them.

### CELLSNP-B020: `-T None` crashes
- Type: validation
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cellsnp.c:239-246,438-440
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

It is a segmentation fault.

Translation: same as not giving the option.

### CELLSNP-B021: Negative `--minCOUNT` and `--minLEN` are compared as huge unsigned numbers
- Type: integer (CWE-195)
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: csp.c:239; csp_fetch.c:97
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Everything is removed. For `--minLEN` this concerns `-R`.

Translation: treated as 0.

### CELLSNP-B022: `csp_mplp_str_mtx*` use a sample index that is off by one
- Type: logic (CWE-193)
- Effect: memory-read
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: mplp.c:356-379
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

The index goes from 1 to the number of samples, so the last one is outside the array. The program does not call these
functions.

Translation: correct index.

### CELLSNP-B023: Errors when writing or merging results are ignored
- Type: error-handling (CWE-252)
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: jfile.c:139-154; csp.c:355-381,407-435
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

A full disk gives truncated output and exit code 0.

Translation: reported, with exit code 1, also if the file system reports them only on closing.

### CELLSNP-B024: An unlimited `RLIMIT_NOFILE` becomes -1
- Type: integer
- Effect: none
- Trigger: environment
- Input: local
- Severity: low
- Security: no
- Evidence: read
- Location: cellsnp.c:283,289
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

Translation: clamped to the largest `int`.

### CELLSNP-B025: `rewrite_mtx` with 0 records drops only the first record
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: csp.c:406-437, rewrite_mtx
- Upstream: found in 8e8ba00c2adf; latest checked: 8e8ba00c2adf (2026-12-30); reported: unknown
- Port: fixed

The other records of the file are kept. The program never calls it that way.

Translation: all records are dropped.

# Upstream bugs that this translation does not reproduce

Found in cellsnp-lite 1.2.4 (commit 8e8ba00) with its bundled use of htslib 1.11.
"Observed" bugs were seen by running the C program; "from source" ones were
found by reading the code.

| Bug in the C program | Evidence | What the translation does |
|---|---|---|
| Pileup of CRAM files (`-T`, `--chrom`) can fail, or give missing, repeated or misplaced sites with exit code 0, because the index is freed before the iterators that use it. | observed | Works; the counts equal those from the same data in BAM. |
| In CRAM files joined with `samtools cat` 1.11 or older, reads after the join are lost if a chromosome goes on there, as HTSlib stops at the end marker in the middle. | observed | All reads are found. |
| In indexed CRAM files that are not sorted, such as two sorted files joined with `samtools cat`, `-R` misses reads without a message. | observed | `-R` finds all reads, and a warning is printed if the index shows this clearly. The other modes stop with an error if a chromosome is not sorted. |
| In CRAM files, reads with FLAG 0x20 but without 0x1 are taken as paired and dropped as orphans. | observed | They count, as in BAM files. |
| CRAM fetching with several threads opens files without giving them their index. | observed | Every thread shares the loaded index. |
| `fetch_read` reads outside the sequence and qualities of reads stored without a sequence (`*`). Results differ between equivalent files. | observed | Such reads count as `N` with quality 0, as in the pileup modes. |
| `fetch_read` stops the program with an assertion for some unusual CIGARs, e.g. a mapped read with no reference-consuming operation. | observed | The read is skipped. |
| `resolve_cigar` reads `cigar[-1]` for reads with a single, non-match operation. Reads of only `D` or `N` can so be counted as bases by `-T` and `--chrom`. | observed | Checked; such reads have no bases. |
| Pileup misses a base after zero-length CIGAR operations (`3M0N0M3M`), although `-R` counts it. | observed | Counted in all modes. |
| If a sequence in the `-f` file is shorter than in the alignment header, the last base is reported as REF for all later positions. The same happens for SNPs beyond the end of a sequence with `-R` and `--minCOUNT 0`. | observed | Those positions are left out. |
| With `-f`, several threads and no `.fai`, all threads create the index at the same time. All sites of a chromosome can be lost, with exit code 0. | observed | Threads never see a half-written index. |
| FASTA files with blanks inside sequence lines give wrong reference bases. | observed | An error. |
| With several inputs, `bam_mplp` compares the reference *numbers* of the files, giving wrong sites if headers list references in different orders. | observed | Files are aligned by reference name. |
| If REF and ALT are the same base in the SNP list, reads are counted twice and OTH wraps to a negative number. | observed | Reads are counted once. |
| A SNP with POS 0 gives a false site at position 1 with `-T`. | observed | It has no reads, as with `-R`. |
| Mapped reads that are stored at POS 0 (invalid) give a site at POS 0 or wrong counts with `-T` and `--chrom`. | observed | Only their bases from position 1 on are counted; if out of order, an error. |
| `-R` with `-p 0` or a negative number crashes with a segmentation fault. | observed | Runs with one thread. |
| An indexed bgzipped SAM file with several threads crashes with a segmentation fault. | observed | Works. |
| A SNP list that is also an output file, such as `out/cellSNP.base.vcf` of an earlier run with `-O out`, is emptied before it is read. | observed | The list is read first. The new output then replaces it, also if the run fails later. |
| `-T None` crashes with a segmentation fault. | observed | Same as not giving the option. |
| Negative `--minCOUNT` and, for `-R`, negative `--minLEN` are compared as huge unsigned numbers, so that everything is removed. | observed | Treated as 0. |
| `csp_mplp_str_mtx*` use a sample index that is off by one. | from source | Correct index. |
| Errors when writing or merging results are ignored: a full disk gives truncated output and exit code 0. | observed | Reported, with exit code 1, also if the file system reports them only on closing. |
| An unlimited `RLIMIT_NOFILE` becomes -1. | from source | Clamped to the largest `int`. |
| `rewrite_mtx` with 0 records drops only the first record of a file and keeps the others. The program never calls it that way. | from source | All records are dropped. |

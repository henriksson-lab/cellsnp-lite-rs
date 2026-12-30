# cellsnp-lite-rs

Faithful Rust translation of `cellsnp-lite` v1.2.4 (git commit 8e8ba00c2adfe6fc758385f99c61ab5545387838)

* 2026-12-30: version 0.1.0. BAM, SAM, CRAM, BCF and FASTA files are now read by pure Rust code, without C libraries. Malformed input gives an error instead of a panic, and known bugs of the original are not reproduced. Extensively compared with the original; see DEVIATIONS.md for the remaining differences
* 2026-05-09: limited validation, more testing needed. Possibly 3-4x faster than the original code but take with a grain of salt. Beware of early translation errors

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Limitations

* See [DEVIATIONS.md](DEVIATIONS.md) for differences from the original, and [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md) for bugs of the original that are not reproduced

## Performance notes

**TODO:** the numbers below are from before version 0.1.0. Replace them with a benchmark on realistic data (e.g. a 10x BAM file with barcodes and a SNP list) that compares this version with the original under the same conditions and gives the ratios of CPU time and RSS.

These numbers are development checks, not a formal benchmark suite. They were run on one host with one thread using `CB`/`UB` tags, `--minCOUNT 20`, `--minMAF 0.00`, `--minLEN 1`, and `--minMAPQ 0`.

Original benchmark baseline: vendored upstream cellsnp-lite v1.2.4 at commit `d291b4a9d1101edec88dc8deea236cca7927cd48`, which differs from 8e8ba00 only in `docs/TODO.md`.

* 2026-07-14 rerun on the staged chr22 5M BAM targeted to 872 candidate variants: this Rust version had a median wall time of 1.03 s and 18,276 KB max RSS across 3 repeats. The original C `cellsnp-lite` had a median wall time of 1.55 s and 16,640 KB max RSS. Outputs were byte-identical for the base VCF, sample list, and sparse matrices. This is about 1.50x faster with about 1.10x RSS.
* Earlier README-only 306k-read and 20M-read subsets were not locally preserved as rerunnable datasets; the presentation benchmark tracker records them as provenance-only rather than current aggregate results.


## Citation

> Xianjie Huang, Yuanhua Huang, Cellsnp-lite: an efficient tool for genotyping single cells, Bioinformatics, Volume 37, Issue 23, December 2021, Pages 4569-4571, https://doi.org/10.1093/bioinformatics/btab358

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029

## License

* Apache 2.0 unless otherwise noted for core code
* Translation of `thpool.{h,c}` from https://github.com/Pithikos/C-Thread-Pool, under MIT license
* The code in `src/aln` follows the algorithms of https://github.com/samtools/htslib, under the MIT/Expat license, and for CRAM the modified 3-clause BSD license
* `src/aln/fqzcomp.rs` follows https://github.com/samtools/htscodecs, under the 3-clause BSD license
* The texts of these licenses are in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md)

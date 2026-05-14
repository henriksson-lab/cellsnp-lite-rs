# cellsnp-lite-rs

Faithful Rust translation of `cellsnp-lite` (git commit d291b4a9d1101edec88dc8deea236cca7927cd48)

* 2026-05-09: limited validation, more testing needed. Possibly 3-4x faster than the original code but take with a grain of salt. Beware of early translation errors

**Waiting for better htslib translation; not ready for use yet**

## This is an LLM-mediated faithful (hopefully) translation, not the original code! 

Most users should probably first see if the existing original code works for them, unless they have reason otherwise. The original source
may have newer features and it has had more love in terms of fixing bugs. In fact, we aim to replicate bugs if they are present, for the
sake of reproducibility! (but then we might have added a few more in the process)

There are however cases when you might prefer this Rust version. We generally agree with [this manifesto](https://rewrites.bio/) but more specifically:
* We have had many issues with ensuring that our software works using existing containers (Docker, PodMan, Singularity). One size does not fit all and it eats our resources trying to keep up with every way of delivering software
* Common package managers do not work well. It was great when we had a few Linux distributions with stable procedures, but now there are just too many ecosystems (Homebrew, Conda). Conda has an NP-complete resolver which does not scale. Homebrew is only so-stable. And our dependencies in Python still break. These can no longer be considered professional serious options. Meanwhile, Cargo enables multiple versions of packages to be available, even within the same program(!)
* The future is the web. We deploy software in the web browser, and until now that has meant Javascript. This is a language where even the == operator is broken. Typescript is one step up, but a game changer is the ability to compile Rust code into webassembly, enabling performance and sharing of code with the backend. Translating code to Rust enables new ways of deployment and running code in the browser has especial benefits for science - researchers do not have deep pockets to run servers, so pushing compute to the user enables deployment that otherwise would be impossible
* Old CLI-based utilities are bad for the environment(!). A large amount of compute resources are spent creating and communicating via small files, which we can bypass by using code as libraries. Even better, we can avoid frequent reloading of databases by hoisting this stage, with up to 100x speedups in some cases. Less compute means faster compute and less electricity wasted
* LLM-mediated translations may actually be safer to use than the original code. This article shows that [running the same code on different operating systems can give somewhat different answers](https://doi.org/10.1038/nbt.3820). This is a gap that Rust+Cargo can reduce. Typesafe interfaces also reduce coding mistakes and error handling, as opposed to typical command-line scripting

But:

* **This approach should still be considered experimental**. The LLM technology is immature and has sharp corners. But there are opportunities to reap, and the genie is not going back into the bottle. This translation is as much aimed to learn how to improve the technology and get feedback on the results.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug reports to the original developers**. Use our Github issues page instead.
* **Do not trust the benchmarks on this page**. They are used to help evaluate the translation. If you want improved performance, you generally have to use this code as a library, and use the additional tricks it offers. We generally accept performance losses in order to reduce our dependency issues
* **Check the original Github pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information
* **If you are the author of the original code and wish to move to Rust, you can obtain ownership of this repository and crate**. Until then, our commitment is to offer an as-faithful-as-possible translation of a snapshot of your code. If we find serious bugs, we will report them to you. Otherwise we will just replicate them, to ensure comparability across studies that claim to use package XYZ v.666. Think of this like a fancy Ubuntu .deb-package of your software - that is how we treat it

This blurb might be out of date. Go to [this page](https://github.com/henriksson-lab/rustification) for the latest information and further information about how we approach translation


## Limitations

* This code includes a partial translation of htslib as it was not possible to achieve the same performance with Noodles higher level API. This means that this code is locked to the htslib as of writing, limiting future compatibility. Fixing this will be a priority of future translations


## Performance notes

These numbers are development checks, not a formal benchmark suite. They were run on one host with one thread, using whole-contig BAM pileup with `CB`/`UB` tags, top 100 barcodes, `--minCOUNT 20`, `--minMAF 0.00`, `--minLEN 1`, `--minMAPQ 0`, no include/exclude flag filters, and effectively unlimited depth.

* On a 306k-read real-data subset, this Rust version completed in 17.62 s with 160,960 KB max RSS. The original C `cellsnp-lite` completed in 47.20 s with 158,720 KB max RSS. Outputs matched exactly. This is about 2.7x faster.
* On a 20M-read real-data BAM subset over `chr1,chr10,chr11`, this Rust version completed in 27:58.87 with 281,884 KB max RSS. The original C run was stopped after about 21 minutes; at that point it had produced about 16.5% of the final Rust base VCF size. A simple progress extrapolation suggests roughly 2 hours for C on that run, or about 4x faster for Rust. Treat this as an estimate because the C run was not allowed to finish.


## Citation

Xianjie Huang, Yuanhua Huang, Cellsnp-lite: an efficient tool for genotyping single cells, Bioinformatics, Volume 37, Issue 23, December 2021, Pages 4569-4571, https://doi.org/10.1093/bioinformatics/btab358

Please cite the original cellsnp-lite paper when using this translation for scientific work.

## License

* Apache 2.0 unless otherwise noted for core code
* Translation of `kvec.h` from klib, under MIT icense
* Translation of `thpool.{h,c}` from https://github.com/Pithikos/C-Thread-Pool, under MIT license
* Includes a partial translation of https://github.com/samtools/htslib, under The MIT/Expat License/BSD license

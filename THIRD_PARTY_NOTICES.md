# Third-party notices

The Yypearl contributors license the following under the MIT license in LICENSE: the original profiler, numerical kernels, reference preparation and submission assembly code. Software and databases distributed by other authors retain their own terms.

## Binaries included in tools

Sylph 1.0.0 for Linux x86-64 was released by Jim Shaw. Its SHA-256 is recorded in tools/binaries.sha256. Its pinned Rust dependency versions are recorded in the upstream Cargo.lock. [Sylph source and license](https://github.com/bluenote-1577/sylph/tree/v1.0.0) · [Dependency lock](https://github.com/bluenote-1577/sylph/blob/v1.0.0/Cargo.lock)

MIT License

Copyright (c) 2023 Jim Shaw

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.


Minimap2 2.31-r1302 uses the Bioconda linux-64 build h118bc1c_0. The executable is bin/minimap2 in the package. The upstream GitHub release and this build have distinct executable hashes. [Binary package](https://conda.anaconda.org/bioconda/linux-64/minimap2-2.31-h118bc1c_0.conda) · [Upstream source and notices](https://github.com/lh3/minimap2/tree/v2.31)

The MIT License

Copyright (c) 2018-     Dana-Farber Cancer Institute
              2017-2018 Broad Institute, Inc.

Permission is hereby granted, free of charge, to any person obtaining
a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be
included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.


## Container dependencies and reference data

The build installs the versions and artifacts listed in linux-64.explicit, including Kraken 2, Bracken, CPython, compression utilities and their dependencies. Package metadata and license files accompany the installed distributions. The base is Debian 12 with micromamba. The downloader is Debian's aria2. OPAL 1.0.14 is distributed under Apache-2.0. The container installs the verified upstream wheel for the standard-library profile reader and retains its license. [Kraken 2](https://github.com/DerrickWood/kraken2) · [Bracken](https://github.com/jenniferlu717/Bracken) · [OPAL](https://pypi.org/project/cami-opal/1.0.14/) · [micromamba](https://github.com/mamba-org/micromamba-docker) · [aria2](https://github.com/aria2/aria2)

GTDB, NCBI, the published Sylph databases and CAMI are the sources of the reference data identified in README.md. Primary data and metadata follow their publishers' terms. The companion archive contains only public reference material and sample-independent lookup tables. [GTDB data](https://gtdb.ecogenomic.org/downloads) · [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) · [CAMI references](https://cami-challenge.org/reference-databases/) · [Sylph databases](https://sylph-docs.github.io/)

### Genome Taxonomy Database R226

The Genome Taxonomy Database (GTDB) team provides the R226 taxonomy and metadata under Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0). The Yypearl contributors adapted these data into `gtdb_r226_lineages.tsv.gz`, `gtdb_r226_to_ncbi_20260701.tsv` and `r226_cluster_july_species.tsv` by extracting representative lineages and linking accessions and clusters to the July NCBI taxonomy. These three companion-archive tables and the repository’s `ssr1_choices.tsv`, which links R226 representatives to reference choices, are distributed under CC BY-SA 4.0. When sharing them or adaptations, credit GTDB and the adapters, link to the license, indicate changes, and distribute adaptations under the same license or a compatible license. [GTDB R226](https://data.gtdb.ecogenomic.org/releases/release226/226.0/) · [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)


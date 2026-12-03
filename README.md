# Yypearl: single-sample taxonomic profiler for CAMI III

Yypearl release 2026-12-03 targets the Longitudinal Human Gut profiling challenge. Each run takes the reads from one sample and one sequencing platform. All four submission profiles use `--biome generic`. Reference sequences, taxonomy, lengths and mappings are shared across samples. Taxon detection and abundance estimation use the current sample’s reads. No habitat-conditioned taxon is added to a submitted profile.

| Track | Selected method | Per-sample output |
|---|---|---|
| short.gtdb | Paired Sylph k31/c200, GTDB R226 native bacterial and archaeal lineages | `result.profile` |
| short.ncbi | Standard-16 (20260626) Kraken 2 and Bracken, R226 and fungal coverage fusion, pruning, L1.strong, SSR-6a.v2, generic | `result.profile` |
| long.gtdb | ONT c200 baseline, c200 nominations, H1 minimap2 competitive alignment, G=5%, n=4, β=0.70 | `result.profile` |
| long.ncbi | ONT Arm A, c50 joint non-host competition and separate positive c200 human coverage, generic | `generic.profile` |

## Build and stage references

Build from this directory on Linux x86-64 with Docker BuildKit. The base image digest, Conda package builds, Sylph 1.0.0, minimap2 2.31-r1302 and the OPAL 1.0.14 reader are pinned. The build checks both native tool versions and runs the standalone tests. The files under `kernels/` are the readable members of `kernels.zip`, which is imported at runtime. `kernels/origins.json` identifies each public source file and its SHA-256. The standalone suite checks equality of the expanded and archived bytes.

The companion `release_public_references.zip` has SHA-256 `48b49baa8add39da9b337a0073cbfc5ecfc78f57eb1ec3306bfc4c77c1731ead`. Place it beside this code directory. Its nine public members supply eight frozen derived tables and the GRCh38.p14 supplement. The installer places the eight locked tables at their public paths, installs the bundled optional SSR-1 choices, and builds the host and viral indexes from versioned genomes. Existing matching assets are reusable. Use `--only` for a subset or `--mirror https://…` for a mirror containing the exact locked bytes. A populated reference folder can be checked offline with `--verify-only`. The public reference transfer is independent of any challenge sample.

```bash
set -eu
curl -fL https://github.com/lijunyanye/Yypearl/releases/download/2026-12-03/release_public_references.zip -o ../release_public_references.zip
echo "48b49baa8add39da9b337a0073cbfc5ecfc78f57eb1ec3306bfc4c77c1731ead  ../release_public_references.zip" | sha256sum -c -
docker build --platform linux/amd64 -t yypearl:2026-12-03 .
mkdir -p refs/cache reads scratch results submissions
user="$(id -u):$(id -g)"
docker run --rm --user "$user" --cap-drop ALL --security-opt no-new-privileges \
  -v "$PWD/refs:/refs" -v "$(cd .. && pwd)/release_public_references.zip:/bundle.zip:ro" \
  --entrypoint /opt/runtime/bin/python yypearl:2026-12-03 \
  /opt/cami/prepare_references.py --refs /refs --bundle /bundle.zip
```

The default installation verifies all 25 reference assets and the R226 representative archive. The R226 archive alone is 136,692,339,030 bytes. It is read sequentially when nominated genomes are first needed. The installer records its local identity on the reference volume. After moving the archive, rerun preparation with `--only gtdb_genomes_reps_r226.tar.gz`. Preparation also resolves each mapped fungal accession present in the July snapshot and caches its FASTA and publisher MD5 or the publisher’s 404 receipt. The July viral build needs 14,990 public genome files. Downloads use each versioned assembly’s published MD5 manifest. The installer fails explicitly on missing input or mismatched output. To reuse downloaded July genomes, place the versioned FASTAs and publisher manifests in the reference cache, or mount them under `/refs/public` as described below.

### Reference inventory

| Asset | Acquisition or derivation | SHA-256 |
|---|---|---|
| `cami_20260701_assembly_summary.txt` | CAMI reference catalog, assembly_summary.txt, 2026-07-01; supplies accession versions, division and FASTA locations. | `47fc377f2764e430595be5ff4c9569d3754b75c627162613b3662213648ad267` |
| `fungi-refseq-2025-10-11-c200-dbv1.syldb` | Publisher Sylph fungal library, 2025-10-11, c200, GCS generation 1760236339711501. | `b3d7b57da17e3f78b325cbce8266693821e6bb244039220ffb760fda46c17802` |
| `gtdb-r226-c1000-dbv1.syldb` | Publisher Sylph R226 sparse library, c1000, GCS generation 1746080831642343. | `8ff86af3b3bd8559b4b00b8da3a4081a9224d7d81b90e063aaa764c17ecc57a2` |
| `gtdb-r226-c200-dbv1.syldb` | Publisher Sylph R226 dense library, c200, GCS generation 1746089526998149. | `759071a5935c043cc16faf5e6809a2ba281fc3e7d50c12c1f415a7d06b268a65` |
| `gtdb_r226_lineages.tsv.gz` | Companion, representative accession → native lineage from the bacterial and archaeal R226 release tables. | `dbd03b3b78bb6c63d4e1770c6e1fe281c3c3cdf42572ceadaa11306c05a94adb` |
| `gtdb_r226_to_ncbi_20260701.tsv` | Companion, actual Sylph R226 members joined to GTDB metadata and the July NCBI tree; accession, rank and ancestor mappings. | `184cee28a142a5f4256c29236de71732003c7ee88c96eb11e65a13a0375c14c8` |
| `human_c200.syldb` | Build with pinned Sylph, k31/c200, one genome. GRCh38.p14 RefSeq FASTA plus four GenBank-only contigs (companion FASTA), 93,366,003 B. | `df29aa3f78d9243eb7a11028cdf3bc8b88f505d8f61683f36e3a85c384e79db9` |
| `july/delnodes.dmp` | CAMI NCBI taxonomy archive taxdmp_2026-07-01.zip, member delnodes.dmp. | `913e7287f188e0c9e03a4420d197ecec1bd6e1142964f4b27539df378f33be59` |
| `july/merged.dmp` | CAMI NCBI taxonomy archive taxdmp_2026-07-01.zip, member merged.dmp. | `6d329bc69b2bcc4e09d8f64926c06990668187a208eb93470b9b37b1f1f930b7` |
| `july/names.dmp` | CAMI NCBI taxonomy archive taxdmp_2026-07-01.zip, member names.dmp. | `f1f823a8326d30fea983542746a186529041d4da383df63c2a658863884a5e61` |
| `july/nodes.dmp` | CAMI NCBI taxonomy archive taxdmp_2026-07-01.zip, member nodes.dmp. | `2b16163f3b042b7e2ab8da71ca140bd261f1a0f43a32413f7e85fec7ad8a4f60` |
| `r226_cluster_july_species.tsv` | Companion, R226 cluster members joined to the July RefSeq versioned accessions or their listed identical GenBank versions. | `73ca86ed7c06042a8abe90dd19c2ba0fd73c287ffa70a00e0f896bcb9b3cc7c0` |
| `s16/database150mers.kmer_distrib` | Publisher Standard-16 directory, 2026-06-26, database150mers.kmer_distrib. | `430bcc37cce0a20ce157495b31b752133ce2469d386afbf97750245116fcbd20` |
| `s16/hash.k2d` | Publisher Standard-16 directory, 2026-06-26, hash.k2d. | `ada718dcb95b6909e815112f73cd86425e58ffb6977431209ed96d5a817f5e70` |
| `s16/names.dmp` | Publisher Standard-16 directory, 2026-06-26, names.dmp. | `90a1667d49a7e177eb7e6a794e8a843975f809f7acd89eb3d1a8d9c0667506e9` |
| `s16/nodes.dmp` | Publisher Standard-16 directory, 2026-06-26, nodes.dmp. | `e90ca7368966e8c9a073eea5c158392650289bdd4eca3a1ef4b19ed5bfc9e909` |
| `s16/opts.k2d` | Publisher Standard-16 directory, 2026-06-26, opts.k2d. | `c72a586bf22fad4de994ed59da8f68f1d1a7712db9126d470ea413cc1fd4ac7e` |
| `s16/taxo.k2d` | Publisher Standard-16 directory, 2026-06-26, taxo.k2d. | `65f9dd8c9a859dc613db5444160e989d275b386475486a013c6ca7f4dd09bc2e` |
| `short_ncbi_july/candidate_lengths.tsv` | Companion, CAMI 2026-07-01 assembly summary and taxonomy. Median ungapped length of complete or chromosome-level bacterial assemblies per species. | `42e6f05964c230fc098a472244330a80c73c5ba0141afd975a7a0e0277e4cfe2` |
| `short_ncbi_july/fungal_triggers.tsv` | Companion, CAMI 2026-07-01 assembly summary and taxonomy. Versioned Sylph fungal members from 2025-10-11 mapped to nuclear assemblies and July species. | `e2da90e0753effc521a351ecf436888c22d8facaf06c4a38e1a9bfbd1eecf80e` |
| `short_ncbi_july/species_genome_size.txt.gz` | Companion, CAMI 2026-07-01 assembly summary and taxonomy. Median ungapped species lengths, with human length from GRCh38.p14 assembly statistics. | `af374efe57972808b01dac963cff80734fe18e84909c2e17d4708d1aa596c321` |
| `short_ncbi_july/viral_assembly_summary.txt` | Companion, CAMI 2026-07-01 assembly summary and taxonomy. Versioned viral assembly lengths from the July catalog. | `2a2019a462cd3a45d8157781d2e1e84986919884c8a2d2a5a92e6c6d428c81a8` |
| `ssr1_choices.tsv` | Bundled locked table for the optional SSR-1 route. Within each representative/species pair choose by reference category, assembly level and accession. | `7c123322ef83df9fc8a711f33bf909e9fd2a270a1416c33550cbd40cc1c5ef51` |
| `trigger_lookup/fungal_triggers.tsv` | Long NCBI Arm A and optional sylph-july-pure only. Companion, 2025-10-11 Sylph fungal members and nuclear RefSeq metadata from November 22, 2026 projected to July species. | `8f09e7dfc9366c728da39022cac6d87fa8e1ec179f9007c6c4acc99a89f6f6d3` |
| `viral.syldb` | Build with pinned Sylph, k31/c50, one thread, bytewise-sorted accession filenames. All 14,990 viral assemblies in the July list, 89,514,484 B. | `ab592b4744b58db5961db0eb8463ead82f104241ec9e12ce2e38873d301305c5` |
| `gtdb_genomes_reps_r226.tar.gz` | GTDB R226 representative genomes, dated release 2025-04-16. Publisher MD5 `b4e6e844bb1f44bcaa13fd88ef1d67d0`. | `3911e9161ee69df38c73e11ec9cd84d05818aea1bc1a2ce424a65e3d77433f32` |

The table gives SHA-256 for individual files, including their compressed bytes where applicable. Long reads also require the R226 representative archive.

Use a fresh `refs` directory when upgrading S16. The publisher’s June build uses S3 objects dated July 13, 2026. As an alternative to fetching individual files, extract the six required members of `k2_standard_16_GB_20260626.tar.gz` (MD5 `f130daa49fd0befa688330b288a623de`, SHA-256 `95df8786b08cd08ee0f3dd8b17b06fe3a75fc9eb28719820b1830ff890cfb2c2`) into `refs/s16/` and run `--verify-only` for those six entries. The four July taxonomy rows are members of CAMI’s dated taxonomy zip. The July assembly summary is obtained through the current link on CAMI’s reference page. The three ready-made Sylph objects are pinned to their publisher’s object generations in `prepare_references.py`. Target taxonomy, cutoff interpretation and public asset sources are documented by the publishers. [CAMI reference catalog](https://cami-challenge.org/reference-databases/) · [S16 release](https://genome-idx.s3.amazonaws.com/kraken/standard_16_GB_20260626/standard_16_GB.md5) · [R226 archive](https://data.gtdb.aau.ecogenomic.org/releases/release226/226.0/genomic_files_reps/gtdb_genomes_reps_r226.tar.gz) · [Sylph reference databases](https://sylph-docs.github.io/)

The container path `/opt/cami` and the `.k09.json` suffix for the local R226 archive receipt follow the frozen build conventions.

## Run one sample

Allow a Linux x86-64 host with fast local storage. For long reads the production configuration used 32 threads and one visit at a time. Budget 64–128 GiB of RAM depending on the nominated genomes and the memory limit of the container. The largest recorded child maximum RSS was 34,345,216 KiB. This measures one process. The largest observed scratch filesystem use was 68,517,679,104 bytes. Reserve at least 80 GB plus the largest decompressed input member when staging an entire sample; allow additional space for reference archives, the persistent candidate cache and outputs. H1 checks usable host and cgroup-v2 memory against eight times the candidate reference bases plus 2 GB and requires a single minimap2 index part. Scratch expansion is checked against six times the compressed input and nominated references, with an additional 2 GB free-space margin.

For these examples, name each FASTQ `reads/SAMPLE_ID.fq.gz`. With separate mates use `--r1 /reads/R1.fq.gz --r2 /reads/R2.fq.gz`. Use a new output directory for each sample and track. A writable cache is mounted underneath the read-only reference volume. Long NCBI may fetch missing July fungal FASTAs with `--fetch-july`. For offline operation, run the default preparation first, then use Docker’s `--network none`. When supplying a prebuilt viral index, also provision its July FASTAs and MD5 files. In `/refs/public`, use `ACCESSION_genomic.fna.gz` and `ACCESSION.md5`. The MD5 text keeps the publisher’s original assembly filename. The numbered sample in these commands can be replaced with any official ID from 0 through 35.

Set `CAMI_VERIFY_CACHE` to a private writable directory to reuse SHA-256 checks for immutable mounted references across runs. The directory must belong to the running user, have no group or other permissions, and be mounted persistently for cross-container reuse. Without a usable cache, the profiler hashes each required reference.

```bash
set -eu
sid_s=cami3_human_gut_short_read_sample_0
sid_l=cami3_human_gut_long_read_sample_0
run() {
  docker run --rm --network none --read-only --user "$(id -u):$(id -g)" --cap-drop ALL \
    --security-opt no-new-privileges --tmpfs /tmp \
    -v "$PWD/reads:/reads:ro" -v "$PWD/refs:/refs:ro" -v "$PWD/refs/cache:/refs/cache:rw" \
    -v "$PWD/scratch:/scratch" -v "$PWD/results:/results" yypearl:2026-12-03 \
    --refs /refs --scratch /scratch --biome generic "$@"
}
for track in short.gtdb short.ncbi; do
  run --track "$track" --sample-id "$sid_s" --interleaved "/reads/$sid_s.fq.gz" \
    --threads 8 --output "/results/$sid_s/$track"
done
run --track long.gtdb --sample-id "$sid_l" --ont "/reads/$sid_l.fq.gz" \
  --threads 32 --h1 --decision /opt/cami/decision.json \
  --decision-sha256 cb80b202efb1ca3705f6d8c595d17ed9795ba9fdf07275ecc5513c8af8801c37 \
  --output "/results/$sid_l/long.gtdb"
run --track long.ncbi --sample-id "$sid_l" --ont "/reads/$sid_l.fq.gz" \
  --threads 32 --both --output "/results/$sid_l/long.ncbi"
```

Each public CLI call processes one sample. The production long-read run processed one sample per invocation with `--threads 32`. Downstream scans use `--threads`. On paired reads, sketch construction always uses `-t 1`. Sylph 1.0.0 can use parallel deduplication on larger paired files. In a full public Toy visit 7 comparison, the serial sketch reproduced the archived short GTDB profile exactly (40,553 bytes); the earlier native 8-thread build changed 26 abundance rows, by up to 0.00020 percentage points. Repeating a parallel run or observing a match on a short input does not establish equivalence on other inputs. [Sylph sketch implementation](https://github.com/bluenote-1577/sylph/blob/v1.0.0/src/parallel_sketch.rs)

## Classification, priors and scope

Short NCBI uses paired fragments and the S16 150 bp Bracken species model at a threshold of ten paired-end fragments. The production input had 150 bp mates. Mates below 35 bp are rejected for this route. Other lengths from 35 bp are accepted with a warning and retain the 150 bp distribution; their abundance calibration has not been evaluated here. Abundance conversion uses the frozen lengths and the original `reestimate` rule. The short_ncbi_july length and trigger tables derive from the July 1 CAMI catalog and taxonomy, the October 2025 Sylph fungal membership and GRCh38.p14 assembly statistics.

The S16 classifier uses its **2026-06-26** source tree. Projection onto the **2026-07-01** NCBI target retains same-ID, same-rank species and rolls other assignments up to a shared ranked ancestor under the conservative history policy.

The short NCBI route combines the S16 estimate with R226 c1000 and fungal evidence. It prunes unsupported low-abundance prokaryotic branches; L1.strong also uses c200 anchors and distinct minimisers. It protects the lineage of human TaxID 9606 and its descendants from that pruning. SSR-6a.v2 requires c200 support for reported positive prokaryotic species. The two GTDB tracks report bacteria and archaea. H1 uses minimap2 `-x map-ont -c --secondary=yes -p 0.8 -N 50 -K 32M`, including a single reference-index part sized for the nominated genomes.

Long NCBI Arm A nominates prokaryotic, fungal and viral genomes and competes them together at k31/c50. Genome-identical nominees share an ancestral taxonomic label. A separate c200 query against the human reference GCF_000001405.40 supplies positive host effective coverage to 9606 along with the non-host coverage weights. Sample evidence can therefore retain host abundance. A known risk is false-positive viral abundance within the 10239 subtree, particularly on communities resembling the public Toy panel. The original accumulation order is retained.

Generic mode makes no habitat-conditioned transfer to TaxID 45202. The optional `human-gut` output introduces a 0.02 percentage-point plasmid prior when 45202 is absent and at least two positive bacterial genera occur in the specified gut-associated families (815, 186803, 216572, 171551, 81850, 2005525). Short reads require positive c200 anchors. Long reads use genera in Arm A. The transfer draws from available direct bacterial or cellular abundance and otherwise from an eligible bacterial species leaf. The magnitude was chosen below the smallest positive Toy development abundance (0.0232%); that development set contained no plasmid-negative samples. The long NCBI command records both modes. Assembly selects `generic.profile`.

## Assemble and validate

After there is one output for each official sample 0 through 35, run the assembler separately for each track. It checks sample identity, ranks, tree closure and parent abundance, and reads the assembled profile with `open_profile_from_tsv`, the Python standard-library-based parser from OPAL 1.0.14 installed in the container. The parser runs with `normalize=False` and both values of `collapse`. A warning fails validation. This step checks format and sample order. It preserves the historical track-specific trailing newline and writes gzip level 9 with a zero timestamp and empty original filename. The output path must be new.

```bash
for track in short.gtdb short.ncbi long.gtdb long.ncbi; do
  name="$track.profile.gz"
  if [ "$track" = short.ncbi ]; then name=short.ncbi.s16-20260626.generic.profile.gz; fi
  docker run --rm --read-only --user "$(id -u):$(id -g)" --cap-drop ALL \
    --security-opt no-new-privileges --tmpfs /tmp -v "$PWD/results:/in:ro" -v "$PWD/submissions:/out" \
    --entrypoint /opt/runtime/bin/python yypearl:2026-12-03 /opt/cami/assemble_submission.py \
    --track "$track" --input /in --output "/out/$name"
done
```

The release check regenerated both short-read profiles for all 36 samples from frozen scan evidence and, for short NCBI, the formal-june classification freeze, regenerated long GTDB from four H1 tables per sample, and assembled the receipt-verified generic long NCBI sample profiles. All four gzip files matched their submission baselines byte for byte. This validation covered the downstream computation and assembly; a fresh 36-sample run from raw FASTQs was outside the release check.

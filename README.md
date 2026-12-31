# oxo-flow-mag — Metagenome assembly, binning and taxonomic classification

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-mag/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-mag/actions/workflows/ci.yml)

> ⇄ Official port of [`nf-core/mag`](https://github.com/nf-core/mag) @ `5.5.0` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

## Overview

Turn paired-end metagenomic reads into quality-checked, assembled, binned and taxonomically classified draft genomes. Reads are trimmed and cleared of phiX contamination (FastQC + fastp + bowtie2), assembled with both SPAdes and MEGAHIT, and assessed with QUAST and Prodigal. The assemblies are binned with six complementary binners (MetaBAT2, MaxBin2, CONCOCT, COMEBin, MetaBinner, SemiBin2), the bins are QC'd with BUSCO, annotated with PROKKA, evaluated with ALE, and summarized into a single MultiQC report. GTDB-Tk taxonomic classification is available as a gated branch (`run_gtdbtk=true`, off by default because its reference database is ~100 GB). Optional upstream branches — host read removal, read normalization (bbnorm), adapterremoval/trimmomatic clipping, DAS Tool refinement, CheckM/CheckM2/GUNC bin QC, Tiara domain classification, CAT/BAT bin classification, virus identification, long-read assembly/QC, ancient DNA and MetaEuk gene prediction — are ported as when-gated rules (see [Gated branches](#gated-branches)).

```
FastQC -> fastp -> phiX removal -> FastQC
  -> SPAdes + MEGAHIT assembly
  -> QUAST + Prodigal per assembly
  -> bowtie2 index + per-sample alignments (group mode)
  -> contig depths (JGI summary)
  -> MetaBAT2 / MaxBin2 / CONCOCT / COMEBin / MetaBinner / SemiBin2
  -> seqkit stats + split_fasta (unbinned contig chunks)
  -> BUSCO bin QC (bins + chunks, --auto-lineage)
  -> per-group QUAST + MAG depths summaries (qsv cat rowskey)
  -> ALE assembly evaluation (one-time ALE build required, see below)
  -> [run_gtdbtk=true] GTDB-Tk classification of QC-passing bins -> gtdbtk_summary
  -> bin_summary + PROKKA annotation
  -> MultiQC report
```

Tool versions and resource requests (CPU/memory/time per process label) match the upstream module environments and `conf/base.config`; see `envs/*.yaml` for the pinned conda environments. User-visible deviations from upstream are summarized under [Upstream fidelity and limitations](#upstream-fidelity-and-limitations).

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.17.0**; CI pins **v0.36.1**. Install the release binary:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
oxo-flow --version
```

Alternatively, install via conda (`conda install -c bioconda oxo-flow-cli`); the conda package may lag behind releases, and binaries for other platforms are available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-mag.git
cd oxo-flow-mag
```

### 3. Requirements

- **Inputs (short reads):** paired-end reads named `{sample}_R1.fastq.gz` / `{sample}_R2.fastq.gz` in `config.input_dir` (default: the tiny shipped fixture `test/fixtures/raw`). Mixed cohorts — single-end, interleaved, arbitrary sample names, or multi-lane samples — use a samplesheet TSV in `config.reads_sheet` (columns `sample, reads_1, reads_2, reads_layout[, lane_base]`; see [Run on your own data](#run-on-your-own-data)). Uniform single-end libraries can alternatively set `[workflow] sample_pattern`.
- **Reference database (optional):** GTDB-Tk classification is **off by default** (`run_gtdbtk = false`), so no database is needed for the default pipeline. To enable it, download the GTDB **R232** reference package expected by the pinned GTDB-Tk 2.7.2 (`gtdbtk_r232_data.tar.gz`, ~100 GB) and pass its path as `gtdb_db`; oxo-flow cannot download it mid-run. See [GTDB-Tk database](#gtdbtk-database).
- **phiX reference:** bundled in the repo (`assets/data/GCA_002596845.1_ASM259684v1_genomic.fna.gz`, the upstream default) — no download needed.
- **Compute:** per-rule requests go up to 12 CPUs and 140 GB RAM — SPAdes requests 10 CPUs / 72 GB / 24 h, GTDB-Tk `classify_wf` 2 CPUs / 140 GB / 12 h; defaults are 1 thread / 6 GB. A large-memory machine or cluster is expected for real datasets; the engine queues rules, so the sum of concurrently running rules may exceed your machine.
- **Software (conda or mamba):** every rule runs in a pinned conda environment from `envs/*.yaml`; no Docker/Singularity or container layer is used. **conda or mamba must be installed.** `oxo-flow` creates each file-backed environment on first use as a content-addressed `<yaml name>-<sha256(envs/<spec>)[:8]>` environment and reuses it afterwards — no manual activation is needed. Use `oxo-flow env list main.oxoflow` to list rule environments and backends, and `oxo-flow env check main.oxoflow` to check that the conda/mamba backend and declared spec files are usable. The only unpinned toolchain is the ALE source-build environment `envs/ale.yaml` (`make`, `gcc`, `zlib`); the pin audit details are in [Test](#test).
- **ALE (required one-time source build):** the upstream bioconda pin (`ale=20180904`) is uninstallable (its pymix dependency chain requires matplotlib <1.5). The ALE rules only call ALE's C binaries, so `envs/ale.yaml` ships the build toolchain and `scripts/build_ale.sh` compiles the pinned upstream source tag (SHA-256 verified) into the workflow's content-addressed `ale-<hash8>` environment. If ALE is not built, the ALE rule fails with an actionable message pointing at `scripts/build_ale.sh`. See [ALE build](#ale-build-one-time) for exact commands.
- **CheckM data (first metabinner env creation):** the `metabinner` environment's `checkm-genome` package downloads the CheckM reference data (~1.1 GB, `data.ace.uq.edu.au`) when the environment is first created. If that host is slow for you, download `checkm_data_2015_01_16.tar.gz` yourself and recreate the environment with `CHECKM_DATA_PATH=/path/to/checkm_data_2015_01_16.tar.gz` exported. The `run_checkm=true` branch uses `envs/checkm.yaml` with the same checkm-genome pin; point `checkm_db` at a local unpacked `checkm_data_2015_01_16` directory to skip first-use download.
- **Optional references (only when the matching branch is enabled):** a host genome FASTA for `host_fasta` (host read removal) and optionally a prebuilt bowtie2 index `host_fasta_bowtie2index`; CheckM2 database for `run_checkm2` (`checkm2 database --download`, ~10 GB `.dmnd`); GUNC reference database for `run_gunc` (`gunc download_db`, ~21 GB); CAT-nr database for `cat_db` (`CAT_pack download` + `CAT_pack prepare`, ~35 GB, archive or unpacked directory containing `db/` and `tax/`); geNomad database for `run_virus_identification` (`genomad download-database`, ~10 GB); MMseqs database archive/directory for `metaeuk_mmseqs_db` and/or a FASTA/HH-suite database for `metaeuk_db` (MetaEuk branch); Tiara downloads its model on first use. Each gated branch fails fast with a clear message when its database is not configured.
- **Disk / network:** real datasets need hundreds of GB of disk (assemblies, bins, database caches). Only environment creation, the one-time ALE source download (unless `ALE_TARBALL` is supplied) and the optional Tiara model download (when `bin_domain_classification=true`) need network access; the workflow rules themselves run offline once references and environments are staged.

## Usage

### Quickstart (shipped fixtures)

The default configuration runs on the shipped paired-end fixtures (`S1`, `S2`) with `run_gtdbtk=false` (the full pipeline minus GTDB-Tk classification):

```bash
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow
oxo-flow dry-run main.oxoflow --samples first:1
oxo-flow run main.oxoflow -j 8
```

`validate`, `lint` and `dry-run` work on a clean checkout. Before the first `oxo-flow run`, complete the one-time [ALE build](#ale-build-one-time) below; if ALE is missing, the ALE rules fail with an actionable message naming `scripts/build_ale.sh`.

### ALE build (one-time)

The default plan includes `ale_spades` and `ale_megahit`. Build the ALE binaries once into the exact content-addressed environment declared by `envs/ale.yaml` before the first run (or rerun after the first `oxo-flow run` has created the environment):

```bash
ENV_NAME=$(bash scripts/build_ale.sh --print-env-name)   # ale-5f3e9293 for the current envs/ale.yaml
conda env create -n "$ENV_NAME" -f envs/ale.yaml          # skip if oxo-flow already created it
bash scripts/build_ale.sh                                 # downloads + SHA-256-verifies ALE 20180904, compiles into the env
bash scripts/build_ale.sh --check                         # verifies ALE and synthReadGen are installed
```

`scripts/build_ale.sh` locates the runtime env via `conda env list`, `--env-prefix DIR`, or `CONDA_PREFIX` (when it names `ale-<hash8>`), and refuses to install into any other environment. On an air-gapped host, download `https://github.com/sc932/ALE/archive/20180904.tar.gz` on a connected machine and run `ALE_TARBALL=/path/to/archive.tar.gz bash scripts/build_ale.sh`. If the env needs to be recreated, use `conda env create -n "$(bash scripts/build_ale.sh --print-env-name)" -f envs/ale.yaml`.

### Run on your own data

#### Option A — default paired-end mode (sample ids `S1` and `S2`)

Default mode is shaped around the shipped paired-end fixtures: reads must be named `S1_R1.fastq.gz`, `S1_R2.fastq.gz`, `S2_R1.fastq.gz`, `S2_R2.fastq.gz` inside `input_dir`, and `cohort_samples` must stay `"S1 S2"` (the `cohort_samples_guard` rule fails fast otherwise). Point `input_dir` at your data (absolute paths or paths relative to the workflow directory):

```bash
# Preview and run the full pipeline minus GTDB-Tk on your own S1/S2 paired-end reads
oxo-flow dry-run main.oxoflow input_dir=/data/reads out_dir=/data/results
oxo-flow run main.oxoflow -j 8 input_dir=/data/reads out_dir=/data/results

# Optional: enable GTDB-Tk classification (needs the R232 database, see below)
oxo-flow run main.oxoflow -j 8 input_dir=/data/reads out_dir=/data/results \
  run_gtdbtk=true gtdb_db=/data/gtdbtk_r232_data.tar.gz
```

#### Option B — samplesheet mode (your own sample names, single-end, interleaved or multi-lane)

For any cohort whose sample ids are not exactly `S1`/`S2`, or that mixes layouts, use a tab-separated samplesheet (paths may be absolute or relative to the workflow directory; `reads_2` is empty for `single`/`interleaved`):

```tsv
sample	reads_1	reads_2	reads_layout
MY1	/data/reads/MY1_R1.fastq.gz	/data/reads/MY1_R2.fastq.gz	pe
MY2	/data/reads/MY2_R1.fastq.gz	/data/reads/MY2_R2.fastq.gz	pe
MY_SE	/data/reads/MY_SE.fastq.gz		single
```

Add an optional fifth `lane_base` column when declaring multi-lane rows (see [Multi-lane samples](#multi-lane-samples)).

Edit these four settings in `main.oxoflow` (all four must match your sheet; `metadata_file` is a `[workflow]` key loaded at parse time and cannot be overridden with `--arg`):

```toml
[workflow]
metadata_file = "/data/samplesheet.tsv"   # per-sample metadata lookup ({meta.*})

[config]
reads_sheet = "/data/samplesheet.tsv"     # turns on the sheet-mode rules
cohort_samples = "MY1 MY2 MY_SE"          # read-set ids that get aligned (ordinary sheet ids + merged base ids; never "S1 S2")

[[sample_groups]]
name = "cohort"
samples = ["MY1", "MY2", "MY_SE"]
```

Then preview/run:

```bash
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 8
```

Alternatively keep the inline `[[sample_groups]]` list untouched and swap the cohort at run time with a group sheet (`name<TAB>samples`, comma-separated ids):

```tsv
name	samples
cohort	MY1,MY2,MY_SE
```

```bash
oxo-flow dry-run main.oxoflow --samples @/data/cohort.tsv
oxo-flow run main.oxoflow -j 8 --samples @/data/cohort.tsv
```

With `--samples @sheet.tsv` you must still edit `[workflow] metadata_file` and `[config] reads_sheet` to your samplesheet path (and set `cohort_samples` to the read-set ids); the engine may print metadata warnings for the replaced inline group names. Editing `[[sample_groups]]` as shown above is the warning-free option.

#### Multi-lane samples

Represent lanes as separate paired-end sheet rows (`S1_lane1`, `S1_lane2`, ...) with `lane_base=S1`; add the lane ids **and** the merged base id (`S1`) to `samples`, and list only the merged base id in `cohort_samples`. After preprocessing, `concat_lane_mate1/2` concatenate the lanes' phiX-removed reads into the canonical merged paths and assembly/binning run on the merged base; lane ids are excluded from downstream rules. The shipped `test/fixtures/reads_sheet.tsv` (and the lane-merge dry-run test) is a working example. `lane_sheet_contract_guard` fails fast if a lane row lacks `lane_base`, is not paired-end, a merged base also has a sheet row, or sheet mode is combined with a non-`fastp` `clip_tool`.

### GTDB-Tk database

GTDB-Tk is gated by `run_gtdbtk` and is **off by default**. The pinned GTDB-Tk 2.7.2 expects the GTDB **R232** reference package (`gtdbtk_r232_data.tar.gz`; see the [GTDB R232 full package directory](https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/)). The R232 directory also lists `split_package/` and `mockup_db/`; the full-package archive is the complete reference tree GTDB-Tk expects:

```bash
curl -fL -o /data/gtdbtk_r232_data.tar.gz \
  https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz
oxo-flow run main.oxoflow -j 8 run_gtdbtk=true gtdb_db=/data/gtdbtk_r232_data.tar.gz
```

`gtdb_db` accepts either the `.tar.gz` archive or an unpacked directory whose tree contains `metadata/`; `gtdbtk_db_preparation` validates the extracted metadata and fails fast when the path is empty or missing. Expect ~100 GB of disk and a large-memory host for the GTDB-Tk classify rules.

### CLI overrides

Every key in the `[config]` section of [main.oxoflow](main.oxoflow) can be overridden on the command line as `KEY=VALUE` or `--arg KEY=VALUE` (run flags come before `KEY=VALUE` overrides), for example `oxo-flow run main.oxoflow clip_tool=trimmomatic` or `oxo-flow run main.oxoflow bbnorm=true`. `[workflow]` keys such as `metadata_file` are loaded at parse time and are edited in the workflow file instead of passed with `--arg`.
## Configuration

All upstream `params` are exposed in the `[config]` section of [main.oxoflow](main.oxoflow); comments directly above each key in that file are the authoritative in-place documentation. Values below are defaults unless noted; override any `[config]` key with `KEY=VALUE` or `--arg KEY=VALUE`.

### Workflow keys (`[workflow]`)

| Key | Default | Notes |
|-----|---------|-------|
| `metadata_file` | `test/fixtures/reads_sheet.tsv` | Per-sample metadata table read as `{meta.*}`; must remain a `[workflow]` key (loaded at parse time; `--arg metadata_file=...` cannot override it). Inert in default mode (`reads_sheet = ""`). |
| `name` / `version` / `description` / `author` | `oxo-flow-mag` / `1.0.0` / — / `oxo-flow-community` | Workflow metadata. |

### Input, output and cohort

| Key | Default | Units / allowed values | Notes |
|-----|---------|------------------------|-------|
| `input_dir` | `test/fixtures/raw` | path | Paired-end reads `{sample}_R1.fastq.gz` / `{sample}_R2.fastq.gz` (default mode). |
| `out_dir` | `results` | path | Published results root. |
| `reads_sheet` | `""` | path to TSV | Sheet-mode switch; when set, `metadata_file` must point at the same TSV and sheet rules replace the default paired-end input pattern. |
| `phix_reference` | `assets/data/GCA_002596845.1_ASM259684v1_genomic.fna.gz` | path | phiX genome bundled in the repo. |
| `cohort_samples` | `"S1 S2"` | space-separated sample ids | Read-set ids aligned in group mode; default mode must stay `"S1 S2"` (`cohort_samples_guard`); sheet mode lists ordinary sheet ids plus merged base ids, never lane ids. |
| `bin_min_size` | `0` | bp | **No-op; not ported** — upstream's seqkit-based minimum bin size filter is not implemented; setting a value has no effect. |
| `bin_max_size` | `""` | bp; empty = no maximum | **No-op; not ported** — upstream's seqkit-based maximum bin size filter is not implemented; setting a value has no effect. |
| `min_contig_size` | `1500` | bp | MetaBinner contig length filter. |
| `min_length_unbinned_contigs` | `1000000` | bp | Upstream unbinned-contig length threshold. |
| `max_unbinned_contigs` | `100` | contigs | Upstream maximum unbinned contigs. |

### Read QC, clipping, host removal and normalization

| Key | Default | Units / allowed values | Notes |
|-----|---------|------------------------|-------|
| `clip_tool` | `fastp` | `fastp` \| `adapterremoval` \| `trimmomatic` | Adapter-trimming branch; sheet mode supports `fastp` only. |
| `reads_minlength` | `15` | bp | Minimum retained read length. |
| `fastp_qualified_quality` | `15` | Phred | fastp `--qualified_quality_phred`. |
| `fastp_cut_mean_quality` | `15` | Phred | fastp `--cut_mean_quality`. |
| `fastp_trim_polyg` | `false` | bool | fastp poly-G trimming. |
| `adapterremoval_minquality` | `2` | Phred | AdapterRemoval `--minquality`. |
| `adapterremoval_adapter1` / `adapterremoval_adapter2` | Illumina adapter sequences | DNA sequence | AdapterRemoval `--adapter1` / `--adapter2`. |
| `adapterremoval_trim_quality_stretch` | `false` | bool | AdapterRemoval quality-stretch trimming. |
| `host_fasta` | `""` | path | Host reference FASTA; setting it enables host read removal. |
| `host_fasta_bowtie2index` | `""` | path | Optional prebuilt bowtie2 index (skips the index build rule). |
| `host_removal_verysensitive` | `false` | bool | Bowtie2 `--very-sensitive` for host alignment. |
| `bbnorm` | `false` | bool | Read normalization between phiX removal and assembly; swaps assembly rules to exclusive `spades_bbnorm`/`megahit_bbnorm` twins. |
| `bbnorm_target` | `100` | mean coverage/depth | BBNorm `target`. |
| `bbnorm_min` | `5` | minimum depth | BBNorm `min`. |
| `long_reads` | `""` | path | One FASTQ of long reads; setting it enables the long-read assembly/binning branch. |
| `long_reads_platform` | `--nano-raw` | minimap2 preset (`--nano-raw`, `--nano-hq`, `--pacbio-raw`, ...) | Long-read platform preset. |
| `long_reads_qc` | `false` | bool | Enables the long-read preprocessing QC chain (see table below). |
| `longread_adaptertrimming_tool` | `porechop_abi` | `porechop_abi` \| `porechop` | Long-read adapter trimmer. |
| `longread_filtering_tool` | `chopper` | `chopper` \| `nanoq` \| `filtlong` | Long-read filtering/QC tool. |
| `longreads_min_length` | `1000` | bp | Long-read minimum length (chopper/filtlong). |
| `longreads_keep_percent` | `90` | percent | Long-read quality filtering percentage. |
| `longreads_length_weight` | `10` | numeric weight | Length weight for long-read filtering. |
| `longreads_min_quality` | `""` | Phred; empty = unset | Optional long-read mean quality threshold. |
| `skip_spadeshybrid` | `true` | bool | Set `false` with `long_reads` set to enable SPAdesHybrid hybrid assembly. |
| `run_pypolca` | `false` | bool | Polish long-read assemblies with pypolca (`long_reads` required). |

### Binning, depth and refinement

| Key | Default | Units / allowed values | Notes |
|-----|---------|------------------------|-------|
| `bin_concoct_chunksize` | `10000` | bp | CONCOCT cut-up chunk size. |
| `bin_concoct_overlap` | `0` | bp | CONCOCT cut-up overlap. |
| `bin_concoct_donotconcatlast` | `false` | bool | When true, omit `--merge_last` in CONCOCT cut-up. |
| `bin_metabinner_scale` | `large` | string | MetaBinner `-s` scale. |
| `semibin_rng_seed` | `1` | integer | SemiBin2 random seed. |
| `semibin_environment` | `global` | string | SemiBin2 `--environment` (passed for single-sample cohorts). |
| `metabat_rng_seed` | `1` | integer | MetaBAT2 random seed. |
| `shortread_percentidentity` | `""` | fraction (e.g. `0.95`); empty = tool default | `--percentIdentity` for short-read JGI depth tables. |
| `refine_bins_dastool` | `false` | bool | Enable DAS Tool bin refinement. |
| `refine_bins_dastool_threshold` | `0.5` | score fraction | DAS Tool score threshold. |

### GTDB-Tk, taxonomy and optional annotation branches

| Key(s) | Default | Units / allowed values | Notes |
|--------|---------|------------------------|-------|
| `gtdb_db` | `""` | path to R232 tarball or unpacked dir | Only used when `run_gtdbtk = true`; fails fast if empty/missing. |
| `run_gtdbtk` | `false` | bool | Enables GTDB-Tk database prep, 12 classify rules and `gtdbtk_summary` (14 rules). |
| `gtdbtk_min_completeness` | `50.0` | percent | BUSCO/CheckM QC filter threshold. |
| `gtdbtk_max_contamination` | `10.0` | percent | QC filter threshold. |
| `gtdbtk_min_perc_aa` | `10` | percent | GTDB-Tk `--min_perc_aa`. |
| `gtdbtk_min_af` | `0.65` | fraction | GTDB-Tk `--min_af` for RED. |
| `gtdbtk_pplacer_cpus` | `1` | CPUs | GTDB-Tk pplacer/placement CPUs. |
| `gtdbtk_use_full_tree` | `false` | bool | Pass `-f` (unsplit full bacterial tree; needs >320 GB RAM). |
| `gtdbtk_place_species` | `false` | bool | Pass `--place_species`. |
| `run_checkm`, `checkm_db` | `false`, `""` | bool, dir path | CheckM lineage QC + QA (feeds the GTDB-Tk filter); `checkm_db` optional local unpacked lineage database. |
| `run_checkm2`, `checkm2_db` | `false`, `""` | bool, path | CheckM2 prediction + summary (feeds the GTDB-Tk filter). |
| `run_gunc`, `gunc_db` | `false`, `""` | bool, path | GUNC contamination QC + summary (feeds the GTDB-Tk filter / BIgMAG). |
| `cat_db`, `cat_allow_unofficial_lineages`, `cat_classify_unbinned` | `""`, `false`, `false` | path, bool, bool | CAT/BAT bin classification (archive/dir with `db/` + `tax/`), `--only_official` toggle, optional unbinned-contig pass. |
| `bin_domain_classification`, `tiara_min_length` | `false`, `3000` | bool, bp | Tiara domain classification branch. |
| `run_virus_identification`, `genomad_db` | `false`, `""` | bool, path | geNomad virus identification. |
| `metaeuk_db`, `metaeuk_mmseqs_db` | `""`, `""` | path, path | MetaEuk eukaryotic gene prediction; either database path is the gate. |
| `generate_bigmag_file` | `false` | bool | BIgMAG summary; requires `run_checkm2`, `run_gunc`, `run_gtdbtk` and their databases. |
| `ancient_dna` | `false` | bool | pydamage damage assessment + ancient consensus branch. |

### PROKKA and ALE

| Key | Default | Units / allowed values | Notes |
|-----|---------|------------------------|-------|
| `prokka_with_compliance` | `false` | bool | Adds `--compliant`; requires a non-empty `prokka_compliance_centre` (guard fails fast otherwise). |
| `prokka_compliance_centre` | `""` | string | PROKKA `--centre` value. |
| `prokka_fast_mode` | `false` | bool | Adds `--fast`. |
| `ale_per_base_output` | `false` | bool | `false` passes `--metagenome --nout` (no per-base output); `true` passes `--metagenome` only, enabling ALE's per-base output. |

## Outputs and QC

`results/` mirrors the upstream `outdir` layout. Primary deliverables: `results/GenomeBinning/bin_summary.tsv`, `results/GenomeBinning/{binner}/bins/`, `results/Annotation/Prokka/{SPAdes,MEGAHIT}/`, `results/Assembly/{SPAdes,MEGAHIT}/QC/`, `results/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv` (only when `run_gtdbtk=true`), and `results/multiqc/multiqc_report.html`.

- `QC_shortreads/` — FastQC HTML, fastp JSON/HTML, bowtie2 phiX logs; adapterremoval/trimmomatic logs and host-removal logs under `bbmap/` when those branches are on.
- `Assembly/{SPAdes,MEGAHIT}/` — assembly FASTA (gz), logs, `QC/{sample}/` with QUAST report files and `ALE/{sample}-{assembler}_ALEoutput.txt`.
- `Annotation/Prodigal/{SPAdes,MEGAHIT}/{sample}/` — fna/gff/faa/all.txt (gz).
- `Annotation/Prokka/{SPAdes,MEGAHIT}/` — per-bin PROKKA output.
- `GenomeBinning/{binner}/bins/` and `.../unbinned/` — bins and contig chunks; `MetaBAT2/discarded/` and `MetaBinner/discarded/` — contigs rejected by the binners; `MetaBinner/unbinned/`; `CONCOCT/stats/`; `QC/BUSCO/.../` — BUSCO summaries; `QC/*.tsv` — concatenated summaries; `QC/CheckM/` (with `run_checkm=true`); `QC/CheckM2/` (with `run_checkm2=true`); `QC/GUNC/` (with `run_gunc=true`) + `gunc_merge_checkm.tsv` (with `run_gunc=true` and `run_checkm=true`); `DASTool/{bins,unbinned}/` (with `refine_bins_dastool=true`); `Tiara/` (with `bin_domain_classification=true`); `depths/bins/`; `bin_summary.tsv`.
- `Taxonomy/GTDB-Tk/{assembler}/{binner}/{sample}/` and `Taxonomy/GTDB-Tk/gtdbtk_summary.tsv` — GTDB-Tk output trees and combined summary (with `run_gtdbtk=true`).
- `Taxonomy/CAT/{assembler}/{binner}/{sample}/bins/` (with `cat_db`); `VirusIdentification/geNomad/{sample}/` (with `run_virus_identification=true`); `Taxonomy/Tiara/` and `GenomeBinning/Tiara/` (with `bin_domain_classification=true`); `GenomeBinning/BIgMAG/bigmag_summary.tsv` (with `generate_bigmag_file=true`); `Assembly/{FLYE,METAMDBG}/` and per-assembly long-read binning outputs (with `long_reads`).
- `multiqc/multiqc_report.html` — final combined report.

**QC checklist before trusting bins/taxonomy:** review `multiqc/multiqc_report.html` (raw/trimmed FastQC, fastp duplication and adapter content, phiX removal rate), `results/GenomeBinning/QC/busco_summary.tsv` (completeness/contamination per bin; the GTDB-Tk QC filter uses thresholds `gtdbtk_min_completeness` / `gtdbtk_max_contamination`), `results/GenomeBinning/bin_summary.tsv` (bin counts, depths, QC columns), `results/GenomeBinning/QC/quast_bin_summary.tsv` (assembly N50/size), per-assembly QUAST reports and `ALE` scores under `results/Assembly/*/QC/`, and — when enabled — `gtdbtk_summary.tsv`, `checkm_summary.tsv` / `checkm2_summary.tsv`, and `gunc_summary.tsv`. Legitimate zero-bin outcomes emit empty declared outputs plus `*.zero_bins.txt` markers rather than failing.

## Gated branches

All optional branches are off by default (or select the upstream default `fastp`/`porechop_abi`/`chopper`); each gate adds only its own rules. With the default configuration the plan runs **120 of 389 rules** (the pre-GTDB-Tk default path); enabling `run_gtdbtk=true` adds the 14 GTDB-Tk rules. `bbnorm=true` swaps `spades`/`megahit` for the exclusive `spades_bbnorm`/`megahit_bbnorm` twins (same outputs, plan count unchanged).

| Branch | Default / enable | Rules | Upstream process / notes |
|--------|------------------|-------|--------------------------|
| GTDB-Tk classification | `run_gtdbtk=false`; enable with `run_gtdbtk=true gtdb_db=/path/gtdbtk_r232_data.tar.gz` | 14 | `GTDBTK_DB_PREPARATION` + 12 `GTDBTK_CLASSIFYWF` rules (bins + unbinned chunks per assembler×binner) + `GTDBTK_SUMMARY`; needs the ~100 GB GTDB R232 package. |
| AdapterRemoval clipping | `clip_tool="adapterremoval"` (default `fastp`) | 1 | `ADAPTERREMOVAL` (nf-core/adapterremoval 2.3.2); default mode only. |
| Trimmomatic clipping | `clip_tool="trimmomatic"` (default `fastp`) | 1 | `TRIMMOMATIC` (nf-core/trimmomatic 0.39); default mode only. |
| Host read removal | `host_fasta=""`; set a FASTA path | 2 | `HOST_REMOVAL_BUILD`, `HOST_REMOVAL_ALIGN` (bowtie2; `host_fasta_bowtie2index` skips the build, `host_removal_verysensitive` toggles `--very-sensitive`). |
| Read normalization | `bbnorm=false`; set `true` | 1 (+ assembly twins) | `BBNORM` (bbmap 39.18, `bbnorm_target`/`bbnorm_min`); swaps the assembly plain-input rules to exclusive twins `spades_bbnorm` / `megahit_bbnorm`. |
| DAS Tool refinement | `refine_bins_dastool=false`; set `true` | 28 | `BINNING_REFINEMENT` subworkflow (`refine_bins_dastool_threshold`). |
| CheckM bin QC | `run_checkm=false`; set `true` (+ optional `checkm_db`) | 25 | `CHECKM_LINEAGEWF` + `CHECKM_QA` (checkm-genome 1.2.5); feeds the GTDB-Tk filter. |
| CheckM2 bin QC | `run_checkm2=false`; set `true` + `checkm2_db` | 13 | `CHECKM2_PREDICT` + `CONCAT_CHECKM2_TSV` (checkm2 1.1.0); feeds the GTDB-Tk filter. |
| GUNC contamination QC | `run_gunc=false`; set `true` + `gunc_db` | 13 | `GUNC_RUN` + `CONCAT_GUNC_TSV` (gunc 1.1.0); with `run_checkm` adds 13 `GUNC_MERGECHECKM` rules + `CONCAT_GUNC_CHECKM_TSV`. |
| Tiara domain classification | `bin_domain_classification=false`; set `true` | 39 | `TIARA` subworkflow (tiara 1.0.3, `tiara_min_length`). |
| CAT/BAT bin classification | `cat_db=""`; set a database path | 50 | `CAT/BAT` subworkflow (cat 6.0.1; `cat_allow_unofficial_lineages` toggles `--only_official`). |
| CAT/BAT unbinned contigs | `cat_db` set + `cat_classify_unbinned=true` | 16 | Second `CAT_pack` pass over chunked unbinned contigs. |
| Virus identification | `run_virus_identification=false`; set `true` + `genomad_db` | 3 | `GENOMAD_ENDTOEND` (genomad 1.11.2). |
| MetaEuk gene prediction | `metaeuk_mmseqs_db` and/or `metaeuk_db` set | 3 | `METAEUK_EASYPREDICT` + `MMSEQS_DATABASES` (metaeuk 6.a5d39d9, mmseqs2 18.8cc5c). |
| Long-read assembly and binning | `long_reads=""`; set a FASTQ (+ `long_reads_platform`) | 12 | `FLYE` + `MetaMDBG` + minimap2 binning prep + per-assembly depth tables + MetaBAT2/MaxBin2/CONCOCT. |
| Long-read QC chain + host removal | `long_reads_qc=false`; set `true` | 10 | `NANOPLOT_RAW` → `PORECHOP_ABI`/`PORECHOP` → `NANOLYSE` → `CHOPPER`/`NANOQ`/`FILTLONG` → optional minimap2 host removal → `NANOPLOT_FILTERED`. |
| Ancient DNA | `ancient_dna=false`; set `true` | 7 | pydamage analyze/filter (MEGAHIT + SPAdes) + freebayes/bcftools ancient consensus + summary. |
| BIgMAG summary | `generate_bigmag_file=false`; set `true` with `run_checkm2=true`, `run_gunc=true`, `run_gtdbtk=true` | 1 | `PREPARE_BIGMAG_SUMMARY` (`scripts/prepare_bigmag_summary.py`, pandas 1.4.3); joins `bin_summary.tsv` with the GUNC report into `GenomeBinning/BIgMAG/bigmag_summary.tsv`; fails fast unless the three upstream-required gates and databases are enabled. |
| SPAdesHybrid assembly | `skip_spadeshybrid=true`; set `false` with `long_reads` set | 1 + SPAdes lane | `METASPADESHYBRID`; strict fail-closed assembly routed through the canonical SPAdes downstream binning/QC/annotation/taxonomy DAG. |
| pypolca polish + downstream | `run_pypolca=false`; set `true` with `long_reads` set | 1 + 12 | `PYPOLCA_RUN` + per-sample polished long-read align/depth/binning (MetaBAT2/MaxBin2/CONCOCT) and QUAST QC; scope deviation: three binners + QUAST only (upstream feeds polished assemblies into all six binners and post-binning stages). |

The optional metadata columns (`sample`, `reads_1`, `reads_2`, `reads_layout`, `lane_base`) in `test/fixtures/reads_sheet.tsv` stay unused in default mode; every `{meta.*}` gate evaluates false at plan time and the default paired-end plan is unchanged. Remaining optional-any rules (`fastqc_raw_sheet`, `host_removal_align`, `phix_align`, `spades_hybrid`, `bin_summary`, `multiqc`) carry static anchor inputs so clean-tree plans are runnable under both oxo-flow 0.36.1 and 0.38.
## Upstream fidelity and limitations

The port follows nf-core/mag 5.5.0 resource labels (`conf/base.config`) and pinned tool versions. User-visible implementation differences:

| Area | Port behavior |
|------|---------------|
| Per-(assembler, binner) processes | One rule per assembler×binner combination with hard-coded names (`_spades`/`_megahit`) because oxo-flow has no assembler/bin wildcard: `04_binning` 50 rules, `05_binqc` 105, `06_taxonomy` 30, `07_refinement` 28, `08_domain` 39, `15_pypolca` 12 (389 rules total; 120 in the default plan). |
| Shared workspace | Rules run in one shared working directory; each rule uses a per-rule `mktemp -d "${TMPDIR:-/tmp}/..."` scratch directory with an `EXIT` trap and publishes outputs only after validation. Tools that write fixed filenames (assembly variants, PROKKA, GTDB-Tk, CONCOCT extraction) stage in scratch and move outputs into place; rule-scoped stale outputs are cleared before each run. |
| Two-run QC groups | BUSCO/QUAST_BINS/MAG_DEPTHS/GTDB-Tk run over both bins and unbinned chunks per (assembler, binner) group, publishing to `...unclassified-unrefined-{sample}/` and `...unclassified-unrefined_unbinned-{sample}/`. |
| GTDB-Tk QC filter | `scripts/filter_bins_by_qc.py` reproduces the upstream Groovy filter: negative readings and bins without metrics are dropped; a bin passes if any reading clears both `gtdbtk_min_completeness` and `gtdbtk_max_contamination`; BUSCO `Duplicated` is the contamination column; CheckM/CheckM2 tables replace BUSCO when those branches are on. |
| `gtdbtk_single_job` | Not ported (off by default upstream). |
| `gtdbtk_use_full_tree` / `gtdbtk_place_species` | Wired as `-f` (unsplit bacterial tree; >320 GB RAM) / `--place_species`; both off by default. |
| Empty bins / zero-bin groups | Explicit empty declared artifacts plus `*.zero_bins.txt` markers are accepted only for documented tool outcomes (e.g. no bins formed); tool failures, missing expected files, partial outputs, or unaccounted contigs fail closed. |
| Versions report | `oxo-flow report --versions-yml <file> main.oxoflow` exports an nf-core-style `versions.yml` from declarations; upstream `pipeline_summary`/`methods_description` boilerplate is not ported. |
| Environment delivery | Pinned conda YAML specs under `envs/` instead of containers; `tar` is added to `gunzip` and `gtdbtk_db_preparation`; file-backed envs are content-addressed by oxo-flow (`<name>-<hash8>`). |
| Published paths and names | `results/` mirrors upstream publish directories; `multiqc/multiqc_report.html` (lowercase); GTDB-Tk/QUAST/BUSCO group names include `{sample}` and `unclassified-unrefined` labels. |
| MetaBAT2 / MetaBinner / CONCOCT details | MetaBAT2 clamps `-m` to ≥1500 and passes `-i` as a file (never a directory); discarded `tooShort`/`lowDepth` contigs go to `GenomeBinning/{binner}/discarded/`; CONCOCT extraction creates its output dir, renames numeric cluster files to the upstream prefixed `.fa.gz` names, and validates staged bins; MetaBinner's contig filter uses `min_contig_size`. |
| Other defaults | COMEBin gets no `-s large`; SemiBin2 `--environment` is passed only for single-sample cohorts; SPAdes requests 10 CPUs / 72 GB / 24 h; MultiQC uses `--force`; `bin_concoct_donotconcatlast`, `shortread_percentidentity`, and the PROKKA compliance/fast flags are wired into their rule commands. |
| Default-mode cohort | Default paired-end alignment outputs are fixed to `S1`/`S2`; any other cohort shape or layout uses `reads_sheet` mode. |
| Known limitations | GTDB-Tk is off by default until the R232 database is configured; ALE needs the one-time source build above; long-read `filtlong` short-reads-aided mode is not ported; pypolca covers three binners + QUAST (not all six binners/post-binning stages); `kaiju` and standalone `diamond` profiling are absent from upstream 5.5.0; upstream `SEQTK_MERGEPE` (`--mergemergedreads`) is not ported (separate multi-lane merge uses CAT_FASTQ concat semantics); upstream `diamond_table` is never supplied by the workflow; `bin_min_size`/`bin_max_size` are accepted for compatibility but not ported (no-op; the upstream seqkit bin-size filter is omitted); `run_gtdbtk=true` and the optional databases require large local references. |

## Test

```bash
bash test/run.sh                       # full offline suite; CI runs this on every push/PR
OXO=/path/to/oxo-flow bash test/run.sh # override the engine binary
```

The suite needs `oxo-flow` on `PATH` (CI pins **v0.36.1**, the same version documented in Installation) and Python 3.11+ for the test scripts, including a `python` executable on `PATH` (some rendered rule shells invoke `python`; if your system only provides `python3`, add a `python -> python3` shim or install `python`). No conda environments, databases or network access are required. **Pre-existing outputs are safe:** `test/run.sh` sources `test/lib_preserve.sh`, moves any existing `results/`, `.oxo-flow/` and `logs/` into a same-filesystem backup before starting from a clean tree, and restores them on exit (including on failure; if a restore operation itself fails, the backup is preserved and reported rather than deleted); `test/preserve_outputs_test.sh` verifies this round-trip, the static wiring, early/partial preserve failures and restore-failure injection, and runs at the start of every suite invocation.

The suite covers:

- **Static acceptance:** `oxo-flow validate`, `lint`, `dry-run` and `debug` for the default configuration, gated-plan flips for BigMAG (including `run_gtdbtk=true`), long-read QC, hybrid/pypolca, MetaEuk, lane merge, and all gated branches, plus rendered-shell `bash -n` syntax checks and strict-mode/fail-closed static guards.
- **Test fixtures:** the default input `test/fixtures/raw` is a deterministic 210 kb marker-bearing community (three 70 kb genomes at 35/50/65% GC split into 35 fragments each, 105 contigs, 13,999 read pairs per sample) generated by `test/fixtures/generate_fixtures.py`; `test/fixture_integrity.py` checks FASTQ pairs/lanes/interleaving, marker CDS, the sheet, and reproducible gzip output.
- **Environment pin check:** `test/env_pin_audit.py` checks all 57 env specs (111 direct deps: 108 exact pins, 56/57 specs fully exact) and rejects container/pip/VCS directives; the only exception is the documented ALE source-build toolchain in `envs/ale.yaml`.
- **Executed deterministic shell tests:** `test/boundary_tests.py`, `test/boundary_knobs.py`, the `test/g2_*.py` suites and `test/branch_coverage_phase1_tests.py` execute the real rendered rule shells with stub tools for binning, bowtie2, Prodigal, BUSCO, QUAST, GTDB-Tk, PROKKA, ALE, depth/summary helpers, sheets/lanes, long-reads, ancient DNA, CAT/geNomad/MetaEuk/CheckM/CheckM2/GUNC/Tiara, DAS Tool, and the preprocessing/assembly/binning-prep branch slice (FASTQC default/sheet paired/single/interleaved, per-lane CAT_FASTQ, sheet SPAdes/MEGAHIT interleaved/single, GUNZIP SPAdes/MEGAHIT default/sheet paired/single/interleaved, bowtie2 assembly indexes for SPAdes/MEGAHIT default/sheet, and `quast_megahit` default/sheet) — for exactly these exercised instances: FASTQC default `fastqc_raw` S1/S2 and `fastqc_trimmed` S1/S2; sheet `fastqc_raw_sheet` S2/SE1/IL1/S1_lane1/S1_lane2, `fastqc_trimmed` S2/S1_lane1/S1_lane2, and `fastqc_trimmed_sheet` S1/SE1/IL1; lane concat `concat_lane_mate1/2` S1; `spades_interleaved_sheet` IL1; `megahit_interleaved_sheet` IL1 and `megahit_single_sheet` SE1; GUNZIP SPAdes default S1/sheet S2/IL1 and MEGAHIT default S1/sheet S2/SE1/IL1; bowtie2 SPAdes default S1/sheet IL1/S2 and MEGAHIT default S1/sheet SE1/IL1/S2; and `quast_megahit` default S1/sheet S2/SE1/IL1. Across the exercised instances, the suite covers success, post-output failure, missing/empty/corrupt outputs, missing input, stale/rerun clearing, strict/validation-guard/sample-stale mutation self-tests, dotted-sibling preservation, zero-input/zero-bin/empty-output paths and exact upstream argv checks; absolute `out_dir` rendering is exercised for `fastqc_raw` default S1, `fastqc_trimmed` default S1, `fastqc_raw_sheet` S2, and `fastqc_trimmed_sheet` SE1. Other rendered variants not listed above (for example default `bowtie2_build_*_cohort_S2`, default `quast_megahit_cohort_S2` and sheet `fastqc_raw_cohort_*`) are rendered but not executed by this suite yet.
- **ALE build and preservation:** `test/build_ale_test.py` verifies the content-addressed env name derived from `envs/ale.yaml`, fail-closed resolution, refusal to install outside that env, SHA-256 verification, upstream-only download, an isolated offline build via a synthetic tarball (no network/compiler needed in CI), idempotence and `--force`; `test/preserve_outputs_test.sh` verifies output backup/restore, early/partial preserve and restore-failure injection; `test/usability_docs_test.py` guards the documented defaults and public-doc sanitization.
- **Pinned-engine shell validation:** `test/engine_shell_validation.py` passes every rendered rule shell through the real pinned engine's shell validation using a fake conda backend.

**Not executed offline:** a full `oxo-flow run` with real conda environments and external tools/databases (including the ~100 GB GTDB-Tk R232 package and the real upstream ALE download/compile), and real-data cluster runs. Those paths are covered by dry-run/plan checks and the deterministic executed stubs above; run the workflow on a small real dataset before scaling to production.

## Source

- Upstream: [nf-core/mag](https://github.com/nf-core/mag) @ `5.5.0` (commit `56abab5b023ce953c9c43fe21090d156ad0e18af`)
- Upstream license: MIT (included verbatim in `LICENSE.upstream`)
- Created 2026-08-15; this workflow may lag behind upstream releases.
- Attribution and provenance details: see [NOTICE.md](NOTICE.md).

## License

Apache-2.0 for this workflow (see [LICENSE](LICENSE)). This port is derived from [nf-core/mag](https://github.com/nf-core/mag) under the MIT license — the upstream LICENSE is included verbatim in [LICENSE.upstream](LICENSE.upstream); see [NOTICE.md](NOTICE.md) for attribution.

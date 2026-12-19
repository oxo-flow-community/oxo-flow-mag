# oxo-flow-mag — Metagenome assembly, binning and taxonomic classification

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-mag-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-mag/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-mag/actions/workflows/ci.yml)

> ⇄ Official port of [`nf-core/mag`](https://github.com/nf-core/mag) @ `5.5.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run this workflow and paired-end metagenomic reads become quality-checked, assembled, binned and taxonomically classified draft genomes. Reads are trimmed and cleared of phiX contamination (FastQC + fastp + bowtie2), assembled with both SPAdes and MEGAHIT, and assessed with QUAST and Prodigal. The assemblies are then binned with six complementary binners (MetaBAT2, MaxBin2, CONCOCT, COMEBin, MetaBinner, SemiBin2), the bins QC'd with BUSCO and classified with GTDB-Tk, annotated with PROKKA, and everything is summarized into a single MultiQC report. The optional upstream branches — host read removal, read normalization (bbnorm), adapterremoval/trimmomatic clipping, DAS Tool refinement, CheckM/CheckM2/GUNC bin QC, Tiara domain classification, CAT/BAT bin classification and virus identification — are ported as when-gated rules, all off by default (see [Gated branches](#gated-branches)):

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
  -> ALE assembly evaluation
  -> GTDB-Tk classification of QC-passing bins (BUSCO filter)
  -> gtdbtk_summary + bin_summary + PROKKA annotation
  -> MultiQC report

Optional branches, each gated by one config key (off by default):
  (optional) adapterremoval / trimmomatic clipping        config.clip_tool
  (optional) host read removal (bowtie2)                  config.host_fasta
  (optional) read normalization                           config.bbnorm
  (optional) DAS Tool bin refinement                      config.refine_bins_dastool
  (optional) CheckM bin QC (feeds the GTDB-Tk filter)     config.run_checkm
  (optional) CheckM2 bin QC (feeds the GTDB-Tk filter)    config.run_checkm2
  (optional) GUNC contamination QC                        config.run_gunc
  (optional) Tiara domain classification                  config.bin_domain_classification
  (optional) CAT/BAT bin classification                   config.cat_db
  (optional) Virus identification (geNomad)               config.run_virus_identification
```

Tool versions and resource requests (cpu/memory/time per process label) match the upstream module environments and `conf/base.config`. The workflow deviates only in the places listed in the fidelity table below, and in one deliberate divergence: the GTDB-Tk database is not downloaded mid-run (see [Requirements](#3-requirements) and [Usage](#usage)). See `envs/*.yaml` for the pinned environments.

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.17.0**; CI pins **v0.36.1**. The release binary is recommended:

```bash
curl -fL -o oxo-flow.tar.gz https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively, install via conda:

```bash
conda install -c bioconda oxo-flow-cli
```

Note: the conda package may lag behind releases; binaries for other platforms are available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-mag.git
cd oxo-flow-mag
```

### 3. Requirements

Derived from the workflow's own inputs and `[rules.resources]`:

- **Reference data you must provide:**
  - Your reads, declared either in `config.input_dir` as paired-end `{sample}_R1.fastq.gz` / `{sample}_R2.fastq.gz` files (default `test/fixtures/raw`, which ships tiny test fixtures) or, for mixed layouts, via `config.reads_sheet` — a samplesheet TSV with columns `sample, reads_1, reads_2, reads_layout` (`pe` | `single` | `interleaved`), mirroring the upstream `--input` samplesheet (an example ships as `test/fixtures/reads_sheet.tsv`). Uniform single-end libraries can also be run by overriding `config.sample_pattern`. Multi-lane samples (a sample sequenced over several lanes) are declared as one sheet row per lane with lane-suffixed ids (`S1_lane1`, `S1_lane2`, ...) — after preprocessing the lanes are concatenated into the canonical merged paths and assembly runs on the merged base id (see [Multi-lane merging](#multi-lane-merging)).
  - A GTDB-Tk reference database for the classification step: oxo-flow cannot download it mid-run, so you must download the release tarball (`gtdbtk_data.tar.gz`, ~100 GB) or unpack it to a directory and set `config.gtdb_db` (see [Usage](#usage)).
  - The phiX reference is already bundled in the repo (`assets/data/GCA_002596845.1_ASM259684v1_genomic.fna.gz`, the upstream default) — no download needed.
- **Compute:** per-rule requests go up to 12 CPUs and 140 GB RAM — SPAdes requests 10 CPUs / 72 GB / 24 h, GTDB-Tk classifywf 2 CPUs / 140 GB / 12 h (defaults are 1 thread / 6 GB). A large-memory machine or cluster is expected for real datasets; the resource pool queues rules so the sum of parallel rules can exceed your machine.
- **Tools:** delivered as **conda environments with pinned versions** — one `envs/*.yaml` per tool, pinning the exact package versions of the upstream nf-core module environments. You need conda (or mamba) installed; there is no container layer, so Docker/Singularity are not used. `test/env_pin_audit.py` audits all 57 env specs (111 direct deps), rejects container/pip/VCS directives, and reports exact counts: 108/111 direct deps are exact pins and 56/57 specs are fully exact-pinned; the only documented exception is the source-build toolchain in `envs/ale.yaml` (`make`, `gcc`, `zlib`). The audit's output states the exception explicitly and does not claim full exact closure.
- **CheckM data (first metabinner env creation):** the `metabinner` environment's checkm-genome package downloads the CheckM reference data (~1.1 GB, `data.ace.uq.edu.au`, sha256 `971ec469…`) when the env is first created — upstream bakes this into its containers at build time. If that host is slow for you, download `checkm_data_2015_01_16.tar.gz` yourself and re-create the env with `CHECKM_DATA_PATH=/path/to/checkm_data_2015_01_16.tar.gz` exported — checkm-genome's installer then copies the local file instead of downloading. The `--run_checkm` branch uses the same reference data via `envs/checkm.yaml` (same checkm-genome pin as the upstream module); point `config.checkm_db` at the local unpacked `checkm_data_2015_01_16` directory to skip the first-use download.
- **Optional references (only when the matching branch is enabled):** a host genome FASTA for `config.host_fasta` (host read removal); a prebuilt bowtie2 index for `config.host_fasta_bowtie2index` (skips the build rule); Tiara downloads its model on first use of the `--bin_domain_classification` branch.
- **Optional reference databases (per gated branch, all user-provided — the engine cannot download mid-run):** the CheckM2 database for `config.run_checkm2` (`checkm2 database --download`, ~10 GB .dmnd; the v4 database is md5-verified live); the GUNC reference database for `config.run_gunc` (`gunc download_db`, ~21 GB); the CAT-nr database for `config.cat_db` (`CAT_pack download` + `CAT_pack prepare`, ~35 GB, or the prepared archive/unpacked directory itself — the branch discovers the `db/` and `tax/` directories inside it); the geNomad database for `config.run_virus_identification` (`genomad download-database`, ~10 GB); the MMseqs database for `config.metaeuk_mmseqs_db` (`mmseqs databases` output, archive or unpacked directory) and/or a FASTA/HH-suite database path for `config.metaeuk_db` (MetaEuk branch). Each gated branch fails fast with a clear message when its database is not configured.
- **ALE (one-time source build):** the upstream pin (`ale=20180904` from bioconda) is uninstallable — its pymix chain needs matplotlib <1.5, which no channel carries. The rules only call ALE's C binaries, so `envs/ale.yaml` ships the build toolchain and `scripts/build_ale.sh` compiles the pinned upstream source tag into the env (idempotent): `bash scripts/build_ale.sh` after the env is created.

## Usage

```bash
oxo-flow run main.oxoflow
```

Samples are discovered from `config.input_dir` (default `test/fixtures/raw`) as `{sample}_R1.fastq.gz` / `{sample}_R2.fastq.gz`. The cohort (default `S1 S2`) controls which assemblies each sample is aligned against, exactly like the upstream `binning_map_mode = 'group'`.

**Default paired-end cohort constraint:** the default-mode alignment rules declare the shipped cohort's per-assembly BAM outputs explicitly (`-S1.bam`/`-S2.bam`), so `config.cohort_samples` is constrained to `"S1 S2"` in default mode by the fail-fast `cohort_samples_guard` rule. Any other cohort shape/layout must use `reads_sheet` mode (see below), whose alignment rules loop over the configured cohort dynamically. This limitation is validated by dry-run and executed stub tests.

### Mixed-layout samplesheet (reads_sheet)

For cohorts mixing paired-end, single-end and interleaved libraries, set `config.reads_sheet` to a samplesheet TSV (mirroring the upstream `--input` sheet) with the columns `sample, reads_1, reads_2, reads_layout` (`pe` | `single` | `interleaved`; `reads_2` empty for single/interleaved rows):

```bash
oxo-flow run main.oxoflow reads_sheet=path/to/samplesheet.tsv
```

The sheet replaces the `{sample}_R1/_R2` input pattern with per-layout preprocessing/assembly rules; the example sheet `test/fixtures/reads_sheet.tsv` ships a pe + single + interleaved cohort over the test fixtures. The sample set still comes from the `[[sample_groups]]` cohort in `main.oxoflow` (or `--samples`), so keep it in sync with the sheet's rows.

**Sheet-mode cohort contract:** the sheet alignment rules (`bowtie2_align_*_sheet`) loop over `config.cohort_samples` and read `intermediates/QC_shortreads/remove_phix/{id}_run1_phix_removed_{1,2}.unmapped.fastq.gz` for each listed read-set id. Keep `config.cohort_samples` equal to the sheet sample ids whose phiX-removed reads exist (or, for multi-lane samples, the merged base id — see [Multi-lane merging](#multi-lane-merging)); the default `S1 S2` matches the shipped fixtures. A listed id without reads fails the alignment rule closed with a missing-reads error.

### Multi-lane merging

Upstream MERGE_LANES (`subworkflows/local/preprocessing_shortread`) merges a sample's lanes AFTER all preprocessing (clip → host removal → phiX removal): lanes are distinct sheet rows (`S1_lane1`, `S1_lane2`), each goes through the QC chain separately (FASTQC_TRIMMED stays per-lane, pre-merge — exactly like upstream), and then `CAT_FASTQ` (`groupTuple` + branch `reads.size() >= 2`) concatenates the phiX-removed mates into the canonical merged paths. The port mirrors this with two discovery-driven rules, `concat_lane_mate1` / `concat_lane_mate2`: their `input_groups` pattern matches only producer outputs of lane-named sheet ids (`{base}_lane*_run1_phix_removed_{1,2}.unmapped.fastq.gz`, grouped by `{base}`), so they instantiate exactly for samples with ≥2 lanes and emit the canonical `{base}_run1_phix_removed_{1,2}` files; single-lane samples never match and skip the concat entirely (like upstream).

Contract:

- One sheet row per lane, id `{base}_lane{n}`, any layout per row; the merged base id (`S1`) has NO sheet row and NO metadata row.
- Add the lanes to the sample set; add the merged base too — it schedules assembly/binning via the `|| {meta.reads_1} == ''` disjunct on the concatenated canonical paths (the engine treats `metadata_file` as a lookup only, and `{meta.*}` renders '' for rowless ids, which is exactly what the disjunct keys on).
- In `cohort_samples`, list the merged base id (e.g. `S1`; the shipped default `S1 S2` already includes it) and do NOT list the lane ids: upstream merges lanes before binning prep, so the align loop reads only the canonical merged `{base}_run1_phix_removed_{1,2}` paths. For non-default sheet cohorts, set `cohort_samples` to the read-set ids actually present (ordinary sheet ids plus merged base ids, excluding lane ids).

### GTDB-Tk database

Upstream downloads the GTDB reference data from a URL by default; oxo-flow cannot download mid-run, so `config.gtdb_db` must point to a local file or directory. Either download the tarball

```bash
curl -fL -o gtdbtk_data.tar.gz \
  "https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_data.tar.gz"
```

and set `gtdb_db = "gtdbtk_data.tar.gz"`, or unpack it and pass the directory. Both forms are accepted by the `gtdbtk_db_preparation` rule (tar.gz and directory input).

### Configuration

All upstream `params` with their default values are exposed in the `[config]` section of [main.oxoflow](main.oxoflow): QC thresholds (`reads_minlength`, `fastp_qualified_quality`, ...), binning parameters (`bin_min_size`, `min_length_unbinned_contigs`, `max_unbinned_contigs`, CONCOCT chunk size/overlap/`bin_concoct_donotconcatlast`, MetaBinner scale, SemiBin2 RNG seed/environment, MetaBAT2 RNG seed, `shortread_percentidentity`), GTDB-Tk thresholds/flags (`gtdbtk_min_completeness`, `gtdbtk_max_contamination`, `gtdbtk_min_perc_aa`, `gtdbtk_min_af`, `gtdbtk_pplacer_cpus`, `gtdbtk_use_full_tree`, `gtdbtk_place_species`), PROKKA options (`prokka_with_compliance`, `prokka_compliance_centre`, `prokka_fast_mode`) and the cohort. Unsupported upstream parameters are omitted (see the fidelity table).

Override any config value on the command line with `KEY=VALUE` arguments (`oxo-flow run main.oxoflow clip_tool=trimmomatic`). The optional branches are switched on the same way: `host_fasta=path/to/host.fna`, `bbnorm=true`, `refine_bins_dastool=true`, `run_checkm=true`, `run_checkm2=true`, `run_gunc=true`, `bin_domain_classification=true`, `clip_tool=adapterremoval|trimmomatic`, `cat_db=path/to/cat_db.tar.gz`, `run_virus_identification=true` (each with its database, see [Requirements](#3-requirements)).

### Outputs

`results/` mirrors the upstream `outdir` layout:

- `QC_shortreads/` — FastQC html, fastp json/html, bowtie2 phiX logs; adapterremoval/trimmomatic logs and host removal logs under `bbmap/` when those branches are on
- `Assembly/{SPAdes,MEGAHIT}/` — assembly fasta (gz), logs, `QC/{sample}/` with the QUAST report files and `ALE/`
- `Annotation/Prodigal/{SPAdes,MEGAHIT}/{sample}/` — fna/gff/faa/all.txt (gz)
- `Annotation/Prokka/{SPAdes,MEGAHIT}/` — per-bin PROKKA output
- `GenomeBinning/{binner}/bins/` and `.../unbinned/` — bins and contig chunks; `MetaBAT2/discarded/` and `MetaBinner/discarded/` — contigs rejected by the binners (as upstream); `MetaBinner/unbinned/` — the unbinned contigs; `CONCOCT/stats/` — clustering tables; `QC/BUSCO/.../` — BUSCO summaries; `QC/*.tsv` — concatenated summaries; `QC/CheckM/` — CheckM lineage QC (with `--run_checkm`); `QC/CheckM2/` — CheckM2 per-group reports (with `--run_checkm2`); `QC/GUNC/` — GUNC per-group raw results plus the merged `gunc_merge_checkm.tsv` (with `--run_gunc`); `DASTool/{bins,unbinned}/` — DAS Tool refined bins (with `--refine_bins_dastool`); `Tiara/` — per-group domain classification tables (with `--bin_domain_classification`); `depths/bins/` — per-bin depths; `bin_summary.tsv`
- `Taxonomy/GTDB-Tk/{assembler}/{binner}/{sample}/` — GTDB-Tk output trees, `gtdbtk_summary.tsv`
- `Taxonomy/CAT/{assembler}/{binner}/{sample}/bins/` — CAT/BAT classification, names and (with the default `cat_allow_unofficial_lineages=false`) summary tables (with `--cat_db`)
- `VirusIdentification/geNomad/{sample}/` — geNomad per-sample virus summary, nucleotide and protein predictions (with `--run_virus_identification`)
- `Taxonomy/Tiara/` — per-assembly Tiara probability tables (with `--bin_domain_classification`)
- `multiqc/multiqc_report.html`

## Source

- Upstream: [nf-core/mag](https://github.com/nf-core/mag) @ `5.5.0` (commit `56abab5b023ce953c9c43fe21090d156ad0e18af`)
- Upstream license: MIT (included verbatim in `LICENSE.upstream`)
- Created 2026-08-15; this workflow may lag behind upstream releases.
- Attribution and provenance details: see [NOTICE.md](NOTICE.md).

## Fidelity

| Upstream | Port | Notes |
|----------|------|-------|
| Process-per-(assembler, binner) with `meta` tuples | One rule per (assembler, binner, ...) combination, names hard-coded | oxo-flow has no assembler/binner wildcard; `04_binning` has 50 rules, `05_binqc` 105, `06_taxonomy` 30, `07_refinement` 28, `08_domain` 39 (372 rules total; 134 in the default plan) |
| Nextflow task workdir per process | Shared workflow dir + per-rule scratch dirs | Hardened rules (binning tools, alignment, Prodigal, 05_binqc QC, depths, CONCOCT cutup) use `mktemp -d "${TMPDIR:-/tmp}/..."` + `EXIT` trap and stage outputs before all-or-nothing publish; tools that write generic-named files (spades, megahit, prokka, gtdbtk) run in named `.tmp/` scratch subdirs |
| bash task scripts | `bash -c` executor (`sh -c` fallback) | Rule shells can use `set -euo pipefail`; process substitution (`2> >(tee ...)` in fastp) replaced with a plain redirect; brace expansion (`short_summary.*.{txt,json}`) split into two `mv` commands |
| Two BUSCO/GTDB-Tk/QUAST_BINS/MAG_DEPTHS runs per group (bins + chunks) | One rule per group that runs the tool twice in separate scratch subdirs | The two upstream runs share output names (`S1-auto-busco.*`); they are kept apart by the publish dirs `...-unclassified-unrefined-{sample}/` and `...-unclassified-unrefined_unbinned-{sample}/` |
| GTDB-Tk QC filter (Groovy) | `scripts/filter_bins_by_qc.py` | Same semantics: negative readings dropped, bins without metrics dropped, pass iff any reading clears both thresholds; BUSCO `Duplicated` is the contamination column |
| `gtdbtk_single_job` option | Not ported | Off by default upstream |
| `gtdbtk_use_full_tree` / `gtdbtk_place_species` | Wired into `GTDBTK_CLASSIFYWF` as `-f` / `--place_species` | Off by default upstream; `-f` uses the unsplit bacterial tree and needs >320 GB RAM |
| Empty bin groups crash upstream (BUSCO on no input) | Explicit verified zero-input / zero-bin paths emit empty artifacts; tool failures or missing outputs fail the rule closed | 05_binqc is strict (`set -euo pipefail`) with stale-output clearing, `mktemp` scratch + `EXIT` trap, non-empty required-output checks and staged all-or-nothing publish; BUSCO/QUAST only emit empty summaries when the input glob matched zero bins, and BUSCO's own `Run failed` marker is preserved |
| nf-core boilerplate (`versions.yml`) | engine-native export: `oxo-flow report --versions-yml <file> main.oxoflow` | oxo-flow ≥ 0.17.0 exports an nf-core-style `versions.yml` derived statically from the workflow declarations: one entry per rule (372 rules) with the pinned conda environment, or a `system` entry with an explicit "no software versions declared" note where no env is declared. Deviation: it is a standalone CI-diff artifact, not a per-process runtime capture — per-rule `versions.yml` emission inside every command is deliberately not replicated (it would change every rule's command while the default plan stays byte-identical). |
| nf-core boilerplate (pipeline_summary, methods_description) | Not ported | Not analysis output |
| `*-busco.batch_summary.failed.txt` | Produced only for BUSCO's explicit failure marker or a verified zero-input group | A nonzero BUSCO exit or missing `batch_summary.txt` now fails the rule closed; when BUSCO exits 0 with `Run failed; check logs` rows the empty filtered summary is paired with a non-empty `*.failed.txt` marker, and a verified zero-input group emits an empty summary plus an explanatory marker |
| `results/GenomeBinning/QC/BUSCO/` flat short_summaries | Published into the same per-group dir as upstream | Same publish pattern `*{.txt,.json,.log}` |
| Conda environments | `envs/*.yaml` with the same pins | `tar` added to `gunzip`/`gtdbtk_db_preparation` because there is no container layer; `split_fasta` and `mag_depths` pin `conda-forge::pandas=1.1.5` exactly like upstream (the other pins use the `bioconda::` channel prefix instead of `conda-forge::` — same package, same version) |
| QUAST_BINS / BUSCO / GTDB-Tk file names | `{assembler}-{binner}-unclassified-unrefined-{sample}[-unbinned]-...` in summary names, QC dirs and input globs | Matches upstream meta naming (`domain=unclassified`, `refinement=unrefined`/`unrefined_unbinned`); the port previously omitted `{sample}` from QUAST summary names and used `-unclassified-unrefined-` in bin input globs, where the files are actually named `{assembler}-{binner}-{sample}*` — the globs matched nothing (fixed) |
| METABAT2 `-m` clamp | `<1500` is clamped to `1500` in the rule shell | Upstream clamps in `conf/modules.config` (`ext.args`); port replicates it with a shell guard. Strict shell + timeout failure now fails closed; only a verified zero-eligible-contig input emits empty artifacts (the undeclared/unconsumed `--saveCls` cluster-membership `$prefix.tsv.gz` was dropped with `--saveCls`) |
| `bin_concoct_donotconcatlast` | Wired into `CONCOCT_CUTUPFASTA` rules | Omits `--merge_last` when true (upstream default false) |
| `shortread_percentidentity` | Wired into the four JGI short-read depth rules | Adds `--percentIdentity <value>` when non-empty (upstream `METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS_SHORTREAD` `ext.args`) |
| `prokka_with_compliance` / `prokka_compliance_centre` / `prokka_fast_mode` | Wired into all 12 PROKKA rules | Adds `--compliant --centre <centre>` and `--fast`; matching upstream `utils_nfcore_mag_pipeline`, `prokka_with_compliance=true` with an empty `prokka_compliance_centre` fails fast via `prokka_compliance_guard` and an inline shell guard. Executed tests cover both set and unset |
| Default-mode cohort contract | `cohort_samples_guard` fail-fast rule + README constraint | Default paired-end alignment outputs are declared for the shipped `S1 S2` cohort; any other cohort must use `reads_sheet` mode (dynamic cohort loop). Executed guard test + dry-run gating test |
| Bin/alignment/Prodigal/annotation fail-closed shells | all 50 `04_binning` rules, all 105 `05_binqc` rules, all 13 PROKKA rules (12 annotation + `prokka_compliance_guard`), all 14 GTDB-Tk rules (db prep, summary, 12 classify), plus `03_binning_prep` alignment and `02_assembly` Prodigal rules | `set -euo pipefail`, stale rule-scoped output clearing, `mktemp` scratch + `EXIT` trap, non-empty/validated output checks before publish, all-or-nothing staging; verified plausible zero-bin outcomes emit explicit empty declared artifacts plus `*.zero_bins.txt` explanatory markers (SemiBin2 exit 0 with the tool's exact zero-bin `SemiBinRun.log` lines; MaxBin2 documented marker-gene abort with upstream message on stdout+log and exit 127/255, or exit-0 zero bins; MetaBAT2 exit-0 zero bins with unbinned/discarded data or zero-eligible-contig input; MetaBinner exit-0 empty result with `Binning Finished!`, or helper exit-0 bins with all contigs in unbinned/tooShort; CONCOCT zero-contig cutup and header-only zero-row extract; COMEBin exit-0 empty `comebin_res.tsv` with empty bins dir); every other nonzero exit, missing expected structure, partial bin output, or unexpected file fails closed; Bowtie2 validates BAM non-empty + `samtools quickcheck`; PROKKA validates a non-empty GFF and stops on tool failure; GTDB-Tk stages summaries/discard lists/Taxonomy outputs and requires classify summaries |
| METABAT2 / METABINNER_BINS discarded bins | tooShort/lowDepth moved to `GenomeBinning/{binner}/discarded/`; METABINNER unbinned also copied to `GenomeBinning/MetaBinner/unbinned/` | Matches the upstream `publishDir` patterns; the lowDepth move is guarded because `create_metabinner_bins.py` never emits that file |
| CONCOCT stats | clustering/merged CSV and coverage TSV copied to `GenomeBinning/CONCOCT/stats/` | Matches the upstream `*.{txt,csv,tsv}` publish pattern |
| CONCOCT_EXTRACTFASTABINS | Rule creates its `$prefix` output dir before calling `extract_fasta_bins.py` (real CONCOCT 1.1.0 does not mkdir), renames numeric cluster files (`1.fa`, `2.fa`) to upstream `${prefix}_<basename>.fa.gz` in scratch, validates every staged bin is prefixed/non-empty, clears stale unprefixed numeric residue, and publishes only after validation; a valid header-only (`contig_id,cluster_id`, zero rows) CSV with exit 0/no bin files is accepted as a verified zero-bin outcome with a `CONCOCT/stats/<prefix>.zero_bins.txt` marker, while rows present with no bins still fail closed | Matches upstream `mkdir ${prefix}` + prefix disambiguation; CSV columns are `contig_id,cluster_id`. Stub test models the real script (no mkdir, header assertion, numeric files) and the header-only zero-row path |
| CONCOCT_CUTUPFASTA empty assembly | Real `cut_up_fasta.py` exits 0 with empty `.fasta`/`.bed` when the FASTA has zero records; rule accepts that verified zero-contig outcome, publishes the empty declared outputs plus an explanatory marker, and fails closed on non-empty output for empty input or empty output for non-empty input | Verified on host with copied fixtures; `CONCOCT_MERGECUTUPCLUSTERING` on a header-only clustering emits a header-only CSV, which feeds the zero-row extract path |
| GTDB-Tk db prep / summary | `gtdbtk_db_preparation` and `gtdbtk_summary` hardened like the 12 classify rules | Strict shell, `mktemp` scratch + `EXIT` trap, stale clearing, staged temp output; db prep validates non-empty `metadata/` before publishing; summary runs `summary_gtdbtk.py` into scratch (avoids argparse `FileType("w")` truncating the declared output), requires non-empty output unless zero inputs, then publishes |
| COMEBin | no `-s large` argument | Upstream `COMEBIN_RUNCOMEBIN` passes no `ext.args` (the `-s` scale flag belongs to MetaBinner, which does pass it) |
| SemiBin2 `--environment` | passed only for single-sample cohorts | Matches upstream `meta.sample_count == 1` in `ext.args2` |
| METABINNER coverage profile | contig length filter uses `{config.min_contig_size}` (was hardcoded 1500) | Upstream passes `val_min_contig_size` to the awk filter |
| SPAdes (METASPADES) resources | 10 cpu / 72 GB / 24 h (was 12 cpu / 16 h) | Matches upstream `base.config` (`cpus = 10 * attempt`, `time = 24.h * attempt`); the `--memory 72` flag matches `memory = 72.GB` |
| MultiQC | report published to `multiqc/` (lowercase) with `--force` | Matches upstream publishDir and the nf-core multiqc module script |
| Convert-depths / split_fasta scratch | per-sample scratch dirs and guarded sample-scoped globs | oxo-flow executes rules in one shared working directory (upstream gives every task its own); the generic `mv *.abund` / `mv *.pooled.fa.gz *.remaining.fa.gz` would otherwise race or fail when a sample produces no such files |
| BINNING_REFINEMENT (DAS Tool) | `07_refinement.oxoflow`, 28 rules gated on `config.refine_bins_dastool` | RENAME_PREDASTOOL -> FASTATOCONTIG2BIN -> DASTOOL_DASTOOL -> RENAME_POSTDASTOOL mirror the upstream wiring; empty binner groups are dropped before DAS Tool exactly like upstream (`binners with no bins never reach DAS Tool`); the `_DASTool_bins`, log/summary/eval/seqlength aux files and `_DASToolUnbinned` gz are published to `GenomeBinning/DASTool/` |
| DAS Tool contig2bin join (upstream bash quirk) | `IFS=\t'` (ANSI-C) instead of upstream `IFS=$"\t"` | Verified empirically: `IFS=$"\t"` splits on the letter `t`, not tabs, so the upstream tiara_classify while-loop is broken for bin names containing `t` (e.g. MetaBAT2); the port uses the ANSI-C form |
| CHECKM_LINEAGEWF / CHECKM_QA (--run_checkm) | `05_binqc.oxoflow` + 25 rules, gated on `config.run_checkm` | `run_checkm()` shell function (gunzip-to-scratch with `-x fa`, `--pplacer_threads`, empty-group touched artifacts), then `checkm qa` with `-o 2 --tab_table`; both per-(assembler, binner) runs cover bins and unbinned chunks; outputs land in `GenomeBinning/QC/CheckM/` with the `-unclassified-unrefined[-_unbinned]` naming; a qsv rowskey concat produces `checkm_summary.tsv` |
| CheckM metrics into the GTDB-Tk filter | `filter_bins_by_qc.py --checkm-qa-file` on both gtdbtk rules; `bin_summary` passes `--checkm_summary` | Matches upstream: with `--run_checkm` the GTDB-Tk filter uses CheckM completeness/contamination instead of BUSCO; without it (the default) the BUSCO-only filter matches the upstream default config |
| CHECKM2_PREDICT / CONCAT_CHECKM2_TSV (--run_checkm2) | `05_binqc.oxoflow` + 13 rules gated on `config.run_checkm2` | `checkm2 predict --input input_bins/*` per (assembler, binner) group (gunzip-to-scratch like the CheckM branch), report copied to `QC/CheckM2/{prefix}_checkm2_report.tsv`, qsv rowskey concat into `checkm2_summary.tsv`; `config.checkm2_db` points at the local `.dmnd` database (the upstream module environment, `checkm2=1.1.0` + keras/numpy/pandas/scikit-learn/scipy/tensorflow pins, is in `envs/checkm2.yaml`); fails fast when unset |
| CheckM2 metrics into the GTDB-Tk filter | `filter_bins_by_qc.py --checkm2-qa-file` on both gtdbtk rules; `bin_summary` passes `--checkm2_summary` | Matches upstream: CheckM2 'Name' column is matched to the bin files with '.fa' appended (upstream appends the extension after CheckM2 strips `.gz`/`.fa`); with `--run_checkm2` the filter uses CheckM2 completeness/contamination (BUSCO/CheckM readings are still merged in exactly like upstream's `[busco, checkm2, checkm]` column list) |
| GUNC_RUN / CONCAT_GUNC_TSV (--run_gunc) | `05_binqc.oxoflow` + 13 rules gated on `config.run_gunc` | `gunc run --input_file` per (assembler, binner) group (bins + unbinned chunks, gunzip-to-scratch), per-database outputs renamed to `{prefix}_maxCSS_level.tsv` and moved under `QC/GUNC/raw/{prefix}/` like the upstream publishDir, qsv rowskey concat into `gunc_summary.tsv`; `config.gunc_db` points at the local reference database (`gunc=1.1.0` in `envs/gunc.yaml`); fails fast when unset. A verified successful `gunc run` that writes no tables (DIAMOND mapped zero genes, live-verified for small/empty bins) emits explicit empty `maxCSS`/`all_levels` tables with an explanatory stderr summary; nonzero, empty-file, or partial (`all_levels` without `maxCSS`) output fails closed |
| GUNC_MERGECHECKM (--run_gunc + --run_checkm) | `05_binqc.oxoflow` + 13 rules gated on `config.run_gunc && config.run_checkm` | `gunc merge_checkm -g <gunc> -c <checkm> -o .` per group; both non-empty runs the tool and validates non-empty output. The live-verified empty-GUNC + non-empty-CheckM (and both-empty) cases emit an explicit empty merge table with a message; GUNC non-empty + CheckM empty fails closed as an inconsistent partial state. `gunc_merge_checkm.tsv` moved to `QC/GUNC/checkmmerged/{prefix}/` like the upstream publishDir, qsv rowskey concat into `gunc_checkm_summary.tsv` |
| CATPACK_BINS / ADDNAMES / SUMMARISE (--cat_db) | `09_catpack.oxoflow`, 38 rules gated on `config.cat_db` | `cat_db_preparation` unpacks the archive/directory and locates the `db/` + `tax/` directories; `CAT_pack bins` per (assembler, binner) group with the upstream `-d -t -s .fa` args (input bins decompressed to a scratch `input_bins/`), results published to `Taxonomy/CAT/{assembler}/{binner}/{sample}/bins/`; `CAT_pack add_names` (with `--only_official` unless `cat_allow_unofficial_lineages=true`) and `CAT_pack summarise` (only with the official-lineage default, as upstream) per group; a header-keeping sorted `bat_summary.tsv` replicates upstream `collectFile keepHeader + sort 'deep'`; `cat=6.0.1` + `gzip=1.14` in `envs/catpack.yaml` |
| GENOMAD_ENDTOEND (--run_virus_identification) | `10_virus_identification.oxoflow`, 3 rules gated on `config.run_virus_identification` | `genomad_db_preparation` unpacks the archive/directory; `genomad end-to-end` per assembly (SPAdes scaffolds + MEGAHIT contigs) with the upstream default args `--cleanup --min-score 0.7 --splits 1`, output `.fna`/`.faa` gzipped and the whole per-sample dir moved to `VirusIdentification/geNomad/{sample}/` like the upstream publishDir; degenerate empty results touch the declared outputs instead of crashing; `genomad=1.11.2` in `envs/genomad.yaml` |
| TIARA_TIARA / TIARA_CLASSIFY (--bin_domain_classification) | `08_domain.oxoflow`, 39 rules gated on `config.bin_domain_classification` | `tiara --probabilities` per assembly, FASTATOCONTIG2BIN per (assembler, binner, bins/unbins) group, `domain_classification.R --join_prokaryotes` per group, one qsv-concatenated `tiara_summary.tsv`; unbins groups exist only for the three binners upstream splits (MetaBAT2, MaxBin2, MetaBinner); only the classification tables are published (as upstream) |

### Gated branches (all off by default, one config key each)

| Branch | Config key | Rules | Upstream process |
|--------|-----------|-------|------------------|
| AdapterRemoval clipping | `clip_tool = "adapterremoval"` | 1 | `ADAPTERREMOVAL` (nf-core/adapterremoval 2.3.2) |
| Trimmomatic clipping | `clip_tool = "trimmomatic"` | 1 | `TRIMMOMATIC` (nf-core/trimmomatic 0.39) |
| Host read removal | `host_fasta = "path/to/host.fna"` | 2 | `HOST_REMOVAL_BUILD`, `HOST_REMOVAL_ALIGN` (bowtie2; `host_fasta_bowtie2index` skips the build, `host_removal_verysensitive` toggles `--very-sensitive`) |
| Read normalization | `bbnorm = true` | 1 | `BBNORM` (bbmap 39.18, params `bbnorm_target`/`bbnorm_min`) |
| DAS Tool bin refinement | `refine_bins_dastool = true` | 28 | `BINNING_REFINEMENT` subworkflow (`refine_bins_dastool_threshold`) |
| CheckM bin QC | `run_checkm = true` | 25 | `CHECKM_LINEAGEWF` + `CHECKM_QA` (checkm-genome 1.2.5); feeds the GTDB-Tk filter (`checkm_db` optional local lineage DB) |
| CheckM2 bin QC | `run_checkm2 = true` | 13 | `CHECKM2_PREDICT` + `CONCAT_CHECKM2_TSV` (checkm2 1.1.0, `checkm2_db`); feeds the GTDB-Tk filter |
| GUNC contamination QC | `run_gunc = true` | 13 | `GUNC_RUN` + `CONCAT_GUNC_TSV` (gunc 1.1.0, `gunc_db`); with `run_checkm` also 13 `GUNC_MERGECHECKM` rules + `CONCAT_GUNC_CHECKM_TSV` |
| Tiara domain classification | `bin_domain_classification = true` | 39 | `TIARA` subworkflow (tiara 1.0.3, `tiara_min_length`) |
| CAT/BAT bin classification | `cat_db = "path/to/db.tar.gz"` | 38 | `CAT/BAT` subworkflow bins column (cat 6.0.1; `cat_allow_unofficial_lineages` toggles `--only_official`) |
| Virus identification | `run_virus_identification = true` | 3 | `GENOMAD_ENDTOEND` (genomad 1.11.2, `genomad_db`) |
| Eukaryotic gene prediction | `metaeuk_mmseqs_db = "path/to/db"` and/or `metaeuk_db = "path/to/db"` | 3 | `METAEUK_EASYPREDICT` + `MMSEQS_DATABASES` (metaeuk 6.a5d39d9, mmseqs2 18.8cc5c; the MMseqs db archive/directory is unpacked by `metaeuk_mmseqs_db_preparation`, the path is the gate) |
| Long-read assembly and binning | `long_reads = "reads.fastq.gz"` (+ `long_reads_platform`) | 10 | `FLYE` + `MetaMDBG` + minimap2 binning prep + MetaBAT2/MaxBin2/CONCOCT (see `modules/12_longreads.oxoflow`) |
| Long-read QC chain + host removal | `long_reads_qc = true` (+ `longread_adaptertrimming_tool` / `longread_filtering_tool`) | 10 | `NANOPLOT_RAW` → `PORECHOP_ABI`/`PORECHOP` (ONT) → `NANOLYSE` (unless chopper) → `CHOPPER`/`NANOQ`/`FILTLONG` → `MINIMAP2_HOST_INDEX`/`MINIMAP2_HOST_ALIGN`+`SAMTOOLS_HOSTREMOVED_UNMAPPED` (host_fasta) → `NANOPLOT_FILTERED` (see `modules/13_longread_qc.oxoflow`; upstream defaults mirrored: `porechop_abi`, `chopper`) |
| Ancient DNA | `ancient_dna = true` | 7 | pydamage analyze/filter (megahit + spades), freebayes/bcftools ancient consensus (`modules/11_ancient_dna.oxoflow`) |
| CAT/BAT unbinned-contigs classification | `cat_db` + `cat_classify_unbinned = true` | 16 | second `CAT_pack` pass over the chunked contigs (`modules/09_catpack.oxoflow`) |
| BIgMAG summary | `generate_bigmag_file = true` | 1 | `PREPARE_BIGMAG_SUMMARY` (`scripts/prepare_bigmag_summary.py`, pandas 1.4.3): joins `bin_summary.tsv` with the GUNC report into `GenomeBinning/BIgMAG/bigmag_summary.tsv`; upstream requires `--run_checkm2` + `--run_gunc` and no skipped BINQC/GTDB-Tk/QUAST/BUSCO — the port keeps BUSCO/QUAST/BINQC always on and the rule fails fast in-shell unless `run_checkm2`/`run_gunc`/`run_gtdbtk` are enabled |

Each gate activates exactly its own branch: with the default config the executed plan (134 rules of 372 total) is identical to the pre-branch port, and toggling one key adds only that branch's rules (verified by `dry-run` per key).

### Branch notes (ported and non-goals)

- **Long-read preprocessing QC** (chopper / nanoq / nanolyse / porechop(+abi) / filtlong / nanoplot; upstream `preprocessing_longread`, QC on by default — `skip_longread_qc=false`): ported as `modules/13_longread_qc.oxoflow`, gated by `long_reads_qc = true` — the port keeps the pre-existing default (QC-passed FASTQ) and opts into the chain; the upstream defaults for the trimming/filtering tools are mirrored (`porechop_abi`, `chopper`) and the lambda reference is bundled (`assets/data/GCA_000840245.1_...fna.gz`, upstream projectDir asset).
- **Long-read host removal** (upstream `hostremoval_longread`, minimap2 + samtools chain): ported in the same module — activates with `long_reads_qc = true` when `host_fasta` is supplied (`MINIMAP2_HOST_INDEX` → `MINIMAP2_HOST_ALIGN` → `SAMTOOLS_HOSTREMOVED_UNMAPPED`; minimap2 presets from the platform like upstream MINIMAP2_HOST_ALIGN).
- **Filtlong filtered-by-shortreads mode** (upstream `filtlong_filtering_by_shortreads`): the port's long-read chain filters by long-read Phred scores only (upstream default); the short-reads-aided mode requires joining long/short streams per sample, which the port's single-FASTQ long-read shape does not model.
- **SPAdesHybrid hybrid assembly** (upstream `assembly_hybrid` / METASPADESHYBRID, `skip_spadeshybrid=false` default): ported as `spades_hybrid` — gated on `config.long_reads` + `config.skip_spadeshybrid = false` (the port ships the branch off like the other gated branches); `--meta --nanopore` (ONT) / `--meta --pacbio` (PacBio) by platform, exactly the upstream branch on `lr_platform`.
- **pypolca polish** (upstream `PYPOLCA_RUN` of long-read assemblies, `--run_pypolca`): ported as `pypolca` — gated on `config.long_reads` + `config.run_pypolca`; polishes the Flye and MetaMDBG assemblies with the sample's phiX-removed short reads (`--careful`, upstream default); outputs land in `intermediates/assembly/pypolca/` (upstream publishes under `Assembly/<assembler>-pypolca/`).
- **MetaEuk eukaryotic gene prediction** (upstream `metaeuk/easypredict` + `mmseqs/databases`): ported as `modules/14_metaeuk.oxoflow` — gated on a non-empty `config.metaeuk_mmseqs_db` (MMseqs database archive or unpacked directory, unpacked/copied by `metaeuk_mmseqs_db_preparation`) or `config.metaeuk_db` (FASTA/HH-suite database path); the path is the gate (cat_db precedent). `metaeuk easy-predict` runs per bin + unbinned chunk on all binners (SPAdes + MEGAHIT variants), proteins to `Annotation/MetaEuk/<assembler>/` like the upstream publishDir. Deviation: upstream filters bins to Tiara `eukarya`/`unclassified` domains when `--bin_domain_classification` is on — the port runs MetaEuk on ALL bins like the shipped PROKKA rules (documented above); the zero-bin guard touches the declared outputs.
- **Kaiju**: absent from upstream 5.5.0 entirely (removed upstream) — there is no module script to translate. **Diamond**: no standalone diamond profiling process exists upstream (only an optional `diamond_table` input the CAT/BAT modules accept but the workflow never supplies) — nothing user-facing to port.
- **Multi-lane merging** (upstream MERGE_LANES / CAT_FASTQ, `subworkflows/local/preprocessing_shortread`): now ported — sheet rows per lane + the `concat_lane_mate{1,2}` rules concatenate phiX-removed lanes into the canonical merged paths (see [Multi-lane merging](#multi-lane-merging)). Note: upstream `SEQTK_MERGEPE` is a different, `--mergemergedreads`-pair merge; the lane merge itself is CAT_FASTQ concat, which is what the port implements.
- **Pydamage report page**: not part of the 7-rule ancient DNA branch above; the CheckM2 and GUNC report pages are ported with their tools.
- **nf-core boilerplate files** (pipeline_summary, methods_description): not analysis output. The `versions.yml` half is covered by the engine-native export (`oxo-flow report --versions-yml <file> main.oxoflow`, see table).

## Test

```bash
bash test/run.sh    # offline: static checks + env audit + executed boundary/knob/mutation tests
```

The suite needs only `oxo-flow` on `PATH` (CI pins **v0.36.1**; override with `OXO=/path/to/oxo-flow`); no conda environments, databases or network are required.

`test/run.sh` runs the static acceptance layer first (`validate`, `lint`, `dry-run`, `debug`, gated-plan flips for BigMAG / long-read QC / hybrid+pypolca / MetaEuk / lane merge), then `test/env_pin_audit.py`, then two executed boundary-stub suites that render the real rule shells through `oxo-flow debug` and run them under `bash` with deterministic stub tools. Executed vs static coverage is:

| Surface | Evidence (2026-12-19 audit hardening) |
|---------|----------------------------------------|
| Executed boundary stubs (`test/boundary_tests.py`, `test/boundary_knobs.py`) | MetaBAT2, MaxBin2, COMEBin, SemiBin2, MetaBinner (kmer/tooshort/run/bins), seqkit stats, split_fasta, CONCOCT cutup and extract (real stub: no mkdir, `contig_id/cluster_id` CSV, numeric cluster files), concat_* family (all 6), mag_depths_summary, ALE (Spades+MEGAHIT), Bowtie2 align (default Spades+MEGAHIT; sheet Spades+MEGAHIT PE/single and missing-read failure), Prodigal (Spades+MEGAHIT), BUSCO, QUAST, gtdbtk_db_preparation (directory/tarball/corrupt/missing metadata), gtdbtk_summary, and gated CheckM lineage_wf+qa, CheckM2, GUNC run+merge_checkm. Assertions cover normal success outputs non-empty/numeric, tool-failure injection nonzero with no stale/partial outputs, stale/rerun cleanup, verified zero-contig/zero-bin/zero-input and GUNC no-mapping honest paths, optional-output guards, second-group failure all-or-nothing staging for BUSCO/QUAST/CheckM/CheckM2/GUNC/merge, scratch `EXIT`-trap cleanup, strict `pipefail`, BAM-header (`samtools quickcheck`) and qsv tab-delimiter checks. Binner zero-bin modes cover: SemiBin2 exit 0 with/without exact log evidence and unexpected files; MaxBin2 documented abort at exit 127/255, wrong exit code/message, missing log, partial bin/summary, and exit-0 zero bins; COMEBin empty tsv vs partial tsv/no outputs/empty bin; MetaBAT2 exit-0 unbinned zero bins, empty data, empty bin, zero-contig; MetaBinner empty result with/without `Binning Finished!`, empty membership/zero-bins/no-artifacts/empty-bin; CONCOCT header-only zero-row extract and zero-contig cutup vs non-empty residue/output failures |
| Executed knob/branch tests (`test/boundary_knobs.py`) | `bin_concoct_donotconcatlast` on/off, `shortread_percentidentity` on/off, `gtdbtk_use_full_tree` + `gtdbtk_place_species` on/off, `prokka_with_compliance` + `prokka_compliance_centre` + `prokka_fast_mode` on/off, PROKKA compliance without centre fail-fast (shell + dry-run guard), `cohort_samples_guard` fail + dry-run skip/run gating, sheet-mode Bowtie2 PE (`-1/-2`) + single-read (`-U`) branches; command-line anchors on rendered shells (comments excluded) plus `bash -n` over every rendered shell in default and all-knobs-on configs; CONCOCT cutup zero-contig empty outputs and wrong-direction failures (empty input/non-empty output, non-empty input/empty output) for both knob states |
| Executed mutation checks (`test/boundary_knobs.py`) | 16 revert-sensitive mutations: strict shell removed (MetaBAT2, COMEBin, Prodigal), MaxBin2 abort exit-code guard removed, MaxBin2 abort message/log guard removed, SemiBin2 zero-bin log-evidence guard removed, Bowtie2 `pipefail` removed, BUSCO scratch trap removed, cohort guard fail exit removed, CONCOCT extract mkdir removed, CONCOCT extract prefixed rename removed, CONCOCT extract zero-row guard removed, GUNC no-mapping fallback removed, gtdbtk_summary direct-output write (partial residue), gtdbtk_db_preparation metadata validation removed, BUSCO early first-group publish (staging); each mutant is caught by the corresponding boundary assertion |
| Static / dry-run only | Remaining gated branches not changed by this audit (CAT/BAT, geNomad, MetaEuk, Tiara, DAS Tool, ancient DNA, long-read QC/assembly, host removal, bbnorm, adapterremoval/trimmomatic, pypolca/hybrid, bigmag, bin_summary/multiqc) are verified by `validate`/`lint`/`dry-run` plan flips and rendered-shell syntax checks, not executed in CI |
| Not executed | A full `oxo-flow run` end-to-end run with real conda environments/databases is not performed by CI or by this offline suite |

**Historical live status (pre-audit, bioinfo-wsx):** real metagenome reference data, `run_gtdbtk=false`; plus a full `run_gtdbtk=true` end-to-end run on 30 KB mock bins with the verified GTDB r232 tarball — 146 rules succeeded, 0 failed, summary tables produced. These live runs predate the strict-shell/fail-closed audit fixes; the changed paths are covered by the executed boundary tests above, not by a fresh cluster re-run in this change. Live queue results:

| Toggle | Result |
|---|---|
| default | ✅ PASS |
| `clip_tool=trimmomatic` | ✅ PASS |
| `bbnorm=true` | ✅ PASS |
| `refine_bins_dastool=true` | ✅ PASS (MEGAHIT + SPAdes, MetaBAT2/COMEBin/SemiBin2/… binning + DASTool refinement) |
| `run_checkm=true` | ✅ PASS (quast + CheckM lineage_wf on all bin sets) |
| `bin_domain_classification=true` | ✅ PASS (TIARA_TIARA per-contig + TIARA_CLASSIFY per bin set; zero-classified sets emit an empty tsv — live-verified guard, see commit b67191b) |
| `run_checkm2=true` + `checkm2_db` | ✅ PASS (checkm2 predict on all bin sets + full run with the GTDB-Tk filter consuming the CheckM2 reports; PR #21 fixed the 0-byte-report aggregation) |

**Tiny-fixture live findings (2026-12-19 follow-up):** the first host live run of the hardened shells on the shipped tiny fixture exposed strict-shell rejections of legitimate zero-bin tool outcomes. Real tools were probed on copies of the fixture under an isolated `/tmp` directory on the host (no `BENCH_HOME` state/config or run directories were touched; temp files removed):

- **SemiBin2 2.2.0 (SPAdes S1)** exits `0` with an empty `output_bins/` and a non-empty `SemiBinRun.log` containing `Number of bins prior to reclustering: 0`, `WARNING: No bins were created. Please check your input data.`, `Number of bins after reclustering: 0`, and `Binning finished`. The rule now accepts only this exact log-evidence/structure and publishes the real log plus `log/<prefix>.zero_bins.txt`; missing log/structure, unexpected files, or any nonzero exit still fail closed.
- **MaxBin2 2.2.7 (SPAdes S1)** aborts with `Marker gene search reveals that the dataset cannot be binned (the medium of marker gene number <= 1). Program stop.` on stdout and in `<prefix>.log`, with exit `127` in the host engine checkpoint (`255` for a direct `run_MaxBin.pl` invocation, matching upstream `exit(-1)`); it produces only an empty `.tooshort`, no `.noclass`/`.summary`/`.marker`, and no bin FASTA. The rule now accepts only exit `127`/`255` + the exact upstream message on both stdout and log + no partial outputs, emitting explicit empty `noclass`/`tooshort` artifacts, an explanatory summary, and a `discarded/<prefix>.zero_bins.txt` marker; any other exit/message/missing log/partial output fails closed.
- **CONCOCT 1.1.0 (cutup/extract):** `cut_up_fasta.py` on an empty FASTA exits `0` with empty `.fasta`/`.bed`; `merge_cutup_clustering.py` on a header-only CSV emits the header only, and `extract_fasta_bins.py` exits `0` writing zero `.fa` files. Both are accepted as verified zero-bin outcomes with empty declared outputs + `zero_bins.txt` markers; rows present but zero bins still fails closed.
- **MetaBinner:** `create_metabinner_bins.py` on an empty membership table exits `0`, creates no bins, and places all 18 fixture contigs in the unbinned archive; the bins rule accepts this only when the helper accounts for contigs in unbinned/tooShort. The run rule accepts an empty `metabinner_result.tsv` only when `run_metabinner.sh` exits `0` and prints the exact `Binning Finished!` line.
- **Real failures that remain fail-closed (not masked):** COMEBin on this tiny fixture exits `0` from `run_comebin.sh` but produces no `comebin_res_bins`/`comebin_res.tsv` (log: `Seed_num: 0`, `Missing quality table...`; CheckM `FileNotFoundError`); MetaBinner's `run_metabinner.sh` exits `1` with `FileNotFoundError` on missing `partial_seed_*` directories because no marker seeds were found; MetaBAT2 2.17 did not finish within a 420 s probe timeout (and 120 s without `--unbinned`), leaving only an empty `tooShort`. The rules fail closed on these missing outputs/partials and report them as residual upstream/tiny-fixture issues.

The remaining when-gated branches are statically verified: `validate` + `lint` + `dry-run` confirm each gate activates exactly its own branch with the default plan unchanged (see the gated-branches table). For the paths hardened in the 2026-12-19 audit (04_binning, 05_binqc, alignment, Prodigal, PROKKA, GTDB-Tk classify/db-prep/summary, wired config knobs), runtime branch behaviour is also covered by the executed boundary-stub suite above.

**Live queue** — the branches ported in the catalog truthification wave (2026-08-27) needed real databases for live verification; results after the box-queue live-testing campaign (2026-09, bioinfo-wsx):

| Toggle | Needs | Status |
|---|---|---|
| `run_checkm2=true` + `checkm2_db` | CheckM2 database v4 (`checkm2 database --download`, ~10 GB .dmnd) | ✅ live-verified (md5-checked download; see the PASS row above) |
| `run_gunc=true` + `gunc_db` | GUNC reference database (`gunc download_db`, ~21 GB) | ✅ live-verified — `gunc run` + `merge_checkm` on the cluster fixtures (issue #11) |
| `cat_db=...` | CAT-nr database (CAT_pack download + prepare, ~35 GB) | ✅ live-verified — 92G GTDB CAT pack, `Done: 8 succeeded, 20 skipped, 0 failed`, zero-bin contract confirmed (issue #12) |
| `run_virus_identification=true` + `genomad_db` | geNomad database (`genomad download-database`, ~10 GB) | ✅ live-verified — real 25G db, `Done: 1 succeeded, 9 skipped, 0 failed`, NODE_12 (5055bp, DTR, score 0.7756) identified; `_summary/` nested outputs (issue #13, PR #33) |
| `metaeuk_mmseqs_db=...` | MMseqs protein database (e.g. the UniRef90 build for MetaEuk; archive or directory) | ✅ live-verified — MMseqs DB built from real Prodigal proteins, `Done: 8 succeeded, 23 skipped, 0 failed`, db fallback detection + zero-bin guard exercised, 32 outputs verified |

The remaining gated branches are statically verified only (validate + lint + dry-run per gate).

## License

Apache-2.0 for this workflow (see [LICENSE](LICENSE)). This port is derived from [nf-core/mag](https://github.com/nf-core/mag) under the MIT license — the upstream LICENSE is included verbatim in [LICENSE.upstream](LICENSE.upstream); see [NOTICE.md](NOTICE.md) for attribution.

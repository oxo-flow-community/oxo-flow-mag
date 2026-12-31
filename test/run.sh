#!/usr/bin/env bash
# Acceptance test for the oxo-flow-mag port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
#
# Two layers, both offline:
#   1. static acceptance (validate + lint + dry-run + debug + gated plan checks)
#   2. executed deterministic boundary-stub shell tests for the real rendered
#      rule shells (tool failure injection, stale/rerun cleanup, zero-input
#      honest paths, wired config knobs, sheet branches, mutations) plus an
#      env-pin/container-directive audit.
# An `oxo-flow run` end-to-end execution is still not performed here: it needs
# the per-tool conda environments and the one-time ALE source build (and the
# GTDB-Tk database only when run_gtdbtk=true; see README).
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
export OXO

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs (CI-fresh clones are unaffected) — start every suite
# from a clean slate, but preserve and restore any pre-existing user outputs
# (results/.oxo-flow/logs) instead of deleting them.
source test/lib_preserve.sh
TMP_TEST_FILES=()
# Dry-run plan output is scratch: stage it under one mktemp directory that
# the EXIT trap removes, instead of leaving plan files directly in /tmp.
DRYRUN_DIR="$(mktemp -d "${TMPDIR:-/tmp}/oxo-mag-dryrun.XXXXXX")"
cleanup_on_exit() {
    local rc=$?
    local f
    local restore_rc=0
    if [ "${#TMP_TEST_FILES[@]}" -gt 0 ]; then
        for f in "${TMP_TEST_FILES[@]}"; do rm -f -- "$f"; done
    fi
    if [ -n "${DRYRUN_DIR:-}" ]; then
        chmod -R u+rwX "$DRYRUN_DIR" 2>/dev/null || true
        rm -rf -- "$DRYRUN_DIR"
    fi
    restore_outputs || restore_rc=$?
    if [ "$restore_rc" -ne 0 ]; then
        echo "ERROR: test/run.sh cleanup could not restore all pre-existing outputs (restore rc=$restore_rc); backup retained at ${OXO_PRESERVE_BACKUP:-unknown}" >&2
        if [ "$rc" -eq 0 ]; then
            exit "$restore_rc"
        fi
    fi
    exit "$rc"
}
# Arm restoration before preserve_outputs: if a later path fails to move,
# the trap restores the paths already backed up. The array guard above is
# required under bash 3.2, where expanding an empty array with set -u
# aborts the trap before restore_outputs can run.
trap cleanup_on_exit EXIT
preserve_outputs results .oxo-flow logs
rm -rf results .oxo-flow logs

echo "==> test-script output preservation self-test"
bash test/preserve_outputs_test.sh

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# oxo-flow 0.20+ prints the Plan headline to stderr; capture both streams
"$OXO" dry-run main.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-$$.txt" 2>&1
grep -q "Plan: would run:" "$DRYRUN_DIR/oxo-dryrun-$$.txt"
if grep -q "optional inputs missing" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "default plan: optional-any rules skipped (oxo-flow #1667 boundary regression)"; exit 1
fi
for required in spades_cohort_S1 megahit_cohort_S1 phix_align_cohort_S1 multiqc; do
    grep -qE "^[[:space:]]*[0-9]+\. ${required}[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt" \
        || { echo "default plan: ${required} not scheduled"; exit 1; }
done

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow 2>&1 | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> BigMAG branch: dry-run with generate_bigmag_file + run_gunc + run_checkm2"
# Upstream PREPARE_BIGMAG_SUMMARY (mag.nf:574-579) is gated on
# params.generate_bigmag_file and consumes BIN_SUMMARY.out.summary +
# BIN_QC.out.gunc_summary. Its setup validation (main.nf:418-420) errors
# unless --run_checkm2 and --run_gunc are set and BINQC/GTDB-Tk/QUAST/BUSCO
# are not skipped. The port keeps BUSCO/QUAST/BINQC always on and gates
# GTDB-Tk on run_gtdbtk (default false), so this branch flip enables
# run_gtdbtk + gtdb_db alongside the two GUNC/CheckM2 inputs; run_checkm is
# not required by upstream either.
bigmag_db=$(mktemp -d)
mkdir -p "$bigmag_db/cat_db" "$bigmag_db/gtdb_db"
sed -e 's/^generate_bigmag_file = false$/generate_bigmag_file = true/' \
    -e 's/^run_gunc = false$/run_gunc = true/' \
    -e 's/^run_checkm = false$/run_checkm = true/' \
    -e 's/^run_checkm2 = false$/run_checkm2 = true/' \
    -e 's/^run_gtdbtk = false$/run_gtdbtk = true/' \
    -e "s|^gtdb_db = \"\"\$|gtdb_db = \"$bigmag_db/gtdb_db\"|" \
    -e "s|^cat_db = \"\"\$|cat_db = \"$bigmag_db/cat_db\"|" \
    main.oxoflow > .bigmag-test-tmp.oxoflow
grep -q '^generate_bigmag_file = true$' .bigmag-test-tmp.oxoflow
grep -q '^run_gunc = true$' .bigmag-test-tmp.oxoflow
grep -q '^run_checkm = true$' .bigmag-test-tmp.oxoflow
grep -q '^run_checkm2 = true$' .bigmag-test-tmp.oxoflow
grep -q '^run_gtdbtk = true$' .bigmag-test-tmp.oxoflow
grep -q "^gtdb_db = \"$bigmag_db/gtdb_db\"$" .bigmag-test-tmp.oxoflow
grep -q "^cat_db = \"$bigmag_db/cat_db\"$" .bigmag-test-tmp.oxoflow
TMP_TEST_FILES+=(".bigmag-test-tmp.oxoflow")
"$OXO" dry-run .bigmag-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-bigmag-$$.txt" 2>&1
# Plan lines are plain rule names (no module prefix in this port)
grep -qE "^[[:space:]]*[0-9]+\. bigmag_summary[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-bigmag-$$.txt" \
    || { echo "BigMAG branch: bigmag_summary not scheduled"; cat "$DRYRUN_DIR/oxo-dryrun-bigmag-$$.txt"; exit 1; }
if grep -qE "^[[:space:]]*[0-9]+\. bigmag_summary[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "BigMAG branch: bigmag_summary scheduled with default config"; exit 1
fi
rm -f .bigmag-test-tmp.oxoflow
rm -rf "$bigmag_db"
echo "  bigmag_summary on when generate_bigmag_file + run_gtdbtk + run_gunc + run_checkm2 are set; off by default"

echo "==> Long-read QC branch: dry-run with long_reads + long_reads_qc"
# Upstream LONGREAD_PREPROCESSING (subworkflows/local/preprocessing_longread):
# NanoPlot (raw) -> adapter trimming (Porechop/Porechop-ABI, ONT) -> NanoLyse
# (unless lambda-removal is chopper's job) -> filtering (Filtlong|Nanoq|Chopper
# per longread_filtering_tool) -> host removal (host_fasta) -> NanoPlot
# (filtered). Defaults mirrored from upstream nextflow.config:
# longread_adaptertrimming_tool = porechop_abi, longread_filtering_tool =
# chopper. The port gates the whole chain on config.long_reads_qc.
sed -e 's|^long_reads = ""$|long_reads = "test/fixtures/longreads_IL1.fastq.gz"|' \
    -e 's|^long_reads_qc = false$|long_reads_qc = true|' \
    main.oxoflow > .lrqc-test-tmp.oxoflow
grep -q '^long_reads = "test/fixtures/longreads_IL1.fastq.gz"' .lrqc-test-tmp.oxoflow
grep -q '^long_reads_qc = true' .lrqc-test-tmp.oxoflow
TMP_TEST_FILES+=(".lrqc-test-tmp.oxoflow")
"$OXO" dry-run .lrqc-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt" 2>&1
grep -qE "^[[:space:]]*[0-9]+\. nanoplot_raw_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt" \
    || { echo "Long-read QC: nanoplot_raw_lr not scheduled"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. porechop_abi_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt" \
    || { echo "Long-read QC: porechop_abi_lr not scheduled (default adaptertrimming_tool)"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. chopper_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt" \
    || { echo "Long-read QC: chopper_lr not scheduled (default filtering_tool)"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. flye_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt" \
    || { echo "Long-read QC: flye_lr not scheduled downstream"; exit 1; }
if grep -qE "^[[:space:]]*[0-9]+\. nanoplot_raw_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "Long-read QC: nanoplot_raw_lr scheduled with default config"; exit 1
fi
if grep -qE "^[[:space:]]*[0-9]+\. porechop_lr[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lrqc-$$.txt"; then
    echo "Long-read QC: porechop_lr scheduled despite porechop_abi default"; exit 1
fi
rm -f .lrqc-test-tmp.oxoflow
echo "  LR QC chain on when long_reads + long_reads_qc are set; off by default"

echo "==> Hybrid assembly + pypolca branches"
# Upstream HYBRID_ASSEMBLY (METASPADESHYBRID, `--meta --nanopore <lr>` /
# `--meta --pacbio <lr>`; skip_spadeshybrid default false upstream — the port
# ships it off, gated like every branch) and PYPOLCA_RUN (--run_pypolca,
# --careful default).
sed -e 's|^long_reads = ""$|long_reads = "test/fixtures/longreads_IL1.fastq.gz"|' \
    -e 's|^skip_spadeshybrid = true$|skip_spadeshybrid = false|' \
    main.oxoflow > .hybrid-test-tmp.oxoflow
TMP_TEST_FILES+=(".hybrid-test-tmp.oxoflow")
"$OXO" dry-run .hybrid-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-hybrid-$$.txt" 2>&1
grep -qE "^[[:space:]]*[0-9]+\. spades_hybrid[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-hybrid-$$.txt" \
    || { echo "hybrid branch: spades_hybrid not scheduled"; exit 1; }
rm -f .hybrid-test-tmp.oxoflow

sed -e 's|^long_reads = ""$|long_reads = "test/fixtures/longreads_IL1.fastq.gz"|' \
    -e 's|^run_pypolca = false$|run_pypolca = true|' \
    main.oxoflow > .pypolca-test-tmp.oxoflow
TMP_TEST_FILES+=(".pypolca-test-tmp.oxoflow")
"$OXO" dry-run .pypolca-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-pypolca-$$.txt" 2>&1
grep -qE "^[[:space:]]*[0-9]+\. pypolca[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-pypolca-$$.txt" \
    || { echo "pypolca branch: pypolca not scheduled"; exit 1; }
rm -f .pypolca-test-tmp.oxoflow
if grep -qE "^[[:space:]]*[0-9]+\. (spades_hybrid|pypolca)[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "hybrid/pypolca branch: rule scheduled with default config"; exit 1
fi
echo "  spades_hybrid (skip_spadeshybrid=false) + pypolca (run_pypolca=true) on when set; off by default"

# MetaEuk branch: dry-run with metaeuk_mmseqs_db set (cat_db precedent: the
# database path is the gate). Assert both per-assembler metaeuk rules schedule
# when the db is set, and nothing metaeuk-related schedules by default.
sed 's|^metaeuk_mmseqs_db = ""$|metaeuk_mmseqs_db = "test/fixtures/fake-mmseqs-db.tar.gz"|'     main.oxoflow > .metaeuk-test-tmp.oxoflow
TMP_TEST_FILES+=(".metaeuk-test-tmp.oxoflow")
grep -q '^metaeuk_mmseqs_db = "test/fixtures/fake-mmseqs-db.tar.gz"$' .metaeuk-test-tmp.oxoflow
"$OXO" dry-run .metaeuk-test-tmp.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-metaeuk-$$.txt" 2>&1
grep -qE "^[[:space:]]*[0-9]+\. metaeuk_spades[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-metaeuk-$$.txt"     || { echo "MetaEuk branch: metaeuk_spades not scheduled"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. metaeuk_megahit[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-metaeuk-$$.txt"     || { echo "MetaEuk branch: metaeuk_megahit not scheduled"; exit 1; }
rm -f .metaeuk-test-tmp.oxoflow
if grep -qE "^[[:space:]]*[0-9]+\. metaeuk_[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "MetaEuk branch: metaeuk rule scheduled with default config"; exit 1
fi
echo "  metaeuk_spades/metaeuk_megahit on when metaeuk_mmseqs_db is set; off by default"

echo "==> Lane-merge branch: dry-run with reads_sheet pointing at the multi-lane sheet"
# Upstream MERGE_LANES (subworkflows/local/preprocessing_shortread):
# lanes are distinct sheet rows (S1_lane1, S1_lane2); after phiX removal,
# CAT_FASTQ concatenates them into the canonical {base}_run1_phix_removed_{
# 1,2} paths (groupTuple + branch reads.size() >= 2). The port instantiates
# concat_lane_mate{1,2} discovery-driven — exactly for lane-named sheet ids —
# and assembly/binning then consume the merged base. The sheet flip also
# needs the sample-group members (the engine treats metadata_file as a
# lookup only). Note the merged base (S1) has NO sheet row: it gets no
# {meta.*} values, so sheet rules prune for it; only the concat rules (which
# bind from the discovered group key) and the paired-end defaults run for it.
sed -e 's|^reads_sheet = ""$|reads_sheet = "test/fixtures/reads_sheet.tsv"|' \
    -e 's|^samples = \["S1", "S2"\]$|samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]|' \
    main.oxoflow > .lane-merge-test-tmp.oxoflow
grep -q '^reads_sheet = "test/fixtures/reads_sheet.tsv"$' .lane-merge-test-tmp.oxoflow
grep -q '^samples = \["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"\]$' .lane-merge-test-tmp.oxoflow
TMP_TEST_FILES+=(".lane-merge-test-tmp.oxoflow")
"$OXO" dry-run .lane-merge-test-tmp.oxoflow --samples S1,S2,SE1,IL1,S1_lane1,S1_lane2 > "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt" 2>&1
if grep -q "optional inputs missing" "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt"; then
    echo "Lane merge: optional-any rules skipped (oxo-flow #1667 boundary regression)"; exit 1
fi
grep -qE "^[[:space:]]*[0-9]+\. concat_lane_mate1_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt" \
    || { echo "Lane merge: concat_lane_mate1_S1 not scheduled"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. concat_lane_mate2_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt" \
    || { echo "Lane merge: concat_lane_mate2_S1 not scheduled"; exit 1; }
# merged-base assertions: S1 has NO sheet row (its lanes do), so {meta.*}
# renders '' and the `|| {meta.reads_1} == ''` disjunct schedules the merged
# base on the concatenated canonical paths. Bare rule names (trailing space)
# keep per-lane instances from satisfying the match.
grep -qE "^[[:space:]]*[0-9]+\. spades_cohort_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt" \
    || { echo "Lane merge: merged-base assembly (spades_cohort_S1) not scheduled"; exit 1; }
grep -qE "^[[:space:]]*[0-9]+\. bowtie2_align_megahit_sheet_cohort_S1[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-lanemerge-$$.txt" \
    || { echo "Lane merge: merged-base align (bowtie2_align_megahit_sheet_cohort_S1) not scheduled"; exit 1; }
if grep -qE "^[[:space:]]*[0-9]+\. concat_lane_mate[12]_[^ ]*[[:space:]]+\[(run|RUN)(:[^]]*)?\]" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
    echo "Lane merge: concat_lane_mate scheduled with default config"; exit 1
fi
rm -f .lane-merge-test-tmp.oxoflow
echo "  concat_lane_mate{1,2} instantiate for lane-named sheet ids; off by default"

echo "==> fixture integrity (FASTQ pairs/lanes/interleaving, markers, sheet, reproducibility)"
python3 -B test/fixture_integrity.py

echo "==> env-pin and container-directive audit"
python3 -B test/env_pin_audit.py

echo "==> ALE build script tests (env-name derivation, fail-closed resolution, isolated offline build)"
python3 -B test/build_ale_test.py

echo "==> usability documentation/metadata consistency guards"
python3 -B test/usability_docs_test.py

echo "==> executed boundary-stub tests (binning, bowtie2, prodigal, BUSCO, QUAST)"
python3 -B test/boundary_tests.py

echo "==> executed knob / sheet-branch / mutation tests and rendered-shell syntax"
python3 -B test/boundary_knobs.py

echo "==> G2 branch regression tests (prefix globs, lanes, long-reads, pyDamage, MetaEuk/geNomad/CAT, DAS Tool, strict shells)"
python3 -B test/g2_audit_tests.py

echo "==> G2 long-read branch tests (assemblers, minimap2, depths, three binners, QC tools)"
python3 -B test/g2_longread_branch_tests.py

echo "==> G2 auxiliary branch tests (MMseqs/geNomad DB, CAT aux, DAS all binners, fastp sheet, bin_summary)"
python3 -B test/g2_other_branch_tests.py

echo "==> G2 residual preprocessing/assembly branch tests (bbnorm, adapters, host removal, bigmag, hybrid, pypolca)"
python3 -B test/g2_preprocessing_branch_tests.py

echo "==> G2 Tiara/ancient-DNA/wiring tests (Tiara, ancient DNA, SPAdesHybrid/pypolca DAG)"
python3 -B test/g2_tiara_ancient_tests.py

echo "==> branch coverage phase 1 (FASTQC, CAT_FASTQ lanes, sheet SPAdes/MEGAHIT, GUNZIP, bowtie2 build, quast_megahit)"
python3 -B test/branch_coverage_phase1_tests.py

echo "==> optional-any plan boundary, bbnorm twins, anchor mutation tests"
python3 -B test/audit_2026_12_22_tests.py

echo "==> pinned-engine shell validation (all rendered rule shells)"
python3 -B test/engine_shell_validation.py

echo "PASS (static acceptance + gated flips + fixture integrity + executed boundary/knob/G2/mutation tests + env-pin audit + ALE build and preservation tests)"

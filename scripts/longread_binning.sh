#!/usr/bin/env bash
# Long-read binning driver for oxo-flow-mag (upstream binning_longread).
# Usage:
#   longread_binning.sh BINNER ASSEMBLER ASSEMBLY_FNA[.gz] COVERAGE \
#       OUT_BINS OUT_UNBINNED THREADS MIN_CONTIG SEED \
#       [CONCOCT_CHUNKSIZE CONCOCT_OVERLAP CONCOCT_DONOTCONCATLAST]
# COVERAGE is a jgi depth table for MetaBAT2/MaxBin2, or the sorted BAM for CONCOCT.
# The optional last three arguments mirror config.bin_concoct_* for CONCOCT.
set -euo pipefail

if [ "$#" -ne 9 ] && [ "$#" -ne 12 ]; then
    echo "longread_binning: expected 9 or 12 arguments, got $#" 1>&2
    exit 2
fi

BINNER=$1
ASSEMBLER=$2
ASSEMBLY=$3
COVERAGE=$4
OUT_BINS=$5
OUT_UNBINNED=$6
THREADS=$7
MIN_CONTIG=$8
SEED=$9
CONCOCT_CHUNKSIZE=${10:-10000}
CONCOCT_OVERLAP=${11:-0}
CONCOCT_DONOTCONCATLAST=${12:-false}

case "$BINNER" in
    metabat2) LABEL=MetaBAT2 ;;
    maxbin2) LABEL=MaxBin2 ;;
    concoct) LABEL=CONCOCT ;;
    *) echo "longread_binning: unsupported binner '$BINNER'" 1>&2; exit 2 ;;
esac
case "$ASSEMBLER" in
    FLYE|METAMDBG) ;;
    *) echo "longread_binning: unsupported assembler '$ASSEMBLER'" 1>&2; exit 2 ;;
esac
PREFIX="${ASSEMBLER}-${LABEL}-longreads"

[ -n "$OUT_BINS" ] && [ -n "$OUT_UNBINNED" ] || {
    echo "longread_binning: empty output directory argument" 1>&2
    exit 2
}
# Clear stale published outputs before doing any work so any failed rerun
# (including missing-input failures) cannot leave stale bins/unbinned outputs.
rm -rf -- "$OUT_BINS" "$OUT_UNBINNED"

[ -s "$ASSEMBLY" ] || { echo "$BINNER: missing/empty assembly $ASSEMBLY" 1>&2; exit 1; }
[ -s "$COVERAGE" ] || { echo "$BINNER: missing/empty coverage input $COVERAGE" 1>&2; exit 1; }

scratch=$(mktemp -d "${TMPDIR:-/tmp}/oxo-mag-longread-binning-${BINNER}-XXXXXX")
cleanup_scratch() { rm -rf -- "$scratch"; }
trap cleanup_scratch EXIT
cd "$scratch"

case "$ASSEMBLY" in
    *.gz) gzip -cdf "$ASSEMBLY" > contigs.fa ;;
    *) cp "$ASSEMBLY" contigs.fa ;;
esac
[ -s contigs.fa ] || { echo "$BINNER: empty decompressed assembly" 1>&2; exit 1; }
grep -q '^>' contigs.fa || { echo "$BINNER: assembly has no FASTA records" 1>&2; exit 1; }
n_input=$(grep -c '^>' contigs.fa)
[ "$n_input" -gt 0 ] || { echo "$BINNER: zero input contigs" 1>&2; exit 1; }

awk '/^>/{id=substr($1,2); print id}' contigs.fa | LC_ALL=C sort > input_ids.txt

stage_bins="$scratch/stage_bins"
stage_unbinned="$scratch/stage_unbinned"
mkdir -p "$stage_bins" "$stage_unbinned"
n_bins=0
zero_bins=0
unbinned_sources=""

add_bin() {
    local src=$1
    [ -e "$src" ] || return 0
    [ -s "$src" ] || { echo "$BINNER: empty bin FASTA $src" 1>&2; exit 1; }
    grep -q '^>' "$src" || { echo "$BINNER: bin FASTA has no records: $src" 1>&2; exit 1; }
    n_bins=$((n_bins + 1))
    gzip -n -c "$src" > "$stage_bins/${PREFIX}.${n_bins}.fa.gz"
    gzip -t "$stage_bins/${PREFIX}.${n_bins}.fa.gz"
}

case "$BINNER" in
    metabat2)
        [ -s "$COVERAGE" ] || { echo "metabat2: empty depth table" 1>&2; exit 1; }
        awk 'NR > 1 && NF > 0 {found=1} END {exit(found ? 0 : 1)}' "$COVERAGE" || {
            echo "metabat2: depth table has no contig rows" 1>&2
            exit 1
        }
        mkdir -p tool
        metabat2 \
            -m "$MIN_CONTIG" \
            --unbinned \
            --seed "$SEED" \
            -i contigs.fa \
            -a "$COVERAGE" \
            -t "$THREADS" \
            -o tool/bin
        # Verify all input contigs are accounted for across bins and discarded sets.
        : > accounted_ids.txt
        for f in tool/bin.*.fa; do
            [ -e "$f" ] || continue
            awk '/^>/{id=substr($1,2); print id}' "$f" >> accounted_ids.txt
        done
        LC_ALL=C sort -o accounted_ids.txt accounted_ids.txt
        if ! cmp -s input_ids.txt accounted_ids.txt; then
            echo "metabat2: bin/discarded FASTA names do not account for every input contig" 1>&2
            exit 1
        fi
        for f in tool/bin.*.fa; do
            [ -e "$f" ] || continue
            case "$f" in
                *.unbinned.fa|*.tooShort.fa|*.lowDepth.fa) unbinned_sources="$unbinned_sources $f" ;;
                *) add_bin "$f" ;;
            esac
        done
        if [ "$n_bins" -eq 0 ]; then
            zero_bins=1
            printf '%s\n' "MetaBAT2: 0 bins (tool exited 0; every input contig accounted for in unbinned/tooShort/lowDepth)" \
                > "$stage_unbinned/${PREFIX}.zero_bins.txt"
        fi
        ;;
    maxbin2)
        awk 'NR > 1 && NF > 0 {found=1} END {exit(found ? 0 : 1)}' "$COVERAGE" || {
            echo "maxbin2: depth table has no contig rows" 1>&2
            exit 1
        }
        # Upstream CONVERT_DEPTHS turns the jgi depth table into a headerless
        # two-column abundance file (contig id, per-read-set depth) for MaxBin2.
        depth_col=$(awk 'NR == 1 { for (i = 1; i <= NF; i++) if ($i ~ /\.bam$/) { print i; exit } }' "$COVERAGE")
        [ -n "$depth_col" ] || {
            echo "maxbin2: depth table has no .bam depth column" 1>&2
            exit 1
        }
        awk -v col="$depth_col" 'NR > 1 && NF > 0 { print $1 "\t" $col }' "$COVERAGE" > abundance.abund
        [ -s abundance.abund ] || { echo "maxbin2: empty converted abundance table" 1>&2; exit 1; }
        awk 'NF != 2 { bad=1 } END { exit(bad ? 1 : 0) }' abundance.abund || {
            echo "maxbin2: converted abundance table is not two-column" 1>&2
            exit 1
        }
        mkdir -p tool
        set +e
        run_MaxBin.pl \
            -contig contigs.fa \
            -abund abundance.abund \
            -out tool/bin \
            -thread "$THREADS" \
            > tool/stdout.log 2>&1
        rc=$?
        set -e
        UNBINNABLE="Marker gene search reveals that the dataset cannot be binned (the medium of marker gene number <= 1). Program stop."
        if [ "$rc" -ne 0 ]; then
            if [ "$rc" -eq 127 ] || [ "$rc" -eq 255 ] || [ "$rc" -eq 1 ]; then
                if grep -Fq "$UNBINNABLE" tool/stdout.log 2>/dev/null || {
                    [ -f tool/bin.log ] && grep -Fq "$UNBINNABLE" tool/bin.log;
                }; then
                    if ls tool/bin.*.fasta >/dev/null 2>&1; then
                        echo "maxbin2: unbinnable message accompanied by partial bin FASTA" 1>&2
                        exit 1
                    fi
                    zero_bins=1
                    printf '%s\n' "MaxBin2: 0 bins (tool reported the documented unbinnable outcome)" \
                        > "$stage_unbinned/${PREFIX}.zero_bins.txt"
                else
                    echo "maxbin2: run_MaxBin.pl failed (exit $rc)" 1>&2
                    cat tool/stdout.log >&2 || true
                    exit 1
                fi
            else
                echo "maxbin2: run_MaxBin.pl failed (exit $rc)" 1>&2
                cat tool/stdout.log >&2 || true
                exit 1
            fi
        fi
        if [ "$zero_bins" -eq 0 ]; then
            : > accounted_ids.txt
            for f in tool/bin.*.fasta tool/bin.noclass tool/bin.tooshort; do
                [ -e "$f" ] || continue
                [ -s "$f" ] || continue
                awk '/^>/{id=substr($1,2); print id}' "$f" >> accounted_ids.txt
            done
            LC_ALL=C sort -o accounted_ids.txt accounted_ids.txt
            if ! cmp -s input_ids.txt accounted_ids.txt; then
                echo "maxbin2: bin/noclass/tooshort FASTA names do not account for every input contig" 1>&2
                exit 1
            fi
            for f in tool/bin.*.fasta; do
                [ -e "$f" ] || continue
                add_bin "$f"
            done
            for f in tool/bin.noclass tool/bin.tooshort; do
                if [ -s "$f" ]; then unbinned_sources="$unbinned_sources $f"; fi
            done
            if [ "$n_bins" -eq 0 ]; then
                [ -s tool/bin.log ] || { echo "maxbin2: zero bins without a tool log" 1>&2; exit 1; }
                zero_bins=1
                printf '%s\n' "MaxBin2: 0 bins (tool exited 0 with zero bin FASTA and a non-empty log)" \
                    > "$stage_unbinned/${PREFIX}.zero_bins.txt"
            fi
        fi
        ;;
    concoct)
        mkdir -p tool/extracted
        merge_last_args=""
        if [ "$CONCOCT_DONOTCONCATLAST" != "true" ]; then
            merge_last_args="--merge_last"
        fi
        cut_up_fasta.py contigs.fa -c "$CONCOCT_CHUNKSIZE" -o "$CONCOCT_OVERLAP" $merge_last_args -b cutup.bed > cutup.fa
        [ -s cutup.fa ] || { echo "concoct: empty cut-up FASTA" 1>&2; exit 1; }
        concoct_coverage_table.py cutup.bed "$COVERAGE" > coverage.tsv
        [ -s coverage.tsv ] || { echo "concoct: empty coverage table" 1>&2; exit 1; }
        concoct \
            --threads "$THREADS" \
            --composition_file cutup.fa \
            --coverage_file coverage.tsv \
            -b tool/clustering
        [ -s tool/clustering_clustering_gt1000.csv ] || { echo "concoct: missing clustering CSV" 1>&2; exit 1; }
        merge_cutup_clustering.py tool/clustering_clustering_gt1000.csv > merged.csv
        header=$(head -n 1 merged.csv | tr -d '\r')
        [ "$header" = "contig_id,cluster_id" ] || { echo "concoct: invalid merged clustering header: $header" 1>&2; exit 1; }
        n_rows=$(awk 'NR > 1 && $0 !~ /^[[:space:]]*$/ {n++} END {print n+0}' merged.csv)
        extract_fasta_bins.py contigs.fa merged.csv --output_path tool/extracted
        for f in tool/extracted/*.fa; do
            [ -e "$f" ] || continue
            add_bin "$f"
        done
        if [ "$n_bins" -eq 0 ]; then
            if [ "$n_rows" -ne 0 ]; then
                echo "concoct: no bins produced despite $n_rows clustering rows" 1>&2
                exit 1
            fi
            zero_bins=1
            printf '%s\n' "CONCOCT: 0 bins (clustering CSV has header and zero rows)" \
                > "$stage_unbinned/${PREFIX}.zero_bins.txt"
        fi
        ;;
esac

# Build a valid unbinned archive (all contigs for zero-bin outcomes, otherwise
# the tool's discarded/unbinned sequences when present, else an empty archive).
if [ "$zero_bins" -eq 1 ]; then
    cp contigs.fa unbinned.fa
else
    : > unbinned.fa
    for f in $unbinned_sources; do
        [ -s "$f" ] || continue
        case "$f" in
            *.gz) gzip -cdf "$f" >> unbinned.fa ;;
            *) cat "$f" >> unbinned.fa ;;
        esac
    done
fi
gzip -n -c unbinned.fa > "$stage_unbinned/${PREFIX}.unbinned.fa.gz"
gzip -t "$stage_unbinned/${PREFIX}.unbinned.fa.gz"
[ -s "$stage_unbinned/${PREFIX}.unbinned.fa.gz" ] || {
    echo "longread_binning: failed to write $PREFIX unbinned archive" 1>&2
    exit 1
}

# All-or-nothing publication of the declared output directories.
rm -rf -- "$OUT_BINS" "$OUT_UNBINNED"
mkdir -p "$OUT_BINS" "$OUT_UNBINNED"
if compgen -G "$stage_bins/*.fa.gz" >/dev/null; then
    mv "$stage_bins"/*.fa.gz "$OUT_BINS/"
fi
mv "$stage_unbinned"/* "$OUT_UNBINNED/"

n_pub=$(find "$OUT_BINS" -maxdepth 1 -type f -name "${PREFIX}.*.fa.gz" | wc -l | tr -d ' ')
[ "$n_pub" -eq "$n_bins" ] || { echo "longread_binning: published bin count mismatch" 1>&2; exit 1; }
[ -s "$OUT_UNBINNED/${PREFIX}.unbinned.fa.gz" ] || { echo "longread_binning: unbinned archive missing" 1>&2; exit 1; }
if [ "$zero_bins" -eq 1 ]; then
    [ "$n_pub" -eq 0 ] || { echo "longread_binning: zero-bin path published bins" 1>&2; exit 1; }
    [ -s "$OUT_UNBINNED/${PREFIX}.zero_bins.txt" ] || { echo "longread_binning: zero-bin marker missing" 1>&2; exit 1; }
else
    [ "$n_pub" -ge 1 ] || { echo "longread_binning: non-zero outcome published no bins" 1>&2; exit 1; }
fi
echo "$BINNER: published $n_pub bin(s) for $PREFIX (zero_bins=$zero_bins)" >&2

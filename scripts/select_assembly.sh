#!/usr/bin/env bash
# Select the assembly FASTA consumed by binning, domain classification and
# DAS Tool refinement (upstream nf-core/mag 5.5.0 workflows/mag.nf:354-366,
# 375-382,419-424).
#
# Usage:
#   select_assembly.sh ANCIENT_DNA SKIP_DAMAGE_CORRECTION ORIGINAL CORRECTED OUT
#
# When ancient_dna=true and skip_ancient_damagecorrection=false, the
# damage-corrected consensus FASTA (BCFTOOLS_CONSENSUS output) replaces the
# original assembly for those downstream stages. Every other configuration
# selects the original assembly. The file is staged next to OUT and moved
# into place only after a non-empty check, so a failed selection can never
# leave a stale output behind.
set -euo pipefail

if [ "$#" -ne 5 ]; then
    echo "select_assembly: expected 5 arguments, got $#" 1>&2
    exit 2
fi

ancient_dna=$1
skip_damage_correction=$2
original=$3
corrected=$4
out=$5

case "$ancient_dna" in
    true|false) ;;
    *)
        echo "select_assembly: invalid ancient_dna flag: $ancient_dna" 1>&2
        exit 2
        ;;
esac
case "$skip_damage_correction" in
    true|false) ;;
    *)
        echo "select_assembly: invalid skip_ancient_damagecorrection flag: $skip_damage_correction" 1>&2
        exit 2
        ;;
esac

if [ "$ancient_dna" = "true" ] && [ "$skip_damage_correction" != "true" ]; then
    source_fasta=$corrected
    source_label="damage-corrected consensus"
else
    source_fasta=$original
    source_label="assembled contigs"
fi

[ -f "$source_fasta" ] && [ -s "$source_fasta" ] || {
    echo "select_assembly: missing/empty $source_label FASTA: $source_fasta" 1>&2
    exit 1
}
# Fail closed on a non-FASTA payload.
grep -q '^>' "$source_fasta" || {
    echo "select_assembly: $source_label input has no FASTA records: $source_fasta" 1>&2
    exit 1
}

out_dir=$(dirname "$out")
mkdir -p "$out_dir"
scratch=$(mktemp -d "${TMPDIR:-/tmp}/oxo-mag-select-assembly-XXXXXX")
cleanup_scratch() {
    if [ -n "${scratch:-}" ] && [ -d "$scratch" ]; then
        rm -rf -- "$scratch"
    fi
}
trap cleanup_scratch EXIT

staged="$scratch/$(basename "$out")"
cp -- "$source_fasta" "$staged"
[ -s "$staged" ] || {
    echo "select_assembly: staged copy is empty: $staged" 1>&2
    exit 1
}
mv -f -- "$staged" "$out"
[ -s "$out" ] || {
    echo "select_assembly: published output is missing/empty: $out" 1>&2
    exit 1
}

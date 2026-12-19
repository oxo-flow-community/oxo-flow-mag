#!/usr/bin/env bash
# Build the reads-sheet test fixtures: 1 PE + 1 SE + 1 interleaved sample +
# a two-lane merged base (S1_lane1/S1_lane2, base S1 — see main.oxoflow
# multi-lane merging), all derived from the repo's tiny raw fixtures.
# The Python helper splits complete FASTQ records, alternates R1/R2 per pair
# for fastp --interleaved_in, and writes repo-relative sheet paths.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 -B test/make_sheet_fixtures.py
cat test/fixtures/reads_sheet.tsv

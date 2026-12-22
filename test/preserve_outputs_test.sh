#!/usr/bin/env bash
# Safety tests for test/lib_preserve.sh and its wiring in test/run.sh.
# Verifies that running the acceptance suite never destroys pre-existing
# results/, .oxo-flow/ or logs/ directories: they are moved aside before the
# clean-tree cleanup and restored on exit (including on failure).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LIB="$ROOT/test/lib_preserve.sh"
RUN="$ROOT/test/run.sh"
SANDBOX="$(mktemp -d "${TMPDIR:-/tmp}/oxo-preserve-test.XXXXXX")"
cleanup() { rm -rf -- "$SANDBOX"; }
trap cleanup EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }

# 1. Static wiring: run.sh sources the library, preserves before the first
#    destructive cleanup, and restores through an EXIT trap.
grep -q 'test/lib_preserve.sh' "$RUN" || fail "run.sh does not source test/lib_preserve.sh"
preserve_line=$(grep -nE '^ *preserve_outputs ' "$RUN" | head -n1 | cut -d: -f1 || true)
[ -n "$preserve_line" ] || fail "run.sh does not call preserve_outputs"
first_rm=$(grep -nE '^ *rm +-rf .*(results|\.oxo-flow|logs)' "$RUN" | head -n1 | cut -d: -f1 || true)
[ -n "$first_rm" ] || fail "run.sh no longer has a results/.oxo-flow/logs cleanup to guard"
[ "$preserve_line" -lt "$first_rm" ] || fail "preserve_outputs (line $preserve_line) must precede cleanup (line $first_rm)"
grep -qE 'preserve_outputs +results +\.oxo-flow +logs' "$RUN" \
    || fail "run.sh must preserve results, .oxo-flow and logs"
grep -q 'restore_outputs' "$RUN" || fail "run.sh does not call restore_outputs"
grep -qE 'trap .*EXIT' "$RUN" || fail "run.sh has no EXIT trap for restore_outputs"

# 2. Unit: preserve moves dirs aside; restore brings originals back and
#    removes test outputs written in the meantime.
work="$SANDBOX/env1"
mkdir -p "$work/results/sub" "$work/.oxo-flow" "$work/logs"
printf 'keep-a\n' > "$work/results/sub/out.txt"
printf 'keep-b\n' > "$work/.oxo-flow/state.json"
printf 'keep-c\n' > "$work/logs/run.log"
(
    cd "$work"
    source "$LIB"
    preserve_outputs results .oxo-flow logs
    [ ! -e results ] || exit 1
    [ ! -e .oxo-flow ] || exit 1
    [ ! -e logs ] || exit 1
    mkdir -p results .oxo-flow logs
    printf 'new\n' > results/new.txt
    restore_outputs
    [ "$(cat results/sub/out.txt)" = "keep-a" ] || exit 1
    [ "$(cat .oxo-flow/state.json)" = "keep-b" ] || exit 1
    [ "$(cat logs/run.log)" = "keep-c" ] || exit 1
    [ ! -e results/new.txt ] || exit 1
    [ -z "$OXO_PRESERVE_BACKUP" ] || exit 1
) || fail "preserve/restore did not round-trip sentinel outputs"
if find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory left behind after restore"
fi

# 3. Missing paths are a no-op and leave no backup directory.
work2="$SANDBOX/env2"
mkdir -p "$work2"
(
    cd "$work2"
    source "$LIB"
    preserve_outputs results .oxo-flow logs
    restore_outputs
    [ -z "$OXO_PRESERVE_BACKUP" ] || exit 1
) || fail "missing-path preserve/restore failed"
if find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "backup directory created for absent outputs"
fi

# 4. A failing test still restores original outputs and preserves exit status.
work3="$SANDBOX/env3"
mkdir -p "$work3/results"
printf 'original\n' > "$work3/results/keep.txt"
set +e
(
    cd "$work3"
    source "$LIB"
    preserve_outputs results
    cleanup_exit() { local rc=$?; restore_outputs || true; exit "$rc"; }
    trap cleanup_exit EXIT
    mkdir -p results
    printf 'partial\n' > results/partial.txt
    exit 7
)
rc=$?
set -e
[ "$rc" -eq 7 ] || fail "failure status not preserved through restore trap (got $rc)"
[ "$(cat "$work3/results/keep.txt")" = "original" ] || fail "original output not restored on failure"
[ ! -e "$work3/results/partial.txt" ] || fail "partial test output survived restore on failure"

# 5. Symlinked output paths are preserved too.
work4="$SANDBOX/env4"
mkdir -p "$work4/target"
printf 'linked\n' > "$work4/target/file.txt"
ln -s target "$work4/results"
(
    cd "$work4"
    source "$LIB"
    preserve_outputs results
    [ ! -e results ] || exit 1
    restore_outputs
    [ -L results ] || exit 1
    [ "$(cat results/file.txt)" = "linked" ] || exit 1
) || fail "symlinked output directory not preserved/restored"

echo "PASS preserve_outputs: run.sh preserves results/.oxo-flow/logs before cleanup and restores them on exit/failure"

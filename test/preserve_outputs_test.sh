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
trap_line=$(grep -nE '^ *trap +cleanup_on_exit +EXIT' "$RUN" | head -n1 | cut -d: -f1 || true)
[ -n "$trap_line" ] || fail "run.sh does not trap cleanup_on_exit EXIT"
[ "$trap_line" -lt "$preserve_line" ] \
    || fail "EXIT trap (line $trap_line) must be armed before preserve_outputs (line $preserve_line)"
grep -qE '\$\{#TMP_TEST_FILES\[@\]\}.*-gt +0|TMP_TEST_FILES\[@\]\+' "$RUN" \
    || fail "run.sh must guard empty TMP_TEST_FILES expansion (bash 3.2 set -u)"
grep -qE '\$\{#OXO_PRESERVE_PATHS\[@\]\}.*-gt +0|OXO_PRESERVE_PATHS\[@\]\+' "$LIB" \
    || fail "lib_preserve.sh must guard empty OXO_PRESERVE_PATHS expansion (bash 3.2 set -u)"
if grep -qE 'restore_outputs *\|\| *true' "$RUN"; then
    fail "run.sh must not swallow restore_outputs failures with '|| true'"
fi
grep -q 'backup preserved' "$RUN" \
    || fail "run.sh cleanup must report a preserved backup when restore fails"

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

# 6. Real run.sh early-failure preservation test (not just the library).
#    Executes the actual test/run.sh in a sandbox copy with a failing engine
#    (fails at validate, before any test files exist) and checks all
#    pre-existing outputs are restored. Run with /bin/bash (3.2 on macOS)
#    when available to exercise the bash-3.2 empty-array behaviour.
CHILD_BASH=/bin/bash
[ -x "$CHILD_BASH" ] || CHILD_BASH=bash
make_child_repo() {
    local dir="$1"
    mkdir -p "$dir/test"
    cp "$RUN" "$dir/test/run.sh"
    cp "$LIB" "$dir/test/lib_preserve.sh"
    printf '#!/usr/bin/env bash\nexit 0\n' > "$dir/test/preserve_outputs_test.sh"
    chmod +x "$dir/test/run.sh" "$dir/test/preserve_outputs_test.sh"
    : > "$dir/main.oxoflow"
    mkdir -p "$dir/results/sub" "$dir/.oxo-flow" "$dir/logs"
    printf 'keep-a\n' > "$dir/results/sub/sentinel.txt"
    printf 'keep-b\n' > "$dir/.oxo-flow/state.json"
    printf 'keep-c\n' > "$dir/logs/keep.log"
}
early="$SANDBOX/early"
make_child_repo "$early"
set +e
early_err=$(cd "$early" && OXO=/usr/bin/false "$CHILD_BASH" test/run.sh 2>&1)
early_rc=$?
set -e
[ "$early_rc" -ne 0 ] || fail "early-failure run.sh unexpectedly succeeded"
case "$early_err" in
    *"unbound variable"*) fail "run.sh early-failure trap hit unbound variable: $early_err" ;;
esac
[ "$(cat "$early/results/sub/sentinel.txt" 2>/dev/null)" = "keep-a" ] \
    || fail "early-failure run.sh did not restore results/sub/sentinel.txt"
[ "$(cat "$early/.oxo-flow/state.json" 2>/dev/null)" = "keep-b" ] \
    || fail "early-failure run.sh did not restore .oxo-flow/state.json"
[ "$(cat "$early/logs/keep.log" 2>/dev/null)" = "keep-c" ] \
    || fail "early-failure run.sh did not restore logs/keep.log"
if find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "early-failure run.sh left a backup directory behind"
fi

# 7. Ordering test: trap armed before preserve_outputs. Force preserve_outputs
#    to fail on the last path (logs) after earlier paths were moved; the EXIT
#    trap must still restore those earlier paths, and logs must stay intact.
REAL_MV=$(command -v mv)
REAL_CP=$(command -v cp)
write_fail_shim() {
    local shimdir="$1" fail_name="$2"
    mkdir -p "$shimdir"
    for tool in mv cp; do
        if [ "$tool" = mv ]; then real="$REAL_MV"; else real="$REAL_CP"; fi
        {
            printf '%s\n' '#!/usr/bin/env bash' 'last=""' 'for arg in "$@"; do last="$arg"; done'
            printf 'case "$last" in */%s) exit 1;; esac\n' "$fail_name"
            printf 'exec "%s" "$@"\n' "$real"
        } > "$shimdir/$tool"
        chmod +x "$shimdir/$tool"
    done
}
partial="$SANDBOX/partial"
make_child_repo "$partial"
write_fail_shim "$SANDBOX/shim-logs" logs
set +e
partial_err=$(cd "$partial" && PATH="$SANDBOX/shim-logs:$PATH" OXO=/usr/bin/false "$CHILD_BASH" test/run.sh 2>&1)
partial_rc=$?
set -e
[ "$partial_rc" -ne 0 ] || fail "partial-preserve failure run.sh unexpectedly succeeded"
case "$partial_err" in
    *"unbound variable"*) fail "partial-preserve trap hit unbound variable: $partial_err" ;;
esac
[ "$(cat "$partial/results/sub/sentinel.txt" 2>/dev/null)" = "keep-a" ] \
    || fail "trap installed after preserve_outputs stranded results/ on partial preserve failure"
[ "$(cat "$partial/.oxo-flow/state.json" 2>/dev/null)" = "keep-b" ] \
    || fail "trap installed after preserve_outputs stranded .oxo-flow/ on partial preserve failure"
[ "$(cat "$partial/logs/keep.log" 2>/dev/null)" = "keep-c" ] \
    || fail "logs/ was damaged when its backup failed"
if find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "partial-preserve failure left a backup directory behind"
fi

# 8. First-path failure: backup directory exists but no path was recorded.
#    restore_outputs must tolerate an empty OXO_PRESERVE_PATHS array.
first="$SANDBOX/first"
make_child_repo "$first"
write_fail_shim "$SANDBOX/shim-results" results
set +e
first_err=$(cd "$first" && PATH="$SANDBOX/shim-results:$PATH" OXO=/usr/bin/false "$CHILD_BASH" test/run.sh 2>&1)
first_rc=$?
set -e
[ "$first_rc" -ne 0 ] || fail "first-path preserve failure run.sh unexpectedly succeeded"
case "$first_err" in
    *"unbound variable"*) fail "first-path preserve failure hit unbound variable: $first_err" ;;
esac
[ "$(cat "$first/results/sub/sentinel.txt" 2>/dev/null)" = "keep-a" ] \
    || fail "first-path preserve failure damaged results/"
[ "$(cat "$first/.oxo-flow/state.json" 2>/dev/null)" = "keep-b" ] \
    || fail "first-path preserve failure damaged .oxo-flow/"
[ "$(cat "$first/logs/keep.log" 2>/dev/null)" = "keep-c" ] \
    || fail "first-path preserve failure damaged logs/"
if find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | grep -q .; then
    fail "first-path preserve failure left a backup directory behind"
fi

write_restore_fail_shim() {
    local shimdir="$1" fail_base="$2"
    mkdir -p "$shimdir"
    for tool in mv cp; do
        if [ "$tool" = mv ]; then real="$REAL_MV"; else real="$REAL_CP"; fi
        {
            printf '%s\n' '#!/usr/bin/env bash' 'last=""' 'for arg in "$@"; do last="$arg"; done'
            printf 'case "$last" in "./%s") exit 1;; esac\n' "$fail_base"
            printf 'exec "%s" "$@"\n' "$real"
        } > "$shimdir/$tool"
        chmod +x "$shimdir/$tool"
    done
}

# 9. Library-level restore-failure injection: restore_outputs must return
#    nonzero, keep the backup directory, and still restore other paths.
work5="$SANDBOX/env5"
mkdir -p "$work5/results/sub" "$work5/.oxo-flow"
printf 'keep-a\n' > "$work5/results/sub/out.txt"
printf 'keep-b\n' > "$work5/.oxo-flow/state.json"
write_restore_fail_shim "$SANDBOX/shim-restore-lib" results
(
    cd "$work5" || exit 1
    source "$LIB"
    preserve_outputs results .oxo-flow
    backup="$OXO_PRESERVE_BACKUP"
    [ -n "$backup" ] || exit 1
    set +e
    PATH="$SANDBOX/shim-restore-lib:$PATH" restore_outputs > "$work5/restore.err" 2>&1
    rrc=$?
    set -e
    [ "$rrc" -ne 0 ] || exit 1
    grep -q "backup preserved at $backup" "$work5/restore.err" || exit 1
    [ "$OXO_PRESERVE_BACKUP" = "$backup" ] || exit 1
    [ "$(cat "$backup/results/sub/out.txt")" = "keep-a" ] || exit 1
    [ "$(cat .oxo-flow/state.json)" = "keep-b" ] || exit 1
    rm -rf -- "$backup"
) || fail "restore_outputs did not fail closed on an injected restore error"

# 10. Real run.sh restore-failure injection: block restoration of results/
#     while preserving everything, and verify the backup is retained and
#     reported, other paths are restored, and the original exit status (7)
#     is preserved.
restore_fail="$SANDBOX/restore-fail"
make_child_repo "$restore_fail"
write_restore_fail_shim "$SANDBOX/shim-restore-results" results
oxo7="$SANDBOX/oxo-exit7"
printf '#!/usr/bin/env bash\nexit 7\n' > "$oxo7"
chmod +x "$oxo7"
set +e
restore_err=$(cd "$restore_fail" && PATH="$SANDBOX/shim-restore-results:$PATH" OXO="$oxo7" "$CHILD_BASH" test/run.sh 2>&1)
restore_rc=$?
set -e
[ "$restore_rc" -eq 7 ] \
    || fail "restore failure did not preserve original exit status 7 (got $restore_rc)"
case "$restore_err" in
    *"unbound variable"*) fail "restore-failure trap hit unbound variable: $restore_err" ;;
esac
case "$restore_err" in
    *"restoration incomplete"*) ;;
    *) fail "restore failure was not reported: $restore_err" ;;
esac
case "$restore_err" in
    *"test/run.sh cleanup could not restore all pre-existing outputs"*) ;;
    *) fail "run.sh cleanup did not surface the restore failure: $restore_err" ;;
esac
[ ! -e "$restore_fail/results/sub/sentinel.txt" ] \
    || fail "restore-failure injection unexpectedly restored results/"
backup_dir=$(find "$SANDBOX" -maxdepth 2 -name '.oxo-test-backup.*' | head -n1 || true)
[ -n "$backup_dir" ] \
    || fail "restore failure deleted the backup directory (pre-existing results lost)"
[ "$(cat "$backup_dir/results/sub/sentinel.txt" 2>/dev/null)" = "keep-a" ] \
    || fail "preserved backup lost results/sub/sentinel.txt"
case "$restore_err" in
    *"$backup_dir"*) ;;
    *) fail "restore failure did not report the preserved backup path: $restore_err" ;;
esac
[ "$(cat "$restore_fail/.oxo-flow/state.json" 2>/dev/null)" = "keep-b" ] \
    || fail "restore failure prevented restoration of .oxo-flow/state.json"
[ "$(cat "$restore_fail/logs/keep.log" 2>/dev/null)" = "keep-c" ] \
    || fail "restore failure prevented restoration of logs/keep.log"
rm -rf -- "$backup_dir"

echo "PASS preserve_outputs: run.sh preserves results/.oxo-flow/logs before cleanup and restores them on exit/failure (including real early/partial preserve and restore-failure injection failures)"

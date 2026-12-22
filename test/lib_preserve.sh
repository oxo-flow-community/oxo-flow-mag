#!/usr/bin/env bash
# Preserve pre-existing workflow outputs around an acceptance test that must
# start from a clean tree. Source this file, call preserve_outputs <paths...>
# before any cleanup, and call restore_outputs from an EXIT trap.

OXO_PRESERVE_BACKUP=""
OXO_PRESERVE_PATHS=()

preserve_outputs() {
    local p base dest parent backup
    for p in "$@"; do
        if [ ! -e "$p" ] && [ ! -L "$p" ]; then continue; fi
        base=$(basename "$p")
        if [ -z "$OXO_PRESERVE_BACKUP" ]; then
            parent=$(cd .. && pwd)
            if backup=$(mktemp -d "$parent/.oxo-test-backup.XXXXXX" 2>/dev/null); then
                OXO_PRESERVE_BACKUP="$backup"
            else
                OXO_PRESERVE_BACKUP=$(mktemp -d "${TMPDIR:-/tmp}/oxo-test-backup.XXXXXX")
            fi
        fi
        dest="$OXO_PRESERVE_BACKUP/$base"
        if mv -- "$p" "$dest" 2>/dev/null; then
            :
        elif cp -a -- "$p" "$dest" 2>/dev/null; then
            rm -rf -- "$p"
        else
            echo "ERROR: could not back up existing '$p' before test cleanup; aborting without deleting it" >&2
            return 1
        fi
        OXO_PRESERVE_PATHS+=("$base")
    done
}

restore_outputs() {
    [ -n "$OXO_PRESERVE_BACKUP" ] || return 0
    local base backup="$OXO_PRESERVE_BACKUP" failed=0
    # Guard the empty-array expansion: bash 3.2 under set -u errors on
    # "${arr[@]}" when arr is empty (e.g. backup created, first move failed).
    if [ "${#OXO_PRESERVE_PATHS[@]}" -gt 0 ]; then
        for base in "${OXO_PRESERVE_PATHS[@]}"; do
            if ! rm -rf -- "./$base"; then
                echo "ERROR: could not clear current './$base' before restoring it from $backup" >&2
                failed=1
                continue
            fi
            if [ -e "$backup/$base" ] || [ -L "$backup/$base" ]; then
                if mv -- "$backup/$base" "./$base" 2>/dev/null; then
                    :
                elif cp -a -- "$backup/$base" "./$base" 2>/dev/null; then
                    # Copy-back sufficed; keep the backup entry until every
                    # path has been restored successfully.
                    :
                else
                    echo "ERROR: could not restore '$base' from $backup" >&2
                    failed=1
                fi
            else
                echo "ERROR: backup entry '$base' is missing from $backup" >&2
                failed=1
            fi
        done
    fi
    if [ "$failed" -ne 0 ]; then
        echo "ERROR: pre-existing output restoration incomplete; backup preserved at $backup" >&2
        return 1
    fi
    if ! rm -rf -- "$backup"; then
        echo "ERROR: outputs restored but could not remove backup directory $backup" >&2
        return 1
    fi
    OXO_PRESERVE_BACKUP=""
    OXO_PRESERVE_PATHS=()
}

#!/usr/bin/env bash
# Build the ALE C binaries into the content-addressed conda environment
# declared by envs/ale.yaml for this workflow.
#
# The upstream bioconda pin (ale=20180904) is uninstallable: its pymix
# dependency chain requires matplotlib <1.5, which no channel carries. The
# rules only invoke ALE's own C binaries (`ALE --metagenome`), so
# envs/ale.yaml ships the build toolchain instead and this script compiles
# the pinned upstream source tag into the exact environment the workflow
# uses.
#
# oxo-flow names file-backed conda environments
# `<yaml name>-<sha256(envs/ale.yaml)[:8]>` (e.g. ale-5f3e9293 for the
# current envs/ale.yaml) and creates them on first use. This script resolves
# that environment and refuses to install into any other one.
#
# Usage:
#   bash scripts/build_ale.sh [--env-prefix DIR] [--check|--print-env-name] [--force]
#   ALE_ENV_PREFIX=/path/to/ale-<hash8> bash scripts/build_ale.sh
#   ALE_TARBALL=/path/to/ALE-20180904.tar.gz bash scripts/build_ale.sh  # offline
#   bash scripts/build_ale.sh --check   # verify ALE + synthReadGen are installed
set -euo pipefail

ALE_TAG="20180904"
ALE_SHA="123457834c173f10710a0b4c2fcefd8c6fa62af11f6ad311f199c242c49e8f68"
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENV_SPEC="$REPO_ROOT/envs/ale.yaml"

die() { echo "ERROR: $*" >&2; exit 1; }

usage() {
    # Print the whole leading comment block (description + all usage
    # examples), stopping at the first non-comment line, so edits above do
    # not silently truncate --help.
    awk 'NR == 1 { next } /^#/ { sub(/^# ?/, ""); print; next } { exit }' "$0"
}

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    elif command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$1" | awk '{print $1}'
    else
        die "no sha256sum or shasum found; cannot verify the ALE source tarball"
    fi
}

# Content-addressed runtime env name derived exactly like the engine does:
# YAML name field (fallback: file stem) + '-' + first 8 hex of sha256(file).
expected_env_name() {
    [ -f "$ENV_SPEC" ] || die "environment spec not found: $ENV_SPEC"
    local base hash
    base=$(sed -n 's/^[[:space:]]*name[[:space:]]*:[[:space:]]*//p' "$ENV_SPEC" | head -n1)
    base=$(printf '%s' "$base" | tr -d '"' | tr -d "'" | tr -d '[:space:]')
    [ -n "$base" ] || base=$(basename "$ENV_SPEC" .yaml)
    hash=$(sha256_file "$ENV_SPEC" | cut -c1-8)
    printf '%s-%s\n' "$base" "$hash"
}

# Resolve the environment prefix, enforcing that it is the declared env.
find_env_prefix() {
    local expected="$1" cand="" source="" found="" active="" raw="" resolved=""
    if [ -n "${ENV_PREFIX_ARG:-}" ]; then
        cand="$ENV_PREFIX_ARG"; source="--env-prefix"
    elif [ -n "${ALE_ENV_PREFIX:-}" ]; then
        cand="$ALE_ENV_PREFIX"; source="ALE_ENV_PREFIX"
    fi
    if [ -n "$cand" ]; then
        raw="$cand"
        cand="${cand%/}"
        if [ "$(basename "$cand")" != "$expected" ]; then
            echo "ERROR: $source points to '$cand', but envs/ale.yaml declares the content-addressed environment '$expected'." >&2
            echo "  Refusing to install ALE outside the workflow environment; point $source at a prefix named '$expected'." >&2
            return 1
        fi
        [ -d "$cand" ] || { echo "ERROR: environment prefix does not exist: $cand" >&2; return 1; }
        # Canonicalize: build_ale runs make/install inside a scratch cd.
        if ! resolved=$(cd "$cand" && pwd -P); then
            echo "ERROR: cannot access environment prefix '$raw'; canonicalizing it failed." >&2
            return 2
        fi
        printf '%s\n' "$resolved"
        return 0
    fi
    # An activated matching env is authoritative; an unrelated active env
    # (e.g. base) is ignored in favour of discovery below.
    if [ -n "${CONDA_PREFIX:-}" ]; then
        active="${CONDA_PREFIX%/}"
        if [ "$(basename "$active")" = "$expected" ] && [ -d "$active" ]; then
            if ! resolved=$(cd "$active" && pwd -P); then
                echo "ERROR: cannot access CONDA_PREFIX environment '$active'; canonicalizing it failed." >&2
                return 2
            fi
            printf '%s\n' "$resolved"
            return 0
        fi
    fi
    local conda="${CONDA_EXE:-}"
    if [ -z "$conda" ]; then conda=$(command -v conda 2>/dev/null || true); fi
    if [ -z "$conda" ]; then conda=$(command -v mamba 2>/dev/null || true); fi
    if [ -n "$conda" ]; then
        local json
        if json=$("$conda" env list --json 2>/dev/null); then
            found=$(printf '%s' "$json" | python3 -c \
                'import json,os,sys; exp=sys.argv[1]; [print(p) for p in json.load(sys.stdin).get("envs", []) if os.path.basename(p.rstrip("/")) == exp]' \
                "$expected" 2>/dev/null | head -n1 || true)
            if [ -n "$found" ] && [ -d "$found" ]; then
                if ! resolved=$(cd "$found" && pwd -P); then
                    echo "ERROR: cannot access environment prefix '$found' reported by conda env list; canonicalizing it failed." >&2
                    return 2
                fi
                printf '%s\n' "$resolved"
                return 0
            fi
        fi
    fi
    return 1
}

not_found_hint() {
    local expected="$1"
    echo "ERROR: ALE environment '$expected' (derived from envs/ale.yaml) was not found." >&2
    echo "Create it from the workflow root, then re-run this script:" >&2
    echo "  conda env create -n $expected -f envs/ale.yaml" >&2
    echo "  # conda/mamba is required; oxo-flow also auto-creates content-addressed envs on first run" >&2
    echo "Then build and verify ALE:" >&2
    echo "  bash scripts/build_ale.sh && bash scripts/build_ale.sh --check" >&2
}

check_env() {
    local prefix="$1" bindir="$1/bin" missing=""
    for b in ALE synthReadGen; do
        if [ ! -x "$bindir/$b" ]; then missing="$missing $b"; fi
    done
    if [ -n "$missing" ]; then
        echo "ERROR: ALE is not built in $prefix (missing:$missing)." >&2
        echo "Run: bash scripts/build_ale.sh --env-prefix '$prefix' (or --force to rebuild)" >&2
        return 1
    fi
    echo "ALE ready in $prefix: $bindir/ALE, $bindir/synthReadGen"
}

build_ale() {
    local prefix="$1" force="${2:-0}" bindir="$1/bin" tool build_dir tarball=""
    mkdir -p "$bindir"
    if [ "$force" != "1" ] && [ -x "$bindir/ALE" ] && [ -x "$bindir/synthReadGen" ]; then
        echo "ALE is already built in $bindir; use --force to rebuild."
        return 0
    fi
    for tool in make gcc; do
        if ! PATH="$bindir:$PATH" command -v "$tool" >/dev/null 2>&1; then
            echo "ERROR: '$tool' not found in $bindir or PATH." >&2
            echo "envs/ale.yaml ships the ALE build toolchain; recreate the environment from envs/ale.yaml before building." >&2
            return 1
        fi
    done
    # Resolve a relative ALE_TARBALL before changing into build_dir.
    if [ -n "${ALE_TARBALL:-}" ]; then
        case "$ALE_TARBALL" in
            /*) tarball="$ALE_TARBALL" ;;
            *)  tarball="$PWD/$ALE_TARBALL" ;;
        esac
        [ -f "$tarball" ] || { echo "ERROR: ALE_TARBALL not found: $ALE_TARBALL" >&2; return 1; }
    fi
    build_dir=$(mktemp -d "${TMPDIR:-/tmp}/oxo-mag-build-ale-XXXXXX")
    cleanup_build() { rm -rf -- "$build_dir"; }
    trap cleanup_build EXIT
    (
        cd "$build_dir"
        if [ -n "$tarball" ]; then
            cp -- "$tarball" ale.tar.gz
        else
            curl -fsSL --retry 3 --retry-delay 2 -o ale.tar.gz \
                "https://github.com/sc932/ALE/archive/${ALE_TAG}.tar.gz" \
                || { echo "ERROR: could not download https://github.com/sc932/ALE/archive/${ALE_TAG}.tar.gz" >&2; \
                     echo "Retry, or download it manually and re-run with ALE_TARBALL=/path/to/tarball." >&2; exit 1; }
        fi
        actual=$(sha256_file ale.tar.gz)
        if [ "$actual" != "$ALE_SHA" ]; then
            echo "ERROR: ALE source tarball SHA-256 mismatch (got $actual, expected $ALE_SHA)." >&2
            exit 1
        fi
        tar -xzf ale.tar.gz --strip-components=1
        # Modern GCC (>=14) hard-errors on this 2018-era code: implicit
        # declarations (strcmp/close/tdestroy/bam_aux_drop_other) and
        # K&R-style pointer usage. Force-include the standard headers the
        # source forgot and downgrade only those specific warnings.
        sed "s|^CFLAGS := -g -O3\$|CFLAGS := -g -O3 -D_GNU_SOURCE -Wno-incompatible-pointer-types -Wno-int-conversion -Wno-implicit-function-declaration -include string.h -include stdlib.h -include unistd.h -include search.h|" \
            src/makefile > src/makefile.patched
        mv src/makefile.patched src/makefile
        PATH="$bindir:$PATH" make
        [ -x src/ALE ] || { echo "ERROR: make did not produce src/ALE" >&2; exit 1; }
        [ -x src/synthReadGen ] || { echo "ERROR: make did not produce src/synthReadGen" >&2; exit 1; }
        install -m 0755 src/ALE "$bindir/ALE"
        install -m 0755 src/synthReadGen "$bindir/synthReadGen"
        for f in src/*.py; do
            [ -e "$f" ] || continue
            sed 's:/usr/bin/python:/usr/bin/env python:' "$f" > "$bindir/$(basename "$f")"
            chmod a+x "$bindir/$(basename "$f")"
        done
    )
    rm -rf -- "$build_dir"
    trap - EXIT
    [ -x "$bindir/ALE" ] && [ -x "$bindir/synthReadGen" ] \
        || { echo "ERROR: ALE build did not install both binaries into $bindir" >&2; return 1; }
    echo "ALE built into $bindir: $bindir/ALE"
}

ENV_PREFIX_ARG=""
MODE="build"
FORCE=0
while [ $# -gt 0 ]; do
    case "$1" in
        --env-prefix)
            [ $# -ge 2 ] || die "--env-prefix requires a directory argument"
            ENV_PREFIX_ARG="$2"; shift 2 ;;
        --env-prefix=*)
            ENV_PREFIX_ARG="${1#*=}"; shift ;;
        --check) MODE="check"; shift ;;
        --print-env-name) MODE="print"; shift ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1 (use --help)" ;;
    esac
done

expected=$(expected_env_name)
if [ "$MODE" = "print" ]; then
    printf '%s\n' "$expected"
    exit 0
fi
find_rc=0
prefix=$(find_env_prefix "$expected") || find_rc=$?
if [ "$find_rc" -ne 0 ]; then
    # Only a genuinely absent environment gets the creation hint; access /
    # canonicalization failures already printed a specific error.
    if [ "$find_rc" -eq 1 ] && [ -z "${ENV_PREFIX_ARG:-}" ] && [ -z "${ALE_ENV_PREFIX:-}" ]; then
        not_found_hint "$expected"
    fi
    exit 1
fi
if [ "$MODE" = "check" ]; then
    check_env "$prefix"
else
    build_ale "$prefix" "$FORCE"
fi

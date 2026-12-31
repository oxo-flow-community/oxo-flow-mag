#!/usr/bin/env python3
"""Executed branch-coverage tests for preprocessing/assembly/binning-prep rules.

Covers the phase-1 branch-coverage slice on the real rendered rule shells:
FASTQC (default and reads-sheet paired/single), per-lane CAT_FASTQ,
sheet-mode SPAdes/MEGAHIT (interleaved and single-end), GUNZIP (SPAdes and
MEGAHIT, paired/single/interleaved), BOWTIE2_ASSEMBLY_BUILD (SPAdes/MEGAHIT)
and quast_megahit.  Every test is offline and deterministic: tool stubs assert
the exact upstream argv, outputs carry numeric/content assertions, rerun and
failure injection prove stale-output clearing and strict failure propagation,
scratch cleanup is checked, and mutation self-tests remove the hardening
guards and require the test to notice.
"""
import sys
sys.dont_write_bytecode = True

import gzip
import os
import re
import shutil
import tempfile
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_testlib import (
    REPO, TestFailure, assert_clean_tmp, check, make_variant, make_workdir,
    read_gz, render_shells, run_shell, shell_for, write_stub,
)
from branch_coverage_phase1_stubs import (
    install_bowtie2_build_stub, install_fastqc_stub, install_megahit_sheet_stub,
    install_pigz_stub, install_quast_stub, install_spades_sheet_stub,
)

TEMP_ROOTS = []

SHEET_REPL = [
    ('\nreads_sheet = ""\n', '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
    ('samples = ["S1", "S2"]',
     'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
]

SLICE_RULES = {
    "01_preprocessing.oxoflow": {
        "fastqc_raw", "fastqc_trimmed", "fastqc_raw_sheet", "fastqc_trimmed_sheet",
        "concat_lane_mate1", "concat_lane_mate2",
    },
    "02_assembly.oxoflow": {
        "spades_interleaved_sheet", "megahit_interleaved_sheet",
        "megahit_single_sheet", "gunzip_spades", "gunzip_megahit",
        "quast_megahit",
    },
    "03_binning_prep.oxoflow": {
        "bowtie2_build_spades", "bowtie2_build_megahit",
    },
}

SHELLS = {}


def temp_dir(prefix):
    p = Path(tempfile.mkdtemp(prefix=prefix))
    TEMP_ROOTS.append(p)
    return p


def work(prefix):
    return make_workdir(temp_dir(prefix))


def rendered(kind):
    if kind not in SHELLS:
        if kind == "default":
            SHELLS[kind] = (REPO, render_shells("main.oxoflow", cwd=REPO))
        else:
            root = make_variant(str(temp_dir("bc-var-")), SHEET_REPL)
            SHELLS[kind] = (root, render_shells("main.oxoflow", cwd=root))
    return SHELLS[kind][1]


def shell(kind, rule, sample="S1"):
    return shell_for(rendered(kind), rule, sample)


def write_bytes(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(data)
    return p


def gz_bytes(data):
    if isinstance(data, str):
        data = data.encode()
    return gzip.compress(data, mtime=0)


def write_gz(root, rel, data):
    return write_bytes(root, rel, gz_bytes(data))


def fastq_records(n, tag="r"):
    return "".join(f"@{tag}{i}\nACGT\n+\nIIII\n" for i in range(1, n + 1))


def stub_log(root):
    p = Path(root) / "stub_args.txt"
    return p.read_text() if p.exists() else ""


def check_scratch_gone(root):
    assert_clean_tmp(root)


def replace_once(sh, old, new):
    check(old in sh, f"mutation anchor missing: {old!r}")
    mut = sh.replace(old, new, 1)
    check(mut != sh, f"mutation did not change shell: {old!r}")
    return mut


def replace_line(sh, needle, new=":"):
    lines = sh.splitlines()
    hits = [i for i, line in enumerate(lines) if needle in line]
    check(len(hits) == 1, f"line mutation anchor {needle!r} matched {len(hits)} lines")
    lines[hits[0]] = new
    return "\n".join(lines)


def module_rules(mod):
    data = tomllib.loads((REPO / "modules" / mod).read_text())
    return {r["name"]: r for r in data.get("rules", [])}


# ---------------------------------------------------------------------------
# Static contracts over every module rule
# ---------------------------------------------------------------------------
def shell_contract_problems(mod, name, sh):
    problems = []
    if not sh.startswith("set -euo pipefail\n"):
        problems.append(f"{mod}/{name}: missing strict shell header")
    touched = mod in SLICE_RULES
    if touched and "$?" in sh:
        problems.append(f"{mod}/{name}: explicit $? status check")
    if touched and ".tmp/" in sh:
        problems.append(f"{mod}/{name}: shared .tmp workspace")
    if touched and "$OLDPWD" in sh:
        problems.append(f"{mod}/{name}: cwd-dependent $OLDPWD")
    if "mktemp -d" in sh:
        if 'cleanup_scratch() { rm -rf -- "$scratch"; }' not in sh:
            problems.append(f"{mod}/{name}: mktemp without quoted cleanup_scratch")
        if "trap cleanup_scratch EXIT" not in sh:
            problems.append(f"{mod}/{name}: mktemp without EXIT trap")
    if touched and "|| true" in sh:
        problems.append(f"{mod}/{name}: masked failure via || true")
    return problems


def test_static_strict_and_scratch_contract():
    problems = []
    found_slice = {mod: set() for mod in SLICE_RULES}
    for path in sorted((REPO / "modules").glob("*.oxoflow")):
        rules = module_rules(path.name)
        for name, rule in rules.items():
            sh = rule.get("shell", "")
            problems.extend(shell_contract_problems(path.name, name, sh))
            if path.name in SLICE_RULES and name in SLICE_RULES[path.name]:
                found_slice[path.name].add(name)
                # every slice rule must use the scratch/cleanup and staged
                # publish pattern
                if "mktemp -d" not in sh:
                    problems.append(f"{path.name}/{name}: slice rule lacks mktemp -d")
                if "rm -f --" not in sh:
                    problems.append(f"{path.name}/{name}: slice rule lacks stale clear")
                if "[ -s " not in sh and "[ -f " not in sh:
                    problems.append(f"{path.name}/{name}: slice rule lacks output check")
    for mod, expected in SLICE_RULES.items():
        if found_slice[mod] != expected:
            problems.append(f"{mod}: slice rule set mismatch: {sorted(expected ^ found_slice[mod])}")
    # GUNZIP must use upstream's `gzip -cd` so corrupt input fails closed;
    # GNU `gzip -cdf` silently copies non-gzip input with exit status 0.
    gunzip_rules = module_rules("02_assembly.oxoflow")
    for name in ("gunzip_spades", "gunzip_megahit"):
        sh = gunzip_rules[name]["shell"]
        if 'gzip -cd "$in_file"' not in sh or "gzip -cdf" in sh:
            problems.append(f"02_assembly.oxoflow/{name}: must decompress with upstream gzip -cd")
    check(not problems, "static shell contract violations:\n" + "\n".join(problems))

    # Mutation self-test: the checker must notice a non-strict shell, a
    # shared .tmp workspace and an untrapped mktemp directory.
    mod = "01_preprocessing.oxoflow"
    check(shell_contract_problems(mod, "r", "echo hi > out\n"),
          "static checker missed missing strict header")
    check(shell_contract_problems(mod, "r", "set -euo pipefail\nrm -rf .tmp/x\n"),
          "static checker missed shared .tmp workspace")
    check(shell_contract_problems(
        mod, "r", 'set -euo pipefail\nscratch=$(mktemp -d)\necho x\n'),
          "static checker missed untracked scratch dir")


# ---------------------------------------------------------------------------
# FASTQC helpers
# ---------------------------------------------------------------------------
def fastqc_args(root):
    lines = [l for l in stub_log(root).splitlines() if l.startswith("fastqc ")]
    check(lines, f"fastqc stub not invoked; log={stub_log(root)!r}")
    toks = lines[-1].split()
    check(toks[:6] == ["fastqc", "--quiet", "--threads", "2", "--memory", toks[5]],
          f"fastqc upstream argv/order mismatch: {toks}")
    check(toks[5].isdigit() and 100 <= int(toks[5]) <= 10000,
          f"fastqc memory outside upstream clamp: {toks[5]}")
    files = toks[6:]
    check(files and len(files) <= 2, f"fastqc file args invalid: {files}")
    for f in files:
        check(f.endswith(".fastq.gz"), f"fastqc input naming mismatch: {f}")
    return files


def fastqc_meta(root):
    lines = [l for l in stub_log(root).splitlines() if l.startswith("fastqc_meta ")]
    check(lines, f"fastqc stub did not record input metadata; log={stub_log(root)!r}")
    entries = []
    for part in lines[-1][len("fastqc_meta "):].split(";"):
        stem, real, count = part.split("|")
        entries.append((stem, real, int(count)))
    return entries


def check_fastqc_outputs(root, rule, sample, counts):
    if rule in ("fastqc_raw", "fastqc_raw_sheet"):
        base = f"{sample}_run1_raw"
    else:
        base = f"{sample}_run1_trimmed"
    outdir = Path(root) / "results/QC_shortreads/fastqc"
    outs = [outdir / f"{base}_1_fastqc.html", outdir / f"{base}_2_fastqc.html"]
    for idx, out in enumerate(outs):
        check(out.is_file(), f"{rule} {sample}: missing output {out}")
        text = out.read_text()
        check(f"Total Sequences: {counts[idx]}" in text,
              f"{rule} {sample}: wrong sequence count in {out.name}: {text!r}")
        title_idx = 1 if rule == "fastqc_trimmed_sheet" else idx + 1
        check(f"<title>{base}_{title_idx}</title>" in text,
              f"{rule} {sample}: wrong title in {out.name}: {text!r}")
    leaked = list(outdir.glob("*.zip"))
    check(not leaked, f"{rule} {sample}: fastqc zip leaked into results: {leaked}")
    return outs


def seed_stale_fastqc(root, rule, sample):
    base = (f"{sample}_run1_raw" if rule in ("fastqc_raw", "fastqc_raw_sheet")
            else f"{sample}_run1_trimmed")
    outdir = Path(root) / "results/QC_shortreads/fastqc"
    outdir.mkdir(parents=True, exist_ok=True)
    for idx in (1, 2):
        (outdir / f"{base}_{idx}_fastqc.html").write_text("STALE HTML\n")


def fastqc_root(prefix, in_rels, counts):
    root = work(prefix)
    install_fastqc_stub(root / "stubs")
    for rel, count in zip(in_rels, counts):
        write_gz(root, rel, fastq_records(count, tag=f"fc{count}_"))
    return root


def fastqc_failure_matrix(rule, kind, sample, in_rels, counts):
    """Run every failure/empty/missing/guard/strict/stale case for one case."""
    sh = shell(kind, rule, sample)
    mirrored = rule == "fastqc_trimmed_sheet"

    # Failure after output: strict shell fails and clears stale outputs.
    root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-fail-", in_rels, counts)
    seed_stale_fastqc(root, rule, sample)
    p = run_shell(sh, root, {"FASTQC_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, f"{rule} {kind} {sample}: tool failure masked")
    for out in check_output_paths(root, rule, sample):
        check(not out.exists(), f"{rule} {kind} {sample}: failed rerun left {out.name}")
    check_scratch_gone(root)

    # Strict-mode mutation: dropping -e lets the same failure return 0.
    root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-strict-", in_rels, counts)
    mut = replace_once(sh, "set -euo pipefail", "set +e")
    p = run_shell(mut, root, {"FASTQC_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0,
          f"{rule} {kind} {sample}: strict-mode mutation not caught")

    # Missing/empty HTML output modes. All paired shells validate both HTML
    # files separately; only fastqc_trimmed_sheet mirrors its single first
    # HTML into output 2 (and its first/only HTML is the one it reads back).
    output_modes = (("missing_first", "empty_first") if mirrored else
                    ("missing_first", "empty_first",
                     "missing_second", "empty_second"))
    for mode in output_modes:
        root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-{mode}-", in_rels, counts)
        p = run_shell(sh, root, {"FASTQC_STUB_MODE": mode})
        check(p.returncode != 0, f"{rule} {kind} {sample}: {mode} accepted")
        if mirrored:
            expected = f"fastqc_trimmed_sheet: missing/empty HTML for {sample}"
        else:
            side = "R1" if mode.endswith("first") else "R2"
            expected = f"{rule}: missing/empty HTML for {sample} {side}"
        check(expected in p.stderr,
              f"{rule} {kind} {sample}: {mode} shell guard diagnostic missing "
              f"(expected {expected!r}): {p.stderr}")
        for out in check_output_paths(root, rule, sample):
            check(not out.exists(),
                  f"{rule} {kind} {sample}: {mode} published {out.name}")
        check_scratch_gone(root)

    # Individual HTML-guard removal probes: removing only one stream guard
    # must change the observed diagnostic (the ordinary mode tests above
    # assert the original guard's own diagnostic).
    if not mirrored:
        for side, mode, guard_re in (
            ("R1", "empty_first", r'^\[ -s \S+_1_fastqc\.html \] \|\| .*$'),
            ("R2", "empty_second", r'^\[ -s \S+_2_fastqc\.html \] \|\| .*$'),
        ):
            mut = re.sub(guard_re, ':', sh, flags=re.M)
            check(mut != sh, f"{rule} {kind} {sample}: {side} guard anchor missing")
            root = fastqc_root(
                f"bc-fc-{rule}-{kind}-{sample}-only-{side}-", in_rels, counts)
            p = run_shell(mut, root, {"FASTQC_STUB_MODE": mode})
            check(p.returncode != 0,
                  f"{rule} {kind} {sample}: single-guard removal {side} passed")
            check(f"missing/empty HTML for {sample} {side}" not in p.stderr,
                  f"{rule} {kind} {sample}: {side} guard mutation did not change "
                  f"the diagnostic: {p.stderr}")
            check_scratch_gone(root)

    # fastqc_trimmed_sheet mirror guard: a cp stub writes an empty html_2
    # while the first HTML is valid, exercising the mirror check on its own.
    if mirrored:
        root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-mirror-", in_rels, counts)
        write_stub(root / "stubs", "cp", r"""
import pathlib, sys
pathlib.Path(sys.argv[-1]).write_bytes(b"")
""")
        p = run_shell(sh, root)
        check(p.returncode != 0,
              f"{rule} {kind} {sample}: empty mirror accepted")
        check("failed to mirror HTML" in p.stderr,
              f"{rule} {kind} {sample}: mirror guard diagnostic missing: {p.stderr}")
        check_scratch_gone(root)

        mut = re.sub(r'^\[ -s html_2\.html \] \|\| .*$', ':', sh, flags=re.M)
        check(mut != sh and "html_2.html ] ||" not in mut,
              f"{rule} {kind} {sample}: mirror-guard mutation anchor missing")
        p = run_shell(mut, root)
        check(p.returncode != 0,
              f"{rule} {kind} {sample}: mirror guard removal unexpectedly passed")
        check("failed to mirror HTML" not in p.stderr,
              f"{rule} {kind} {sample}: mirror guard mutation diagnostic unchanged: "
              f"{p.stderr}")
        check_scratch_gone(root)

    # Validation-guard mutation: removing the non-empty HTML checks and the
    # published-output check lets the empty output mode return 0.
    root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-guard-", in_rels, counts)
    empty_mode = "empty_first" if mirrored else "empty_second"
    p = run_shell(sh, root, {"FASTQC_STUB_MODE": empty_mode})
    check(p.returncode != 0,
          f"{rule} {kind} {sample}: {empty_mode} original guard did not reject")
    mut = re.sub(r'^\[ -s \S+_fastqc\.html \] \|\| .*$', ':', sh, flags=re.M)
    mut = re.sub(r'^\[ -s html_2\.html \] \|\| .*$', ':', mut, flags=re.M)
    mut = re.sub(r'^\[ -s "\$out1" \] && \[ -s "\$out2" \] \|\| .*$', ':', mut,
                 flags=re.M)
    check(mut != sh and "_fastqc.html ] ||" not in mut,
          f"{rule} {kind} {sample}: output-validation mutation anchor missing")
    p = run_shell(mut, root, {"FASTQC_STUB_MODE": empty_mode})
    check(p.returncode == 0,
          f"{rule} {kind} {sample}: output-validation mutation not caught")
    outs = check_output_paths(root, rule, sample)
    check(any(o.is_file() and o.stat().st_size == 0 for o in outs),
          f"{rule} {kind} {sample}: validation mutation did not publish empty HTML")
    check_scratch_gone(root)

    # Missing input: each required stream fails through the shell guard with
    # its own diagnostic and clears stale outputs before validation.
    for idx, missing_rel in enumerate(in_rels):
        root = work(f"bc-fc-{rule}-{kind}-{sample}-missing-{idx}-")
        install_fastqc_stub(root / "stubs")
        for j, (rel, count) in enumerate(zip(in_rels, counts)):
            if j == idx:
                continue
            write_gz(root, rel, fastq_records(count, tag=f"fc{count}_"))
        seed_stale_fastqc(root, rule, sample)
        p = run_shell(sh, root)
        check(p.returncode != 0,
              f"{rule} {kind} {sample}: missing input {missing_rel} accepted")
        if rule in ("fastqc_raw", "fastqc_trimmed", "fastqc_raw_sheet"):
            expected = "missing R1 input" if idx == 0 else "missing R2 input"
        else:
            expected = "missing phiX-removed reads"
        check(expected in p.stderr,
              f"{rule} {kind} {sample}: missing input shell guard error missing "
              f"for {missing_rel}: {p.stderr}")
        for out in check_output_paths(root, rule, sample):
            check(not out.exists(),
                  f"{rule} {kind} {sample}: missing input left stale {out.name}")
        check_scratch_gone(root)

    # Stale-clear mutation: removing rm -f leaves stale HTML after failure.
    root = fastqc_root(f"bc-fc-{rule}-{kind}-{sample}-stale-", in_rels, counts)
    seed_stale_fastqc(root, rule, sample)
    mut = replace_once(sh, 'rm -f -- "$out1" "$out2"', ":")
    p = run_shell(mut, root, {"FASTQC_STUB_MODE": "fail_no_output"})
    check(p.returncode != 0,
          f"{rule} {kind} {sample}: stale mutation unexpectedly succeeded")
    outs = check_output_paths(root, rule, sample)
    check(all(o.exists() and "STALE" in o.read_text() for o in outs),
          f"{rule} {kind} {sample}: stale-clear mutation not caught")
    check_scratch_gone(root)


def test_fastqc_default_rules():
    cases = [
        # rule, kind, sample, input rels, counts, stub-seen file names
        ("fastqc_raw", "default", "S1",
         ["test/fixtures/raw/S1_R1.fastq.gz",
          "test/fixtures/raw/S1_R2.fastq.gz"],
         [2, 3], ["S1_run1_raw_1.fastq.gz", "S1_run1_raw_2.fastq.gz"]),
        ("fastqc_raw", "default", "S2",
         ["test/fixtures/raw/S2_R1.fastq.gz",
          "test/fixtures/raw/S2_R2.fastq.gz"],
         [1, 4], ["S2_run1_raw_1.fastq.gz", "S2_run1_raw_2.fastq.gz"]),
        ("fastqc_trimmed", "default", "S1",
         ["intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz"],
         [1, 2], ["S1_run1_trimmed_1.fastq.gz", "S1_run1_trimmed_2.fastq.gz"]),
        ("fastqc_trimmed", "default", "S2",
         ["intermediates/QC_shortreads/remove_phix/S2_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S2_run1_phix_removed_2.unmapped.fastq.gz"],
         [2, 3], ["S2_run1_trimmed_1.fastq.gz", "S2_run1_trimmed_2.fastq.gz"]),
        # sheet paired row exercises the reads_sheet != '' && meta.reads_2 != ''
        # side of fastqc_trimmed's when-gate.
        ("fastqc_trimmed", "sheet", "S2",
         ["intermediates/QC_shortreads/remove_phix/S2_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S2_run1_phix_removed_2.unmapped.fastq.gz"],
         [4, 5], ["S2_run1_trimmed_1.fastq.gz", "S2_run1_trimmed_2.fastq.gz"]),
        # paired per-lane rows of the trimmed rule
        ("fastqc_trimmed", "sheet", "S1_lane1",
         ["intermediates/QC_shortreads/remove_phix/S1_lane1_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S1_lane1_run1_phix_removed_2.unmapped.fastq.gz"],
         [3, 4], ["S1_lane1_run1_trimmed_1.fastq.gz",
                  "S1_lane1_run1_trimmed_2.fastq.gz"]),
        ("fastqc_trimmed", "sheet", "S1_lane2",
         ["intermediates/QC_shortreads/remove_phix/S1_lane2_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S1_lane2_run1_phix_removed_2.unmapped.fastq.gz"],
         [5, 6], ["S1_lane2_run1_trimmed_1.fastq.gz",
                  "S1_lane2_run1_trimmed_2.fastq.gz"]),
    ]
    for rule, kind, sample, in_rels, counts, seen_names in cases:
        sh = shell(kind, rule, sample)
        root = work(f"bc-{rule}-{kind}-{sample}-")
        install_fastqc_stub(root / "stubs")
        for rel, count in zip(in_rels, counts):
            write_gz(root, rel, fastq_records(count, tag=f"{sample}_n{count}_"))
        seed_stale_fastqc(root, rule, sample)
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{rule} {kind} {sample} failed: {p.stderr}")
        outs = check_fastqc_outputs(root, rule, sample, counts)
        check(all("STALE" not in o.read_text() for o in outs),
              f"{rule} {sample}: stale HTML survived rerun")
        files = fastqc_args(root)
        check(files == seen_names, f"{rule} {sample}: fastqc file args {files} != {seen_names}")
        entries = fastqc_meta(root)
        check([e[0] for e in entries] == [n[:-len(".fastq.gz")] for n in seen_names],
              f"{rule} {sample}: stub saw wrong stems: {entries}")
        check([e[2] for e in entries] == counts,
              f"{rule} {sample}: stub counts {entries} != {counts}")
        for rel, entry in zip(in_rels, entries):
            check(entry[1] == os.path.realpath(root / rel),
                  f"{rule} {sample}: symlink did not resolve to {rel}: {entry}")
        check_scratch_gone(root)
        fastqc_failure_matrix(rule, kind, sample, in_rels, counts)


def check_output_paths(root, rule, sample):
    if rule in ("fastqc_raw", "fastqc_raw_sheet"):
        base = f"{sample}_run1_raw"
    else:
        base = f"{sample}_run1_trimmed"
    outdir = Path(root) / "results/QC_shortreads/fastqc"
    return [outdir / f"{base}_1_fastqc.html", outdir / f"{base}_2_fastqc.html"]


def test_fastqc_sheet_rules():
    paired_rels = ["test/fixtures/raw/S2_R1.fastq.gz", "test/fixtures/raw/S2_R2.fastq.gz"]
    single_rel = ["test/fixtures/raw/S1_R1.fastq.gz"]
    il_rel = ["test/fixtures/interleaved_IL1.fastq.gz"]

    cases = [
        # raw sheet paired row: distinct R1/R2 streams
        ("fastqc_raw_sheet", "S2", paired_rels, [2, 3], True, "paired", [2, 3]),
        # raw sheet single and interleaved rows: one stream symlinked to both
        ("fastqc_raw_sheet", "SE1", single_rel, [4], False, "single", [4, 4]),
        ("fastqc_raw_sheet", "IL1", il_rel, [5], False, "interleaved", [5, 5]),
        # paired per-lane rows of the raw sheet rule
        ("fastqc_raw_sheet", "S1_lane1",
         ["test/fixtures/S1_lane1_R1.fastq.gz",
          "test/fixtures/S1_lane1_R2.fastq.gz"],
         [8, 9], True, "paired", [8, 9]),
        ("fastqc_raw_sheet", "S1_lane2",
         ["test/fixtures/S1_lane2_R1.fastq.gz",
          "test/fixtures/S1_lane2_R2.fastq.gz"],
         [10, 11], True, "paired", [10, 11]),
        # trimmed sheet single and interleaved rows: one phiX-removed stream,
        # second HTML mirrored from the first
        ("fastqc_trimmed_sheet", "S1",
         ["intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz"],
         [12], False, "single", [12, 12]),
        ("fastqc_trimmed_sheet", "SE1",
         ["intermediates/QC_shortreads/remove_phix/SE1_run1_phix_removed_1.unmapped.fastq.gz"],
         [6], False, "single", [6, 6]),
        ("fastqc_trimmed_sheet", "IL1",
         ["intermediates/QC_shortreads/remove_phix/IL1_run1_phix_removed_1.unmapped.fastq.gz"],
         [7], False, "interleaved", [7, 7]),
    ]
    for rule, sample, in_rels, in_counts, paired, layout, out_counts in cases:
        sh = shell("sheet", rule, sample)
        root = work(f"bc-{rule}-{sample}-")
        install_fastqc_stub(root / "stubs")
        for rel, count in zip(in_rels, in_counts):
            write_gz(root, rel, fastq_records(count, tag=f"{sample}_n{count}_"))
        seed_stale_fastqc(root, rule, sample)
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{rule} {sample} failed: {p.stderr}")
        outs = check_fastqc_outputs(root, rule, sample, out_counts)
        check(all("STALE" not in o.read_text() for o in outs),
              f"{rule} {sample}: stale HTML survived rerun")
        files = fastqc_args(root)
        if rule == "fastqc_trimmed_sheet":
            check(len(files) == 1,
                  f"{rule} {sample}: trimmed-sheet must call fastqc once: {files}")
            base = f"{sample}_run1_trimmed"
            check(outs[0].read_text() == outs[1].read_text(),
                  f"{rule} {sample}: second HTML not mirrored from first")
        else:
            base = f"{sample}_run1_raw"
            check(len(files) == 2,
                  f"{rule} {sample}: raw-sheet must pass both naming targets: {files}")
        expected_files = ([f"{base}_1.fastq.gz"] if rule == "fastqc_trimmed_sheet"
                          else [f"{base}_1.fastq.gz", f"{base}_2.fastq.gz"])
        check(files == expected_files,
              f"{rule} {sample}: unexpected fastqc inputs {files} != {expected_files}")
        entries = fastqc_meta(root)
        check(len(entries) == len(files), f"{rule} {sample}: meta count mismatch")
        expected_counts = ([in_counts[0]] if rule == "fastqc_trimmed_sheet"
                           else out_counts)
        check([e[2] for e in entries] == expected_counts,
              f"{rule} {sample}: wrong sequence counts {entries} != {expected_counts}")
        if paired:
            check(entries[0][1] == os.path.realpath(root / in_rels[0]) and
                  entries[1][1] == os.path.realpath(root / in_rels[1]),
                  f"{rule} {sample}: paired symlinks resolved incorrectly {entries}")
            check(entries[0][1] != entries[1][1],
                  f"{rule} {sample}: paired inputs collapsed to one stream")
        elif rule == "fastqc_trimmed_sheet":
            check(len(entries) == 1 and
                  entries[0][1] == os.path.realpath(root / in_rels[0]),
                  f"{rule} {sample}: trimmed-sheet stream resolved wrong {entries}")
        else:
            check(len(entries) == 2 and
                  entries[0][1] == entries[1][1] == os.path.realpath(root / in_rels[0]),
                  f"{rule} {sample}: single stream not shared across both targets {entries}")
        check_scratch_gone(root)
        fastqc_failure_matrix(rule, "sheet", sample, in_rels, in_counts)


def test_fastqc_absolute_out_dir():
    """Absolute config.out_dir must not be prefixed with $wd by FASTQC shells."""
    abs_out = temp_dir("bc-abs-out-")
    default_root = make_variant(
        str(temp_dir("bc-abs-default-")),
        [('out_dir = "results"', f'out_dir = "{abs_out}"')],
    )
    sheet_root = make_variant(
        str(temp_dir("bc-abs-sheet-")),
        [('out_dir = "results"', f'out_dir = "{abs_out}"')] + SHEET_REPL,
    )
    default_shells = render_shells("main.oxoflow", cwd=default_root)
    sheet_shells = render_shells("main.oxoflow", cwd=sheet_root)
    cases = [
        ("fastqc_raw", default_shells, "S1",
         ["test/fixtures/raw/S1_R1.fastq.gz",
          "test/fixtures/raw/S1_R2.fastq.gz"], [2, 3]),
        ("fastqc_trimmed", default_shells, "S1",
         ["intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
          "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz"],
         [1, 2]),
        ("fastqc_raw_sheet", sheet_shells, "S2",
         ["test/fixtures/raw/S2_R1.fastq.gz",
          "test/fixtures/raw/S2_R2.fastq.gz"], [4, 5]),
        ("fastqc_trimmed_sheet", sheet_shells, "SE1",
         ["intermediates/QC_shortreads/remove_phix/SE1_run1_phix_removed_1.unmapped.fastq.gz"],
         [6]),
    ]
    outdir = abs_out / "QC_shortreads/fastqc"
    for rule, shells, sample, in_rels, in_counts in cases:
        sh = shell_for(shells, rule, sample)
        check(str(abs_out) in sh, f"{rule} {sample}: absolute out_dir not rendered")
        check(not re.search(r'^out[12]="\$wd/', sh, re.M),
              f"{rule} {sample}: absolute out_dir regression: shell still prefixes with $wd")
        root = work(f"bc-abs-{rule}-{sample}-")
        install_fastqc_stub(root / "stubs")
        for rel, count in zip(in_rels, in_counts):
            write_gz(root, rel, fastq_records(count, tag=f"abs_{sample}_{count}_"))
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{rule} {sample} absolute out_dir failed: {p.stderr}")
        base = (f"{sample}_run1_raw" if rule in ("fastqc_raw", "fastqc_raw_sheet")
                else f"{sample}_run1_trimmed")
        out_counts = ([in_counts[0], in_counts[0]]
                      if rule == "fastqc_trimmed_sheet" else in_counts)
        for idx, count in enumerate(out_counts, start=1):
            out = outdir / f"{base}_{idx}_fastqc.html"
            check(out.is_file(), f"{rule} {sample}: absolute output missing {out}")
            check(f"Total Sequences: {count}" in out.read_text(),
                  f"{rule} {sample}: absolute output content wrong {out}")
        check_scratch_gone(root)


# ---------------------------------------------------------------------------
# Per-lane CAT_FASTQ
# ---------------------------------------------------------------------------
def test_concat_lane_rules():
    for mate in (1, 2):
        rule = f"concat_lane_mate{mate}"
        sh = shell("sheet", rule, "S1")
        in1 = f"intermediates/QC_shortreads/remove_phix/S1_lane1_run1_phix_removed_{mate}.unmapped.fastq.gz"
        in2 = f"intermediates/QC_shortreads/remove_phix/S1_lane2_run1_phix_removed_{mate}.unmapped.fastq.gz"
        out = f"intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_{mate}.unmapped.fastq.gz"
        payload1 = fastq_records(1, tag=f"lane1_m{mate}_")
        payload2 = fastq_records(1, tag=f"lane2_m{mate}_")

        root = work(f"bc-concat-{mate}-")
        p1 = write_gz(root, in1, payload1)
        p2 = write_gz(root, in2, payload2)
        seed = write_bytes(root, out, b"STALE GZIP")
        check(seed.exists() and seed.read_bytes() == b"STALE GZIP", "stale seed failed")
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{rule} failed: {p.stderr}")
        out_path = Path(root) / out
        check(out_path.read_bytes() == p1.read_bytes() + p2.read_bytes(),
              f"{rule}: output is not byte-exact concat of lane gz members")
        decompressed = read_gz(out_path).decode()
        check(decompressed == payload1 + payload2,
              f"{rule}: decompressed payload mismatch")
        records = [ln for ln in decompressed.splitlines() if ln.startswith("@")]
        check(len(records) == 2, f"{rule}: expected 2 FASTQ records, got {records}")
        check_scratch_gone(root)

        # corrupt gzip input: fail closed and clear stale output
        root = work(f"bc-concat-corrupt-{mate}-")
        write_gz(root, in1, payload1)
        write_bytes(root, in2, b"not a gzip stream")
        seed = write_bytes(root, out, b"STALE GZIP")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{rule}: corrupt input accepted")
        check("corrupt gzip input" in p.stderr, f"{rule}: wrong error {p.stderr}")
        check(not seed.exists(), f"{rule}: corrupt input left stale output")
        check_scratch_gone(root)

        # missing lane input: fail closed, stale output cleared
        root = work(f"bc-concat-missing-{mate}-")
        write_gz(root, in1, payload1)
        seed = write_bytes(root, out, b"STALE GZIP")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{rule}: missing lane input accepted")
        check("missing input" in p.stderr, f"{rule}: wrong missing error {p.stderr}")
        check(not seed.exists(), f"{rule}: missing input left stale output")
        check_scratch_gone(root)

        # stale-clear mutation
        root = work(f"bc-concat-stale-mut-{mate}-")
        write_gz(root, in1, payload1)
        seed = write_bytes(root, out, b"STALE GZIP")
        mut = replace_once(sh, 'rm -f -- "$out"', ":")
        p = run_shell(mut, root)
        check(p.returncode != 0, f"{rule}: stale mutation unexpectedly passed")
        check(seed.exists() and seed.read_bytes() == b"STALE GZIP",
              f"{rule}: stale-clear mutation not caught")
        check_scratch_gone(root)

        # input==output canonical-path guard (symlinked output/input aliases)
        root = work(f"bc-concat-guard-{mate}-")
        shared = write_gz(root, "shared_link_target.fastq.gz", payload1)
        out_path = Path(root) / out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.symlink_to(shared)
        in1_path = Path(root) / in1
        in1_path.parent.mkdir(parents=True, exist_ok=True)
        in1_path.symlink_to(shared)
        write_gz(root, in2, payload2)
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{rule}: input==output alias not rejected")
        check("input path equals output" in p.stderr,
              f"{rule}: guard error missing: {p.stderr}")
        check(out_path.is_symlink(), f"{rule}: guard deleted aliased output")
        check(read_gz(shared).decode() == payload1, f"{rule}: shared target modified")
        check_scratch_gone(root)

        mut = replace_line(sh, '[ "$real" != "$out_real" ]')
        root = work(f"bc-concat-guard-mut-{mate}-")
        shared = write_gz(root, "shared_link_target.fastq.gz", payload1)
        out_path = Path(root) / out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.symlink_to(shared)
        in1_path = Path(root) / in1
        in1_path.parent.mkdir(parents=True, exist_ok=True)
        in1_path.symlink_to(shared)
        write_gz(root, in2, payload2)
        p = run_shell(mut, root)
        check(p.returncode == 0, f"{rule}: input==output guard mutation not caught: {p.stderr}")
        check(out_path.read_bytes() ==
              shared.read_bytes() + (Path(root) / in2).read_bytes(),
              f"{rule}: mutated output payload mismatch")
        check_scratch_gone(root)


# ---------------------------------------------------------------------------
# Sheet-mode SPAdes (interleaved)
# ---------------------------------------------------------------------------
def spades_setup(prefix):
    root = work(prefix)
    install_spades_sheet_stub(root / "stubs")
    in_rel = "intermediates/QC_shortreads/remove_phix/IL1_run1_phix_removed_1.unmapped.fastq.gz"
    write_gz(root, in_rel, fastq_records(2, tag="il_"))
    out_gz = "intermediates/assembly/SPAdes/SPAdes-IL1.scaffolds.fa.gz"
    out_log = "results/Assembly/SPAdes/SPAdes-IL1.spades.log"
    return root, in_rel, out_gz, out_log


def test_spades_interleaved_sheet():
    sh = shell("sheet", "spades_interleaved_sheet", "IL1")
    check("--12 reads.fastq.gz" in sh, "spades interleaved shell missing --12")
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-interleaved-")
    seed_gz = write_bytes(root, out_gz, b"STALE GZ")
    seed_log = write_bytes(root, out_log, b"STALE LOG\n")
    p = run_shell(sh, root)
    check(p.returncode == 0, f"spades_interleaved_sheet failed: {p.stderr}")
    gz_path = Path(root) / out_gz
    log_path = Path(root) / out_log
    check(gz_path.is_file() and log_path.is_file(),
          "spades_interleaved_sheet outputs missing")
    check(read_gz(gz_path) == b">contig_1\nACGTACGT\n",
          f"spades scaffolds content wrong: {read_gz(gz_path)!r}")
    check(gz_path.read_bytes()[4:8] == b"\x00\x00\x00\x00",
          "spades gzip header is not deterministic (mtime != 0)")
    check("SPAdes: 1 contigs, 8 bp" in log_path.read_text(),
          f"spades log content wrong: {log_path.read_text()!r}")
    lines = stub_log(root).splitlines()
    spades_lines = [l for l in lines if l.startswith("spades.py ") and " input " not in l]
    check(len(spades_lines) == 1, f"spades.py stub invocation count wrong: {spades_lines}")
    toks = spades_lines[0].split()
    check(toks[0] == "spades.py" and toks[1:3] == ["--meta", "--threads"] and toks[3] == "10",
          f"spades argv mismatch: {toks}")
    check(toks[4] == "--memory" and toks[5].isdigit() and int(toks[5]) > 0,
          f"spades memory arg invalid: {toks}")
    check(toks[6:] == ["--12", "reads.fastq.gz", "-o", "./"],
          f"spades interleaved argv mismatch: {toks}")
    check("-1" not in toks and "-2" not in toks,
          f"spades interleaved shell used paired flags: {toks}")
    meta = [l for l in lines if l.startswith("spades.py input ")]
    check(meta and meta[-1] == "spades.py input " + os.path.realpath(root / in_rel),
          f"spades interleaved input path wrong: {meta}")
    check_scratch_gone(root)

    # empty assembly result channel: accepted as empty decompressed output
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-empty-")
    p = run_shell(sh, root, {"SPADES_SHEET_STUB_MODE": "empty_assembly"})
    check(p.returncode == 0, f"spades empty assembly failed: {p.stderr}")
    check(read_gz(root / out_gz) == b"", "spades empty assembly not empty")
    check((root / out_log).stat().st_size > 0, "spades empty log missing")
    check_scratch_gone(root)

    # zero-contig branch: missing scaffolds.fasta is emitted as empty file
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-noscaf-")
    p = run_shell(sh, root, {"SPADES_SHEET_STUB_MODE": "no_scaffolds"})
    check(p.returncode == 0, f"spades zero-contig branch failed: {p.stderr}")
    check(read_gz(root / out_gz) == b"", "spades zero-contig output not empty")
    check_scratch_gone(root)
    mut = replace_once(sh, "touch scaffolds.fasta", ":")
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-noscaf-mut-")
    p = run_shell(mut, root, {"SPADES_SHEET_STUB_MODE": "no_scaffolds"})
    check(p.returncode != 0, "spades zero-contig touch mutation not caught")

    # failure after output: stale outputs cleared, no published files
    seed_gz = write_bytes(root, out_gz, b"STALE GZ")
    seed_log = write_bytes(root, out_log, b"STALE LOG\n")
    p = run_shell(sh, root, {"SPADES_SHEET_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "spades failure masked")
    check(not seed_gz.exists() and not seed_log.exists(),
          "spades failed rerun left stale outputs")
    check_scratch_gone(root)

    # missing/empty log guards
    for mode in ("missing_log", "empty_log"):
        root, in_rel, out_gz, out_log = spades_setup(f"bc-spades-{mode}-")
        seed = write_bytes(root, out_gz, b"STALE GZ")
        p = run_shell(sh, root, {"SPADES_SHEET_STUB_MODE": mode})
        check(p.returncode != 0, f"spades {mode} accepted")
        check(not seed.exists() and not (root / out_log).exists(),
              f"spades {mode} left outputs")
        check_scratch_gone(root)

    # log-validation mutation: dropping the non-empty log checks lets empty_log pass
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-logmut-")
    p = run_shell(sh, root, {"SPADES_SHEET_STUB_MODE": "empty_log"})
    check(p.returncode != 0, "spades empty_log guard missing")
    mut = re.sub(r'^\[ -s spades\.log \] \|\| .*$', ':', sh, flags=re.M)
    mut = re.sub(r'^\[ -s "\$out_gz" \] && \[ -s "\$out_log" \] \|\| .*$', ':', mut, flags=re.M)
    check(mut != sh, "spades log-guard mutation anchor missing")
    p = run_shell(mut, root, {"SPADES_SHEET_STUB_MODE": "empty_log"})
    check(p.returncode == 0, "spades log-guard mutation not caught")

    # missing input clears stale outputs and fails closed
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-noinput-")
    (Path(root) / in_rel).unlink()
    seed_gz = write_bytes(root, out_gz, b"STALE GZ")
    p = run_shell(sh, root)
    check(p.returncode != 0, "spades missing input accepted")
    check("spades_interleaved_sheet: missing input" in p.stderr,
          f"spades missing-input shell guard error missing: {p.stderr}")
    check(not seed_gz.exists(), "spades missing input left stale output")
    check_scratch_gone(root)

    # strict-mode mutation and stale-clear mutation
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-strict-mut-")
    mut = replace_once(sh, "set -euo pipefail", "set +e")
    p = run_shell(mut, root, {"SPADES_SHEET_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "spades strict-mode mutation not caught")
    root, in_rel, out_gz, out_log = spades_setup("bc-spades-stale-mut-")
    seed_gz = write_bytes(root, out_gz, b"STALE GZ")
    seed_log = write_bytes(root, out_log, b"STALE LOG\n")
    mut = replace_once(sh, 'rm -f -- "$out_gz" "$out_log"', ":")
    p = run_shell(mut, root, {"SPADES_SHEET_STUB_MODE": "fail_no_output"})
    check(p.returncode != 0, "spades stale mutation unexpectedly passed")
    check(seed_gz.exists() and seed_log.exists(), "spades stale-clear mutation not caught")
    check_scratch_gone(root)


# ---------------------------------------------------------------------------
# Sheet-mode MEGAHIT (interleaved / single)
# ---------------------------------------------------------------------------
def megahit_setup(prefix, sample):
    root = work(prefix)
    install_megahit_sheet_stub(root / "stubs")
    install_pigz_stub(root / "stubs")
    in_rel = (f"intermediates/QC_shortreads/remove_phix/"
              f"{sample}_run1_phix_removed_1.unmapped.fastq.gz")
    write_gz(root, in_rel, fastq_records(2, tag=f"{sample}_"))
    out_gz = f"intermediates/assembly/MEGAHIT/MEGAHIT-{sample}.contigs.fa.gz"
    out_log = f"results/Assembly/MEGAHIT/MEGAHIT-{sample}.log"
    return root, in_rel, out_gz, out_log


def test_megahit_sheet_rules():
    for rule, sample, layout, flag in [
        ("megahit_interleaved_sheet", "IL1", "interleaved", "--12"),
        ("megahit_single_sheet", "SE1", "single", "-r"),
    ]:
        sh = shell("sheet", rule, sample)
        check(f"{flag} reads.fastq.gz" in sh,
              f"{rule}: rendered shell lacks {flag} branch")
        env = {"MEGAHIT_EXPECT_MODE": layout}
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-", sample)
        seed_gz = write_bytes(root, out_gz, b"STALE GZ")
        seed_log = write_bytes(root, out_log, b"STALE LOG\n")
        p = run_shell(sh, root, env)
        check(p.returncode == 0, f"{rule} failed: {p.stderr}")
        gz_path = Path(root) / out_gz
        log_path = Path(root) / out_log
        check(read_gz(gz_path) == b">k1\nACGTACGT\n",
              f"{rule}: contigs content wrong: {read_gz(gz_path)!r}")
        check(gz_path.read_bytes()[4:8] == b"\x00\x00\x00\x00",
              f"{rule}: gzip header mtime not deterministic")
        check("megahit log: 1 contig, 8 bp" in log_path.read_text(),
              f"{rule}: log content wrong")
        lines = stub_log(root).splitlines()
        meg_lines = [l for l in lines if l.startswith("megahit ") and " input " not in l]
        check(len(meg_lines) == 1, f"{rule}: megahit invocation count wrong: {meg_lines}")
        toks = meg_lines[0].split()
        check(toks[:1] == ["megahit"] and toks[1] == "-m" and toks[2].isdigit()
              and int(toks[2]) > 0, f"{rule}: megahit -m invalid: {toks}")
        check(toks[3:5] == ["-t", "8"], f"{rule}: megahit threads mismatch: {toks}")
        check(toks[5:] == [flag, "reads.fastq.gz", "--out-prefix", f"MEGAHIT-{sample}"],
              f"{rule}: megahit {flag} argv mismatch: {toks}")
        check("-1" not in toks and "-2" not in toks,
              f"{rule}: sheet megahit used paired flags: {toks}")
        meta = [l for l in lines if l.startswith("megahit input ")]
        check(meta and meta[-1] == "megahit input " + os.path.realpath(root / in_rel),
              f"{rule}: megahit input path wrong: {meta}")
        pigz_lines = [l for l in lines if l.startswith("pigz ")]
        check(len(pigz_lines) == 1, f"{rule}: pigz invocation count wrong: {pigz_lines}")
        ptoks = pigz_lines[0].split()
        check(len(ptoks) == 6 and ptoks[:4] == ["pigz", "--no-name", "-p", "8"],
              f"{rule}: pigz argv mismatch: {ptoks}")
        check(ptoks[4].endswith(".fa") and ptoks[5].endswith(".fa"),
              f"{rule}: pigz inputs missing: {ptoks}")
        check_scratch_gone(root)

        # empty contig fasta is a valid edge output (gzip is non-empty)
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-empty-", sample)
        p = run_shell(sh, root, dict(env, MEGAHIT_SHEET_STUB_MODE="empty_contigs"))
        check(p.returncode == 0, f"{rule} empty contigs failed: {p.stderr}")
        check(read_gz(root / out_gz) == b"", f"{rule} empty contigs not empty")
        check((root / out_log).stat().st_size > 0, f"{rule} empty cntigs log missing")
        check_scratch_gone(root)

        # failure after output: stale outputs cleared
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-fail-", sample)
        seed_gz = write_bytes(root, out_gz, b"STALE GZ")
        seed_log = write_bytes(root, out_log, b"STALE LOG\n")
        p = run_shell(sh, root, dict(env, MEGAHIT_SHEET_STUB_MODE="fail_after_output"))
        check(p.returncode != 0, f"{rule}: failure masked")
        check(not seed_gz.exists() and not seed_log.exists(),
              f"{rule}: failed rerun left stale outputs")
        check_scratch_gone(root)

        for mode in ("missing_contigs", "missing_log", "empty_log"):
            root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-{mode}-", sample)
            seed = write_bytes(root, out_gz, b"STALE GZ")
            p = run_shell(sh, root, dict(env, MEGAHIT_SHEET_STUB_MODE=mode))
            check(p.returncode != 0, f"{rule}: {mode} accepted")
            check(not seed.exists() and not (root / out_log).exists(),
                  f"{rule}: {mode} left outputs")
            check_scratch_gone(root)

        # missing input clears stale outputs
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-noin-", sample)
        (Path(root) / in_rel).unlink()
        seed_gz = write_bytes(root, out_gz, b"STALE GZ")
        p = run_shell(sh, root, env)
        check(p.returncode != 0, f"{rule}: missing input accepted")
        check(f"{rule}: missing input" in p.stderr,
              f"{rule}: missing-input shell guard error missing: {p.stderr}")
        check(not seed_gz.exists(), f"{rule}: missing input left stale output")
        check_scratch_gone(root)

        # strict-mode mutation
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-strict-mut-", sample)
        mut = replace_once(sh, "set -euo pipefail", "set +e")
        p = run_shell(mut, root, dict(env, MEGAHIT_SHEET_STUB_MODE="fail_after_output"))
        check(p.returncode == 0, f"{rule}: strict mutation not caught")

        # stale-clear mutation
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-stale-mut-", sample)
        seed_gz = write_bytes(root, out_gz, b"STALE GZ")
        seed_log = write_bytes(root, out_log, b"STALE LOG\n")
        mut = replace_once(sh, 'rm -f -- "$out_gz" "$out_log"', ":")
        p = run_shell(mut, root, dict(env, MEGAHIT_SHEET_STUB_MODE="fail_no_output"))
        check(p.returncode != 0, f"{rule}: stale mutation unexpectedly passed")
        check(seed_gz.exists() and seed_log.exists(),
              f"{rule}: stale-clear mutation not caught")
        check_scratch_gone(root)

        # pigz --no-name contract mutation (stub rejects missing --no-name)
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-pigz-mut-", sample)
        p = run_shell(sh, root, env)
        check(p.returncode == 0, f"{rule}: baseline before pigz mutation failed")
        mut = replace_once(sh, "    --no-name \\\n", "")
        root, in_rel, out_gz, out_log = megahit_setup(f"bc-{rule}-pigz-mut2-", sample)
        p = run_shell(mut, root, env)
        check(p.returncode != 0, f"{rule}: pigz --no-name mutation not caught")

    # branch-flag mutation: single branch using --12 is rejected by the stub
    root, in_rel, out_gz, out_log = megahit_setup("bc-megahit-flag-mut-", "SE1")
    sh_single = shell("sheet", "megahit_single_sheet", "SE1")
    mut = replace_once(sh_single, "-r reads.fastq.gz", "--12 reads.fastq.gz")
    p = run_shell(mut, root, {"MEGAHIT_EXPECT_MODE": "single"})
    check(p.returncode != 0, "megahit single-branch flag mutation not caught")


# ---------------------------------------------------------------------------
# GUNZIP
# ---------------------------------------------------------------------------
def test_gunzip_rules():
    cases = [
        ("gunzip_spades", "default", "S1",
         "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz",
         "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa"),
        ("gunzip_megahit", "default", "S1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa.gz",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa"),
        ("gunzip_spades", "sheet", "S2",
         "intermediates/assembly/SPAdes/SPAdes-S2.scaffolds.fa.gz",
         "intermediates/assembly/SPAdes/SPAdes-S2.scaffolds.fa"),
        ("gunzip_spades", "sheet", "IL1",
         "intermediates/assembly/SPAdes/SPAdes-IL1.scaffolds.fa.gz",
         "intermediates/assembly/SPAdes/SPAdes-IL1.scaffolds.fa"),
        ("gunzip_megahit", "sheet", "S2",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S2.contigs.fa.gz",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S2.contigs.fa"),
        ("gunzip_megahit", "sheet", "SE1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-SE1.contigs.fa.gz",
         "intermediates/assembly/MEGAHIT/MEGAHIT-SE1.contigs.fa"),
        ("gunzip_megahit", "sheet", "IL1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-IL1.contigs.fa.gz",
         "intermediates/assembly/MEGAHIT/MEGAHIT-IL1.contigs.fa"),
    ]
    payload = b">contig1\nACGT\n>contig2\nTTAA\n"
    for rule, kind, sample, in_rel, out_rel in cases:
        label = f"{rule} {kind} {sample}"
        sh = shell(kind, rule, sample)
        root = work(f"bc-{rule}-{kind}-{sample}-")
        write_gz(root, in_rel, payload)
        seed = write_bytes(root, out_rel, b"STALE CONTENT\n")
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{label} failed: {p.stderr}")
        out_path = Path(root) / out_rel
        check(out_path.is_file(), f"{label}: missing output")
        check(out_path.read_bytes() == payload,
              f"{label}: output bytes mismatch")
        check(out_path.read_text() == payload.decode(),
              f"{label}: text mismatch")
        check(out_path.read_text().count(">") == 2,
              f"{label}: expected two fasta records")
        check("STALE" not in out_path.read_text(),
              f"{label}: stale output survived rerun")
        check_scratch_gone(root)

        # empty decompressed output is valid (upstream gzip -cd succeeds with
        # a zero-byte stream and the shell publishes the empty file)
        root = work(f"bc-{rule}-{kind}-{sample}-empty-")
        write_gz(root, in_rel, b"")
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{label} empty stream failed: {p.stderr}")
        out_path = Path(root) / out_rel
        check(out_path.is_file() and out_path.read_bytes() == b"",
              f"{label}: empty stream output wrong")
        check_scratch_gone(root)

        # corrupt gzip: fail closed, stale cleared
        root = work(f"bc-{rule}-{kind}-{sample}-corrupt-")
        write_bytes(root, in_rel, b"not gzip data")
        seed = write_bytes(root, out_rel, b"STALE CONTENT\n")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: corrupt input accepted")
        check(not seed.exists(), f"{label}: corrupt input left stale output")
        check_scratch_gone(root)

        # strict-mode mutation: corrupt gzip with set +e returns 0
        mut = replace_once(sh, "set -euo pipefail", "set +e")
        root = work(f"bc-{rule}-{kind}-{sample}-strict-mut-")
        write_bytes(root, in_rel, b"not gzip data")
        p = run_shell(mut, root)
        check(p.returncode == 0, f"{label}: strict mutation not caught")
        check_scratch_gone(root)

        # missing input clears stale output
        root = work(f"bc-{rule}-{kind}-{sample}-missing-")
        seed = write_bytes(root, out_rel, b"STALE CONTENT\n")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: missing input accepted")
        check("missing input" in p.stderr,
              f"{label}: missing input error wrong: {p.stderr}")
        check(not seed.exists(), f"{label}: missing input left stale output")
        check_scratch_gone(root)

        # input==output symlink guard + mutation
        root = work(f"bc-{rule}-{kind}-{sample}-guard-")
        in_path = write_gz(root, in_rel, payload)
        out_path = Path(root) / out_rel
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.symlink_to(in_path)
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: input==output alias not rejected")
        check("input path equals output" in p.stderr,
              f"{label}: guard error missing: {p.stderr}")
        check(out_path.is_symlink(), f"{label}: guard removed aliased output")
        check(read_gz(in_path) == payload, f"{label}: guard modified shared target")
        check_scratch_gone(root)

        mut = replace_line(sh, '[ "$in_real" != "$out_real" ]')
        root = work(f"bc-{rule}-{kind}-{sample}-guard-mut-")
        in_path = write_gz(root, in_rel, payload)
        out_path = Path(root) / out_rel
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.symlink_to(in_path)
        p = run_shell(mut, root)
        check(p.returncode == 0, f"{label}: guard mutation not caught: {p.stderr}")
        check(out_path.is_file() and not out_path.is_symlink() and
              out_path.read_bytes() == payload,
              f"{label}: guard mutation output wrong")
        check_scratch_gone(root)

        # stale-clear mutation
        root = work(f"bc-{rule}-{kind}-{sample}-stale-mut-")
        write_bytes(root, in_rel, b"not gzip data")
        seed = write_bytes(root, out_rel, b"STALE CONTENT\n")
        mut = replace_once(sh, 'rm -f -- "$out"', ":")
        p = run_shell(mut, root)
        check(p.returncode != 0, f"{label}: stale mutation unexpectedly passed")
        check(seed.exists() and seed.read_bytes() == b"STALE CONTENT\n",
              f"{label}: stale-clear mutation not caught")
        check_scratch_gone(root)


# ---------------------------------------------------------------------------
# BOWTIE2_ASSEMBLY_BUILD
# ---------------------------------------------------------------------------

def bt2_setup(prefix, in_rel):
    root = work(prefix)
    install_bowtie2_build_stub(root / "stubs")
    write_bytes(root, in_rel, b">c1\nACGTACGT\n")
    return root


def test_bowtie2_build_rules():
    cases = [
        ("bowtie2_build_spades", "default", "S1",
         "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
         "intermediates/binning/assembly_index/SPAdes", "SPAdes-S1"),
        ("bowtie2_build_spades", "sheet", "IL1",
         "intermediates/assembly/SPAdes/SPAdes-IL1.scaffolds.fa",
         "intermediates/binning/assembly_index/SPAdes", "SPAdes-IL1"),
        ("bowtie2_build_spades", "sheet", "S2",
         "intermediates/assembly/SPAdes/SPAdes-S2.scaffolds.fa",
         "intermediates/binning/assembly_index/SPAdes", "SPAdes-S2"),
        ("bowtie2_build_megahit", "default", "S1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa",
         "intermediates/binning/assembly_index/MEGAHIT", "MEGAHIT-S1"),
        ("bowtie2_build_megahit", "sheet", "SE1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-SE1.contigs.fa",
         "intermediates/binning/assembly_index/MEGAHIT", "MEGAHIT-SE1"),
        ("bowtie2_build_megahit", "sheet", "IL1",
         "intermediates/assembly/MEGAHIT/MEGAHIT-IL1.contigs.fa",
         "intermediates/binning/assembly_index/MEGAHIT", "MEGAHIT-IL1"),
        ("bowtie2_build_megahit", "sheet", "S2",
         "intermediates/assembly/MEGAHIT/MEGAHIT-S2.contigs.fa",
         "intermediates/binning/assembly_index/MEGAHIT", "MEGAHIT-S2"),
    ]
    exts = ["1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"]
    stale_block = ("for ext in 1.bt2 2.bt2 3.bt2 4.bt2 rev.1.bt2 rev.2.bt2; do\n"
                   '    rm -f -- "$outdir/$prefix.$ext" "$outdir/$prefix.${ext}l"\n'
                   "done")
    for rule, kind, sample, in_rel, outdir_rel, prefix in cases:
        label = f"{rule} {kind} {sample}"
        sh = shell(kind, rule, sample)
        other = prefix[:-len(sample)] + ("S1" if sample == "S2" else "S2")
        dotted_file = f"{prefix}.extra.1.bt2"

        def sibling_bytes(root, name, desc):
            f = Path(root) / outdir_rel / name
            check(f.is_file(), f"{label}: {desc} {name} missing/deleted")
            return f.read_bytes()

        def seed_index(root):
            outdir = Path(root) / outdir_rel
            outdir.mkdir(parents=True, exist_ok=True)
            (outdir / f"{prefix}.1.bt2").write_bytes(b"OLD")
            (outdir / f"{prefix}.rev.1.bt2").write_bytes(b"OLDREV")
            for ext in exts:
                (outdir / f"{prefix}.{ext}l").write_bytes(
                    f"OLDL-{ext}".encode())
            (outdir / f"{other}.1.bt2").write_bytes(b"S2KEEP")
            (outdir / dotted_file).write_bytes(b"DOTTEDKEEP")

        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-", in_rel)
        outdir = Path(root) / outdir_rel
        seed_index(root)
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{label} failed: {p.stderr}")
        size = len(b">c1\nACGTACGT\n")
        for ext in exts:
            f = outdir / f"{prefix}.{ext}"
            check(f.is_file(), f"{label}: missing published {f.name}")
            check(f.read_bytes() == b"BT2|" + f"{prefix}|{ext}|1|{size}\n".encode(),
                  f"{label}: wrong index content {f.name}: {f.read_bytes()!r}")
            check(not (outdir / f"{prefix}.{ext}l").exists(),
                  f"{label}: stale .bt2l variant survived: {prefix}.{ext}l")
        check(sibling_bytes(root, f"{other}.1.bt2", "other sample") == b"S2KEEP",
              f"{label}: stale clear deleted another sample's index")
        check(sibling_bytes(root, dotted_file, "dotted sibling") == b"DOTTEDKEEP",
              f"{label}: stale clear deleted dotted sibling id {dotted_file}")
        lines = stub_log(root).splitlines()
        b2 = [l for l in lines if l.split()[1:3] == ["--threads", "1"] and len(l.split()) == 5]
        check(len(b2) == 1, f"{label}: build invocation count wrong: {b2}")
        toks = b2[0].split()
        check(toks[0].endswith("-build"), f"{rule}: wrong executable: {toks[0]}")
        check(len(toks) == 5 and toks[1] == "--threads" and toks[2] == "1",
              f"{label}: threads argv wrong: {toks}")
        check(os.path.isabs(toks[3]) and
              os.path.realpath(toks[3]) == os.path.realpath(root / in_rel),
              f"{label}: input path wrong: {toks[3]}")
        check(toks[4] == prefix, f"{label}: index prefix wrong: {toks[4]}")
        check("$OLDPWD" not in sh, f"{label}: shell depends on $OLDPWD")
        check_scratch_gone(root)

        # failure after output: stale cleared, no sample index published,
        # sibling and dotted-sibling files preserved
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-fail-", in_rel)
        seed_index(root)
        outdir = Path(root) / outdir_rel
        p = run_shell(sh, root, {"BOWTIE2_BUILD_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, f"{label}: failure masked")
        for ext in exts:
            check(not (outdir / f"{prefix}.{ext}").exists(),
                  f"{label}: failed rerun left stale {ext}")
            check(not (outdir / f"{prefix}.{ext}l").exists(),
                  f"{label}: failed rerun left stale {ext}l")
        check(sibling_bytes(root, f"{other}.1.bt2", "other sample") == b"S2KEEP",
              f"{label}: failed rerun deleted other sample")
        check(sibling_bytes(root, dotted_file, "dotted sibling") == b"DOTTEDKEEP",
              f"{label}: failed rerun deleted dotted sibling")
        check_scratch_gone(root)

        # partial/empty index output modes fail closed
        for mode in ("missing_2", "empty_rev2"):
            root = bt2_setup(f"bc-{rule}-{kind}-{sample}-{mode}-", in_rel)
            seed_index(root)
            outdir = Path(root) / outdir_rel
            p = run_shell(sh, root, {"BOWTIE2_BUILD_STUB_MODE": mode})
            check(p.returncode != 0, f"{label}: {mode} accepted")
            for ext in exts:
                check(not (outdir / f"{prefix}.{ext}").exists(),
                      f"{label}: {mode} left/published {ext}")
                check(not (outdir / f"{prefix}.{ext}l").exists(),
                      f"{label}: {mode} left stale {ext}l")
            check(sibling_bytes(root, f"{other}.1.bt2", "other sample") == b"S2KEEP",
                  f"{label}: {mode} deleted other sample")
            check(sibling_bytes(root, dotted_file, "dotted sibling") == b"DOTTEDKEEP",
                  f"{label}: {mode} deleted dotted sibling")
            check_scratch_gone(root)

        # missing input clears stale sample index and fails through shell guard
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-noinput-", in_rel)
        (Path(root) / in_rel).unlink()
        seed_index(root)
        outdir = Path(root) / outdir_rel
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: missing input accepted")
        check(f"{rule}: missing/empty assembly" in p.stderr,
              f"{label}: missing-input shell guard error missing: {p.stderr}")
        for ext in exts:
            check(not (outdir / f"{prefix}.{ext}").exists(),
                  f"{label}: missing input left stale {ext}")
            check(not (outdir / f"{prefix}.{ext}l").exists(),
                  f"{label}: missing input left stale {ext}l")
        check(sibling_bytes(root, f"{other}.1.bt2", "other sample") == b"S2KEEP",
              f"{label}: missing input deleted other sample")
        check(sibling_bytes(root, dotted_file, "dotted sibling") == b"DOTTEDKEEP",
              f"{label}: missing input deleted dotted sibling")
        check_scratch_gone(root)

        # input-inside-output guard + guard mutation
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-guard-", in_rel)
        outdir = Path(root) / outdir_rel
        outdir.mkdir(parents=True, exist_ok=True)
        target = outdir / "real_assembly.fa"
        target.write_bytes(b">c1\nACGTACGT\n")
        in_path = Path(root) / in_rel
        in_path.parent.mkdir(parents=True, exist_ok=True)
        if in_path.exists() or in_path.is_symlink():
            in_path.unlink()
        in_path.symlink_to(target)
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: input-inside-output accepted")
        check("input inside output directory" in p.stderr,
              f"{label}: guard error missing: {p.stderr}")
        check(target.is_file(), f"{label}: guard removed input target")
        check_scratch_gone(root)

        mut = replace_line(sh, 'case "$in_real" in "$outdir_real"/*')
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-guard-mut-", in_rel)
        outdir = Path(root) / outdir_rel
        outdir.mkdir(parents=True, exist_ok=True)
        target = outdir / "real_assembly.fa"
        target.write_bytes(b">c1\nACGTACGT\n")
        in_path = Path(root) / in_rel
        in_path.parent.mkdir(parents=True, exist_ok=True)
        if in_path.exists() or in_path.is_symlink():
            in_path.unlink()
        in_path.symlink_to(target)
        p = run_shell(mut, root)
        check(p.returncode == 0, f"{label}: guard mutation not caught: {p.stderr}")
        check((outdir / f"{prefix}.1.bt2").is_file(),
              f"{label}: guard mutation did not publish index")
        check_scratch_gone(root)

        # strict-mode mutation
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-strict-mut-", in_rel)
        mut = replace_once(sh, "set -euo pipefail", "set +e")
        p = run_shell(mut, root, {"BOWTIE2_BUILD_STUB_MODE": "fail_after_output"})
        check(p.returncode == 0, f"{label}: strict-mode mutation not caught")
        check_scratch_gone(root)

        # stale-clear mutation: stale sample files survive a failed rerun,
        # while sibling and dotted-sibling files are untouched
        root = bt2_setup(f"bc-{rule}-{kind}-{sample}-stale-mut-", in_rel)
        seed_index(root)
        outdir = Path(root) / outdir_rel
        mut = replace_once(sh, stale_block, ":")
        p = run_shell(mut, root, {"BOWTIE2_BUILD_STUB_MODE": "fail_no_output"})
        check(p.returncode != 0, f"{label}: stale mutation unexpectedly passed")
        check(sibling_bytes(root, f"{prefix}.1.bt2", "stale sample") == b"OLD",
              f"{label}: stale-clear mutation not caught")
        check(sibling_bytes(root, f"{prefix}.rev.1.bt2", "stale sample") == b"OLDREV",
              f"{label}: stale-clear mutation left other stale index file")
        check(sibling_bytes(root, f"{prefix}.1.bt2l", "stale sample") ==
              b"OLDL-1.bt2", f"{label}: stale-clear mutation left stale 1.bt2l")
        check(sibling_bytes(root, f"{prefix}.rev.2.bt2l", "stale sample") ==
              b"OLDL-rev.2.bt2", f"{label}: stale-clear mutation left stale rev.2.bt2l")
        check(sibling_bytes(root, f"{other}.1.bt2", "other sample") == b"S2KEEP",
              f"{label}: stale mutation touched other sample")
        check(sibling_bytes(root, dotted_file, "dotted sibling") == b"DOTTEDKEEP",
              f"{label}: stale mutation touched dotted sibling")
        check_scratch_gone(root)


# ---------------------------------------------------------------------------
# quast_megahit
# ---------------------------------------------------------------------------
def quast_setup(prefix, sample):
    root = work(prefix)
    install_quast_stub(root / "stubs")
    in_rel = f"intermediates/assembly/MEGAHIT/MEGAHIT-{sample}.contigs.fa"
    write_bytes(root, in_rel, b">c1\nACGTACGT\n")
    return root, in_rel


def test_quast_megahit():
    cases = [
        ("default", "S1"),
        ("sheet", "S2"),
        ("sheet", "SE1"),
        ("sheet", "IL1"),
    ]
    for kind, sample in cases:
        label = f"quast_megahit {kind} {sample}"
        sh = shell(kind, "quast_megahit", sample)
        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-", sample)
        outdir = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}"
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "stale.txt").write_text("STALE\n")
        (outdir / "report_rawassemblies.tsv").write_text("STALE REPORT\n")
        inter = Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv"
        inter.parent.mkdir(parents=True, exist_ok=True)
        inter.write_text("STALE INTERMEDIATE\n")
        p = run_shell(sh, root)
        check(p.returncode == 0, f"{label} failed: {p.stderr}")
        report = "Assembly\tlength\n" + f"MEGAHIT-{sample}\t100\n"
        for rel in (
            f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv",
            f"results/Assembly/MEGAHIT/QC/{sample}/report_rawassemblies.tsv",
            f"results/Assembly/MEGAHIT/QC/{sample}/transposed_report.tsv",
        ):
            f = Path(root) / rel
            check(f.is_file() and f.read_text() == report,
                  f"{label}: report content wrong at {rel}: {f.read_text() if f.exists() else 'MISSING'}")
        html = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}/report.html"
        check(html.is_file() and f"quast MEGAHIT-{sample}" in html.read_text(),
              f"{label}: HTML wrong")
        for d in ("basic_stats", "contigs_reports"):
            check((Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}" / d).is_dir(),
                  f"{label}: missing {d}")
        check(not (outdir / "stale.txt").exists(),
              f"{label}: stale output directory file survived rerun")
        check("STALE" not in inter.read_text(),
              f"{label}: stale intermediate survived")
        lines = stub_log(root).splitlines()
        mq = [l for l in lines if l.startswith("metaquast ") and " input " not in l]
        check(len(mq) == 1, f"{label}: metaquast invocation count wrong: {mq}")
        toks = mq[0].split()
        check(toks == ["metaquast", "--threads", "1", "--rna-finding",
                       "--max-ref-number", "0", "-l", f"MEGAHIT-{sample}",
                       "assembly.fa", "-o", "QUAST"],
              f"{label}: metaquast argv mismatch: {toks}")
        meta = [l for l in lines if l.startswith("metaquast input ")]
        check(meta and meta[-1] == (
            "metaquast input " + os.path.realpath(root / in_rel) +
            " label=MEGAHIT-" + sample),
              f"{label}: input/label metadata wrong: {meta}")
        check_scratch_gone(root)

        # failure-after-output clears stale outputs and leaves nothing published
        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-fail-", sample)
        outdir = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}"
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "stale.txt").write_text("STALE\n")
        inter = Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv"
        inter.parent.mkdir(parents=True, exist_ok=True)
        inter.write_text("STALE\n")
        p = run_shell(sh, root, {"QUAST_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, f"{label}: failure masked")
        check(not outdir.exists(), f"{label}: failed rerun left outdir")
        check(not inter.exists(), f"{label}: failed rerun left intermediate report")
        check_scratch_gone(root)

        for mode in ("missing_report", "empty_html"):
            root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-{mode}-", sample)
            p = run_shell(sh, root, {"QUAST_STUB_MODE": mode})
            check(p.returncode != 0, f"{label}: {mode} accepted")
            check(not (Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}").exists(),
                  f"{label}: {mode} published output")
            check(not (Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv").exists(),
                  f"{label}: {mode} published intermediate")
            check_scratch_gone(root)

        # missing/empty input fail closed and clear stale outputs
        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-noinput-", sample)
        (Path(root) / in_rel).unlink()
        outdir = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}"
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "stale.txt").write_text("STALE\n")
        inter = Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv"
        inter.parent.mkdir(parents=True, exist_ok=True)
        inter.write_text("STALE\n")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: missing input accepted")
        check("quast: missing/empty assembly" in p.stderr,
              f"{label}: missing-input shell guard error missing: {p.stderr}")
        check(not outdir.exists(), f"{label}: missing input left stale outdir")
        check(not inter.exists(), f"{label}: missing input left stale intermediate")
        check_scratch_gone(root)

        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-emptyinput-", sample)
        write_bytes(root, in_rel, b"")
        outdir = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}"
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "stale.txt").write_text("STALE\n")
        inter = Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv"
        inter.parent.mkdir(parents=True, exist_ok=True)
        inter.write_text("STALE\n")
        p = run_shell(sh, root)
        check(p.returncode != 0, f"{label}: empty input accepted")
        check("quast: missing/empty assembly" in p.stderr,
              f"{label}: empty-input shell guard error missing: {p.stderr}")
        check(not outdir.exists(), f"{label}: empty input left stale outdir")
        check(not inter.exists(), f"{label}: empty input left stale intermediate")
        check_scratch_gone(root)

        # strict-mode mutation
        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-strict-mut-", sample)
        mut = replace_once(sh, "set -euo pipefail", "set +e")
        p = run_shell(mut, root, {"QUAST_STUB_MODE": "fail_after_output"})
        check(p.returncode == 0, f"{label}: strict mutation not caught")
        check_scratch_gone(root)

        # cleanup-dark mutation: removing rm -rf leaves stale output directory
        root, in_rel = quast_setup(f"bc-quast-{kind}-{sample}-stale-mut-", sample)
        outdir = Path(root) / f"results/Assembly/MEGAHIT/QC/{sample}"
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "stale.txt").write_text("STALE\n")
        inter = Path(root) / f"intermediates/assembly/quast/MEGAHIT-{sample}.report_rawassemblies.tsv"
        inter.parent.mkdir(parents=True, exist_ok=True)
        inter.write_text("STALE\n")
        mut = replace_once(sh, 'rm -rf "$outdir"', ":")
        p = run_shell(mut, root, {"QUAST_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, f"{label}: stale mutation unexpectedly passed")
        check((outdir / "stale.txt").exists(),
              f"{label}: stale-clear mutation not caught")
        check(not inter.exists(),
              f"{label}: stale mutation unexpectedly affected intermediate clear")
        check_scratch_gone(root)

def main():
    tests = [
        test_static_strict_and_scratch_contract,
        test_fastqc_default_rules,
        test_fastqc_sheet_rules,
        test_fastqc_absolute_out_dir,
        test_concat_lane_rules,
        test_spades_interleaved_sheet,
        test_megahit_sheet_rules,
        test_gunzip_rules,
        test_bowtie2_build_rules,
        test_quast_megahit,
    ]
    try:
        for fn in tests:
            fn()
            print(f"PASS {fn.__name__}")
    finally:
        for root in TEMP_ROOTS:
            shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

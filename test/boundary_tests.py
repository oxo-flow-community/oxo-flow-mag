#!/usr/bin/env python3
"""Executed deterministic boundary-stub tests for oxo-flow-mag rule shells.

No conda environments, databases or network are needed: the real rendered
rule shells (from `oxo-flow debug`) run under bash with deterministic stub
tools on PATH. Failures are injected at the tool boundary so fail-closed
strict-shell behaviour, stale-output clearing, zero-input honest paths and
all-or-nothing publishing are exercised directly.
"""
import sys
sys.dont_write_bytecode = True
import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import boundary_stubs as stubs
from audit_testlib import (
    REPO, OXO, TestFailure, assert_clean_tmp, check, clone_repo,
    make_variant, make_workdir, mutate_rule_shell, read_gz, render_shells,
    run_shell, shell_for,
)

DEFAULT_SHELLS = None
ALL_ON_SHELLS = None
SHEET_SHELLS = None


def default_shells():
    global DEFAULT_SHELLS
    if DEFAULT_SHELLS is None:
        DEFAULT_SHELLS = render_shells("main.oxoflow", cwd=REPO)
    return DEFAULT_SHELLS


def variant_shells(name, replacements):
    tmp = Path(tempfile.mkdtemp(prefix=f"oxo-mag-{name}-"))
    root = make_variant(tmp, replacements)
    try:
        return render_shells("main.oxoflow", cwd=root), root
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def write_file_gz(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(p, "wb") as fh:
        fh.write(data if isinstance(data, bytes) else data.encode())


def write_file(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(data)


def gz_nonempty(path):
    data = read_gz(path)
    return len(data) > 0


# --------------------------------------------------------------------------
# Binning tools
# --------------------------------------------------------------------------
def test_metabat2_spades():
    shell = shell_for(default_shells(), "metabat2_spades")
    check("set -euo pipefail" in shell, "metabat2 shell not strict")
    # Normal success
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-ok-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                   ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t12\t5\n")
        # stale rule outputs to prove cleanup
        write_file_gz(root, "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz", b">old\nA\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz", b">old\nA\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"metabat2 normal failed: {p.stderr}")
        check("--saveCls" not in (root / "stub_args.txt").read_text(), "--saveCls unexpectedly used")
        args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                if ln.startswith("metabat2 ")]
        check(args and " -i assembly.fa " in args[0], f"metabat2 did not pass direct FASTA file: {args}")
        bgzip_args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                      if ln.startswith("bgzip ")]
        check(bgzip_args and not any("assembly.fa" in ln for ln in bgzip_args),
              f"metabat2 compressed its input assembly symlink: {bgzip_args}")
        check(any("SPAdes-MetaBAT2-S1.1.fa" in ln for ln in bgzip_args),
              f"metabat2 did not bgzip its bin output: {bgzip_args}")
        check(gz_nonempty(root / "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz"),
              "metabat2 unbinned output missing/empty")
        check(gz_nonempty(root / "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz"),
              "metabat2 bin missing/empty")
        check(not (root / "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz").exists(),
              "stale metabat2 bin not cleared")
        check(gz_nonempty(root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.tooShort.fa.gz"),
              "metabat2 tooShort missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Tool failure after writing valid outputs must fail closed (strict mode).
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-fail-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t12\t5\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz", b">old\nA\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, "metabat2 failure was masked as success")
        check(not list((root / "results/GenomeBinning/MetaBAT2/bins").glob("*")) if (root / "results/GenomeBinning/MetaBAT2/bins").exists() else True,
              "metabat2 failure published outputs")
        check(not (root / "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz").exists(),
              "metabat2 failure left intermediate output")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # No hard-coded 20-minute wrapper: MetaBAT2 must be allowed to use the
    # rule's declared 8h resource budget; a tool exit 124 still fails closed.
    check("timeout 1200" not in shell and "timeout " not in shell.split("metabat2")[0],
          "metabat2 shell still hardcodes a timeout wrapper")
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-exit124-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t12\t5\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "exit_124"})
        check(p.returncode != 0, "metabat2 exit 124 was masked")
        check(not list((root / "results/GenomeBinning/MetaBAT2/bins").glob("*"))
              if (root / "results/GenomeBinning/MetaBAT2/bins").exists() else True,
              "metabat2 exit 124 published outputs")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Verified zero-contig input: tool must not be called; empty artifacts.
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", "")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"metabat2 zero-contig honest path failed: {p.stderr}")
        z = root / "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz"
        check(z.exists() and read_gz(z) == b"",
              "metabat2 zero-contig unbinned archive should be valid empty gzip")
        check(not list((root / "results/GenomeBinning/MetaBAT2/bins").glob("*")),
              "metabat2 zero-contig produced bins")
        marker = root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text(),
              "metabat2 zero-contig zero-bin marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # All-short input (eligible=0 under old pre-check) now runs the real tool
    # contract: tooShort accounts for the input and zero bins are accepted.
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-short-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">short\nACGT\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nshort\t4\t5\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_tooshort"})
        check(p.returncode == 0, f"metabat2 all-short path failed: {p.stderr}")
        check("metabat2" in (root / "stub_args.txt").read_text(),
              "metabat2 all-short path skipped the tool")
        ts = root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.tooShort.fa.gz"
        check(ts.exists() and b">short" in read_gz(ts),
              "metabat2 all-short tooShort artifact missing")
        marker = root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text(),
              "metabat2 all-short zero-bin marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Contig accounting: dropping an input contig from zero-bin artifacts fails.
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-drop-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                   ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\nc2\t2400\t5\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_drop"})
        check(p.returncode != 0, "metabat2 dropped-contig zero-bin result was accepted")
        check(not (root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt").exists(),
              "metabat2 dropped-contig result published zero marker")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Name-set accounting: same total count but a duplicate name replacing a
    # missing contig must also fail (count-only accounting would accept it).
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-dup-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                   ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\nc2\t2400\t5\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_duplicate"})
        check(p.returncode != 0, "metabat2 duplicate-name zero-bin result was accepted")
        check(not (root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt").exists(),
              "metabat2 duplicate-name result published zero marker")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Interleaved lexicographic names across output files: per-file sorted
    # lists (unbinned NODE_15,NODE_9 then tooShort NODE_3) must be globally
    # sorted before comparison with input (NODE_15,NODE_3,NODE_9).
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-order-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                   ">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                   + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nNODE_9\t2400\t5\nNODE_3\t2400\t5\nNODE_15\t2400\t5\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_interleaved"})
        check(p.returncode == 0, f"metabat2 interleaved-name zero-bin failed: {p.stderr}")
        marker = root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text(),
              "metabat2 interleaved-name zero-bin marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Verified exit-0 zero-bin outcome: unbinned data present, no bins.
    tmp = tempfile.mkdtemp(prefix="oxo-metabat2-zero-bins-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_metabat2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
        write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                      "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz", b">old\nA\n")
        write_file(root, "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt", "stale\n")
        p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins"})
        check(p.returncode == 0, f"metabat2 zero-bin honest path failed: {p.stderr}")
        check(gz_nonempty(root / "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz"),
              "metabat2 zero-bin unbinned missing")
        bins_dir = root / "results/GenomeBinning/MetaBAT2/bins"
        check(not list(bins_dir.glob("SPAdes-MetaBAT2-S1.*.fa.gz")),
              "metabat2 zero-bin published bins")
        marker = root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text() and "tool exited 0" in marker.read_text(),
              "metabat2 zero-bin marker missing/not refreshed")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Zero bins with eligible contigs but no data artifacts, or an empty bin,
    # are partial/silent failures, not legitimate zero-bin outcomes.
    for mode, label in [("zero_bins_empty", "zero-bins-empty"), ("empty_bin", "empty-bin")]:
        tmp = tempfile.mkdtemp(prefix="oxo-metabat2-badzero-")
        try:
            root = make_workdir(tmp)
            stubs.install_timeout_and_bgzip(root / "stubs")
            stubs.install_metabat2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
            write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                          "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\n")
            p = run_shell(shell, root, {"METABAT2_STUB_MODE": mode})
            check(p.returncode != 0, f"metabat2 {label} was masked as success")
            check(not list((root / "results/GenomeBinning/MetaBAT2/bins").glob("*"))
                  if (root / "results/GenomeBinning/MetaBAT2/bins").exists() else True,
                  f"metabat2 {label} published bins")
            check(not (root / "results/GenomeBinning/MetaBAT2/discarded/SPAdes-MetaBAT2-S1.zero_bins.txt").exists(),
                  f"metabat2 {label} published zero marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_maxbin2_spades():
    shell = shell_for(default_shells(), "maxbin2_spades")
    check("set -euo pipefail" in shell, "maxbin2 shell not strict")

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_maxbin2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                   ">c1\nACGTACGTACGT\n>c2\nACGTACGT\n")
        write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund",
                   "c1\t5\nc2\t3\n")
        return root

    tmp = tempfile.mkdtemp(prefix="oxo-maxbin2-ok-")
    try:
        root = setup(tmp)
        write_file_gz(root, "results/GenomeBinning/MaxBin2/bins/SPAdes-MaxBin2-S1.999.fa.gz", b">old\nA\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"maxbin2 normal failed: {p.stderr}")
        check(gz_nonempty(root / "intermediates/binning/maxbin2/S1/SPAdes-MaxBin2-S1.noclass.gz"),
              "maxbin2 noclass missing")
        check(gz_nonempty(root / "results/GenomeBinning/MaxBin2/bins/SPAdes-MaxBin2-S1.001.fa.gz"),
              "maxbin2 bin missing")
        check((root / "results/GenomeBinning/MaxBin2/SPAdes-MaxBin2-S1.summary").stat().st_size > 0,
              "maxbin2 summary missing/empty")
        check(gz_nonempty(root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.tooshort.gz"),
              "maxbin2 tooshort missing")
        check(not (root / "results/GenomeBinning/MaxBin2/bins/SPAdes-MaxBin2-S1.999.fa.gz").exists(),
              "stale maxbin2 bin not cleared")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for mode, label in [
        ("fail_after_output", "failure"),
        ("missing_summary", "missing summary"),
        ("unbinnable_rc1", "unbinnable wrong exit code"),
        ("unbinnable_wrong_message", "unbinnable wrong message"),
        ("unbinnable_no_log", "unbinnable missing log"),
        ("unbinnable_partial_bin", "unbinnable partial bin"),
        ("unbinnable_partial_summary", "unbinnable partial summary"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-maxbin2-fail-")
        try:
            root = setup(tmp)
            write_file_gz(root, "results/GenomeBinning/MaxBin2/bins/SPAdes-MaxBin2-S1.999.fa.gz", b">old\nA\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": mode})
            check(p.returncode != 0, f"maxbin2 {label} was masked as success")
            check(not list((root / "results/GenomeBinning/MaxBin2/bins").glob("*"))
                  if (root / "results/GenomeBinning/MaxBin2/bins").exists() else True,
                  f"maxbin2 {label} published bins")
            check(not (root / "intermediates/binning/maxbin2/S1/SPAdes-MaxBin2-S1.noclass.gz").exists(),
                  f"maxbin2 {label} published noclass")
            check(not (root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.zero_bins.txt").exists(),
                  f"maxbin2 {label} published zero marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    tmp = tempfile.mkdtemp(prefix="oxo-maxbin2-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_maxbin2(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", "")
        write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund", "c1\t5\n")
        p = run_shell(shell, root, {"MAXBIN_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"maxbin2 zero-contig path failed: {p.stderr}")
        z = root / "intermediates/binning/maxbin2/S1/SPAdes-MaxBin2-S1.noclass.gz"
        check(z.exists() and read_gz(z) == b"",
              "maxbin2 zero-contig noclass should be valid empty gzip")
        check("0 bins" in (root / "results/GenomeBinning/MaxBin2/SPAdes-MaxBin2-S1.summary").read_text(),
              "maxbin2 zero-contig summary missing explanatory text")
        marker = root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text(),
              "maxbin2 zero-contig zero-bin marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Verified small-dataset abort (127 observed live, 255 from exit(-1)) and
    # exit-0 zero-bin runs are honest empty-bin outcomes.
    for mode, label in [
        ("unbinnable_127", "abort-127"),
        ("unbinnable_255", "abort-255"),
        ("unbinnable_tooshort", "abort-with-short-contigs"),
        ("zero_bins_rc0", "exit-0-zero-bins"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-maxbin2-zero-bin-")
        try:
            root = setup(tmp)
            write_file_gz(root, "results/GenomeBinning/MaxBin2/bins/SPAdes-MaxBin2-S1.999.fa.gz", b">old\nA\n")
            write_file(root, "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.zero_bins.txt", "stale\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": mode})
            check(p.returncode == 0, f"maxbin2 {label} failed: {p.stderr}")
            z = root / "intermediates/binning/maxbin2/S1/SPAdes-MaxBin2-S1.noclass.gz"
            check(z.exists() and read_gz(z) == b"",
                  f"maxbin2 {label} noclass should be valid empty gzip")
            check(not list((root / "results/GenomeBinning/MaxBin2/bins").glob("SPAdes-MaxBin2-S1.*.fa.gz")),
                  f"maxbin2 {label} published bins")
            summary = (root / "results/GenomeBinning/MaxBin2/SPAdes-MaxBin2-S1.summary").read_text()
            check("0 bins" in summary, f"maxbin2 {label} summary missing zero-bin explanation")
            marker = root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.zero_bins.txt"
            check(marker.exists() and "0 bins" in marker.read_text() and "stale" not in marker.read_text(),
                  f"maxbin2 {label} zero-bin marker missing/not refreshed")
            ts = root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.tooshort.gz"
            check(ts.exists(), f"maxbin2 {label} tooshort artifact missing")
            if mode == "unbinnable_tooshort":
                check(b">short" in read_gz(ts),
                      "maxbin2 abort truncated legitimate non-empty tooshort contigs")
            if mode.startswith("unbinnable_"):
                check("documented" in summary and "Marker gene search" in summary,
                      "maxbin2 abort summary missing upstream evidence")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_comebin_spades():
    shell = shell_for(default_shells(), "comebin_spades")
    check("set -euo pipefail" in shell, "comebin shell not strict")

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_comebin(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
        write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam1")
        write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S2.bam", "bam2")
        return root

    tmp = tempfile.mkdtemp(prefix="oxo-comebin-ok-")
    try:
        root = setup(tmp)
        write_file_gz(root, "results/GenomeBinning/COMEBin/bins/SPAdes-COMEBin-S1.999.fa.gz", b">old\nA\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"comebin normal failed: {p.stderr}")
        bins = list((root / "results/GenomeBinning/COMEBin/bins").glob("SPAdes-COMEBin-S1.*.fa.gz"))
        check(len(bins) == 1 and gz_nonempty(bins[0]), "comebin bin missing/empty")
        check(not (root / "results/GenomeBinning/COMEBin/bins/SPAdes-COMEBin-S1.999.fa.gz").exists(),
              "stale comebin bin not cleared")
        check((root / "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.comebin_res.tsv").stat().st_size > 0,
              "comebin stats tsv missing")
        check((root / "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.comebin.log").stat().st_size > 0,
              "comebin log missing")
        check(not (root / "results/GenomeBinning/COMEBin/stats/comebin_res.tsv").exists(),
              "comebin wrote unprefixed colliding stats name")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for mode, label in [
        ("fail_after_output", "failure"),
        ("partial_tsv_no_bins", "partial tsv no bins"),
        ("no_outputs", "silent no outputs"),
        ("empty_bin", "empty bin"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-comebin-fail-")
        try:
            root = setup(tmp)
            write_file_gz(root, "results/GenomeBinning/COMEBin/bins/SPAdes-COMEBin-S1.999.fa.gz", b">old\nA\n")
            p = run_shell(shell, root, {"COMEBIN_STUB_MODE": mode})
            check(p.returncode != 0, f"comebin {label} was masked as success")
            check(not list((root / "results/GenomeBinning/COMEBin/bins").glob("*"))
                  if (root / "results/GenomeBinning/COMEBin/bins").exists() else True,
                  f"comebin {label} published bins")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Verified exit-0 zero-bin outcome: filter_small_bins leaves an explicit
    # empty tsv and empty bins dir.
    tmp = tempfile.mkdtemp(prefix="oxo-comebin-zero-")
    try:
        root = setup(tmp)
        write_file_gz(root, "results/GenomeBinning/COMEBin/bins/SPAdes-COMEBin-S1.999.fa.gz", b">old\nA\n")
        write_file(root, "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.zero_bins.txt", "stale\n")
        p = run_shell(shell, root, {"COMEBIN_STUB_MODE": "no_bins"})
        check(p.returncode == 0, f"comebin zero-bin failed: {p.stderr}")
        bins = list((root / "results/GenomeBinning/COMEBin/bins").glob("SPAdes-COMEBin-S1.*.fa.gz"))
        check(not bins, "comebin zero-bin published bins")
        tsv = root / "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.comebin_res.tsv"
        check(tsv.exists() and tsv.stat().st_size == 0, "comebin zero-bin tsv not explicitly empty")
        check((root / "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.comebin.log").stat().st_size > 0,
              "comebin zero-bin log missing")
        marker = root / "results/GenomeBinning/COMEBin/stats/SPAdes-COMEBin-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text() and "stale" not in marker.read_text(),
              "comebin zero-bin marker missing/not refreshed")
        check((root / "results/GenomeBinning/COMEBin/unbinned").is_dir(),
              "comebin zero-bin unbinned dir missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_semibin_spades():
    shell = shell_for(default_shells(), "semibin_spades")
    check("set -euo pipefail" in shell, "semibin shell not strict")

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_timeout_and_bgzip(root / "stubs")
        stubs.install_semibin(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
        write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam1")
        return root

    tmp = tempfile.mkdtemp(prefix="oxo-semibin-ok-")
    try:
        root = setup(tmp)
        write_file_gz(root, "results/GenomeBinning/SemiBin2/bins/SPAdes-SemiBin2-S1.999.fa.gz", b">old\nA\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"semibin normal failed: {p.stderr}")
        bins = list((root / "results/GenomeBinning/SemiBin2/bins").glob("*.fa.gz"))
        unb = list((root / "results/GenomeBinning/SemiBin2/unbinned").glob("*.fa.gz"))
        check(len(bins) >= 1 and gz_nonempty(bins[0]), "semibin bin missing/empty")
        check(len(unb) >= 1 and gz_nonempty(unb[0]), "semibin unbinned missing/empty")
        check(list((root / "results/GenomeBinning/SemiBin2/log").glob("*.log")),
              "semibin log missing")
        check(not (root / "results/GenomeBinning/SemiBin2/bins/SPAdes-SemiBin2-S1.999.fa.gz").exists(),
              "stale semibin bin not cleared")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for mode, label in [
        ("fail_after_output", "failure"),
        ("fail_no_output", "no output"),
        ("empty_bin", "empty bin"),
        ("zero_bins_no_log_evidence", "zero bins without log evidence"),
        ("zero_bins_missing_output_bins", "zero bins missing output_bins"),
        ("zero_bins_unexpected_file", "zero bins unexpected file"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-semibin-fail-")
        try:
            root = setup(tmp)
            p = run_shell(shell, root, {"SEMIBIN_STUB_MODE": mode})
            check(p.returncode != 0, f"semibin {label} was masked as success")
            for d in ("bins", "unbinned", "log"):
                pdir = root / "results/GenomeBinning/SemiBin2" / d
                check(not list(pdir.glob("*")) if pdir.exists() else True,
                      f"semibin {label} published {d} files")
            check(not (root / "results/GenomeBinning/SemiBin2/log/SPAdes-SemiBin2-S1.zero_bins.txt").exists(),
                  f"semibin {label} published zero marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Verified exit-0 zero-bin outcome with the real SemiBinRun.log lines.
    tmp = tempfile.mkdtemp(prefix="oxo-semibin-zero-")
    try:
        root = setup(tmp)
        write_file_gz(root, "results/GenomeBinning/SemiBin2/bins/SPAdes-SemiBin2-S1.999.fa.gz", b">old\nA\n")
        write_file(root, "results/GenomeBinning/SemiBin2/log/SPAdes-SemiBin2-S1.zero_bins.txt", "stale\n")
        p = run_shell(shell, root, {"SEMIBIN_STUB_MODE": "zero_bins"})
        check(p.returncode == 0, f"semibin zero-bin failed: {p.stderr}")
        check(not list((root / "results/GenomeBinning/SemiBin2/bins").glob("SPAdes-SemiBin2-S1*.fa.gz")),
              "semibin zero-bin published bins")
        check(not list((root / "results/GenomeBinning/SemiBin2/unbinned").glob("SPAdes-SemiBin2-S1*.fa.gz")),
              "semibin zero-bin published unbinned")
        log = root / "results/GenomeBinning/SemiBin2/log/SPAdes-SemiBin2-S1.SemiBinRun.log"
        check(log.exists() and "Binning finished" in log.read_text(),
              "semibin zero-bin real log missing")
        marker = root / "results/GenomeBinning/SemiBin2/log/SPAdes-SemiBin2-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text() and "stale" not in marker.read_text(),
              "semibin zero-bin marker missing/not refreshed")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_metabinner():
    shells = default_shells()
    # kmer
    for rule, mode, label in [
        ("metabinner_kmer_spades", "success", "normal"),
        ("metabinner_kmer_spades", "fail_after_output", "failure"),
        ("metabinner_tooshort_spades", "success", "normal"),
        ("metabinner_tooshort_spades", "fail_after_output", "failure"),
    ]:
        shell = shell_for(shells, rule)
        check("set -euo pipefail" in shell, f"{rule} not strict")
        tmp = tempfile.mkdtemp(prefix=f"oxo-{rule}-")
        try:
            root = make_workdir(tmp)
            stubs.install_metabinner(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
            p = run_shell(shell, root, {"METABINNER_STUB_MODE": mode})
            if mode == "success":
                check(p.returncode == 0, f"{rule} normal failed: {p.stderr}")
                out = (root / "intermediates/binning/metabinner/S1").glob("SPAdes-MetaBinner-S1*")
                outs = list(out)
                check(len(outs) == 1 and outs[0].stat().st_size > 0, f"{rule} output missing/empty")
            else:
                check(p.returncode != 0, f"{rule} failure masked as success")
                check(not (root / "intermediates/binning/metabinner/S1").exists()
                      or not list((root / "intermediates/binning/metabinner/S1").glob("*")),
                      f"{rule} failure left outputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # run: both assemblers use a scratch filtered.fa symlink, clean legacy
    # MetaBinner sidecars beside the declared input, and never reuse them.
    for rule, asm in [("metabinner_run_spades", "SPAdes"),
                      ("metabinner_run_megahit", "MEGAHIT")]:
        for mode, label, expect_ok in [
            ("success", "normal", True),
            ("zero_bins", "zero-bins", True),
            ("fail_after_output", "failure", False),
            ("empty_no_finished", "empty-without-Binning-Finished", False),
        ]:
            shell = shell_for(shells, rule)
            check("set -euo pipefail" in shell, f"{rule} not strict")
            tmp = tempfile.mkdtemp(prefix=f"oxo-mb-run-{asm}-")
            try:
                root = make_workdir(tmp)
                stubs.install_metabinner(root / "stubs")
                input_fa = f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.1500.fa"
                kmer_gz = f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1_kmer_4_f1500.csv.gz"
                depth_gz = f"intermediates/binning/depths/{asm}-S1-depth.txt.gz"
                write_file_gz(root, input_fa, ">c1\n" + "ACGT" * 600 + "\n")
                write_file_gz(root, kmer_gz, "contig,kmer4\nc1,ACGT\n")
                write_file_gz(root, depth_gz, "contigName\tcontigLen\ttotalAvgDepth\nc1\t5000\t5\n")
                stale_sidecars = [
                    input_fa + ".frag.faa", input_fa + ".frag.out",
                    input_fa + ".bacar_marker.hmmout",
                    input_fa + ".bacar_marker.3quarter_lencutoff_1001.seed",
                ]
                for sc in stale_sidecars:
                    write_file(root, sc, "stale\n")
                p = run_shell(shell, root, {"METABINNER_RUN_STUB_MODE": mode})
                tsv = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.tsv.gz"
                log = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.metabinner.log.gz"
                marker = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.zero_bins.txt"
                for sc in stale_sidecars:
                    check(not (root / sc).exists(), f"{rule} left legacy sidecar {sc}")
                if expect_ok:
                    check(p.returncode == 0, f"{rule} {label} failed: {p.stderr}")
                    check(log.exists() and gz_nonempty(log), f"{rule} {label} log missing")
                    if mode == "zero_bins":
                        check(tsv.exists() and read_gz(tsv) == b"",
                              f"{rule} zero-bin tsv should be explicitly empty gzip")
                        check(marker.exists() and "0 bins" in marker.read_text(),
                              f"{rule} zero-bin marker missing")
                    else:
                        check(gz_nonempty(tsv), f"{rule} tsv missing")
                    args_txt = (root / "stub_args.txt").read_text()
                    check("-s large" in args_txt, f"{rule} scale arg missing")
                    run_lines = [ln for ln in args_txt.splitlines()
                                 if ln.startswith("run_metabinner.sh ")]
                    check(len(run_lines) == 1, f"{rule} expected one run_metabinner.sh call: {run_lines}")
                    toks = run_lines[0].split()
                    check("-a" in toks, f"{rule} run line lacks -a: {run_lines[0]}")
                    a_val = toks[toks.index("-a") + 1]
                    check(a_val.endswith("/filtered.fa") and str(root / "tmp") in a_val
                          and input_fa not in a_val,
                          f"{rule} did not pass scratch filtered.fa to MetaBinner: {a_val}")
                else:
                    check(p.returncode != 0, f"{rule} {label} masked")
                    for outname in (f"{asm}-MetaBinner-S1.tsv.gz",
                                    f"{asm}-MetaBinner-S1.metabinner.log.gz"):
                        check(not (root / "intermediates/binning/metabinner/S1" / outname).exists(),
                              f"{rule} failure left output " + outname)
                    check(not marker.exists(), f"{rule} failure left zero marker")
                assert_clean_tmp(root)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

    # Missing or zero-byte input assemblies must fail closed before the
    # tool runs: diagnostic, no published outputs, sidecars cleared, scratch
    # cleaned.
    for rule, asm in [("metabinner_run_spades", "SPAdes"),
                      ("metabinner_run_megahit", "MEGAHIT")]:
        shell = shell_for(shells, rule)
        for case in ("missing", "empty"):
            tmp = tempfile.mkdtemp(prefix=f"oxo-mb-run-{asm}-{case}-")
            try:
                root = make_workdir(tmp)
                stubs.install_metabinner(root / "stubs")
                input_fa = f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.1500.fa"
                write_file_gz(root, f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1_kmer_4_f1500.csv.gz",
                              "contig,kmer4\nc1,ACGT\n")
                write_file_gz(root, f"intermediates/binning/depths/{asm}-S1-depth.txt.gz",
                              "contigName\tcontigLen\ttotalAvgDepth\nc1\t5000\t5\n")
                stale_sidecars = [
                    input_fa + ".frag.faa", input_fa + ".frag.out",
                    input_fa + ".bacar_marker.hmmout",
                    input_fa + ".bacar_marker.3quarter_lencutoff_1001.seed",
                ]
                for sc in stale_sidecars:
                    write_file(root, sc, "stale\n")
                if case == "empty":
                    write_file(root, input_fa, "")
                # "missing": leave the input absent; stale sidecars above
                # already created its parent directory.
                p = run_shell(shell, root)
                check(p.returncode != 0, f"{rule} {case} input did not fail closed")
                expected = f"metabinner: missing/empty input assembly for {asm}-MetaBinner-S1"
                check(expected in p.stderr,
                      f"{rule} {case} input diagnostic missing: {p.stderr!r}")
                tsv = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.tsv.gz"
                log = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.metabinner.log.gz"
                marker = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.zero_bins.txt"
                check(not tsv.exists() and not log.exists() and not marker.exists(),
                      f"{rule} {case} input published outputs")
                for sc in stale_sidecars:
                    check(not (root / sc).exists(), f"{rule} {case} left sidecar {sc}")
                args_file = root / "stub_args.txt"
                check(not args_file.exists() or "run_metabinner.sh" not in args_file.read_text(),
                      f"{rule} {case} invoked run_metabinner.sh despite guard")
                assert_clean_tmp(root)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

    # bins: normal, zero-unbinned, verified zero-bin, failure/no-artifacts,
    # dropped/duplicated contigs, empty bin
    zero_bin_modes = ("no_bins", "no_bins_unbinned_only")
    accounting_modes = ("no_bins_drop", "no_bins_duplicate")
    for mode, expect_ok, label in [
        ("success", True, "normal"),
        ("success_interleaved", True, "interleaved-name-order"),
        ("no_unbinned", True, "zero-unbinned"),
        ("no_bins", True, "zero-bins-tooshort-only"),
        ("no_bins_unbinned_only", True, "zero-bins-unbinned-only"),
        ("fail_after_output", False, "failure"),
        ("no_bins_no_artifacts", False, "no-bins-no-artifacts"),
        ("no_bins_drop", False, "zero-bins-dropped-contig"),
        ("no_bins_duplicate", False, "zero-bins-duplicate-contig"),
        ("empty_bin", False, "empty-bin"),
    ]:
        shell = shell_for(shells, "metabinner_bins_spades")
        check("set -euo pipefail" in shell, "metabinner_bins not strict")
        tmp = tempfile.mkdtemp(prefix="oxo-mb-bins-")
        try:
            root = make_workdir(tmp)
            stubs.install_metabinner(root / "stubs")
            if mode == "success_interleaved":
                assembly = (">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                            + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
                membership = "NODE_9\tb1\nNODE_3\tb2\nNODE_15\tb3\n"
            else:
                assembly = ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n"
                membership = ("" if mode in zero_bin_modes + accounting_modes
                              else "c1\tb1\nc2\tb2\n")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", assembly)
            write_file_gz(root, "intermediates/binning/metabinner/S1/SPAdes-MetaBinner-S1.tsv.gz",
                          membership)
            p = run_shell(shell, root, {"METABINNER_STUB_MODE": mode})
            bins_dir = root / "results/GenomeBinning/MetaBinner/bins"
            marker = root / "results/GenomeBinning/MetaBinner/discarded/SPAdes-MetaBinner-S1.zero_bins.txt"
            if expect_ok:
                check(p.returncode == 0, f"metabinner_bins {label} failed: {p.stderr}")
                unb = root / "intermediates/binning/metabinner/S1/SPAdes-MetaBinner-S1.unbinned.fa.gz"
                if mode in ("no_unbinned", "no_bins"):
                    check(unb.exists() and read_gz(unb) == b"",
                          f"metabinner_bins {label} unbinned should be valid empty gzip")
                else:
                    check(gz_nonempty(unb), f"metabinner_bins {label} unbinned missing")
                if mode in zero_bin_modes:
                    check(not list(bins_dir.glob("*.fa.gz")), f"metabinner_bins {label} published bins")
                    check(marker.exists() and "0 bins" in marker.read_text(),
                          f"metabinner_bins {label} zero-bin marker missing")
                else:
                    bins = list(bins_dir.glob("*.fa.gz"))
                    check(len(bins) >= 1 and gz_nonempty(bins[0]), f"metabinner_bins {label} bins missing")
                    check(not marker.exists(), f"metabinner_bins {label} unexpectedly wrote zero marker")
            else:
                check(p.returncode != 0, f"metabinner_bins {label} masked as success")
                check(not list(bins_dir.glob("*")) if bins_dir.exists() else True,
                      f"metabinner_bins {label} published bins")
                check(not marker.exists(), f"metabinner_bins {label} published zero marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


# --------------------------------------------------------------------------
# Bowtie2 / samtools alignment
# --------------------------------------------------------------------------
def test_bowtie2_align():
    shells = default_shells()
    for asm, rule, suffix, fa in [
        ("SPAdes", "bowtie2_align_spades", "scaffolds.fa", "spades"),
        ("MEGAHIT", "bowtie2_align_megahit", "contigs.fa", "megahit"),
    ]:
        shell = shell_for(shells, rule)
        check("set -euo pipefail" in shell, f"{rule} not strict")

        def setup(tmp):
            root = make_workdir(tmp)
            stubs.install_bowtie2_samtools(root / "stubs")
            write_file(root, f"intermediates/binning/assembly_index/{asm}/{asm}-S1.1.bt2", "idx")
            write_file(root, f"intermediates/binning/assembly_index/{asm}/{asm}-S1.rev.1.bt2", "idx")
            for s in ("S1", "S2"):
                write_file_gz(root, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_1.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
                write_file_gz(root, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_2.unmapped.fastq.gz", "@r\nTGCA\n+\nIIII\n")
            return root

        tmp = tempfile.mkdtemp(prefix=f"oxo-{fa}-align-ok-")
        try:
            root = setup(tmp)
            write_file(root, f"intermediates/binning/alignments/{asm}/{asm}-S1-S1.bam", "stale")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"{rule} normal failed: {p.stderr}")
            for s in ("S1", "S2"):
                bam = root / f"intermediates/binning/alignments/{asm}/{asm}-S1-{s}.bam"
                check(bam.exists() and bam.stat().st_size > 0, f"{rule} bam {s} missing")
                check((root / f"intermediates/binning/alignments/{asm}/{asm}-S1-{s}.bam.bai").stat().st_size > 0,
                      f"{rule} bai {s} missing")
            check((root / f"results/Assembly/{asm}/QC/S1/{asm}-S1.bowtie2.log").stat().st_size > 0,
                  f"{rule} own log missing")
            check((root / f"results/Assembly/{asm}/QC/S1/{asm}-S1-S2.bowtie2.log").stat().st_size > 0,
                  f"{rule} cross log missing")
            check("stale" not in (root / f"intermediates/binning/alignments/{asm}/{asm}-S1-S1.bam").read_text(),
                  f"{rule} stale bam not replaced")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        # Failure on the second cohort member: pipefail must fail and nothing
        # (including the first successfully aligned member) may be published.
        tmp = tempfile.mkdtemp(prefix=f"oxo-{fa}-align-fail-")
        try:
            root = setup(tmp)
            p = run_shell(shell, root, {"BOWTIE2_FAIL_ON": "S2_run1_phix_removed_1"})
            check(p.returncode != 0, f"{rule} bowtie2 failure was masked")
            for s in ("S1", "S2"):
                check(not (root / f"intermediates/binning/alignments/{asm}/{asm}-S1-{s}.bam").exists(),
                      f"{rule} failure left partial bam {s}")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        # Bowtie2 exits 0 but produces no header -> quickcheck fails closed.
        tmp = tempfile.mkdtemp(prefix=f"oxo-{fa}-align-nohdr-")
        try:
            root = setup(tmp)
            p = run_shell(shell, root, {"BOWTIE2_STUB_MODE": "no_header"})
            check(p.returncode != 0, f"{rule} missing BAM header was masked")
            check(not list((root / f"intermediates/binning/alignments/{asm}").glob("*.bam"))
                  if (root / f"intermediates/binning/alignments/{asm}").exists() else True,
                  f"{rule} published headerless bam")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


# --------------------------------------------------------------------------
# Prodigal
# --------------------------------------------------------------------------
def test_prodigal():
    shells = default_shells()
    for asm, rule, inpath in [
        ("SPAdes", "prodigal_spades", "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa"),
        ("MEGAHIT", "prodigal_megahit", "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa"),
    ]:
        shell = shell_for(shells, rule)
        check("set -euo pipefail" in shell, f"{rule} not strict")
        outdir = f"results/Annotation/Prodigal/{asm}/S1"
        prefix = f"{asm}-S1_prodigal"

        def setup(tmp):
            root = make_workdir(tmp)
            stubs.install_prodigal(root / "stubs")
            write_file(root, inpath, ">c1\nACGTACGT\n")
            return root

        tmp = tempfile.mkdtemp(prefix=f"oxo-{asm}-prodigal-ok-")
        try:
            root = setup(tmp)
            write_file_gz(root, f"{outdir}/{prefix}.fna.gz", b">old\nA\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"{rule} normal failed: {p.stderr}")
            for suffix in (".fna.gz", ".gff.gz", ".faa.gz", "_all.txt.gz"):
                f = root / outdir / (prefix + suffix)
                check(f.exists() and f.stat().st_size > 0 and gz_nonempty(f),
                      f"{rule} output {suffix} missing/empty")
            check(b">old" not in read_gz(root / outdir / (prefix + ".fna.gz")),
                  f"{rule} stale output not cleared")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

        for mode, label in [("fail_after_output", "failure"), ("empty_faa", "empty output")]:
            tmp = tempfile.mkdtemp(prefix=f"oxo-{asm}-prodigal-fail-")
            try:
                root = setup(tmp)
                write_file_gz(root, f"{outdir}/{prefix}.fna.gz", b">old\nA\n")
                p = run_shell(shell, root, {"PRODIGAL_STUB_MODE": mode})
                check(p.returncode != 0, f"{rule} {label} was masked")
                for suffix in (".fna.gz", ".gff.gz", ".faa.gz", "_all.txt.gz"):
                    check(not (root / outdir / (prefix + suffix)).exists(),
                          f"{rule} {label} left published output {suffix}")
                assert_clean_tmp(root)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)


# --------------------------------------------------------------------------
# BUSCO / QUAST
# --------------------------------------------------------------------------
def test_busco():
    shell = shell_for(default_shells(), "busco_spades_metabat2")
    check("set -euo pipefail" in shell, "busco shell not strict")
    g1 = "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined-S1"
    g2 = "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined_unbinned-S1"

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_busco(root / "stubs")
        (root / "augustus").mkdir()
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGTACGT\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c1\nTTTT\n")
        return root

    env = lambda root: {"AUGUSTUS_CONFIG_PATH": root / "augustus"}
    tmp = tempfile.mkdtemp(prefix="oxo-busco-ok-")
    try:
        root = setup(tmp)
        write_file(root, g1 + "/stale_old.txt", "old")
        p = run_shell(shell, root, env(root))
        check(p.returncode == 0, f"busco normal failed: {p.stderr}")
        for g in (g1, g2):
            s = root / g / "S1-auto-busco.batch_summary.txt"
            check(s.exists() and s.stat().st_size > 0, f"busco summary missing in {g}")
            check("Run failed" not in s.read_text(), "busco summary kept failure line")
        check(not (root / g1 / "stale_old.txt").exists(), "busco stale output not cleared")
        check(any((root / g1).glob("short_summary.*.txt")), "busco short summary missing")
        check((root / g1 / "S1-auto-busco.log").stat().st_size > 0, "busco log missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for mode, label in [("fail_after_output", "tool failure"), ("missing_summary", "missing summary")]:
        tmp = tempfile.mkdtemp(prefix="oxo-busco-fail-")
        try:
            root = setup(tmp)
            write_file(root, g1 + "/stale_old.txt", "old")
            p = run_shell(shell, root, {**env(root), "BUSCO_STUB_MODE": mode})
            check(p.returncode != 0, f"busco {label} was masked")
            check(not (root / g1).exists(), f"busco {label} left group output")
            check(not (root / g2).exists(), f"busco {label} left chunk output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Second-group failure must not publish the first group (all-or-nothing staging).
    tmp = tempfile.mkdtemp(prefix="oxo-busco-failsecond-")
    try:
        root = setup(tmp)
        write_file(root, g1 + "/stale_old.txt", "old")
        (root / "count.txt").write_text("0")
        p = run_shell(shell, root, {**env(root), "BUSCO_STUB_MODE": "fail_on_second",
                                    "BUSCO_COUNT_FILE": root / "count.txt"})
        check(p.returncode != 0, "busco second-group failure was masked")
        check(not (root / g1).exists(), "busco second-group failure published first-group output")
        check(not (root / g2).exists(), "busco second-group failure published second-group output")
        check(int((root / "count.txt").read_text()) == 2, "busco stub did not reach second group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # BUSCO's own explicit 'Run failed' marker is preserved honestly.
    tmp = tempfile.mkdtemp(prefix="oxo-busco-runfailed-")
    try:
        root = setup(tmp)
        p = run_shell(shell, root, {**env(root), "BUSCO_STUB_MODE": "run_failed"})
        check(p.returncode == 0, f"busco run_failed branch failed unexpectedly: {p.stderr}")
        for g in (g1, g2):
            check((root / g / "S1-auto-busco.batch_summary.txt").exists(), "busco failed summary missing")
            check((root / g / "S1-auto-busco.batch_summary.failed.txt").stat().st_size > 0,
                  "busco failed marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Zero-input honest path: busco not invoked; explicit empty summary + marker.
    tmp = tempfile.mkdtemp(prefix="oxo-busco-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_busco(root / "stubs")
        (root / "augustus").mkdir()
        p = run_shell(shell, root, {**env(root), "BUSCO_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"busco zero-input path failed: {p.stderr}")
        for g in (g1, g2):
            s = root / g / "S1-auto-busco.batch_summary.txt"
            m = root / g / "S1-auto-busco.batch_summary.failed.txt"
            check(s.exists() and s.stat().st_size == 0, "busco zero-input summary should be empty")
            check(m.exists() and m.stat().st_size > 0, "busco zero-input marker missing")
        check(not (root / "stub_args.txt").exists(), "busco was invoked for zero-input group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_quast():
    shell = shell_for(default_shells(), "quast_bins_spades_metabat2")
    check("set -euo pipefail" in shell, "quast shell not strict")
    s1 = "results/GenomeBinning/QC/SPAdes-MetaBAT2-unclassified-unrefined-S1-quast_summary.tsv"
    s2 = "results/GenomeBinning/QC/SPAdes-MetaBAT2-unclassified-unrefined_unbinned-S1-quast_summary.tsv"
    qdir = "results/GenomeBinning/QC/QUAST"

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_quast(root / "stubs")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.2.fa.gz", ">c2\nACGT\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c3\nACG\n")
        return root

    tmp = tempfile.mkdtemp(prefix="oxo-quast-ok-")
    try:
        root = setup(tmp)
        write_file(root, s1, "old\n")
        write_file(root, qdir + "/SPAdes-MetaBAT2-S1.old.fa.gz/old.txt", "old")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"quast normal failed: {p.stderr}")
        check((root / s1).stat().st_size > 0 and (root / s2).stat().st_size > 0, "quast summaries missing")
        lines = (root / s1).read_text().splitlines()
        check(len(lines) == 3, f"quast summary expected header+2 rows, got {lines}")
        check(not (root / qdir / "SPAdes-MetaBAT2-S1.old.fa.gz").exists(), "quast stale dir not cleared")
        check(len(list((root / qdir).glob("*.fa.gz"))) >= 3, "quast per-bin dirs missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for mode, label in [
        ("fail_on_second", "second-bin failure"),
        ("missing_report", "missing report"),
        ("fail_first", "first-bin failure"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-quast-fail-")
        try:
            root = setup(tmp)
            write_file(root, s1, "old\n")
            write_file(root, qdir + "/SPAdes-MetaBAT2-S1.old.fa.gz/old.txt", "old")
            (root / "count.txt").write_text("0")
            p = run_shell(shell, root, {"QUAST_STUB_MODE": mode, "QUAST_COUNT_FILE": root / "count.txt"})
            check(p.returncode != 0, f"quast {label} was masked")
            check(not (root / s1).exists() and not (root / s2).exists(),
                  f"quast {label} left summary")
            check(not list((root / qdir).glob("*.fa.gz")) if (root / qdir).exists() else True,
                  f"quast {label} left public QUAST dirs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Second-group (chunk) failure after a successful bins group must leave no public output.
    tmp = tempfile.mkdtemp(prefix="oxo-quast-failsecond-")
    try:
        root = make_workdir(tmp)
        stubs.install_quast(root / "stubs")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c2\nTTTT\n")
        write_file(root, s1, "old\n")
        (root / "count.txt").write_text("0")
        p = run_shell(shell, root, {"QUAST_STUB_MODE": "fail_on_second",
                                    "QUAST_COUNT_FILE": root / "count.txt"})
        check(p.returncode != 0, "quast second-group failure was masked")
        check(not (root / s1).exists() and not (root / s2).exists(),
              "quast second-group failure left public summary")
        check(not list((root / qdir).glob("*.fa.gz")) if (root / qdir).exists() else True,
              "quast second-group failure left public QUAST dir from first group")
        check(int((root / "count.txt").read_text()) == 2, "quast stub did not reach second group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # Zero-input honest path
    tmp = tempfile.mkdtemp(prefix="oxo-quast-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_quast(root / "stubs")
        p = run_shell(shell, root, {"QUAST_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"quast zero-input path failed: {p.stderr}")
        for s in (s1, s2):
            check((root / s).exists() and (root / s).stat().st_size == 0,
                  f"quast zero-input summary should be empty: {s}")
        check(not (root / "stub_args.txt").exists(), "quast invoked for zero-input group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_extra_04_rules():
    shells = default_shells()
    # seqkit stats
    shell = shell_for(shells, "seqkit_spades_metabat2")
    check("set -euo pipefail" in shell, "seqkit shell not strict")
    for mode, expect_ok, label in [("success", True, "normal"), ("fail_after_output", False, "failure")]:
        tmp = tempfile.mkdtemp(prefix="oxo-seqkit-")
        try:
            root = make_workdir(tmp)
            stubs.install_seqkit_split_concoct_stubs(root / "stubs")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            write_file(root, "intermediates/binning/seqkit/SPAdes-MetaBAT2-S1.tsv", "old")
            p = run_shell(shell, root, {"SEQKIT_STUB_MODE": mode})
            out = root / "intermediates/binning/seqkit/SPAdes-MetaBAT2-S1.tsv"
            if expect_ok:
                check(p.returncode == 0, f"seqkit {label} failed: {p.stderr}")
                check(out.stat().st_size > 0 and "old" not in out.read_text(), "seqkit output missing/stale")
            else:
                check(p.returncode != 0, f"seqkit {label} masked as success")
                check(not out.exists(), f"seqkit {label} left output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    tmp = tempfile.mkdtemp(prefix="oxo-seqkit-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_seqkit_split_concoct_stubs(root / "stubs")
        p = run_shell(shell, root, {"SEQKIT_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"seqkit zero-bin failed: {p.stderr}")
        out = root / "intermediates/binning/seqkit/SPAdes-MetaBAT2-S1.tsv"
        check(out.exists() and out.stat().st_size == 0, "seqkit zero-bin output should be empty")
        check(not (root / "stub_args.txt").exists(), "seqkit invoked for zero-bin input")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # split_fasta
    shell = shell_for(shells, "split_fasta_metabat2_spades")
    check("set -euo pipefail" in shell, "split_fasta shell not strict")
    for mode, expect_ok, label in [("success", True, "normal"),
                                   ("no_chunks", True, "zero-chunk"),
                                   ("fail_after_output", False, "failure")]:
        tmp = tempfile.mkdtemp(prefix="oxo-split-")
        try:
            root = make_workdir(tmp)
            stubs.install_seqkit_split_concoct_stubs(root / "stubs")
            write_file_gz(root, "intermediates/binning/metabat2/S1/SPAdes-MetaBAT2-S1.unbinned.fa.gz", ">c1\nACGT\n")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.999.fa.gz", b">old\nA\n")
            p = run_shell(shell, root, {"SPLIT_STUB_MODE": mode})
            if expect_ok:
                check(p.returncode == 0, f"split_fasta {label} failed: {p.stderr}")
                disc = root / "results/GenomeBinning/MetaBAT2/unbinned/discarded"
                check(gz_nonempty(disc / "SPAdes-MetaBAT2-S1.unbinned.pooled.fa.gz"),
                      f"split_fasta {label} pooled missing")
                check(gz_nonempty(disc / "SPAdes-MetaBAT2-S1.unbinned.remaining.fa.gz"),
                      f"split_fasta {label} remaining missing")
                check(not (root / "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.999.fa.gz").exists(),
                      "split_fasta stale chunk not cleared")
                chunk = root / "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz"
                if mode == "success":
                    check(chunk.exists() and gz_nonempty(chunk), "split_fasta chunk missing")
                else:
                    check(not chunk.exists(), "split_fasta zero-chunk path created a chunk")
            else:
                check(p.returncode != 0, f"split_fasta {label} masked as success")
                check(not list((root / "results/GenomeBinning/MetaBAT2/unbinned/discarded").glob("*"))
                      if (root / "results/GenomeBinning/MetaBAT2/unbinned/discarded").exists() else True,
                      "split_fasta failure published discarded files")
                check(not (root / "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz").exists(),
                      "split_fasta failure published chunk")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # concoct extract (real CONCOCT behavior: no mkdir in script, numeric
    # cluster files, contig_id/cluster_id CSV, upstream prefixed names)
    shell = shell_for(shells, "concoct_extract_spades")
    check("set -euo pipefail" in shell, "concoct_extract shell not strict")
    for mode, expect_ok, expect_bins, label in [
        ("success", True, 2, "normal"),
        ("partial_cluster", True, 1, "single-cluster"),
        ("fail_after_output", False, 0, "failure"),
        ("no_bins", False, 0, "no-bins"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-concoct-extract-")
        try:
            root = make_workdir(tmp)
            stubs.install_seqkit_split_concoct_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n>c2\nTTTT\n")
            write_file(root, "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.csv",
                       "contig_id,cluster_id\nc1,1\nc2,2\n")
            write_file_gz(root, "results/GenomeBinning/CONCOCT/bins/1.fa.gz", b">stale\nA\n")
            p = run_shell(shell, root, {"CONCOCT_EXTRACT_STUB_MODE": mode})
            outdir = root / "results/GenomeBinning/CONCOCT/bins"
            if expect_ok:
                check(p.returncode == 0, f"concoct_extract {label} failed: {p.stderr}")
                bins = sorted(outdir.glob("SPAdes-CONCOCT-S1_*.fa.gz"))
                check(len(bins) == expect_bins, f"concoct_extract {label} prefixed bins wrong: {bins}")
                check(all(gz_nonempty(b) for b in bins), f"concoct_extract {label} empty bin")
                check(not (outdir / "1.fa.gz").exists(), "concoct_extract left unprefixed public residue")
                check(not list(outdir.glob("[0-9]*.fa.gz")), "concoct_extract left unprefixed numeric files")
            else:
                check(p.returncode != 0, f"concoct_extract {label} masked as success")
                check(not list(outdir.glob("*")) if outdir.exists() else True,
                      f"concoct_extract {label} published bins")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Verified exit-0 zero-bin outcome: header-only clustering CSV (no rows)
    # makes extract_fasta_bins.py exit 0 without writing bin FASTA files.
    tmp = tempfile.mkdtemp(prefix="oxo-concoct-extract-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_seqkit_split_concoct_stubs(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
        write_file(root, "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.csv",
                   "contig_id,cluster_id\n")
        write_file_gz(root, "results/GenomeBinning/CONCOCT/bins/1.fa.gz", b">stale\nA\n")
        write_file(root, "results/GenomeBinning/CONCOCT/unbinned/SPAdes-CONCOCT-S1.zero_bins.txt", "stale\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"concoct_extract zero-row failed: {p.stderr}")
        outdir = root / "results/GenomeBinning/CONCOCT/bins"
        check(not list(outdir.glob("SPAdes-CONCOCT-S1_*.fa.gz")),
              "concoct_extract zero-row published prefixed bins")
        check(not list(outdir.glob("[0-9]*.fa.gz")), "concoct_extract zero-row left stale numeric bin")
        marker = root / "results/GenomeBinning/CONCOCT/unbinned/SPAdes-CONCOCT-S1.zero_bins.txt"
        check(marker.exists() and "0 bins" in marker.read_text() and "stale" not in marker.read_text(),
              "concoct_extract zero-row marker missing/not refreshed")
        check(not (root / "results/GenomeBinning/CONCOCT/stats").exists(),
              "concoct_extract zero-row created undeclared stats dir")
        # A pre-upgrade workdir may contain the old undeclared stats/ marker;
        # rerun must clear it and refresh the declared unbinned/ marker.
        write_file(root, "results/GenomeBinning/CONCOCT/stats/SPAdes-CONCOCT-S1.zero_bins.txt",
                   "legacy\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"concoct_extract zero-row rerun failed: {p.stderr}")
        check(not (root / "results/GenomeBinning/CONCOCT/stats/SPAdes-CONCOCT-S1.zero_bins.txt").exists(),
              "concoct_extract left legacy stats zero marker")
        check(marker.exists() and "0 bins" in marker.read_text(),
              "concoct_extract zero-row rerun marker missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)



def test_megahit_binning_guards():
    shells = default_shells()
    # MetaBAT2 MEGAHIT: name-set accounting accepts all-accounted zero bins
    # and rejects same-count duplicate or interleaved-name ordering bugs.
    shell = shell_for(shells, "metabat2_megahit")
    for mode, expect_ok in [("zero_bins", True), ("zero_bins_interleaved", True),
                            ("zero_bins_duplicate", False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-megahit-mb2-")
        try:
            root = make_workdir(tmp)
            stubs.install_timeout_and_bgzip(root / "stubs")
            stubs.install_metabat2(root / "stubs")
            if mode == "zero_bins_interleaved":
                assembly = (">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                            + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
                depth = "contigName\tcontigLen\ttotalAvgDepth\nNODE_9\t2400\t5\nNODE_3\t2400\t5\nNODE_15\t2400\t5\n"
            else:
                assembly = ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n"
                depth = "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\nc2\t2400\t5\n"
            write_file(root, "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa", assembly)
            write_file_gz(root, "intermediates/binning/depths/MEGAHIT-S1-depth.txt.gz", depth)
            p = run_shell(shell, root, {"METABAT2_STUB_MODE": mode})
            marker = root / "results/GenomeBinning/MetaBAT2/discarded/MEGAHIT-MetaBAT2-S1.zero_bins.txt"
            bgzip_args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                          if ln.startswith("bgzip ")]
            check(not any("assembly.fa" in ln for ln in bgzip_args),
                  f"metabat2_megahit compressed input assembly: {bgzip_args}")
            if expect_ok:
                check(p.returncode == 0, f"metabat2_megahit {mode} failed: {p.stderr}")
                check(marker.exists() and "0 bins" in marker.read_text(),
                      f"metabat2_megahit {mode} marker missing")
            else:
                check(p.returncode != 0, f"metabat2_megahit {mode} was accepted")
                check(not marker.exists(), f"metabat2_megahit {mode} published zero marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # MetaBinner bins MEGAHIT: full name accounting on success, interleaved
    # cross-file order, and duplicate names.
    shell = shell_for(shells, "metabinner_bins_megahit")
    for mode, expect_ok in [("success", True), ("success_interleaved", True),
                            ("no_bins_duplicate", False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-megahit-mb-")
        try:
            root = make_workdir(tmp)
            stubs.install_metabinner(root / "stubs")
            if mode == "success_interleaved":
                assembly = (">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                            + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
                membership = "NODE_9\tb1\nNODE_3\tb2\nNODE_15\tb3\n"
            else:
                assembly = ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n"
                membership = "c1\tb1\nc2\tb2\n" if mode == "success" else ""
            write_file(root, "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa", assembly)
            write_file_gz(root, "intermediates/binning/metabinner/S1/MEGAHIT-MetaBinner-S1.tsv.gz",
                          membership)
            p = run_shell(shell, root, {"METABINNER_STUB_MODE": mode})
            bins_dir = root / "results/GenomeBinning/MetaBinner/bins"
            marker = root / "results/GenomeBinning/MetaBinner/discarded/MEGAHIT-MetaBinner-S1.zero_bins.txt"
            if expect_ok:
                check(p.returncode == 0, f"metabinner_bins_megahit {mode} failed: {p.stderr}")
                bins = list(bins_dir.glob("MEGAHIT-MetaBinner-S1.*.fa.gz"))
                check(len(bins) == 1 and gz_nonempty(bins[0]),
                      f"metabinner_bins_megahit {mode} bin missing")
                unb = root / "intermediates/binning/metabinner/S1/MEGAHIT-MetaBinner-S1.unbinned.fa.gz"
                check(gz_nonempty(unb), f"metabinner_bins_megahit {mode} unbinned missing")
            else:
                check(p.returncode != 0, f"metabinner_bins_megahit {mode} was accepted")
                check(not list(bins_dir.glob("*")) if bins_dir.exists() else True,
                      f"metabinner_bins_megahit {mode} published bins")
                check(not marker.exists(), f"metabinner_bins_megahit {mode} published marker")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # CONCOCT extract MEGAHIT: zero-row path clears legacy stats/ marker and
    # writes the declared unbinned/ marker.
    shell = shell_for(shells, "concoct_extract_megahit")
    tmp = tempfile.mkdtemp(prefix="oxo-megahit-cxzero-")
    try:
        root = make_workdir(tmp)
        stubs.install_seqkit_split_concoct_stubs(root / "stubs")
        write_file(root, "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa", ">c1\nACGT\n")
        write_file(root, "intermediates/binning/concoct/S1/MEGAHIT-CONCOCT-S1.csv",
                   "contig_id,cluster_id\n")
        legacy = root / "results/GenomeBinning/CONCOCT/stats/MEGAHIT-CONCOCT-S1.zero_bins.txt"
        write_file(root, "results/GenomeBinning/CONCOCT/stats/MEGAHIT-CONCOCT-S1.zero_bins.txt",
                   "legacy\n")
        p = run_shell(shell, root)
        marker = root / "results/GenomeBinning/CONCOCT/unbinned/MEGAHIT-CONCOCT-S1.zero_bins.txt"
        check(p.returncode == 0, f"concoct_extract_megahit zero-row failed: {p.stderr}")
        check(marker.exists() and "0 bins" in marker.read_text(),
              "concoct_extract_megahit zero marker missing")
        check(not legacy.exists(), "concoct_extract_megahit left legacy stats marker")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


TESTS = [
    test_metabat2_spades,
    test_maxbin2_spades,
    test_comebin_spades,
    test_semibin_spades,
    test_metabinner,
    test_megahit_binning_guards,
    test_bowtie2_align,
    test_prodigal,
    test_busco,
    test_quast,
    test_extra_04_rules,
]


def main():
    failures = []
    for fn in TESTS:
        try:
            fn()
            print(f"PASS {fn.__name__}")
        except Exception as exc:
            failures.append((fn.__name__, exc))
            print(f"FAIL {fn.__name__}: {exc}")
    if failures:
        print(f"\n{len(failures)} boundary test group(s) failed")
        return 1
    print("\nAll boundary-stub tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

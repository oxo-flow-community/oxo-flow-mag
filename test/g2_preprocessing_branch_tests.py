#!/usr/bin/env python3
"""Executed tests for the residual preprocessing/assembly branches."""
import sys
sys.dont_write_bytecode = True

import gzip
import os
import shutil
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g2_audit_tests as g2
import g2_stubs as gstubs
import branch_stubs as bstubs
from audit_testlib import (
    REPO, TestFailure, assert_clean_tmp, check, make_workdir, read_gz,
    run_shell, write_stub,
)


def fresh(prefix, *installers):
    root = make_workdir(g2.temp_dir(prefix))
    for installer in installers:
        installer(root / "stubs")
    return root


def test_bbnorm_adapter_trimmomatic():
    # bbnorm: success, failure, and stale cleanup on a failed rerun.
    repl = [("bbnorm = false", "bbnorm = true")]
    shell, _ = g2.shell_variant("bbnorm", repl)
    root = fresh("g2-bbnorm-", bstubs.install_preprocessing_branch_stubs)
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                "@r\nTGCA\n+\nIIII\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"bbnorm failed: {p.stderr}")
    out1 = root / "intermediates/QC_shortreads/bbnorm/S1_1.nm.fastq.gz"
    out2 = root / "intermediates/QC_shortreads/bbnorm/S1_2.nm.fastq.gz"
    log = root / "results/bbmap/bbnorm/logs/S1_run1_bbnorm.log"
    check(out1.exists() and read_gz(out1), "bbnorm out1 missing")
    check(out2.exists() and read_gz(out2), "bbnorm out2 missing")
    check(log.exists() and log.stat().st_size > 0, "bbnorm log missing")
    p = run_shell(shell, root, {"BBNORM_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "bbnorm failure masked")
    check(not out1.exists() and not out2.exists() and not log.exists(),
          "bbnorm failed rerun left stale outputs")
    mut = shell.replace("set -euo pipefail", "set +e", 1)
    p = run_shell(mut, root, {"BBNORM_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "bbnorm strict-mode mutation not caught")
    assert_clean_tmp(root)

    # AdapterRemoval default branch: success + failure/stale.
    repl = [('clip_tool = "fastp"', 'clip_tool = "adapterremoval"')]
    shell, _ = g2.shell_variant("adapterremoval_pe", repl)
    root = fresh("g2-adapter-", bstubs.install_preprocessing_branch_stubs)
    os.symlink(REPO / "test", root / "test")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"adapterremoval failed: {p.stderr}")
    out1 = root / "intermediates/QC_shortreads/adapterremoval/S1_run1_ar2.pair1.truncated.fastq.gz"
    out2 = root / "intermediates/QC_shortreads/adapterremoval/S1_run1_ar2.pair2.truncated.fastq.gz"
    sett = root / "results/QC_shortreads/adapterremoval/S1/S1_run1_ar2.settings"
    check(out1.exists() and read_gz(out1) and out2.exists() and read_gz(out2),
          "AdapterRemoval outputs missing")
    check(sett.exists() and sett.stat().st_size > 0, "AdapterRemoval settings missing")
    p = run_shell(shell, root, {"ADAPTER_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "AdapterRemoval failure masked")
    check(not out1.exists() and not out2.exists() and not sett.exists(),
          "AdapterRemoval failed rerun left stale outputs")
    mut = shell.replace("set -euo pipefail", "set +e", 1)
    p = run_shell(mut, root, {"ADAPTER_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "AdapterRemoval strict-mode mutation not caught")
    assert_clean_tmp(root)

    # Trimmomatic default branch: success + failure/stale.
    repl = [('clip_tool = "fastp"', 'clip_tool = "trimmomatic"')]
    shell, _ = g2.shell_variant("trimmomatic", repl)
    root = fresh("g2-trim-", bstubs.install_preprocessing_branch_stubs)
    os.symlink(REPO / "test", root / "test")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"trimmomatic failed: {p.stderr}")
    outs = [
        root / "intermediates/QC_shortreads/trimmomatic/S1_run1_trimmomatic.paired.trim_1.fastq.gz",
        root / "intermediates/QC_shortreads/trimmomatic/S1_run1_trimmomatic.paired.trim_2.fastq.gz",
        root / "intermediates/QC_shortreads/trimmomatic/S1_run1_trimmomatic.unpaired.trim_1.fastq.gz",
        root / "intermediates/QC_shortreads/trimmomatic/S1_run1_trimmomatic.unpaired.trim_2.fastq.gz",
    ]
    log = root / "results/QC_shortreads/trimmomatic/S1/S1_run1_trimmomatic_trim.log"
    for f in outs:
        check(f.exists() and read_gz(f), f"trimmomatic output missing {f.name}")
    check(log.exists() and log.stat().st_size > 0, "trimmomatic log missing")
    p = run_shell(shell, root, {"TRIM_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "trimmomatic failure masked")
    check(all(not f.exists() for f in outs) and not log.exists(),
          "trimmomatic failed rerun left stale outputs")
    mut = shell.replace("set -euo pipefail", "set +e", 1)
    p = run_shell(mut, root, {"TRIM_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "trimmomatic strict-mode mutation not caught")
    assert_clean_tmp(root)

    # Absolute config.input_dir: both shells must resolve absolute input paths
    # before [ -s ]/ln -sf (regression from the prior $wd/{input} form).
    absdir = g2.temp_dir("g2-abs-input-")
    g2.write_gz(absdir, "S1_R1.fastq.gz", "@r\nACGT\n+\nIIII\n")
    g2.write_gz(absdir, "S1_R2.fastq.gz", "@r\nTGCA\n+\nIIII\n")
    abs_repl = [('input_dir = "test/fixtures/raw"', f'input_dir = "{absdir}"')]
    cases = [
        ("adapterremoval_pe",
         [('clip_tool = "fastp"', 'clip_tool = "adapterremoval"')] + abs_repl,
         "g2-adapter-abs-",
         "intermediates/QC_shortreads/adapterremoval/S1_run1_ar2.pair1.truncated.fastq.gz",
         "adapterremoval"),
        ("trimmomatic",
         [('clip_tool = "fastp"', 'clip_tool = "trimmomatic"')] + abs_repl,
         "g2-trim-abs-",
         "intermediates/QC_shortreads/trimmomatic/S1_run1_trimmomatic.paired.trim_1.fastq.gz",
         "trimmomatic"),
    ]
    for rule, repl, prefix, out_rel, label in cases:
        shell_abs, _ = g2.shell_variant(rule, repl)
        root_abs = fresh(prefix, bstubs.install_preprocessing_branch_stubs)
        p = run_shell(shell_abs, root_abs)
        check(p.returncode == 0, f"{label} absolute input_dir failed: {p.stderr}")
        check((root_abs / out_rel).exists() and read_gz(root_abs / out_rel),
              f"{label} absolute input_dir output missing")
        mut = shell_abs.replace(
            'case "$src1" in /*) ;; *) src1="$wd/$src1" ;; esac',
            'src1="$wd/$src1"', 1)
        mut = mut.replace(
            'case "$src2" in /*) ;; *) src2="$wd/$src2" ;; esac',
            'src2="$wd/$src2"', 1)
        check(mut != shell_abs, f"{label} absolute-path mutation anchor missing")
        root_mut = fresh(prefix + "mut-", bstubs.install_preprocessing_branch_stubs)
        p = run_shell(mut, root_mut)
        check(p.returncode != 0,
              f"{label} absolute input_dir regression mutation not caught")
        assert_clean_tmp(root_abs)
        assert_clean_tmp(root_mut)


def test_preprocessing_plan_flips():
    def run_names(repl):
        root = g2.make_variant(g2.temp_dir("g2-preproc-plan-"), repl)
        plan = g2.dryrun_plan(root, samples="S1")
        return {item["name"] for item in plan["plan"] if item["status"] == "run"}

    default_run = run_names([])
    for name in ("bbnorm_cohort_S1", "adapterremoval_pe_cohort_S1",
                 "trimmomatic_cohort_S1"):
        check(name not in default_run,
              f"default plan unexpectedly scheduled {name}")
    bbnorm_run = run_names([("bbnorm = false", "bbnorm = true")])
    check("bbnorm_cohort_S1" in bbnorm_run, "bbnorm gate flip did not schedule bbnorm")
    adapter_run = run_names([('clip_tool = "fastp"', 'clip_tool = "adapterremoval"')])
    check("adapterremoval_pe_cohort_S1" in adapter_run,
          "adapterremoval clip_tool flip did not schedule adapterremoval_pe")
    check("fastp_cohort_S1" not in adapter_run,
          "fastp still scheduled under adapterremoval clip_tool")
    trim_run = run_names([('clip_tool = "fastp"', 'clip_tool = "trimmomatic"')])
    check("trimmomatic_cohort_S1" in trim_run,
          "trimmomatic clip_tool flip did not schedule trimmomatic")
    check("fastp_cohort_S1" not in trim_run,
          "fastp still scheduled under trimmomatic clip_tool")


def test_phix_host_removal_branches():
    # phiX index build: absolute reference path, success and failure.
    shell, _ = g2.shell_variant("phix_build", [])
    root = fresh("g2-phix-build-", bstubs.install_bowtie2_build_stub)
    os.symlink(REPO / "assets", root / "assets")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"phix_build failed: {p.stderr}")
    idx = root / "intermediates/binning/phix_index"
    check((idx / "GCA_002596845.1_ASM259684v1_genomic.fna.1.bt2").exists(),
          "phiX forward index missing")
    check((idx / "GCA_002596845.1_ASM259684v1_genomic.fna.rev.1.bt2").exists(),
          "phiX reverse index missing")
    p = run_shell(shell, root, {"BOWTIE2_BUILD_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "phix_build failure masked")
    check(not idx.exists(), "phix_build failed rerun left stale index")
    assert_clean_tmp(root)

    # host_removal_build: absolute host path, success/failure.
    host = str(REPO / "test/fixtures/marker_genes.fasta")
    repl = [('host_fasta = ""', f'host_fasta = "{host}"')]
    shell, _ = g2.shell_variant("host_removal_build", repl)
    root = fresh("g2-host-build-", bstubs.install_bowtie2_build_stub)
    p = run_shell(shell, root)
    check(p.returncode == 0, f"host_removal_build failed: {p.stderr}")
    idx = root / "intermediates/binning/host_index"
    check(list(idx.glob("*.rev.1.bt2")), "host index reverse file missing")
    p = run_shell(shell, root, {"BOWTIE2_BUILD_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "host_removal_build failure masked")
    check(not idx.exists(), "host_removal_build failed rerun left stale index")
    assert_clean_tmp(root)

    # host_removal_align paired-end: success, stale failure.
    shell, _ = g2.shell_variant("host_removal_align", repl)
    root = fresh("g2-host-align-pe-", gstubs.install_common_shell_stubs)
    idx = root / "intermediates/binning/host_index"
    idx.mkdir(parents=True)
    (idx / "host.rev.1.bt2").write_text("idx")
    (idx / "host.1.bt2").write_text("idx")
    g2.write_gz(root, "intermediates/QC_shortreads/fastp/S1_run1_fastp_1.fastp.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    g2.write_gz(root, "intermediates/QC_shortreads/fastp/S1_run1_fastp_2.fastp.fastq.gz",
                "@r\nTGCA\n+\nIIII\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"host_removal_align PE failed: {p.stderr}")
    o1 = root / "intermediates/QC_shortreads/remove_host/S1_run1_host_removed.unmapped_1.fastq.gz"
    o2 = root / "intermediates/QC_shortreads/remove_host/S1_run1_host_removed.unmapped_2.fastq.gz"
    log = root / "results/QC_shortreads/remove_host/S1_run1_host_removed.bowtie2.log"
    check(o1.exists() and read_gz(o1) and o2.exists() and read_gz(o2),
          "host_removal_align PE outputs missing")
    check(log.exists() and log.stat().st_size > 0, "host_removal_align PE log missing")
    p = run_shell(shell, root, {"BOWTIE2_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "host_removal_align PE failure masked")
    check(not o1.exists() and not o2.exists() and not log.exists(),
          "host_removal_align PE failed rerun left stale outputs")
    assert_clean_tmp(root)

    # host_removal_align sheet single/interleaved: -U branch and empty _2 archive.
    for sample in ("SE1", "IL1"):
        repl_sheet = repl + [
            ('\nreads_sheet = ""\n', '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
            ('samples = ["S1", "S2"]', 'samples = ["S1", "S2", "SE1", "IL1"]'),
        ]
        shell, _ = g2.shell_variant("host_removal_align", repl_sheet, sample=sample)
        root = fresh(f"g2-host-align-{sample}-", gstubs.install_common_shell_stubs)
        idx = root / "intermediates/binning/host_index"
        idx.mkdir(parents=True)
        (idx / "host.rev.1.bt2").write_text("idx")
        g2.write_gz(root, f"intermediates/QC_shortreads/fastp/{sample}_run1_fastp_1.fastp.fastq.gz",
                    "@r\nACGT\n+\nIIII\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"host_removal_align sheet {sample} failed: {p.stderr}")
        o1 = root / f"intermediates/QC_shortreads/remove_host/{sample}_run1_host_removed.unmapped_1.fastq.gz"
        o2 = root / f"intermediates/QC_shortreads/remove_host/{sample}_run1_host_removed.unmapped_2.fastq.gz"
        check(o1.exists() and read_gz(o1), f"host_removal_align {sample} unmapped missing")
        check(o2.exists() and read_gz(o2) == b"", f"host_removal_align {sample} _2 not empty gzip")
        args = (root / "stub_args.txt").read_text()
        bowtie2_lines = [ln for ln in args.splitlines() if ln.startswith("bowtie2 ")]
        toks = bowtie2_lines[-1].split() if bowtie2_lines else []
        check("-U" in toks and "-1" not in toks,
              f"host_removal_align sheet {sample} wrong branch: {args}")
        mut = shell.replace("single=1", "single=0", 1)
        p = run_shell(mut, root)
        check(p.returncode != 0, "host_removal_align single-stream mutation not caught")
        assert_clean_tmp(root)


def test_sheet_guard_and_phix_sheet_host_integration():
    # reads_sheet mode supports fastp clipping only; fail fast for other clippers.
    base = [('clip_tool = "fastp"', 'clip_tool = "trimmomatic"')]
    sheet = base + [
        ("\nreads_sheet = \"\"\n", "\nreads_sheet = \"sheet.tsv\"\n"),
        ('samples = ["S1", "S2"]', 'samples = ["S1", "S2", "SE1", "IL1"]'),
    ]
    shell, _ = g2.shell_variant("lane_sheet_contract_guard", sheet)
    root = make_workdir(g2.temp_dir("g2-sheet-guard-clip-"))
    g2.write_file(root, "sheet.tsv",
                  "sample\treads_1\treads_2\treads_layout\tlane_base\n"
                  "SE1\ttest/fixtures/raw/S1_R1.fastq.gz\t\tsingle\t\n")
    p = run_shell(shell, root)
    check(p.returncode != 0, "sheet guard accepted unsupported clip_tool")
    check("clip_tool=fastp only" in p.stderr, f"sheet guard clip_tool message unclear: {p.stderr}")
    assert_clean_tmp(root)

    # Sheet single/interleaved phiX removal prefers host-removed reads when set.
    host = str(REPO / "test/fixtures/marker_genes.fasta")
    sheet_host = [
        ('host_fasta = ""', f'host_fasta = "{host}"'),
        ("\nreads_sheet = \"\"\n", "\nreads_sheet = \"test/fixtures/reads_sheet.tsv\"\n"),
        ('samples = ["S1", "S2"]', 'samples = ["S1", "S2", "SE1", "IL1"]'),
    ]
    shell, _ = g2.shell_variant("phix_align_sheet", sheet_host, sample="SE1")
    root = fresh("g2-phix-sheet-host-", gstubs.install_common_shell_stubs)
    idx = root / "intermediates/binning/phix_index"
    idx.mkdir(parents=True)
    (idx / "phix.rev.1.bt2").write_text("idx")
    g2.write_gz(root, "intermediates/QC_shortreads/remove_host/SE1_run1_host_removed.unmapped_1.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"phix_align_sheet host single failed: {p.stderr}")
    o1 = root / "intermediates/QC_shortreads/remove_phix/SE1_run1_phix_removed_1.unmapped.fastq.gz"
    o2 = root / "intermediates/QC_shortreads/remove_phix/SE1_run1_phix_removed_2.unmapped.fastq.gz"
    check(o1.exists() and read_gz(o1), "phix_align_sheet host single output missing")
    check(o2.exists() and read_gz(o2) == b"", "phix_align_sheet _2 not empty gzip")
    assert_clean_tmp(root)


def test_bigmag_summary():
    repl = [("generate_bigmag_file = false", "generate_bigmag_file = true"),
            ("run_checkm2 = false", "run_checkm2 = true"),
            ("run_gunc = false", "run_gunc = true"),
            ("run_gtdbtk = false", "run_gtdbtk = true")]
    shell, _ = g2.shell_variant("bigmag_summary", repl)
    root = fresh("g2-bigmag-", bstubs.install_bigmag_python_stub)
    g2.write_file(root, "results/GenomeBinning/bin_summary.tsv", "bin\tcomp\nbin1\t95\n")
    g2.write_file(root, "results/GenomeBinning/QC/gunc_summary.tsv", "bin\tmaxCSS\nbin1\t0.1\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"bigmag_summary failed: {p.stderr}")
    out = root / "results/GenomeBinning/BIgMAG/bigmag_summary.tsv"
    check(out.exists() and out.stat().st_size > 0, "bigmag_summary output missing")
    args = (root / "stub_args.txt").read_text()
    check("--gunc_summary" in args, f"bigmag_summary did not pass gunc summary: {args}")
    p = run_shell(shell, root, {"BIGMAG_PY_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "bigmag_summary failure masked")
    check(not out.exists(), "bigmag_summary failed rerun left stale output")
    p = run_shell(shell, root, {"BIGMAG_PY_STUB_MODE": "empty_output"})
    check(p.returncode != 0, "bigmag_summary accepted empty script output")
    assert_clean_tmp(root)

    # Missing required gate fails before invoking Python.
    shell_bad, _ = g2.shell_variant(
        "bigmag_summary", [("generate_bigmag_file = false", "generate_bigmag_file = true")])
    root = fresh("g2-bigmag-gate-", bstubs.install_bigmag_python_stub)
    p = run_shell(shell_bad, root)
    check(p.returncode != 0, "bigmag_summary gate not enforced")
    check(not (root / "stub_args.txt").exists(), "bigmag_summary ran python despite failed gate")
    assert_clean_tmp(root)


def test_spades_hybrid_and_pypolca_shells():
    longreads = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")
    lr_repl = [('long_reads = ""', f'long_reads = "{longreads}"'),
               ("skip_spadeshybrid = true", "skip_spadeshybrid = false")]
    shell, _ = g2.shell_variant("spades_hybrid", lr_repl)
    for mode, ok in (("success", True), ("fail_after_output", False),
                     ("empty_assembly", False)):
        root = fresh(f"g2-spades-hybrid-{mode}-", bstubs.install_hybrid_stubs)
        g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
                    "@r\nACGT\n+\nIIII\n")
        g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                    "@r\nTGCA\n+\nIIII\n")
        p = run_shell(shell, root, {"SPADES_HYBRID_STUB_MODE": mode,
                                    "SPADES_EXPECT_MODE": "nanopore"})
        hyb = root / "intermediates/assembly/SPAdesHybrid/SPAdesHybrid-S1.scaffolds.fa.gz"
        canon = root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz"
        log = root / "results/Assembly/SPAdesHybrid/SPAdesHybrid-S1.spades.log"
        if ok:
            check(p.returncode == 0, f"spades_hybrid failed: {p.stderr}")
            args = (root / "stub_args.txt").read_text()
            spades_lines = [ln for ln in args.splitlines()
                            if ln.startswith("spades.py ")]
            check(spades_lines, "spades.py stub was not invoked")
            line = spades_lines[-1]
            check("--meta" in line and "--nanopore lr.fastq.gz" in line,
                  f"unexpected SPAdes hybrid CLI: {line}")
            check(line.split().count("lr.fastq.gz") == 1,
                  f"long-read input passed more than once in SPAdes CLI: {line}")
            check(hyb.exists() and read_gz(hyb), "spades_hybrid output missing/empty")
            check(canon.exists() and read_gz(canon), "hybrid canonical SPAdes assembly missing")
            check(log.exists() and log.stat().st_size > 0, "spades_hybrid log missing")
            # Failed rerun clears both published assemblies and logs.
            p = run_shell(shell, root, {"SPADES_HYBRID_STUB_MODE": "fail_after_output"})
            check(p.returncode != 0, "spades_hybrid rerun failure masked")
            check(not hyb.exists() and not canon.exists() and not log.exists(),
                  "spades_hybrid failed rerun left stale outputs")
            mut = "\n".join(
                "true" if ln.startswith("[ -s scaffolds.fasta ]") else ln
                for ln in shell.splitlines())
            check(mut != shell, "spades_hybrid empty-guard mutation anchor changed")
            p = run_shell(mut, root, {"SPADES_HYBRID_STUB_MODE": "empty_assembly"})
            check(p.returncode == 0, "spades_hybrid empty-assembly mutation not caught")
        else:
            check(p.returncode != 0, f"spades_hybrid {mode} failure masked")
            check(not hyb.exists() and not canon.exists() and not log.exists(),
                  f"spades_hybrid {mode} published outputs")
        assert_clean_tmp(root)

    # PacBio platform maps to --pacbio with its filename value (not a bare flag).
    lr_repl_pacbio = lr_repl + [
        ('long_reads_platform = "--nano-raw"', 'long_reads_platform = "--pacbio-raw"')]
    shell_pb, _ = g2.shell_variant("spades_hybrid", lr_repl_pacbio)
    root = fresh("g2-spades-hybrid-pacbio-", bstubs.install_hybrid_stubs)
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                "@r\nTGCA\n+\nIIII\n")
    p = run_shell(shell_pb, root, {"SPADES_HYBRID_STUB_MODE": "success",
                                   "SPADES_EXPECT_MODE": "pacbio"})
    check(p.returncode == 0, f"spades_hybrid pacbio failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    pb_lines = [ln for ln in args.splitlines() if ln.startswith("spades.py ")]
    check(pb_lines and "--meta" in pb_lines[-1]
          and "--pacbio lr.fastq.gz" in pb_lines[-1],
          f"unexpected SPAdes hybrid pacbio CLI: {pb_lines}")
    assert_clean_tmp(root)

    # Mutation: pre-fix bare flag + trailing positional CLI must be rejected by
    # the SPAdes 4.1.0 contract stub and publish no outputs.
    mut = shell.replace(
        'spades.py --meta "$LR_MODE" lr.fastq.gz --threads',
        'spades.py --meta "$LR_MODE" --threads', 1)
    mut = mut.replace(
        '-1 r1.fastq.gz -2 r2.fastq.gz -o ./',
        '-1 r1.fastq.gz -2 r2.fastq.gz lr.fastq.gz -o ./', 1)
    check(mut != shell and " lr.fastq.gz --threads" not in mut,
          "spades_hybrid CLI mutation anchor changed")
    root = fresh("g2-spades-hybrid-oldcli-", bstubs.install_hybrid_stubs)
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                "@r\nTGCA\n+\nIIII\n")
    p = run_shell(mut, root, {"SPADES_EXPECT_MODE": "nanopore"})
    check(p.returncode != 0, "old SPAdes hybrid CLI was accepted")
    hyb = root / "intermediates/assembly/SPAdesHybrid/SPAdesHybrid-S1.scaffolds.fa.gz"
    canon = root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz"
    log = root / "results/Assembly/SPAdesHybrid/SPAdesHybrid-S1.spades.log"
    check(not hyb.exists() and not canon.exists() and not log.exists(),
          "old SPAdes hybrid CLI left outputs")
    assert_clean_tmp(root)

    # pypolca paired and single-read sheet paths.
    repl = [('long_reads = ""', f'long_reads = "{longreads}"'),
            ("run_pypolca = false", "run_pypolca = true")]
    shell, _ = g2.shell_variant("pypolca", repl)
    for paired in (True, False):
        root = fresh(f"g2-pypolca-{'pe' if paired else 'se'}-", bstubs.install_hybrid_stubs)
        g2.write_gz(root, "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly.fasta.gz",
                    ">c1\nACGTACGT\n")
        g2.write_gz(root, "intermediates/assembly_lr/METAMDBG/METAMDBG-longreads.contigs.fasta.gz",
                    ">c1\nACGTACGT\n")
        g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz",
                    "@r\nACGT\n+\nIIII\n")
        if paired:
            g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                        "@r\nTGCA\n+\nIIII\n")
        else:
            g2.write_gz(root, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz",
                        b"")
        p = run_shell(shell, root, {"PYPOLCA_STUB_MODE": "success"})
        check(p.returncode == 0, f"pypolca paired={paired} failed: {p.stderr}")
        outs = [
            root / "intermediates/assembly/pypolca/pypolca-S1-flye.fasta",
            root / "intermediates/assembly/pypolca/pypolca-S1-metamdbg.fasta",
            root / "results/Assembly/FLYE-pypolca/S1-pypolca.fasta",
            root / "results/Assembly/METAMDBG-pypolca/S1-pypolca.fasta",
        ]
        for f in outs:
            check(f.exists() and f.stat().st_size > 0, f"pypolca output missing {f.name}")
        args = (root / "stub_args.txt").read_text()
        has_r2 = any("-2" in ln.split() for ln in args.splitlines() if ln.startswith("pypolca "))
        check(has_r2 == paired, f"pypolca paired flag mismatch: {args}")
        p = run_shell(shell, root, {"PYPOLCA_STUB_MODE": "missing_corrected"})
        check(p.returncode != 0, "pypolca accepted missing corrected assembly")
        check(all(not f.exists() for f in outs), "pypolca failure left stale outputs")
        assert_clean_tmp(root)


def main():
    tests = [
        test_bbnorm_adapter_trimmomatic,
        test_preprocessing_plan_flips,
        test_phix_host_removal_branches,
        test_sheet_guard_and_phix_sheet_host_integration,
        test_bigmag_summary,
        test_spades_hybrid_and_pypolca_shells,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    for root in g2.TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

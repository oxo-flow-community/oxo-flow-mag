#!/usr/bin/env python3
"""Executed tests for Tiara, ancient-DNA, and hybrid/pypolca wiring branches."""
import sys
sys.dont_write_bytecode = True

import os
import shlex
import shutil
import subprocess
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g2_audit_tests as g2
import g2_stubs as gstubs
import branch_stubs as bstubs
import boundary_stubs as bstubs_old
from audit_testlib import (
    OXO, REPO, TestFailure, assert_clean_tmp, check, make_workdir, read_gz,
    render_shells, run_shell, shell_for,
)


def fresh(prefix, *installers):
    root = make_workdir(g2.temp_dir(prefix))
    for installer in installers:
        installer(root / "stubs")
    return root


def test_tiara_branch():
    repl = [("bin_domain_classification = false", "bin_domain_classification = true")]
    vroot = g2.make_variant(g2.temp_dir("g2-tiara-plan-"), repl)
    plan = g2.dryrun_plan(vroot, samples="S1")
    names = {p["name"] for p in plan["plan"] if p["status"] == "run"}
    for n in ("tiara_tiara_spades", "tiara_tiara_megahit",
              "fastatocontig2bin_tiara_spades_metabat2_bins",
              "tiara_classify_spades_metabat2_bins", "concat_tiara_tsv"):
        check(any(x == n or x.startswith(n + "_cohort_") for x in names),
              f"Tiara branch rule {n} not scheduled when enabled")
    td = tomllib.loads((REPO / "modules/08_domain.oxoflow").read_text())
    for r in td["rules"]:
        check(r["shell"].startswith("set -euo pipefail\n"),
              f"Tiara rule not strict: {r['name']}")
        check("touch " not in r["shell"], f"Tiara rule still touches placeholder: {r['name']}")

    # TIARA_TIARA strict success/failure/stale.
    shell, _ = g2.shell_variant("tiara_tiara_spades", repl)
    root = fresh("g2-tiara-", bstubs.install_tiara_stubs)
    g2.write_gz(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz",
                ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"tiara_tiara_spades failed: {p.stderr}")
    out = root / "results/Taxonomy/Tiara/SPAdes-S1.tiara.txt"
    check(out.exists() and out.stat().st_size > 0, "Tiara classification output missing")
    p = run_shell(shell, root, {"TIARA_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "Tiara tool failure masked")
    check(not out.exists(), "Tiara failure left stale output")
    assert_clean_tmp(root)

    # Fasta_to_Contig2Bin: success, tool failure, and zero-bin explicit empty.
    shell, _ = g2.shell_variant("fastatocontig2bin_tiara_spades_metabat2_bins", repl)
    root = fresh("g2-f2c-tiara-", gstubs.install_annotation_stubs)
    g2.write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz",
                ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"Tiara Fasta_to_Contig2Bin failed: {p.stderr}")
    out = root / "intermediates/domain/contig2bin/SPAdes-MetaBAT2-bins-S1.tsv"
    check(out.exists() and out.stat().st_size > 0, "Tiara contig2bin table missing")
    p = run_shell(shell, root, {"FASTA2BIN_STUB_MODE": "fail"})
    check(p.returncode != 0, "Tiara Fasta_to_Contig2Bin failure masked")
    check(not out.exists(), "Tiara Fasta_to_Contig2Bin failure left stale output")
    rootz = fresh("g2-f2c-tiara-zero-", gstubs.install_annotation_stubs)
    (rootz / "results/GenomeBinning/MetaBAT2/bins").mkdir(parents=True)
    p = run_shell(shell, rootz)
    check(p.returncode == 0, f"Tiara zero-bin Fasta_to_Contig2Bin failed: {p.stderr}")
    outz = rootz / "intermediates/domain/contig2bin/SPAdes-MetaBAT2-bins-S1.tsv"
    check(outz.exists() and outz.stat().st_size == 0, "Tiara zero-bin table not empty")
    assert_clean_tmp(rootz)

    # TIARA_CLASSIFY: success, tool failure, and zero-bin explicit empty.
    shell, _ = g2.shell_variant("tiara_classify_spades_metabat2_bins", repl)
    root = fresh("g2-tiara-classify-", bstubs.install_tiara_stubs)
    g2.write_file(root, "results/Taxonomy/Tiara/SPAdes-S1.tiara.txt",
                  "sequence_id\tarc\tbac\teuk\torg\tunk1\nc1\t0.1\t0.8\t0.05\t0.01\t0.04\n")
    g2.write_file(root, "intermediates/domain/contig2bin/SPAdes-MetaBAT2-bins-S1.tsv",
                  "c1\tSPAdes-MetaBAT2-S1.1.fa\n")
    g2.write_file(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", "x")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"tiara_classify failed: {p.stderr}")
    out = root / "results/GenomeBinning/Tiara/SPAdes-MetaBAT2-bins-S1.binclassification.tsv"
    check(out.exists() and out.stat().st_size > 0, "Tiara classification table missing")
    for mode in ("fail_no_output", "fail_after_output"):
        p = run_shell(shell, root, {"DOMAIN_CLASSIFY_STUB_MODE": mode})
        check(p.returncode != 0, f"Tiara domain_classification.R {mode} masked")
        check(not out.exists(), f"Tiara domain_classification.R {mode} left stale output")
    # zero-bin table: no R invocation, explicit empty classification output.
    rootz = fresh("g2-tiara-classify-zero-", bstubs.install_tiara_stubs)
    g2.write_file(rootz, "results/Taxonomy/Tiara/SPAdes-S1.tiara.txt", "sequence_id\n")
    g2.write_file(rootz, "intermediates/domain/contig2bin/SPAdes-MetaBAT2-bins-S1.tsv", "")
    (rootz / "results/GenomeBinning/MetaBAT2/bins").mkdir(parents=True)
    p = run_shell(shell, rootz)
    check(p.returncode == 0, f"Tiara classify zero-bin failed: {p.stderr}")
    outz = rootz / "results/GenomeBinning/Tiara/SPAdes-MetaBAT2-bins-S1.binclassification.tsv"
    check(outz.exists() and outz.stat().st_size == 0, "Tiara zero-bin classify output not empty")
    check(not (rootz / "stub_args.txt").exists(), "Tiara classify invoked R on zero bins")
    assert_clean_tmp(rootz)

    # CONCAT_TIARA_TSV strict + zero-input explicit empty.
    shell, _ = g2.shell_variant("concat_tiara_tsv", repl)
    root = fresh("g2-concat-tiara-", bstubs_old.install_concat_ale_summary_stubs)
    tdir = root / "results/GenomeBinning/Tiara"
    tdir.mkdir(parents=True)
    (tdir / "a.binclassification.tsv").write_text("BinID\tclassification\nb1\tprokarya\n")
    (tdir / "b.binclassification.tsv").write_text("BinID\tclassification\nb2\teukarya\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"concat_tiara_tsv failed: {p.stderr}")
    out = root / "results/GenomeBinning/Tiara/tiara_summary.tsv"
    text = out.read_text()
    check(out.stat().st_size > 0 and "b1" in text and "b2" in text,
          f"Tiara summary missing rows: {text}")
    p = run_shell(shell, root, {"QSV_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "Tiara concat qsv failure masked")
    check(not out.exists(), "Tiara concat failed rerun left stale output")
    rootz = fresh("g2-concat-tiara-zero-", bstubs_old.install_concat_ale_summary_stubs)
    p = run_shell(shell, rootz, {"QSV_STUB_MODE": "forbid"})
    check(p.returncode == 0, f"Tiara concat zero-input failed: {p.stderr}")
    outz = rootz / "results/GenomeBinning/Tiara/tiara_summary.tsv"
    check(outz.exists() and outz.stat().st_size == 0, "Tiara zero-input summary not empty")
    check(not (rootz / "stub_args.txt").exists(), "Tiara concat invoked qsv on zero inputs")
    assert_clean_tmp(root)


def test_ancient_dna_scripts_and_summary():
    repl = [("ancient_dna = false", "ancient_dna = true")]
    ad = tomllib.loads((REPO / "modules/11_ancient_dna.oxoflow").read_text())
    for r in ad["rules"]:
        check(r["shell"].startswith("set -euo pipefail\n"),
              f"ancient DNA rule not strict: {r['name']}")
        check("rm -rf .tmp" not in r["shell"],
              f"ancient DNA rule still uses masking scratch cleanup: {r['name']}")
    # Strict pydamage analyze/filter.
    shell, _ = g2.shell_variant("pydamage_analyze_spades", repl)
    root = fresh("g2-anc-analyze-", bstubs.install_ancient_stubs)
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam",
                  "@HD\tVN:1.6\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam.bai", "BAI")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pydamage_analyze_spades failed: {p.stderr}")
    out = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_results.csv"
    check(out.exists() and out.stat().st_size > 0, "pydamage analyze output missing")
    p = run_shell(shell, root, {"PYDAMAGE_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pydamage analyze failure masked")
    check(not out.exists(), "pydamage analyze failed rerun left stale output")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("pydamage_filter_spades", repl)
    root = fresh("g2-anc-filter-", bstubs.install_ancient_stubs)
    g2.write_file(root, "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_results.csv",
                  "reference,mean,std\nc1,1.0,0.2\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pydamage_filter_spades failed: {p.stderr}")
    out = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_filtered_results.csv"
    check(out.exists() and out.stat().st_size > 0, "pydamage filter output missing")
    p = run_shell(shell, root, {"PYDAMAGE_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pydamage filter failure masked")
    check(not out.exists(), "pydamage filter failed rerun left stale output")
    assert_clean_tmp(root)

    # Strict consensus chain.
    shell, _ = g2.shell_variant("ancient_consensus_spades", repl)
    root = fresh("g2-anc-consensus-", bstubs.install_ancient_stubs,
                 gstubs.install_lr_binning_stubs)
    g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                  ">c1\nACGTACGT\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam",
                  "@HD\tVN:1.6\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam.bai", "BAI")
    g2.write_file(root, "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_filtered_results.csv",
                  "reference,mean,std\nc1,1.0,0.2\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"ancient_consensus_spades failed: {p.stderr}")
    corr = root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa"
    vcf = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1_recalibrated.vcf.gz"
    check(corr.exists() and corr.stat().st_size > 0, "ancient consensus FASTA missing")
    check(vcf.exists() and vcf.stat().st_size > 0, "ancient consensus VCF missing")
    for env in ({"FREEBAYES_STUB_MODE": "fail_no_output"},
                {"BCFTOOLS_STUB_MODE": "fail_after_output"}):
        p = run_shell(shell, root, env)
        check(p.returncode != 0, f"ancient consensus failure not masked {env}")
        check(not corr.exists() and not vcf.exists(),
              f"ancient consensus failure left stale outputs {env}")
    assert_clean_tmp(root)

    # Two-sample summary over raw bins only, with DASTool refined bins present.
    shell, _ = g2.shell_variant("pydamage_bins_summary", repl)
    root = fresh("g2-anc-summary-")
    # The rendered shell invokes `python`; provide a deterministic local shim
    # so the test does not depend on an ambient `python` executable.
    py_shim = root / "stubs" / "python"
    py_shim.write_text("#!/bin/sh\nexec " + shlex.quote(sys.executable) + ' "$@"\n')
    py_shim.chmod(0o755)
    for sample, contigs in (("S1", ["c1", "c2", "c3"]), ("S2", ["c4"])):
        rows = "reference,mean,std\n" + "".join(f"{c},1.0,0.2\n" for c in contigs)
        g2.write_file(root, f"intermediates/ancient_dna/SPAdes/SPAdes-{sample}_pydamage_results.csv", rows)
        g2.write_gz(root,
                    f"results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-{sample}.1.fa.gz",
                    "".join(f">{c}\nACGT\n" for c in contigs[:2]))
    # Numeric unbinned chunk is a depth input and must enter the map.
    g2.write_gz(root,
                "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz",
                ">c3\nACGT\n")
    # Refined DASTool bin and raw nonnumeric unbinned archives are NOT depth
    # inputs and must NOT enter pydamage_bins_summary (raw_bins_only contract).
    g2.write_gz(root, "results/GenomeBinning/DASTool/bins/SPAdes-MetaBAT2Refined-S1.1.fa.gz",
                ">c1\nACGT\n")
    for raw_unbinned in (
        "results/GenomeBinning/MetaBinner/unbinned/SPAdes-MetaBinner-S1.unbinned.fa.gz",
        "results/GenomeBinning/SemiBin2/unbinned/SPAdes-SemiBin2-S2_unbinned.fa.gz",
    ):
        g2.write_gz(root, raw_unbinned, ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pydamage_bins_summary failed: {p.stderr}")
    summary = (root / "results/GenomeBinning/QC/pydamage_bins_summary.tsv").read_text()
    check("SPAdes-MetaBAT2-S1.1.fa" in summary and "SPAdes-MetaBAT2-S2.1.fa" in summary,
          f"pydamage summary missing raw bins: {summary}")
    check("SPAdes-MetaBAT2-S1.unbinned.1.fa" in summary,
          f"pydamage summary missing numeric unbinned chunk: {summary}")
    for bad in ("DASTool", "Refined", "MetaBinner", "SemiBin2"):
        check(bad not in summary,
              f"pydamage summary included non-depth bin source {bad}: {summary}")
    assert_clean_tmp(root)

    # Single-instance summary on a two-sample plan, even with DAS Tool on.
    vroot = g2.make_variant(g2.temp_dir("g2-anc-plan-"),
                            repl + [("refine_bins_dastool = false", "refine_bins_dastool = true")])
    plan = g2.dryrun_plan(vroot, samples="S1,S2")
    summaries = [p["name"] for p in plan["plan"] if p["name"].startswith("pydamage_bins_summary")]
    check(summaries == ["pydamage_bins_summary"],
          f"pydamage_bins_summary not a single instance: {summaries}")

    # Sheet mode: ancient rules are reachable (no unreachable non-sheet align gates).
    sheet_repl = repl + [
        ('\nreads_sheet = ""\n', '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ('samples = ["S1", "S2"]',
         'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
    ]
    vroot = g2.make_variant(g2.temp_dir("g2-anc-sheet-plan-"), sheet_repl)
    plan = g2.dryrun_plan(vroot, samples="S1,S2,SE1,IL1,S1_lane1,S1_lane2")
    run = {p["name"] for p in plan["plan"] if p["status"] == "run"}
    for n in ("pydamage_analyze_megahit_cohort_SE1",
              "ancient_consensus_megahit_cohort_SE1",
              "pydamage_analyze_spades_cohort_IL1",
              "ancient_consensus_spades_cohort_IL1",
              "pydamage_bins_summary"):
        check(n in run, f"ancient-DNA sheet-mode rule {n} not reachable")
    check("pydamage_analyze_spades_cohort_SE1" not in run,
          "single-end SE1 should not schedule SPAdes ancient analyze")
    check(sum(1 for n in run if n.startswith("pydamage_bins_summary")) == 1,
          "sheet-mode pydamage_bins_summary should be a single instance")


def test_hybrid_pypolca_wiring():
    longreads = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")
    repl = [('long_reads = ""', f'long_reads = "{longreads}"'),
            ("skip_spadeshybrid = true", "skip_spadeshybrid = false"),
            ("run_pypolca = false", "run_pypolca = true"),
            ('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n'),
            ("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n")]
    vroot = g2.make_variant(g2.temp_dir("g2-hyb-plan-"), repl)
    plan = g2.dryrun_plan(vroot, samples="S1,S2")
    status = {p["name"]: p["status"] for p in plan["plan"]}
    for n in ("spades_hybrid_cohort_S1", "spades_hybrid_cohort_S2",
              "gunzip_spades_cohort_S1", "metabat2_spades_cohort_S1",
              "quast_spades_cohort_S1", "gtdbtk_spades_metabat2_cohort_S1"):
        check(status.get(n) == "run", f"hybrid wiring rule {n} not scheduled: {status.get(n)}")
    check(status.get("spades_cohort_S1") != "run",
          "normal SPAdes should yield to spades_hybrid when hybrid is enabled")
    check(status.get("minimap2_align_lr_flye") != "run",
          "raw long-read alignment should yield to pypolca when pypolca is enabled")
    for n in ("pypolca_cohort_S1", "pypolca_minimap2_flye_cohort_S1",
              "pypolca_depths_flye_cohort_S1", "pypolca_metabat2_flye_cohort_S1",
              "pypolca_quast_flye_cohort_S1", "pypolca_metabat2_metamdbg_cohort_S2"):
        check(status.get(n) == "run", f"pypolca wiring rule {n} not scheduled: {status.get(n)}")

    # Executed pypolca downstream binned/QC shells.
    pypolca_fasta = "intermediates/assembly/pypolca/pypolca-S1-flye.fasta"
    shell, _ = g2.shell_variant("pypolca_metabat2_flye", repl)
    root = fresh("g2-pypolca-bin-", gstubs.install_lr_binning_stubs)
    g2.write_file(root, pypolca_fasta, ">c1\nACGTACGT\n>c2\nTTTT\n")
    g2.write_file(root, "intermediates/binning_lr/pypolca/depths/FLYE-S1-depth.txt",
                  "contigName\tcontigLen\ttotalAvgDepth\tS1.bam\tS1.bam-var\n"
                  "c1\t8\t5.0\t5.0\t0.1\nc2\t4\t3.0\t3.0\t0.1\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pypolca_metabat2_flye failed: {p.stderr}")
    outdir = root / "results/GenomeBinning/pypolca/FLYE/MetaBAT2/S1"
    check(len(list((outdir / "bins").glob("*.fa.gz"))) == 1,
          "pypolca downstream bin missing")
    g2.write_file(root, pypolca_fasta, ">c1\nACGTACGT\n")
    p = run_shell(shell, root, {"METABAT2_LR_MODE": "fail_after_output"})
    check(p.returncode != 0, "pypolca downstream failure masked")
    check(not (outdir / "bins").exists() and not (outdir / "unbinned").exists(),
          "pypolca downstream failure left stale output")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("pypolca_minimap2_flye", repl)
    root = fresh("g2-pypolca-mm2-", gstubs.install_lr_binning_stubs)
    g2.write_file(root, pypolca_fasta, ">c1\nACGTACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pypolca_minimap2_flye failed: {p.stderr}")
    bam = root / "intermediates/binning_lr/pypolca/alignments/FLYE/S1/S1.bam"
    check(bam.exists() and bam.stat().st_size > 0 and Path(str(bam) + ".bai").exists(),
          "pypolca minimap2 BAM/index missing")
    p = run_shell(shell, root, {"MINIMAP2_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pypolca minimap2 failure masked")
    check(not bam.exists(), "pypolca minimap2 failure left stale BAM")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("pypolca_depths_flye", repl)
    root = fresh("g2-pypolca-depths-", gstubs.install_lr_binning_stubs)
    g2.write_file(root, "intermediates/binning_lr/pypolca/alignments/FLYE/S1/S1.bam",
                  "@HD\tVN:1.6\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pypolca_depths_flye failed: {p.stderr}")
    dep = root / "intermediates/binning_lr/pypolca/depths/FLYE-S1-depth.txt"
    check(dep.exists() and dep.stat().st_size > 0, "pypolca depths table missing")
    p = run_shell(shell, root, {"JGI_STUB_MODE": "fail"})
    check(p.returncode != 0, "pypolca depths failure masked")
    check(not dep.exists(), "pypolca depths failure left stale table")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("pypolca_quast_flye", repl)
    root = fresh("g2-pypolca-quast-", gstubs.install_common_shell_stubs)
    g2.write_file(root, pypolca_fasta, ">c1\nACGTACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pypolca_quast_flye failed: {p.stderr}")
    outdir = root / "results/GenomeBinning/pypolca/QC/FLYE/S1"
    check((outdir / "report.tsv").stat().st_size > 0, "pypolca QUAST report missing")
    p = run_shell(shell, root, {"QUAST_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pypolca QUAST failure masked")
    check(not outdir.exists(), "pypolca QUAST failure left stale output")
    assert_clean_tmp(root)


def test_pypolca_longread_qc_stream():
    longreads = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")
    qc_repl = [
        ('long_reads = ""', f'long_reads = "{longreads}"'),
        ("long_reads_qc = false", "long_reads_qc = true"),
    ]
    repl = qc_repl + [("run_pypolca = false", "run_pypolca = true")]

    # Graph: long_reads_qc + run_pypolca schedules QC and pypolca downstream.
    vroot = g2.make_variant(g2.temp_dir("g2-pypolca-qc-plan-"), repl)
    plan = g2.dryrun_plan(vroot, samples="S1")
    status = {p["name"]: p["status"] for p in plan["plan"]}
    for n in ("porechop_abi_lr", "chopper_lr", "nanoplot_filtered_lr",
              "pypolca_minimap2_flye_cohort_S1",
              "pypolca_minimap2_metamdbg_cohort_S1",
              "pypolca_depths_flye_cohort_S1",
              "pypolca_metabat2_flye_cohort_S1",
              "pypolca_concoct_metamdbg_cohort_S1"):
        check(status.get(n) == "run",
              f"pypolca+QC rule {n} not scheduled: {status.get(n)}")

    # Static graph contract: both minimap rules depend on the QC chain and all
    # six binning rules list the helper script as an input (freshness).
    mod = tomllib.loads((REPO / "modules/15_pypolca.oxoflow").read_text())
    rules = {r["name"]: r for r in mod["rules"]}
    for name in ("pypolca_minimap2_flye", "pypolca_minimap2_metamdbg"):
        deps = set(rules[name]["depends_on"])
        for dep in ("pypolca", "nanoplot_filtered_lr", "host_removal_lr",
                    "filtlong_lr", "nanoq_lr", "chopper_lr", "nanolyse_lr",
                    "porechop_lr", "porechop_abi_lr"):
            check(dep in deps, f"{name} missing dependency {dep}")
    for name in ("pypolca_metabat2_flye", "pypolca_maxbin2_flye",
                 "pypolca_concoct_flye", "pypolca_metabat2_metamdbg",
                 "pypolca_maxbin2_metamdbg", "pypolca_concoct_metamdbg"):
        check("scripts/longread_binning.sh" in rules[name]["input"],
              f"{name} input omits scripts/longread_binning.sh")

    # Executed combo: run real QC rule shells (porechop_abi + chopper) and then
    # both pypolca minimap2 shells; they must consume filtered.fastq.gz, not
    # config.long_reads.
    pore_shell, _ = g2.shell_variant("porechop_abi_lr", qc_repl)
    chop_shell, _ = g2.shell_variant("chopper_lr", qc_repl)
    flye_shell, _ = g2.shell_variant("pypolca_minimap2_flye", repl)
    meta_shell, _ = g2.shell_variant("pypolca_minimap2_metamdbg", repl)

    root = fresh("g2-pypolca-qc-exec-", gstubs.install_lr_qc_stubs,
                 gstubs.install_lr_binning_stubs)
    os.symlink(REPO / "assets", root / "assets")
    g2.write_file(root, "intermediates/assembly/pypolca/pypolca-S1-flye.fasta",
                  ">c1\nACGTACGT\n")
    g2.write_file(root, "intermediates/assembly/pypolca/pypolca-S1-metamdbg.fasta",
                  ">c1\nACGTACGT\n")
    p = run_shell(pore_shell, root)
    check(p.returncode == 0, f"porechop_abi_lr failed: {p.stderr}")
    p = run_shell(chop_shell, root)
    check(p.returncode == 0, f"chopper_lr failed: {p.stderr}")
    filtered = root / "intermediates/longread_qc/filtered.fastq.gz"
    check(filtered.exists() and read_gz(filtered), "QC filtered output missing")

    def selected_input(run_root=None):
        run_root = run_root or root
        args = (run_root / "stub_args.txt").read_text()
        lines = [ln for ln in args.splitlines()
                 if ln.startswith("minimap2 ") and " -a " in ln]
        check(lines, f"minimap2 alignment not invoked: {args}")
        return Path(lines[-1].split()[-1]).resolve()

    p = run_shell(flye_shell, root, {"MINIMAP2_STUB_MODE": "success"})
    check(p.returncode == 0, f"pypolca_minimap2_flye with QC failed: {p.stderr}")
    check(selected_input() == filtered.resolve(),
          f"pypolca FLYE used {selected_input()}, expected {filtered}")
    p = run_shell(meta_shell, root)
    check(p.returncode == 0, f"pypolca_minimap2_metamdbg with QC failed: {p.stderr}")
    check(selected_input() == filtered.resolve(),
          f"pypolca METAMDBG used {selected_input()}, expected {filtered}")

    # Priority: hostremoved > filtered > nanolyse > trimmed.
    for name in ("hostremoved", "filtered", "nanolyse", "trimmed"):
        g2.write_gz(root, f"intermediates/longread_qc/{name}.fastq.gz",
                    "@r\nACGT\n+\nIIII\n")
    for expected, remove_after in (("hostremoved", "hostremoved"),
                                   ("filtered", "filtered"),
                                   ("nanolyse", "nanolyse"),
                                   ("trimmed", None)):
        p = run_shell(flye_shell, root)
        check(p.returncode == 0,
              f"pypolca minimap2 priority {expected} failed: {p.stderr}")
        want = (root / f"intermediates/longread_qc/{expected}.fastq.gz").resolve()
        check(selected_input() == want,
              f"pypolca minimap2 picked {selected_input()}, expected {want}")
        if remove_after:
            (root / f"intermediates/longread_qc/{remove_after}.fastq.gz").unlink()

    # Mutation: restoring the old raw-read assignment must ignore QC output.
    new_lr = '''lr=""
for cand in hostremoved filtered nanolyse trimmed; do
    if [ -s "$wd/intermediates/longread_qc/${cand}.fastq.gz" ]; then lr="$wd/intermediates/longread_qc/${cand}.fastq.gz"; break; fi
done
if [ -z "$lr" ]; then
    case "{config.long_reads}" in
        /*) lr="{config.long_reads}" ;;
        *)  lr="$wd/{config.long_reads}" ;;
    esac
fi'''
    old_lr = 'lr="{config.long_reads}"\ncase "$lr" in /*) ;; *) lr="$wd/$lr" ;; esac'
    mut_shell, _ = g2.shell_variant(
        "pypolca_minimap2_flye", repl,
        patches=[("modules/15_pypolca.oxoflow", "pypolca_minimap2_flye",
                  new_lr, old_lr)])
    rootm = fresh("g2-pypolca-qc-mut-", gstubs.install_lr_qc_stubs,
                  gstubs.install_lr_binning_stubs)
    g2.write_file(rootm, "intermediates/assembly/pypolca/pypolca-S1-flye.fasta",
                  ">c1\nACGTACGT\n")
    g2.write_gz(rootm, "intermediates/longread_qc/filtered.fastq.gz",
                "@r\nACGT\n+\nIIII\n")
    p = run_shell(mut_shell, rootm)
    check(p.returncode == 0,
          f"pypolca raw-input mutation failed unexpectedly: {p.stderr}")
    gotm = selected_input(rootm)
    check(gotm == Path(longreads).resolve(),
          f"pypolca raw-input mutation did not use config.long_reads: {gotm}")
    check(gotm != (rootm / "intermediates/longread_qc/filtered.fastq.gz").resolve(),
          "pypolca raw-input mutation still selected the QC stream")
    assert_clean_tmp(root)
    assert_clean_tmp(rootm)


def main():
    tests = [
        test_tiara_branch,
        test_ancient_dna_scripts_and_summary,
        test_hybrid_pypolca_wiring,
        test_pypolca_longread_qc_stream,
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

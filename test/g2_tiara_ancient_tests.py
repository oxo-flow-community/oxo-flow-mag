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
    g2.write_file(root, "intermediates/assembly/selected/SPAdes-S1.fa",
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
    # Strict pydamage analyze/filter (upstream publish tree + -t args).
    shell, _ = g2.shell_variant("pydamage_analyze_spades", repl)
    root = fresh("g2-anc-analyze-", bstubs.install_ancient_stubs)
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam",
                  "@HD\tVN:1.6\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam.bai", "BAI")
    args_log = root / "stub_args.txt"
    p = run_shell(shell, root, {"STUB_ARGS": str(args_log)})
    check(p.returncode == 0, f"pydamage_analyze_spades failed: {p.stderr}")
    out = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_results.csv"
    pub = root / "results/Ancient_DNA/pydamage/analyze/SPAdes-S1/SPAdes-S1_pydamage_results.csv"
    check(out.exists() and out.stat().st_size > 0, "pydamage analyze output missing")
    check(pub.exists() and pub.read_text() == out.read_text(),
          "pydamage analyze publish path missing/divergent")
    p = run_shell(shell, root, {"PYDAMAGE_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pydamage analyze failure masked")
    check(not out.exists() and not pub.exists(),
          "pydamage analyze failed rerun left stale output")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("pydamage_filter_spades", repl)
    root = fresh("g2-anc-filter-", bstubs.install_ancient_stubs)
    g2.write_file(root, "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_results.csv",
                  "reference,mean,std\nc1,1.0,0.2\n")
    args_log = root / "stub_args.txt"
    p = run_shell(shell, root, {"STUB_ARGS": str(args_log)})
    check(p.returncode == 0, f"pydamage_filter_spades failed: {p.stderr}")
    out = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_filtered_results.csv"
    pub = root / "results/Ancient_DNA/pydamage/filter/SPAdes-S1/SPAdes-S1_pydamage_filtered_results.csv"
    check(out.exists() and out.stat().st_size > 0, "pydamage filter output missing")
    check(pub.exists() and pub.read_text() == out.read_text(),
          "pydamage filter publish path missing/divergent")
    slog = args_log.read_text()
    check("pydamage -t 0.5 filter SPAdes-S1_pydamage_results.csv" in slog,
          f"pydamage filter missing upstream -t threshold: {slog}")
    # Non-default pydamage_accuracy must reach argv.
    acc_shell, _ = g2.shell_variant(
        "pydamage_filter_spades",
        repl + [("pydamage_accuracy = 0.5", "pydamage_accuracy = 0.75")])
    args_log2 = root / "stub_args2.txt"
    p = run_shell(acc_shell, root, {"STUB_ARGS": str(args_log2)})
    check(p.returncode == 0, f"pydamage_filter_spades accuracy run failed: {p.stderr}")
    check("pydamage -t 0.75 filter" in args_log2.read_text(),
          f"pydamage_accuracy not wired: {args_log2.read_text()}")
    p = run_shell(shell, root, {"PYDAMAGE_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "pydamage filter failure masked")
    check(not out.exists() and not pub.exists(),
          "pydamage filter failed rerun left stale output")
    assert_clean_tmp(root)

    # Strict consensus chain: freebayes args -> bgzip/index -> bcftools view
    # filter -> bcftools consensus, with upstream publish tree.
    shell, _ = g2.shell_variant("ancient_consensus_spades", repl)
    root = fresh("g2-anc-consensus-", bstubs.install_ancient_stubs,
                 gstubs.install_lr_binning_stubs)
    g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                  ">c1\nACGTACGT\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam",
                  "@HD\tVN:1.6\n")
    g2.write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam.bai", "BAI")
    args_log = root / "stub_args.txt"
    p = run_shell(shell, root, {"STUB_ARGS": str(args_log)})
    check(p.returncode == 0, f"ancient_consensus_spades failed: {p.stderr}")
    corr = root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa"
    raw_vcf = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1.vcf.gz"
    raw_tbi = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1.vcf.gz.tbi"
    filt_vcf = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1.filtered.vcf.gz"
    filt_tbi = root / "intermediates/ancient_dna/SPAdes/SPAdes-S1.filtered.vcf.gz.tbi"
    pub_fb = root / "results/Ancient_DNA/variant_calling/freebayes/SPAdes-S1.vcf.gz"
    pub_filt = root / "results/Ancient_DNA/variant_calling/filtered/SPAdes-S1.filtered.vcf.gz"
    pub_cons = root / "results/Ancient_DNA/variant_calling/consensus/SPAdes-S1.fa"
    for f in (corr, raw_vcf, raw_tbi, filt_vcf, filt_tbi, pub_fb, pub_filt, pub_cons):
        check(f.exists() and f.stat().st_size > 0,
              f"ancient consensus output missing: {f.relative_to(root)}")
    check(corr.read_text() == pub_cons.read_text(), "published consensus diverges from corrected")
    check(raw_vcf.read_bytes() == pub_fb.read_bytes(), "published freebayes VCF diverges")
    check(filt_vcf.read_bytes() == pub_filt.read_bytes(), "published filtered VCF diverges")
    slog = args_log.read_text()
    for needle in (
        "freebayes -f ref.fa -p 1 -q 20 -F 0.33 SPAdes-S1-S1.bam",
        "bgzip -c raw.vcf",
        # The composite rule uses the maximum component threads (upstream
        # BCFTOOLS_VIEW/CONSENSUS = 6), so index and view both see --threads 6.
        "bcftools index -t --threads 6 raw.vcf.gz",
        "bcftools view --output filtered.vcf.gz -Oz -W=tbi -v snps,mnps "
        "-i QUAL>=30 || (QUAL>=20 && FORMAT/AO>=3) --threads 6 raw.vcf.gz",
        "bcftools consensus filtered.vcf.gz",
    ):
        check(needle in slog, f"ancient consensus argv missing {needle!r}: {slog}")
    # Non-default freebayes/bcftools params must reach argv.
    knob_shell, _ = g2.shell_variant(
        "ancient_consensus_spades",
        repl + [("freebayes_ploidy = 1", "freebayes_ploidy = 2"),
                ("freebayes_min_basequality = 20", "freebayes_min_basequality = 25"),
                ("freebayes_minallelefreq = 0.33", "freebayes_minallelefreq = 0.4"),
                ("bcftools_view_high_variant_quality = 30", "bcftools_view_high_variant_quality = 31"),
                ("bcftools_view_medium_variant_quality = 20", "bcftools_view_medium_variant_quality = 21"),
                ("bcftools_view_minimal_allelesupport = 3", "bcftools_view_minimal_allelesupport = 4")])
    args_log2 = root / "stub_args2.txt"
    p = run_shell(knob_shell, root, {"STUB_ARGS": str(args_log2)})
    check(p.returncode == 0, f"ancient_consensus_spades knob run failed: {p.stderr}")
    slog2 = args_log2.read_text()
    check("freebayes -f ref.fa -p 2 -q 25 -F 0.4 " in slog2,
          f"freebayes params not wired: {slog2}")
    check("QUAL>=31 || (QUAL>=21 && FORMAT/AO>=4)" in slog2,
          f"bcftools view params not wired: {slog2}")
    for env in ({"FREEBAYES_STUB_MODE": "fail_no_output"},
                {"BCFTOOLS_STUB_MODE": "fail_no_output"},
                {"BCFTOOLS_STUB_MODE": "fail_after_output"},
                {"BGZIP_STUB_MODE": "fail_after_output"}):
        p = run_shell(shell, root, env)
        check(p.returncode != 0, f"ancient consensus failure not masked {env}")
        for f in (corr, raw_vcf, raw_tbi, filt_vcf, filt_tbi, pub_fb, pub_filt, pub_cons):
            check(not f.exists(),
                  f"ancient consensus failure left stale output {f.relative_to(root)} {env}")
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
    map_path = root / "results/GenomeBinning/contig_to_bin/contig_to_bin_map.tsv"
    check(map_path.exists() and map_path.stat().st_size > 0,
          "contig_to_bin_map.tsv not published")
    map_text = map_path.read_text()
    map_lines = map_text.splitlines()
    check(map_lines[0] == "assembly_id\tcontig_id\tbinner\tbin_id",
          f"unexpected contig_to_bin_map header: {map_lines[:1]}")
    check(map_lines[1:] == sorted(map_lines[1:]), "contig_to_bin_map rows not sorted")
    check("SPAdes-S1\tc1\tMetaBAT2\tSPAdes-MetaBAT2-S1.1.fa" in map_lines,
          f"map missing S1 bin row: {map_lines}")
    check("SPAdes-S1\tc3\tMetaBAT2\tSPAdes-MetaBAT2-S1.unbinned.1.fa" in map_lines,
          f"map missing numeric unbinned row: {map_lines}")
    for bad in ("DASTool", "Refined", "MetaBinner", "SemiBin2"):
        check(bad not in map_text, f"map included non-depth bin source {bad}: {map_text}")
    pbin_dir = root / "results/GenomeBinning/QC/summarise_pydamagebins"
    pbin = sorted(pbin_dir.glob("*_pydamage_bin_results.tsv"))
    pbin_names = [x.name for x in pbin]
    check("SPAdes-MetaBAT2-S1.1_pydamage_bin_results.tsv" in pbin_names
          and "SPAdes-MetaBAT2-S2.1_pydamage_bin_results.tsv" in pbin_names
          and "SPAdes-MetaBAT2-S1.unbinned.1_pydamage_bin_results.tsv" in pbin_names,
          f"per-bin pydamage tables not published: {pbin_names}")
    for f in pbin:
        check(f.stat().st_size > 0, f"empty published per-bin table {f.name}")
    s1_bin = (pbin_dir / "SPAdes-MetaBAT2-S1.1_pydamage_bin_results.tsv").read_text()
    check("c1" in s1_bin and "c2" in s1_bin,
          f"per-bin table missing contigs: {s1_bin}")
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


def test_ancient_damage_correction_wiring():
    # Static contract: upstream freebayes/bcftools/pydamage knobs exposed,
    # filtered CSV is not a false consensus dependency, and the corrected
    # contig selector replaces assembly inputs for binning/domain/refinement.
    main = (REPO / "main.oxoflow").read_text()
    for key in ("pydamage_accuracy", "skip_ancient_damagecorrection",
                "freebayes_ploidy", "freebayes_min_basequality",
                "freebayes_minallelefreq",
                "bcftools_view_high_variant_quality",
                "bcftools_view_medium_variant_quality",
                "bcftools_view_minimal_allelesupport"):
        check(f"\n{key} = " in main, f"main.oxoflow missing ancient-DNA config {key}")
    env = (REPO / "envs/freebayes.yaml").read_text()
    check("bioconda::samtools=1.22.1" in env,
          "envs/freebayes.yaml must pin samtools=1.22.1 explicitly")
    ad = tomllib.loads((REPO / "modules/11_ancient_dna.oxoflow").read_text())
    rules = {r["name"]: r for r in ad["rules"]}
    for name in ("ancient_consensus_spades", "ancient_consensus_megahit"):
        r = rules[name]
        check(any("pydamage_filtered_results.csv" in x for x in r["input"]) is False,
              f"{name} still declares the unread filtered CSV input")
        check("skip_ancient_damagecorrection" in r["when"],
              f"{name} not gated on skip_ancient_damagecorrection")
        for needle in ("-p {config.freebayes_ploidy}",
                       "-q {config.freebayes_min_basequality}",
                       "-F {config.freebayes_minallelefreq}",
                       "-Oz -W=tbi -v snps,mnps",
                       "QUAL>={config.bcftools_view_high_variant_quality}",
                       "FORMAT/AO>={config.bcftools_view_minimal_allelesupport}",
                       "bcftools index -t",
                       "bcftools consensus"):
            check(needle in r["shell"], f"{name} shell missing {needle!r}")
        check("Ancient_DNA/variant_calling/freebayes/" in r["shell"]
              and "Ancient_DNA/variant_calling/filtered/" in r["shell"]
              and "Ancient_DNA/variant_calling/consensus/" in r["shell"],
              f"{name} missing upstream publish paths")
    for name in ("pydamage_filter_spades", "pydamage_filter_megahit"):
        r = rules[name]
        check("pydamage -t {config.pydamage_accuracy} filter" in r["shell"],
              f"{name} missing -t pydamage_accuracy")
        check("Ancient_DNA/pydamage/filter/" in r["shell"],
              f"{name} missing filter publish path")
    for name in ("pydamage_analyze_spades", "pydamage_analyze_megahit"):
        check("Ancient_DNA/pydamage/analyze/" in rules[name]["shell"],
              f"{name} missing analyze publish path")
    for name in ("pydamage_bins_summary",):
        r = rules[name]
        check("GenomeBinning/contig_to_bin/contig_to_bin_map.tsv" in r["shell"],
              "summary rule missing contig_to_bin_map publish")
        check("GenomeBinning/QC/summarise_pydamagebins" in r["shell"],
              "summary rule missing per-bin publish dir")
    # Selected assembly replaces the original in binning/refinement/domain.
    for rel in ("modules/04_binning.oxoflow", "modules/07_refinement.oxoflow"):
        text = (REPO / rel).read_text()
        check("intermediates/assembly/selected/SPAdes-{sample}.fa" in text
              and "intermediates/assembly/selected/MEGAHIT-{sample}.fa" in text,
              f"{rel} does not consume selected assembly")
        check("intermediates/assembly/SPAdes/SPAdes-{sample}.scaffolds.fa" not in text,
              f"{rel} still consumes original SPAdes assembly")
        check("intermediates/assembly/MEGAHIT/MEGAHIT-{sample}.contigs.fa" not in text,
              f"{rel} still consumes original MEGAHIT assembly")
    dom = (REPO / "modules/08_domain.oxoflow").read_text()
    check("intermediates/assembly/selected/SPAdes-{sample}.fa" in dom
          and "intermediates/assembly/selected/MEGAHIT-{sample}.fa" in dom,
          "domain module does not consume selected assembly")

    # Executed selector rule: default -> original, ancient -> corrected,
    # ancient+skip -> original, missing corrected fails closed and clears stale.
    def selector_root(prefix):
        root = fresh(prefix)
        g2.write_file(root, "scripts/select_assembly.sh",
                      (REPO / "scripts/select_assembly.sh").read_text())
        g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                      ">orig\nAAAA\n")
        g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa",
                      ">corr\nCCCC\n")
        return root

    default_shell, _ = g2.shell_variant("assembly_select_spades", [])
    root = selector_root("g2-anc-select-default-")
    p = run_shell(default_shell, root)
    check(p.returncode == 0, f"assembly_select_spades default failed: {p.stderr}")
    out = root / "intermediates/assembly/selected/SPAdes-S1.fa"
    check(out.exists() and out.read_text() == ">orig\nAAAA\n",
          f"default selector did not select original: {out}")
    # Stale selection is replaced on rerun.
    out.write_text(">stale\nGGGG\n")
    p = run_shell(default_shell, root)
    check(p.returncode == 0 and out.read_text() == ">orig\nAAAA\n",
          "selector rerun left stale selected assembly")
    assert_clean_tmp(root)

    ancient_repl = [("ancient_dna = false", "ancient_dna = true")]
    ancient_shell, _ = g2.shell_variant("assembly_select_spades", ancient_repl)
    root = selector_root("g2-anc-select-ancient-")
    out = root / "intermediates/assembly/selected/SPAdes-S1.fa"
    p = run_shell(ancient_shell, root)
    check(p.returncode == 0, f"assembly_select_spades ancient failed: {p.stderr}")
    check(out.exists() and out.read_text() == ">corr\nCCCC\n",
          "ancient selector did not select damage-corrected contigs")
    # Missing corrected contigs with ancient_dna on: fail closed, no stale output.
    (root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa").unlink()
    p = run_shell(ancient_shell, root)
    check(p.returncode != 0, "ancient selector accepted missing corrected contigs")
    check(not out.exists(), "ancient selector left stale selected assembly on failure")
    assert_clean_tmp(root)

    skip_shell, _ = g2.shell_variant(
        "assembly_select_spades",
        ancient_repl + [("skip_ancient_damagecorrection = false",
                         "skip_ancient_damagecorrection = true")])
    root = selector_root("g2-anc-select-skip-")
    out = root / "intermediates/assembly/selected/SPAdes-S1.fa"
    p = run_shell(skip_shell, root)
    check(p.returncode == 0, f"assembly_select_spades skip failed: {p.stderr}")
    check(out.exists() and out.read_text() == ">orig\nAAAA\n",
          "skip_ancient_damagecorrection selector did not use original assembly")
    assert_clean_tmp(root)

    # Script rejects invalid flags and non-FASTA input.
    root = selector_root("g2-anc-select-invalid-")
    script = root / "scripts/select_assembly.sh"
    p = subprocess.run(["bash", str(script), "yes", "false",
                        str(root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa"),
                        str(root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa"),
                        str(root / "bad.fa")],
                       cwd=str(root), text=True, capture_output=True)
    check(p.returncode != 0 and not (root / "bad.fa").exists(),
          "select_assembly accepted invalid ancient flag")
    g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa",
                  "not a fasta\n")
    p = subprocess.run(["bash", str(script), "true", "false",
                        str(root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa"),
                        str(root / "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.corrected.fa"),
                        str(root / "bad.fa")],
                       cwd=str(root), text=True, capture_output=True)
    check(p.returncode != 0 and not (root / "bad.fa").exists(),
          "select_assembly accepted non-FASTA corrected input")
    assert_clean_tmp(root)

    # Plan wiring: selectors stay planned in all modes (optional="any" anchor),
    # consensus is pruned by skip_ancient_damagecorrection, and binning runs.
    vroot = g2.make_variant(g2.temp_dir("g2-anc-wire-default-"), [])
    plan = g2.dryrun_plan(vroot, samples="S1")
    status = {p["name"]: p["status"] for p in plan["plan"]}
    for n in ("assembly_select_spades_cohort_S1",
              "assembly_select_megahit_cohort_S1",
              "metabat2_spades_cohort_S1"):
        check(status.get(n) == "run", f"default plan missing {n}: {status.get(n)}")
    check(status.get("ancient_consensus_spades_cohort_S1") != "run",
          "default plan scheduled ancient consensus")

    vroot = g2.make_variant(g2.temp_dir("g2-anc-wire-ancient-"), ancient_repl)
    plan = g2.dryrun_plan(vroot, samples="S1")
    status = {p["name"]: p["status"] for p in plan["plan"]}
    for n in ("ancient_consensus_spades_cohort_S1",
              "ancient_consensus_megahit_cohort_S1",
              "pydamage_filter_spades_cohort_S1",
              "assembly_select_spades_cohort_S1",
              "assembly_select_megahit_cohort_S1",
              "metabat2_spades_cohort_S1"):
        check(status.get(n) == "run", f"ancient plan missing {n}: {status.get(n)}")

    vroot = g2.make_variant(g2.temp_dir("g2-anc-wire-skip-"), ancient_repl + [
        ("skip_ancient_damagecorrection = false",
         "skip_ancient_damagecorrection = true")])
    plan = g2.dryrun_plan(vroot, samples="S1")
    status = {p["name"]: p["status"] for p in plan["plan"]}
    for n in ("pydamage_filter_spades_cohort_S1",
              "assembly_select_spades_cohort_S1",
              "metabat2_spades_cohort_S1"):
        check(status.get(n) == "run", f"ancient skip plan missing {n}: {status.get(n)}")
    for n in ("ancient_consensus_spades_cohort_S1",
              "ancient_consensus_megahit_cohort_S1"):
        check(status.get(n) != "run", f"skip plan scheduled {n}")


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
        test_ancient_damage_correction_wiring,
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

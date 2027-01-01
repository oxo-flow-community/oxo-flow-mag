#!/usr/bin/env python3
"""Executed branch tests for the G2 long-read fixes.

Covers every long-read assembly/alignment/depth/binning shell (Flye and
MetaMDBG; MetaBAT2, MaxBin2, CONCOCT), including failure injection, zero-bin
outcomes, and contig-accounting failure. Also covers every long-read QC branch:
raw/filtered NanoPlot, porechop/porechop_abi, nanolyse, filtlong, nanoq,
chopper, and host-index preparation.
"""
import sys
sys.dont_write_bytecode = True

import os
import shutil
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g2_audit_tests as g2
import g2_stubs as gstubs
from audit_testlib import (
    REPO, TestFailure, assert_clean_tmp, check, make_workdir, read_gz,
    run_shell, shell_for,
)

FLYE_ASM = "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly.fasta.gz"
META_ASM = "intermediates/assembly_lr/METAMDBG/METAMDBG-longreads.contigs.fasta.gz"
FLYE_BAM = "intermediates/binning_lr/alignments/FLYE/FLYE-longreads.bam"
META_BAM = "intermediates/binning_lr/alignments/METAMDBG/METAMDBG-longreads.bam"
FLYE_DEPTH = "intermediates/binning_lr/depths/FLYE-depth.txt"
META_DEPTH = "intermediates/binning_lr/depths/METAMDBG-depth.txt"


def fresh(prefix):
    root = make_workdir(g2.temp_dir(prefix))
    gstubs.install_lr_binning_stubs(root / "stubs")
    return root


def seed_assembly(root, assembler):
    if assembler == "FLYE":
        g2.write_gz(root, FLYE_ASM, ">c1\nACGTACGTACGT\n>c2\nTTTTTTTT\n")
    else:
        g2.write_gz(root, META_ASM, ">c1\nACGTACGT\n>c2\nTTTT\n")


def seed_depth(root, assembler):
    path = FLYE_DEPTH if assembler == "FLYE" else META_DEPTH
    bam = "FLYE-longreads.bam" if assembler == "FLYE" else "METAMDBG-longreads.bam"
    g2.write_file(
        root, path,
        f"contigName\tcontigLen\ttotalAvgDepth\t{bam}\t{bam}-var\n"
        "c1\t12\t5\t5.0\t0.1\n"
        "c2\t8\t3\t3.0\t0.1\n")


def seed_bam(root, assembler):
    path = FLYE_BAM if assembler == "FLYE" else META_BAM
    g2.write_file(root, path, "@HD\tVN:1.6\tSO:unsorted\nr1\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")


def test_longread_assemblies_and_alignment():
    lr = [('long_reads = ""', f'long_reads = "{REPO / "test/fixtures/longreads_IL1.fastq.gz"}"')]

    # MetaMDBG: success publishes both outputs; post-output failure publishes none.
    shell, _ = g2.shell_variant("metamdbg_lr", lr)
    for mode, ok in (("success", True), ("fail_after_output", False)):
        root = fresh(f"g2-metamdbg-{mode}-")
        p = run_shell(shell, root, {"METAMDBG_STUB_MODE": mode})
        out = root / META_ASM
        log = root / "results/Assembly/METAMDBG/METAMDBG-longreads.metaMDBG.log"
        if ok:
            check(p.returncode == 0, f"metamdbg failed: {p.stderr}")
            check(out.exists() and read_gz(out), "metamdbg assembly gzip missing/empty")
            check(log.exists() and log.stat().st_size > 0, "metamdbg log missing")
        else:
            check(p.returncode != 0, "metamdbg failure masked")
            check(not out.exists() and not log.exists(), "metamdbg failure published output")
        assert_clean_tmp(root)

    # minimap2 alignment for both long-read assemblies.
    align = [("FLYE", "minimap2_align_lr_flye", FLYE_ASM, FLYE_BAM),
             ("METAMDBG", "minimap2_align_lr_metamdbg", META_ASM, META_BAM)]
    for assembler, rule, asm_rel, bam_rel in align:
        shell, _ = g2.shell_variant(rule, lr)
        for mode, ok in (("success", True), ("fail_after_output", False)):
            root = fresh(f"g2-mm2-{assembler}-{mode}-")
            seed_assembly(root, assembler)
            p = run_shell(shell, root, {"MINIMAP2_STUB_MODE": mode})
            bam = root / bam_rel
            if ok:
                check(p.returncode == 0, f"{rule} failed: {p.stderr}")
                check(bam.exists() and bam.stat().st_size > 0, f"{rule} BAM missing")
                check(Path(str(bam) + ".bai").exists(), f"{rule} BAI missing")
            else:
                check(p.returncode != 0, f"{rule} failure masked")
                check(not bam.exists() and not Path(str(bam) + ".bai").exists(),
                      f"{rule} failure published BAM/index")
            assert_clean_tmp(root)

    # Depth tables for both assemblies; JGI failure must fail closed.
    depths = [("FLYE", "depths_lr_flye", FLYE_BAM, FLYE_DEPTH),
              ("METAMDBG", "depths_lr_metamdbg", META_BAM, META_DEPTH)]
    for assembler, rule, bam_rel, depth_rel in depths:
        shell, _ = g2.shell_variant(rule, lr)
        root = fresh(f"g2-depths-{assembler}-")
        seed_bam(root, assembler)
        p = run_shell(shell, root)
        check(p.returncode == 0, f"{rule} failed: {p.stderr}")
        check((root / depth_rel).stat().st_size > 0, f"{rule} depth table missing")
        p = run_shell(shell, root, {"JGI_STUB_MODE": "fail"})
        check(p.returncode != 0, f"{rule} JGI failure masked")
        check(not (root / depth_rel).exists(), f"{rule} failure left stale depth table")
        assert_clean_tmp(root)


def test_longread_binning_branches():
    lr = [('long_reads = ""', f'long_reads = "{REPO / "test/fixtures/longreads_IL1.fastq.gz"}"')]

    # MetaBAT2 on the MetaMDBG assembly (same driver; covers the second assembler).
    shell, _ = g2.shell_variant("metabat2_lr_metamdbg", lr)
    root = fresh("g2-metabat-meta-")
    seed_assembly(root, "METAMDBG")
    seed_depth(root, "METAMDBG")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"metabat2_lr_metamdbg failed: {p.stderr}")
    outdir = root / "results/GenomeBinning/METAMDBG/METABAT2"
    bins = list((outdir / "bins").glob("*.fa.gz"))
    check(len(bins) == 1 and read_gz(bins[0]), "MetaMDBG MetaBAT2 bin missing/empty")
    check((outdir / "unbinned/METAMDBG-MetaBAT2-longreads.unbinned.fa.gz").exists(),
          "MetaMDBG MetaBAT2 unbinned archive missing")
    # Missing input on a rerun must clear prior outputs too (fail closed, no stale).
    (root / META_ASM).unlink()
    p = run_shell(shell, root)
    check(p.returncode != 0, "MetaMDBG MetaBAT2 missing-assembly failure masked")
    check(not (outdir / "bins").exists() and not (outdir / "unbinned").exists(),
          "MetaMDBG MetaBAT2 missing-input rerun left stale bins/unbinned outputs")
    seed_assembly(root, "METAMDBG")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"MetaMDBG MetaBAT2 reseed run failed: {p.stderr}")
    p = run_shell(shell, root, {"METABAT2_LR_MODE": "fail_after_output"})
    check(p.returncode != 0, "MetaMDBG MetaBAT2 failure masked")
    check(not (outdir / "bins").exists() and not (outdir / "unbinned").exists(),
          "MetaMDBG MetaBAT2 failed rerun left stale bins/unbinned outputs")
    assert_clean_tmp(root)

    # MaxBin2: success, documented unbinnable, zero bins, dropped-contig accounting,
    # and tool failure.
    shell, _ = g2.shell_variant("maxbin2_lr_flye", lr)
    for mode, expect in (("success", "bins"), ("unbinnable", "zero"),
                         ("zero_bins", "zero"), ("drop_contig", "fail"),
                         ("fail_no_output", "fail")):
        root = fresh(f"g2-maxbin-{mode}-")
        seed_assembly(root, "FLYE")
        seed_depth(root, "FLYE")
        cap = root / "captured_abund.tsv"
        env = {"MAXBIN2_LR_MODE": mode}
        if mode == "success":
            env["MAXBIN2_ABUND_CAPTURE"] = str(cap)
        p = run_shell(shell, root, env)
        outdir = root / "results/GenomeBinning/FLYE/MAXBIN2"
        if expect == "fail":
            check(p.returncode != 0, f"MaxBin2 {mode} failure masked")
            check(not outdir.exists(), f"MaxBin2 {mode} published output")
            if mode == "drop_contig":
                check("account for every input contig" in p.stderr,
                      f"MaxBin2 drop_contig not caught by accounting: {p.stderr}")
        elif expect == "bins":
            check(p.returncode == 0, f"MaxBin2 success failed: {p.stderr}")
            bins = list((outdir / "bins").glob("FLYE-MaxBin2-longreads.*.fa.gz"))
            check(len(bins) == 1 and read_gz(bins[0]), "MaxBin2 bin missing/empty")
            check(not list((outdir / "bins").glob("*zero_bins*")), "MaxBin2 marker with bins")
            check(cap.exists() and cap.read_text() == "c1\t5.0\nc2\t3.0\n",
                  f"MaxBin2 abundance file not headerless two-column: {cap.read_text() if cap.exists() else 'missing'}")
            p = run_shell(shell, root, {"MAXBIN2_LR_MODE": "fail_after_output"})
            check(p.returncode != 0, "MaxBin2 rerun failure masked")
            check(not (outdir / "bins").exists() and not (outdir / "unbinned").exists(),
                  "MaxBin2 failed rerun left stale bins/unbinned")
        else:
            check(p.returncode == 0, f"MaxBin2 {mode} failed: {p.stderr}")
            check(not list((outdir / "bins").glob("*")), f"MaxBin2 {mode} published bins")
            markers = list((outdir / "unbinned").glob("*zero_bins.txt"))
            check(markers, f"MaxBin2 {mode} marker missing")
            check((outdir / "unbinned/FLYE-MaxBin2-longreads.unbinned.fa.gz").exists(),
                  f"MaxBin2 {mode} unbinned archive missing")
        assert_clean_tmp(root)

    # CONCOCT: success, zero-row explicit marker, post-output failure, tool failure.
    shell, _ = g2.shell_variant("concoct_lr_flye", lr)
    for mode, expect in (("success", "bins"), ("zero_rows", "zero"),
                         ("fail_after_output", "fail"),
                         ("fail_no_output", "fail")):
        root = fresh(f"g2-concoct-{mode}-")
        seed_assembly(root, "FLYE")
        seed_bam(root, "FLYE")
        p = run_shell(shell, root, {"CONCOCT_LR_MODE": mode})
        outdir = root / "results/GenomeBinning/FLYE/CONCOCT"
        if expect == "fail":
            check(p.returncode != 0, f"CONCOCT {mode} failure masked")
            check(not outdir.exists(), f"CONCOCT {mode} published output")
        elif expect == "bins":
            check(p.returncode == 0, f"CONCOCT success failed: {p.stderr}")
            bins = list((outdir / "bins").glob("FLYE-CONCOCT-longreads.*.fa.gz"))
            check(len(bins) == 1 and read_gz(bins[0]), "CONCOCT bin missing/empty")
            args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                    if ln.startswith("cut_up_fasta.py")]
            check(len(args) == 1, "CONCOCT cut_up_fasta stub not called")
            tokens = args[0].split()
            check("--merge_last" in tokens, f"CONCOCT default missing --merge_last: {tokens}")
            check(tokens[tokens.index("-c") + 1] == "10000" and
                  tokens[tokens.index("-o") + 1] == "0",
                  f"CONCOCT default chunk/overlap wrong: {tokens}")
            p = run_shell(shell, root, {"CONCOCT_LR_MODE": "fail_after_output"})
            check(p.returncode != 0, "CONCOCT rerun failure masked")
            check(not (outdir / "bins").exists() and not (outdir / "unbinned").exists(),
                  "CONCOCT failed rerun left stale bins/unbinned")
        else:
            check(p.returncode == 0, f"CONCOCT {mode} failed: {p.stderr}")
            check(not list((outdir / "bins").glob("*")), "CONCOCT zero rows published bins")
            check(list((outdir / "unbinned").glob("*zero_bins.txt")),
                  "CONCOCT zero-row marker missing")
        assert_clean_tmp(root)


def test_concoct_longread_config_knobs():
    lr = [('long_reads = ""', f'long_reads = "{REPO / "test/fixtures/longreads_IL1.fastq.gz"}"'),
          ('bin_concoct_donotconcatlast = false', 'bin_concoct_donotconcatlast = true'),
          ('bin_concoct_chunksize = 10000', 'bin_concoct_chunksize = 5000'),
          ('bin_concoct_overlap = 0', 'bin_concoct_overlap = 100')]
    shell, _ = g2.shell_variant("concoct_lr_flye", lr)
    root = fresh("g2-concoct-knobs-")
    seed_assembly(root, "FLYE")
    seed_bam(root, "FLYE")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"CONCOCT knob variant failed: {p.stderr}")
    args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
            if ln.startswith("cut_up_fasta.py")]
    tokens = args[0].split()
    check("-c" in tokens and tokens[tokens.index("-c") + 1] == "5000",
          f"CONCOCT chunksize knob not propagated: {tokens}")
    check("-o" in tokens and tokens[tokens.index("-o") + 1] == "100",
          f"CONCOCT overlap knob not propagated: {tokens}")
    check("--merge_last" not in tokens,
          f"CONCOCT donotconcatlast knob not propagated: {tokens}")
    assert_clean_tmp(root)


def test_longread_qc_branches():
    lr = [('long_reads = ""', f'long_reads = "{REPO / "test/fixtures/longreads_IL1.fastq.gz"}"'),
          ("long_reads_qc = false", "long_reads_qc = true")]
    # Filtered NanoPlot report uses the 1.46.1 filename too.
    shell, _ = g2.shell_variant("nanoplot_filtered_lr", lr)
    root = fresh("g2-nanoplot-filtered-")
    gstubs.install_lr_qc_stubs(root / "stubs")
    g2.write_gz(root, "intermediates/longread_qc/filtered.fastq.gz", "@r\nACGT\n+\nIIII\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"nanoplot_filtered_lr failed: {p.stderr}")
    check((root / "intermediates/longread_qc/NanoPlot/filtered_NanoPlot-report.html").exists(),
          "filtered NanoPlot report missing")
    p = run_shell(shell, root, {"NANOPLOT_STUB_MODE": "old_name"})
    check(p.returncode != 0, "filtered NanoPlot old filename accepted")
    assert_clean_tmp(root)

    # Adapter trimming: both porechop_abi (default) and porechop branches.
    for tool, rule, repl in (
        ("porechop_abi", "porechop_abi_lr", lr),
        ("porechop", "porechop_lr", lr + [
            ('longread_adaptertrimming_tool = "porechop_abi"',
             'longread_adaptertrimming_tool = "porechop"')]),
    ):
        shell, _ = g2.shell_variant(rule, repl)
        for mode, ok in (("success", True), ("fail_after_output", False)):
            root = fresh(f"g2-{tool}-{mode}-")
            gstubs.install_lr_qc_stubs(root / "stubs")
            p = run_shell(shell, root, {"PORECHOP_STUB_MODE": mode})
            out = root / "intermediates/longread_qc/trimmed.fastq.gz"
            if ok:
                check(p.returncode == 0, f"{rule} failed: {p.stderr}")
                check(out.exists() and read_gz(out), f"{rule} trimmed output missing")
            else:
                check(p.returncode != 0, f"{rule} failure masked")
                check(not out.exists(), f"{rule} failure left output")
            assert_clean_tmp(root)

    # NanoLyse + Filtlong path (filtering_tool=filtlong enables nanolyse).
    fl_repl = lr + [
        ('longread_filtering_tool = "chopper"', 'longread_filtering_tool = "filtlong"'),
        ('longreads_min_quality = ""', 'longreads_min_quality = "10"'),
    ]
    shell, _ = g2.shell_variant("nanolyse_lr", fl_repl)
    root = fresh("g2-nanolyse-")
    gstubs.install_lr_qc_stubs(root / "stubs")
    os.symlink(REPO / "assets", root / "assets")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"nanolyse_lr failed: {p.stderr}")
    check((root / "intermediates/longread_qc/nanolyse.fastq.gz").exists(),
          "nanolyse output missing")
    check((root / "intermediates/longread_qc/nanolyse.log").stat().st_size > 0,
          "nanolyse log missing")
    p = run_shell(shell, root, {"NANOLYSE_STUB_MODE": "fail"})
    check(p.returncode != 0, "nanolyse pipeline failure masked")
    check(not (root / "intermediates/longread_qc/nanolyse.fastq.gz").exists(),
          "nanolyse failure left output")
    mut = shell.replace("set -euo pipefail", "set -eu\nset +o pipefail", 1)
    p = run_shell(mut, root, {"NANOLYSE_STUB_MODE": "fail"})
    check(p.returncode == 0, "nanolyse pipefail mutation not caught")
    assert_clean_tmp(root)

    shell, _ = g2.shell_variant("filtlong_lr", fl_repl)
    root = fresh("g2-filtlong-")
    gstubs.install_lr_qc_stubs(root / "stubs")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"filtlong_lr failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check("--min_mean_q 10" in args, f"filtlong missing quality arg: {args}")
    check((root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "filtlong filtered output missing")
    p = run_shell(shell, root, {"FILTLONG_STUB_MODE": "fail"})
    check(p.returncode != 0, "filtlong pipeline failure masked")
    check(not (root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "filtlong failure left output")
    assert_clean_tmp(root)

    # Nanoq path.
    nq_repl = lr + [
        ('longread_filtering_tool = "chopper"', 'longread_filtering_tool = "nanoq"'),
        ('longreads_min_quality = ""', 'longreads_min_quality = "12"'),
    ]
    shell, _ = g2.shell_variant("nanoq_lr", nq_repl)
    root = fresh("g2-nanoq-")
    gstubs.install_lr_qc_stubs(root / "stubs")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"nanoq_lr failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check("--min-qual 12" in args, f"nanoq missing quality arg: {args}")
    check((root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "nanoq filtered output missing")
    check((root / "intermediates/longread_qc/nanoq_filtered.stats").stat().st_size > 0,
          "nanoq stats missing")
    p = run_shell(shell, root, {"NANOQ_STUB_MODE": "fail"})
    check(p.returncode != 0, "nanoq failure masked")
    check(not (root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "nanoq failure left output")
    assert_clean_tmp(root)

    # Host index preparation.
    host_repl = lr + [('host_fasta = ""',
                       f'host_fasta = "{REPO / "test/fixtures/marker_genes.fasta"}"')]
    shell, _ = g2.shell_variant("host_removal_lr_index", host_repl)
    root = fresh("g2-host-index-")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"host_removal_lr_index failed: {p.stderr}")
    check((root / "intermediates/longread_qc/host_index/mm").stat().st_size > 0,
          "host index missing")
    assert_clean_tmp(root)


def test_minimap2_platform_presets():
    """P1-1: every minimap2 alignment passes -x with the upstream 5.5.0
    preset mapping (conf/modules.config MINIMAP2_HOST_ALIGN / ASSEMBLY_ALIGN):
    --nano-raw -> map-ont, --nano-hq -> lr:hq, --pacbio-raw -> map-pb,
    --pacbio-hifi -> map-hifi. Unknown values fail closed."""
    mapping = [
        ("--nano-raw", "map-ont"),
        ("--nano-hq", "lr:hq"),
        ("--pacbio-raw", "map-pb"),
        ("--pacbio-hifi", "map-hifi"),
    ]
    fixture_lr = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")
    host_fasta = str(REPO / "test/fixtures/marker_genes.fasta")
    base_lr = [('long_reads = ""', f'long_reads = "{fixture_lr}"')]

    def align_presets(root):
        lines = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                 if ln.startswith("minimap2 ") and " -a " in ln]
        check(lines, f"minimap2 alignment not invoked: {(root / 'stub_args.txt').read_text()}")
        toks = lines[-1].split()
        return toks[toks.index("-x") + 1] if "-x" in toks else None, toks

    # host_removal_lr (13_longread_qc)
    for platform, preset in mapping:
        repl = base_lr + [
            ("long_reads_qc = false", "long_reads_qc = true"),
            ('host_fasta = ""', f'host_fasta = "{host_fasta}"'),
            ('long_reads_platform = "--nano-raw"',
             f'long_reads_platform = "{platform}"'),
        ]
        shell, _ = g2.shell_variant("host_removal_lr", repl)
        root = fresh(f"g2-host-preset-{platform.strip('-')}-")
        g2.write_file(root, "intermediates/longread_qc/host_index/mm", "MMI2")
        got, _ = None, None
        p = run_shell(shell, root)
        check(p.returncode == 0, f"host_removal_lr {platform} failed: {p.stderr}")
        got, _ = align_presets(root)
        check(got == preset, f"host_removal_lr {platform}: -x {got!r}, want {preset!r}")
        assert_clean_tmp(root)

    # minimap2_align_lr_flye / minimap2_align_lr_metamdbg (12_longreads)
    for rule in ("minimap2_align_lr_flye", "minimap2_align_lr_metamdbg"):
        for platform, preset in mapping:
            repl = base_lr + [
                ('long_reads_platform = "--nano-raw"',
                 f'long_reads_platform = "{platform}"'),
            ]
            shell, _ = g2.shell_variant(rule, repl)
            root = fresh(f"g2-{rule}-{platform.strip('-')}-")
            seed_assembly(root, "FLYE" if rule.endswith("flye") else "METAMDBG")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"{rule} {platform} failed: {p.stderr}")
            got, _ = align_presets(root)
            check(got == preset, f"{rule} {platform}: -x {got!r}, want {preset!r}")
            assert_clean_tmp(root)

    # pypolca_minimap2_flye / pypolca_minimap2_metamdbg (15_pypolca)
    for rule, asm_rel in (
            ("pypolca_minimap2_flye",
             "intermediates/assembly/pypolca/pypolca-S1-flye.fasta"),
            ("pypolca_minimap2_metamdbg",
             "intermediates/assembly/pypolca/pypolca-S1-metamdbg.fasta")):
        for platform, preset in mapping:
            repl = base_lr + [
                ("run_pypolca = false", "run_pypolca = true"),
                ('long_reads_platform = "--nano-raw"',
                 f'long_reads_platform = "{platform}"'),
            ]
            shell, _ = g2.shell_variant(rule, repl)
            root = fresh(f"g2-{rule}-{platform.strip('-')}-")
            g2.write_file(root, asm_rel, ">c1\nACGTACGT\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"{rule} {platform} failed: {p.stderr}")
            got, _ = align_presets(root)
            check(got == preset, f"{rule} {platform}: -x {got!r}, want {preset!r}")
            assert_clean_tmp(root)

    # Unknown platform refuses to run rather than silently defaulting.
    repl = base_lr + [('long_reads_platform = "--nano-raw"',
                       'long_reads_platform = "--bogus"')]
    shell, _ = g2.shell_variant("minimap2_align_lr_flye", repl)
    root = fresh("g2-mm2-bogus-")
    seed_assembly(root, "FLYE")
    p = run_shell(shell, root)
    check(p.returncode != 0, "minimap2 accepted unsupported long_reads_platform")


def main():
    tests = [
        test_longread_assemblies_and_alignment,
        test_longread_binning_branches,
        test_concoct_longread_config_knobs,
        test_longread_qc_branches,
        test_minimap2_platform_presets,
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

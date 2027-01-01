#!/usr/bin/env python3
"""G2 branch regression tests for oxo-flow-mag.

Every fixed finding has an executed test on the real rendered rule shell
(or the real helper script), deterministic stub/input fixtures, and a
mutation check where the pre-fix behaviour would make the assertion fail.
All tests are offline; no conda environments or databases are required.
"""
import sys
sys.dont_write_bytecode = True

import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import boundary_stubs as bstubs
import g2_stubs as gstubs
from audit_testlib import (
    OXO, REPO, TestFailure, assert_clean_tmp, check, clone_repo,
    make_variant, make_workdir, mutate_rule_shell, read_gz,
    render_shells, run_shell, shell_for, write_genomad_flat_db,
)

TEMP_ROOTS = []


def temp_dir(prefix):
    p = tempfile.mkdtemp(prefix=prefix)
    TEMP_ROOTS.append(p)
    return Path(p)


def shell_variant(rule, replacements, sample="S1", patches=None):
    root = make_variant(str(temp_dir("g2-var-")), replacements)
    for module, rname, old, new in (patches or []):
        mutate_rule_shell(root / module, rname, old, new)
    shells = render_shells("main.oxoflow", cwd=root, rule=rule)
    return shell_for(shells, rule, sample), root


def write_file(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(data)


def write_gz(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(p, "wb") as fh:
        fh.write(data if isinstance(data, bytes) else data.encode())


def dryrun_plan(root, samples=None, args=None):
    cmd = [OXO, "dry-run", "main.oxoflow", "--json"]
    if samples:
        cmd += ["--samples", samples]
    for a in (args or []):
        cmd += ["--arg", a]
    p = subprocess.run(cmd, cwd=str(root), text=True, capture_output=True, timeout=180)
    check(p.returncode == 0, f"dry-run failed: {p.stderr[-1500:]}")
    return json.loads(p.stdout)


def read_text(root, rel):
    return (Path(root) / rel).read_text()


# ---------------------------------------------------------------------------
# 1. Shared-prefix globs (S1 vs S10)
# ---------------------------------------------------------------------------
def unsafe_glob_lines(text):
    """Flag {sample}* / {sample}"* and non-boundary char-class globs.

    {sample}[._]* / {sample}[-._]* are boundary-safe (one of '.', '_', '-'
    is required before the wildcard); a direct '*' is not.
    """
    out = []
    for ln in text.splitlines():
        for m in re.finditer(r"\{sample\}", ln):
            rest = ln[m.end():].lstrip("\"'")
            if rest.startswith("*"):
                out.append(ln.strip())
                break
            if rest.startswith("["):
                close = rest.find("]")
                if close != -1 and not re.fullmatch(r"[._-]+", rest[1:close]):
                    if rest[close + 1:].startswith("*"):
                        out.append(ln.strip())
                        break
    return out


def test_prefix_globs():
    offenders = {}
    for mod in sorted((REPO / "modules").glob("*.oxoflow")):
        bad = unsafe_glob_lines(mod.read_text())
        if bad:
            offenders[mod.name] = bad
    check(not offenders, f"unbounded sample globs remain: {offenders}")
    # Mutation self-test: the old S1/S10-unsafe pattern must be detected.
    check(unsafe_glob_lines('for f in .../SPAdes-MetaBAT2-{sample}*.fa.gz; do'),
          "glob guard failed to detect old S1/S10-unsafe pattern")
    check(unsafe_glob_lines('for f in ".../SPAdes-MetaBAT2-{sample}"*.fa.gz; do'),
          "glob guard failed to detect quoted old pattern")

    # Executed: bowtie2 index lookup must select SPAdes-S1, not SPAdes-S10.
    shell, _ = shell_variant("bowtie2_align_spades", [])
    tmp = temp_dir("g2-bowtie-index-")
    root = make_workdir(tmp)
    bstubs.install_bowtie2_samtools(root / "stubs")
    for s in ("S1", "S2"):
        write_gz(root, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_1.unmapped.fastq.gz",
                 "@r\nACGT\n+\nIIII\n")
        write_gz(root, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_2.unmapped.fastq.gz",
                 "@r\nTGCA\n+\nIIII\n")
    write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.1.bt2", "idx")
    write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.rev.1.bt2", "idx")
    write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S10.1.bt2", "idx")
    write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S10.rev.1.bt2", "idx")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"bowtie2_align_spades failed: {p.stderr}")
    lines = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
             if ln.startswith("bowtie2 ")]
    check(lines, "bowtie2 stub not invoked")
    for ln in lines:
        check("SPAdes-S10" not in ln, f"S1 alignment selected S10 index: {ln}")
        check("SPAdes-S1" in ln, f"S1 index missing from bowtie2 args: {ln}")

    # Executed: S1 bin cleanup must not delete S10's bins.
    mb_shell = shell_for(render_shells("main.oxoflow", cwd=REPO), "metabat2_spades")
    tmp = temp_dir("g2-prefix-bins-")
    root = make_workdir(tmp)
    bstubs.install_timeout_and_bgzip(root / "stubs")
    bstubs.install_metabat2(root / "stubs")
    write_file(root, "intermediates/assembly/selected/SPAdes-S1.fa",
               ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
    write_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
             "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\nc2\t2400\t5\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz", b">old\nA\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", b">s10\nA\n")
    p = run_shell(mb_shell, root)
    check(p.returncode == 0, f"metabat2_spades failed: {p.stderr}")
    check(not (root / "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.999.fa.gz").exists(),
          "S1 stale bin not cleared")
    check((root / "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz").exists(),
          "S1 rule deleted S10 bin")
    assert_clean_tmp(root)


# ---------------------------------------------------------------------------
# 2. Multi-lane downstream handling
# ---------------------------------------------------------------------------
def test_multilane():
    repl = [
        ('\nreads_sheet = ""\n', '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ('samples = ["S1", "S2"]',
         'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
        ('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n'),
        ('\nrun_gtdbtk = false\n', '\nrun_gtdbtk = true\n'),
    ]
    root = make_variant(str(temp_dir("g2-lane-")), repl)
    plan = dryrun_plan(root, samples="S1,S2,SE1,IL1,S1_lane1,S1_lane2")
    run = {p["name"] for p in plan["plan"] if p["status"] == "run"}
    preprocessing = {
        "fastp_sheet", "fastqc_raw_sheet", "phix_align", "fastqc_trimmed",
    }
    for lane in ("S1_lane1", "S1_lane2"):
        lane_rules = {n for n in run if n.endswith("_" + lane)}
        check(lane_rules, f"no preprocessing rules scheduled for {lane}")
        for n in lane_rules:
            stem = n.split("_cohort_")[0]
            check(stem in preprocessing,
                  f"lane id {lane} leaked into downstream rule {n}")
    for required in (
        "spades_cohort_S1", "megahit_cohort_S1", "metabat2_spades_cohort_S1",
        "prokka_spades_metabat2_cohort_S1", "gtdbtk_spades_metabat2_cohort_S1",
        "ale_spades_cohort_S1", "ale_megahit_cohort_S1",
    ):
        check(required in run, f"merged base S1 missing downstream rule {required}")
    check("spades_cohort_SE1" not in run, "single-end SE1 scheduled SPAdes")
    check("megahit_single_sheet_cohort_SE1" in run, "SE1 missing MEGAHIT")
    check("spades_interleaved_sheet_cohort_IL1" in run,
          "IL1 missing interleaved SPAdes branch")
    check("lane_sheet_contract_guard" in run, "lane sheet guard not scheduled")

    # Guard executed: valid sheet passes; malformed lane rows fail closed.
    guard, _ = shell_variant(
        "lane_sheet_contract_guard",
        [('\nreads_sheet = ""\n', '\nreads_sheet = "sheet.tsv"\n')],
    )
    tmp = temp_dir("g2-lane-guard-")
    wroot = make_workdir(tmp)
    good = ("sample\treads_1\treads_2\treads_layout\tlane_base\n"
            "S2\tr1\tr2\tpe\t\n"
            "S1_lane1\tr1\tr2\tpe\tS1\n"
            "S1_lane2\tr1\tr2\tpe\tS1\n")
    write_file(wroot, "sheet.tsv", good)
    p = run_shell(guard, wroot)
    check(p.returncode == 0, f"lane guard rejected valid sheet: {p.stderr}")
    check((wroot / "intermediates/lane_sheet_guard.ok").exists(),
          "lane guard success marker missing")
    bad_cases = {
        "missing column": good.replace("\tlane_base", "").replace("\tS1", "\t"),
        "empty lane_base": good.replace("S1_lane1\tr1\tr2\tpe\tS1",
                                        "S1_lane1\tr1\tr2\tpe\t"),
        "wrong lane_base": good.replace("S1_lane1\tr1\tr2\tpe\tS1",
                                        "S1_lane1\tr1\tr2\tpe\tS2"),
        "non-pe lane": good.replace("S1_lane1\tr1\tr2\tpe\tS1",
                                    "S1_lane1\tr1\tr2\tsingle\tS1"),
        "base row": good + "S1\tr1\tr2\tpe\t\n",
    }
    for label, text in bad_cases.items():
        shutil.rmtree(wroot / "intermediates", ignore_errors=True)
        write_file(wroot, "sheet.tsv", text)
        p = run_shell(guard, wroot)
        check(p.returncode != 0, f"lane guard accepted {label}")
        check("lane sheet guard" in p.stderr, f"lane guard error unclear for {label}: {p.stderr}")
        check(not (wroot / "intermediates/lane_sheet_guard.ok").exists(),
              f"lane guard published marker for {label}")

    # Mutation: removing the lane gate makes lane ids leak into downstream.
    mroot = clone_repo(temp_dir("g2-lane-mut-") / "repo")
    main = (mroot / "main.oxoflow").read_text()
    main = main.replace('\nreads_sheet = ""\n',
                        '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n', 1)
    main = main.replace('samples = ["S1", "S2"]',
                        'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]', 1)
    main = main.replace('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n', 1)
    main = main.replace('\nrun_gtdbtk = false\n', '\nrun_gtdbtk = true\n', 1)
    (mroot / "main.oxoflow").write_text(main)
    mod = mroot / "modules/02_assembly.oxoflow"
    text = mod.read_text()
    text = text.replace(" && {meta.lane_base} == ''", "", 2)
    mod.write_text(text)
    mplan = dryrun_plan(mroot, samples="S1,S2,SE1,IL1,S1_lane1,S1_lane2")
    mrun = {p["name"] for p in mplan["plan"] if p["status"] == "run"}
    check("spades_cohort_S1_lane1" in mrun,
          "lane-gate mutation was not caught (lane spades not scheduled)")
    check("spades_cohort_S1_lane1" not in run,
          "fixed plan still scheduled lane spades")


# ---------------------------------------------------------------------------
# 3. Long-read branch + long-read QC
# ---------------------------------------------------------------------------
def test_longread_branch_and_qc():
    longreads = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")
    lr_repl = [("long_reads = \"\"", f'long_reads = "{longreads}"')]
    plan = dryrun_plan(make_variant(str(temp_dir("g2-lr-plan-")), lr_repl),
                       args=[f"long_reads={longreads}"])
    names = {p["name"] for p in plan["plan"] if p["status"] == "run"}
    for n in ("flye_lr", "metamdbg_lr", "minimap2_align_lr_flye",
              "minimap2_align_lr_metamdbg", "depths_lr_flye",
              "depths_lr_metamdbg", "metabat2_lr_flye", "maxbin2_lr_flye",
              "concoct_lr_flye", "metabat2_lr_metamdbg",
              "maxbin2_lr_metamdbg", "concoct_lr_metamdbg"):
        check(n in names, f"long-read branch rule {n} not scheduled")

    # Mutation: literal config.long_reads inputs reproduce the old plan error.
    mroot = clone_repo(temp_dir("g2-lr-mut-") / "repo")
    mod = mroot / "modules/12_longreads.oxoflow"
    mod.write_text(mod.read_text().replace('input = ["{config.long_reads}"]',
                                           'input = ["config.long_reads"]', 1))
    p = subprocess.run([OXO, "dry-run", "main.oxoflow", "--arg", f"long_reads={longreads}"],
                       cwd=str(mroot), text=True, capture_output=True, timeout=120)
    check(p.returncode != 0 or "missing" in (p.stdout + p.stderr),
          "literal config.long_reads mutation was not rejected")

    # Executed Flye shell: success publishes, tool failure fails closed.
    flye_shell, _ = shell_variant("flye_lr", lr_repl)
    for mode, expect_ok in (("success", True), ("fail_after_output", False)):
        tmp = temp_dir(f"g2-flye-{mode}-")
        root = make_workdir(tmp)
        gstubs.install_lr_binning_stubs(root / "stubs")
        p = run_shell(flye_shell, root, {"FLYE_STUB_MODE": mode})
        out = root / "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly.fasta.gz"
        if expect_ok:
            check(p.returncode == 0, f"flye success failed: {p.stderr}")
            check(out.exists() and read_gz(out), "flye gzip assembly missing/empty")
            check((root / "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly_info.txt").exists(),
                  "flye assembly_info missing")
            for rel in (
                    "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly_graph.gfa.gz",
                    "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly_graph.gv.gz",
                    "intermediates/assembly_lr/FLYE/FLYE-longreads.params.json",
                    "results/Assembly/FLYE/FLYE-longreads.assembly.fasta.gz",
                    "results/Assembly/FLYE/FLYE-longreads.assembly_graph.gfa.gz",
                    "results/Assembly/FLYE/FLYE-longreads.assembly_info.txt",
                    "results/Assembly/FLYE/FLYE-longreads.flye.log"):
                f = root / rel
                check(f.exists() and f.stat().st_size > 0, f"flye upstream output missing: {rel}")
            args = (root / "stub_args.txt").read_text()
            flye_lines = [ln for ln in args.splitlines() if ln.startswith("flye ")]
            check(flye_lines and "--meta" in flye_lines[-1].split(),
                  f"flye metagenome flag --meta missing: {flye_lines}")
        else:
            check(p.returncode != 0, "flye failure masked")
            check(not out.exists(), "flye failure published output")
            check(not (root / "results/Assembly/FLYE/FLYE-longreads.assembly.fasta.gz").exists(),
                  "flye failure published upstream assembly copy")
        assert_clean_tmp(root)
    # Mutation: removing strict mode masks a tool that wrote outputs then failed.
    mut_flye = flye_shell.replace("set -euo pipefail", "set +e", 1)
    tmp = temp_dir("g2-flye-mut-")
    root = make_workdir(tmp)
    gstubs.install_lr_binning_stubs(root / "stubs")
    p = run_shell(mut_flye, root, {"FLYE_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "flye strict-mode mutation was not caught")

    # Executed long-read binning driver via MetaBAT2 rule shell.
    mb_shell, _ = shell_variant("metabat2_lr_flye", lr_repl)
    tmp = temp_dir("g2-lr-metabat-")
    root = make_workdir(tmp)
    gstubs.install_lr_binning_stubs(root / "stubs")
    write_gz(root, "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly.fasta.gz",
             ">c1\n" + "ACGT" * 20 + "\n>c2\n" + "TTTT" * 20 + "\n")
    write_file(root, "intermediates/binning_lr/depths/FLYE-depth.txt",
               "contigName\tcontigLen\ttotalAvgDepth\nc1\t80\t5\nc2\t80\t3\n")
    p = run_shell(mb_shell, root)
    check(p.returncode == 0, f"long-read MetaBAT2 failed: {p.stderr}")
    bins = list((root / "results/GenomeBinning/FLYE/METABAT2/bins").glob("*.fa.gz"))
    check(len(bins) == 1 and read_gz(bins[0]), "long-read MetaBAT2 bin missing/empty")
    check((root / "results/GenomeBinning/FLYE/METABAT2/unbinned").is_dir(),
          "long-read MetaBAT2 unbinned dir missing")
    assert_clean_tmp(root)
    for mode, label in (("fail_no_output", "tool failure"),
                        ("zero_bins", "zero bins")):
        tmp = temp_dir(f"g2-lr-metabat-{mode}-")
        root = make_workdir(tmp)
        gstubs.install_lr_binning_stubs(root / "stubs")
        write_gz(root, "intermediates/assembly_lr/FLYE/FLYE-longreads.assembly.fasta.gz",
                 ">c1\n" + "ACGT" * 20 + "\n>c2\n" + "TTTT" * 20 + "\n")
        write_file(root, "intermediates/binning_lr/depths/FLYE-depth.txt",
                   "contigName\tcontigLen\ttotalAvgDepth\nc1\t80\t5\nc2\t80\t3\n")
        p = run_shell(mb_shell, root, {"METABAT2_LR_MODE": mode})
        if mode == "fail_no_output":
            check(p.returncode != 0, "long-read MetaBAT2 failure masked")
            check(not (root / "results/GenomeBinning/FLYE/METABAT2/bins").exists(),
                  "long-read MetaBAT2 failure published bins")
        else:
            check(p.returncode == 0, f"long-read MetaBAT2 zero-bin failed: {p.stderr}")
            check(not list((root / "results/GenomeBinning/FLYE/METABAT2/bins").glob("*")),
                  "long-read MetaBAT2 zero-bin published bins")
            marker = list((root / "results/GenomeBinning/FLYE/METABAT2/unbinned").glob("*zero_bins.txt"))
            check(marker, "long-read MetaBAT2 zero-bin marker missing")
        assert_clean_tmp(root)

    # Long-read QC: NanoPlot report filename, chopper lambda + pipefail, host stats.
    lrqc_repl = lr_repl + [("long_reads_qc = false", "long_reads_qc = true")]
    np_shell, _ = shell_variant("nanoplot_raw_lr", lrqc_repl)
    tmp = temp_dir("g2-nanoplot-")
    root = make_workdir(tmp)
    gstubs.install_lr_qc_stubs(root / "stubs")
    p = run_shell(np_shell, root)
    check(p.returncode == 0, f"nanoplot_raw_lr failed: {p.stderr}")
    check((root / "intermediates/longread_qc/NanoPlot/raw_NanoPlot-report.html").exists(),
          "NanoPlot report file not named raw_NanoPlot-report.html")
    p = run_shell(np_shell, root, {"NANOPLOT_STUB_MODE": "old_name"})
    check(p.returncode != 0, "NanoPlot old output name accepted")
    assert_clean_tmp(root)

    chop_shell, _ = shell_variant("chopper_lr", lrqc_repl)
    tmp = temp_dir("g2-chopper-")
    root = make_workdir(tmp)
    gstubs.install_lr_qc_stubs(root / "stubs")
    os.symlink(REPO / "assets", root / "assets")
    p = run_shell(chop_shell, root)
    check(p.returncode == 0, f"chopper_lr failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check("--contam lambda.fna" in args, f"chopper missing lambda --contam: {args}")
    check((root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "chopper filtered output missing")
    p = run_shell(chop_shell, root, {"CHOPPER_STUB_MODE": "fail"})
    check(p.returncode != 0, "chopper pipeline failure masked")
    check(not (root / "intermediates/longread_qc/filtered.fastq.gz").exists(),
          "chopper failure left stale output")
    # Mutation: without pipefail the upstream chopper failure is masked by gzip.
    mut_chop = chop_shell.replace("set -euo pipefail", "set -eu\nset +o pipefail", 1)
    p = run_shell(mut_chop, root, {"CHOPPER_STUB_MODE": "fail"})
    check(p.returncode == 0, "chopper pipefail mutation was not caught")
    assert_clean_tmp(root)

    host_file = str(REPO / "test/fixtures/marker_genes.fasta")
    host_repl = lrqc_repl + [("host_fasta = \"\"", f'host_fasta = "{host_file}"')]
    host_shell, _ = shell_variant("host_removal_lr", host_repl)
    tmp = temp_dir("g2-hostlr-")
    root = make_workdir(tmp)
    gstubs.install_lr_binning_stubs(root / "stubs")
    gstubs.install_lr_qc_stubs(root / "stubs")
    os.symlink(REPO / "assets", root / "assets")
    write_file(root, "intermediates/longread_qc/host_index/mm", "MMI2")
    p = run_shell(host_shell, root)
    check(p.returncode == 0, f"host_removal_lr failed: {p.stderr}")
    check((root / "intermediates/longread_qc/hostremoved.fastq.gz").exists(),
          "host_removal_lr hostremoved missing")
    check((root / "intermediates/longread_qc/host_stats.txt").stat().st_size > 0,
          "host_removal_lr host_stats missing")
    p = run_shell(host_shell, root, {"SAMTOOLS_STUB_MODE": "missing_stats"})
    check(p.returncode != 0, "host_removal_lr accepted empty host_stats")
    assert_clean_tmp(root)


# ---------------------------------------------------------------------------
# 4. pyDamage schema/aggregation
# ---------------------------------------------------------------------------
def test_pydamage():
    script = REPO / "scripts/summarise_pydamagebins.py"
    tmp = temp_dir("g2-pyd-script-")
    write_file(tmp, "map.tsv",
               "assembly_id\tcontig_id\tbinner\tbin_id\n"
               "SPAdes-S1\tc1\tMetaBAT2\tSPAdes-MetaBAT2-S1.1.fa\n"
               "SPAdes-S1\tc2\tMetaBAT2\tSPAdes-MetaBAT2-S1.1.fa\n"
               "SPAdes-S1\tc3\tMetaBAT2\tSPAdes-MetaBAT2-S1.2.fa\n")
    write_file(tmp, "SPAdes-S1_pydamage_results.csv",
               "reference,mean,std\nc1,1.0,0.2\nc2,3.0,0.4\nc3,7.0,0.1\n")
    out = tmp / "out.tsv"
    p = subprocess.run(
        [sys.executable, str(script), "--contig-to-bin-map", str(tmp / "map.tsv"),
         "--output", str(out), "--per-bin-dir", str(tmp / "per"),
         str(tmp / "SPAdes-S1_pydamage_results.csv")],
        text=True, capture_output=True)
    check(p.returncode == 0, f"pydamage script failed: {p.stderr}")
    lines = out.read_text().splitlines()
    check(lines[0] == "bin_id\tmean\tstd", f"unexpected pydamage header: {lines}")
    check("SPAdes-MetaBAT2-S1.1.fa\t2.0\t0.30000000000000004" in lines
          or "SPAdes-MetaBAT2-S1.1.fa\t2.0\t0.3" in lines,
          f"pydamage median wrong: {lines}")
    check("SPAdes-MetaBAT2-S1.2.fa\t7.0\t0.1" in lines, f"pydamage row wrong: {lines}")
    check(len(list((tmp / "per").glob("*_pydamage_bin_results.tsv"))) == 2,
          "per-bin pydamage results missing")
    # Old two-column map must fail closed (previously KeyError assembly_id).
    write_file(tmp, "old_map.tsv", "bin\tcontig\nbin1\tc1\n")
    p = subprocess.run([sys.executable, str(script), "--contig-to-bin-map",
                        str(tmp / "old_map.tsv"), "--output", str(tmp / "bad.tsv"),
                        str(tmp / "SPAdes-S1_pydamage_results.csv")],
                       text=True, capture_output=True)
    check(p.returncode != 0 and "assembly_id" in p.stderr,
          f"pydamage script accepted old 2-column map: {p.stderr}")

    # Rule shell executed over real bins/reports, including S1/S10 boundary.
    shell, _ = shell_variant(
        "pydamage_bins_summary", [("ancient_dna = false", "ancient_dna = true")],
        sample="S1")
    tmp = temp_dir("g2-pyd-rule-")
    root = make_workdir(tmp)
    # The rendered shell invokes `python`; install a local shim so the test
    # does not depend on an ambient `python` executable (systems that only
    # ship `python3` fail otherwise).
    py_shim = root / "stubs" / "python"
    py_shim.write_text("#!/bin/sh\nexec " + shlex.quote(sys.executable) + ' "$@"\n')
    py_shim.chmod(0o755)
    write_file(root, "intermediates/ancient_dna/SPAdes/SPAdes-S1_pydamage_results.csv",
               "reference,mean,std\nc1,1.0,0.2\nc2,3.0,0.4\n")
    write_file(root, "intermediates/ancient_dna/SPAdes/SPAdes-S10_pydamage_results.csv",
               "reference,mean,std\nc1,100.0,9.9\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n>c2\nTTTT\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"pydamage_bins_summary failed: {p.stderr}")
    summary = read_text(root, "results/GenomeBinning/QC/pydamage_bins_summary.tsv")
    check("SPAdes-MetaBAT2-S1.1.fa\t2.0" in summary, f"S1 pydamage row missing: {summary}")
    check("SPAdes-MetaBAT2-S10.1.fa\t100.0" in summary, f"S10 pydamage row missing: {summary}")
    check(not (root / "pydamage_bins_summary.tsv").exists(),
          "pydamage script wrote to cwd instead of declared --output")
    assert_clean_tmp(root)

    # bin_summary wiring references the optional pydamage summary.
    mod = (REPO / "modules/06_taxonomy.oxoflow").read_text()
    check("pydamage_bins_summary.tsv" in mod and "--pydamagebins_summary" in mod,
          "bin_summary does not wire pydamage summary")


# ---------------------------------------------------------------------------
# 5. MetaEuk / geNomad / CATpack fail-closed
# ---------------------------------------------------------------------------
def test_metaeuk_genomad_cat():
    db = str(REPO / "test/fixtures/marker_genes.fasta")
    meta_repl = [('metaeuk_db = ""', f'metaeuk_db = "{db}"')]
    shell, _ = shell_variant("metaeuk_spades", meta_repl)
    tmp = temp_dir("g2-metaeuk-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"metaeuk_spades failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check(db in args, f"metaeuk did not receive config.metaeuk_db path: {args}")
    out = root / "results/Annotation/MetaEuk/SPAdes"
    check((out / "SPAdes-MetaBAT2-S1.1.fas").exists(), "MetaEuk S1 output missing")
    check(not list(out.glob("*S10*")), "MetaEuk S1 rule published S10 output")
    for label, mode in (("failure", "fail_after_output"), ("missing GFF", "missing_gff")):
        tmp = temp_dir(f"g2-metaeuk-{label}-")
        root = make_workdir(tmp)
        gstubs.install_annotation_stubs(root / "stubs")
        write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
        p = run_shell(shell, root, {"METAEUK_STUB_MODE": mode})
        check(p.returncode != 0, f"MetaEuk {label} masked")
        check(not list((root / "results/Annotation/MetaEuk/SPAdes").glob("*")),
              f"MetaEuk {label} left outputs")
        assert_clean_tmp(root)
    # Zero-bin path: no bin for S1 (S10 exists) -> marker, tool not called.
    tmp = temp_dir("g2-metaeuk-zero-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", ">c1\nACGT\n")
    p = run_shell(shell, root, {"METAEUK_STUB_MODE": "fail_no_output"})
    check(p.returncode == 0, f"MetaEuk zero-bin path failed: {p.stderr}")
    check(list((root / "results/Annotation/MetaEuk/SPAdes").glob("*S1.zero_bins.txt")),
          "MetaEuk zero-bin marker missing")
    assert_clean_tmp(root)

    # geNomad: flat download-database layout (version.txt, MMseqs DB files,
    # taxonomy) passed directly; realistic stub writes uncompressed .fna/.faa
    # (geNomad 1.11.2 behavior) and the rule gzips them like upstream
    # GENOMAD_ENDTOEND. Failure must not publish 0-byte placeholders; the
    # zero-virus path (with empty raw files or no raw files at all) publishes
    # a header-only summary plus valid empty gzip archives.
    db = str(temp_dir("g2-genomad-db-"))
    g = write_genomad_flat_db(db)
    virus_repl = [("run_virus_identification = false", "run_virus_identification = true"),
                  ('genomad_db = ""', f'genomad_db = "{db}"')]
    shell, _ = shell_variant("genomad_spades", virus_repl)
    for label, mode, expect_ok in (("success", "success", True),
                                   ("failure", "fail_after_output", False),
                                   ("zero", "zero", True),
                                   ("zero no raw fasta", "zero_no_fasta", True),
                                   ("missing summary", "missing_summary", False)):
        tmp = temp_dir(f"g2-genomad-{label.replace(' ', '-')}-")
        root = make_workdir(tmp)
        gstubs.install_annotation_stubs(root / "stubs")
        write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
        # The rule input is intermediates/genomad_db/db (flat download-database layout).
        write_genomad_flat_db(root / "intermediates/genomad_db/db")
        p = run_shell(shell, root, {"GENOMAD_STUB_MODE": mode})
        outdir = root / "results/VirusIdentification/geNomad/S1"
        if expect_ok:
            check(p.returncode == 0, f"geNomad {label} failed: {p.stderr}")
            summary_dir = outdir / "SPAdes-S1.scaffolds_summary"
            check((summary_dir / "SPAdes-S1.scaffolds_virus_summary.tsv").exists(),
                  f"geNomad {label} summary missing")
            fna = summary_dir / "SPAdes-S1.scaffolds_virus.fna.gz"
            faa = summary_dir / "SPAdes-S1.scaffolds_virus_proteins.faa.gz"
            for gz in (fna, faa):
                check(gz.exists() and gz.stat().st_size > 0,
                      f"geNomad {label} missing/0-byte gzip {gz.name}")
            check(gzip.decompress(fna.read_bytes())
                  == (b">v1\nACGT\n" if mode == "success" else b""),
                  f"geNomad {label} .fna.gz content mismatch")
            check(gzip.decompress(faa.read_bytes())
                  == (b">v1\nMKK\n" if mode == "success" else b""),
                  f"geNomad {label} .faa.gz content mismatch")
            check(not list(summary_dir.glob("*.fna"))
                  and not list(summary_dir.glob("*.faa")),
                  f"geNomad {label} left uncompressed .fna/.faa published")
            args = (root / "stub_args.txt").read_text()
            db_path = str((root / "intermediates/genomad_db/db").resolve())
            check(f"genomad end-to-end SPAdes-S1.scaffolds.fa ./ {db_path} " in args,
                  f"geNomad {label} did not pass flat DB dir directly: {args}")
            check("--cleanup" in args and "--min-score 0.7" in args and "--splits 1" in args,
                  f"geNomad {label} argv missing upstream end-to-end flags: {args}")
        else:
            check(p.returncode != 0, f"geNomad {label} masked")
            check(not outdir.exists() or not list(outdir.rglob("*")),
                  f"geNomad {label} published outputs")
        assert_clean_tmp(root)

    # CATpack: tool failure fails closed; zero-input path emits explicit marker
    # and never calls the tool; S10 bins are not matched by an S1 rule.
    cat_repl = [('cat_db = ""', 'cat_db = "resources/CAT"')]
    shell, _ = shell_variant("catpack_bins_spades_metabat2", cat_repl)
    tmp = temp_dir("g2-cat-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    (root / "intermediates/cat_db/db/db").mkdir(parents=True)
    (root / "intermediates/cat_db/db/tax").mkdir(parents=True)
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"catpack bins failed: {p.stderr}")
    outdir = root / "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/bins"
    check((outdir / "SPAdes-MetaBAT2-S1-bins.bin2classification.txt").stat().st_size > 0,
          "CATpack classification output missing")
    check(not list(outdir.glob("*S10*")), "CATpack S1 rule matched S10")
    p = run_shell(shell, root, {"CAT_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "CATpack failure masked")
    check(not list(outdir.glob("*")), "CATpack failure left published outputs")
    # Zero input for S1 but S10 present: no tool run, explicit zero marker.
    tmp = temp_dir("g2-cat-zero-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    (root / "intermediates/cat_db/db/db").mkdir(parents=True)
    (root / "intermediates/cat_db/db/tax").mkdir(parents=True)
    write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S10.1.fa.gz", ">c1\nACGT\n")
    p = run_shell(shell, root, {"CAT_STUB_MODE": "fail_no_output"})
    check(p.returncode == 0, f"CATpack zero-bin path failed: {p.stderr}")
    outdir = root / "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/bins"
    check(list(outdir.glob("*zero_bins.txt")), "CATpack zero-bin marker missing")
    check(not list(outdir.glob("*S10*")), "CATpack zero-bin rule matched S10")
    assert_clean_tmp(root)


# ---------------------------------------------------------------------------
# 6. DAS Tool filename regex + fail closed
# ---------------------------------------------------------------------------
def test_dastool():
    repl = [("refine_bins_dastool = false", "refine_bins_dastool = true")]
    for asm, binner, prefix in (
        ("spades", "concoct", "SPAdes-CONCOCT-S1_1.fa.gz"),
        ("spades", "semibin2", "SPAdes-SemiBin2-S1_SemiBin_0.fa.gz"),
    ):
        shell, _ = shell_variant(f"dastool_rename_pre_{asm}_{binner}", repl)
        tmp = temp_dir(f"g2-das-{binner}-")
        root = make_workdir(tmp)
        write_gz(root, f"results/GenomeBinning/{ 'CONCOCT' if binner=='concoct' else 'SemiBin2' }/bins/{prefix}",
                 ">c1\nACGT\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"DAS rename {binner} failed: {p.stderr}")
        outdir = root / f"intermediates/refinement/renamed_bins/SPAdes-{ 'CONCOCT' if binner=='concoct' else 'SemiBin2' }Refined-S1"
        files = list(outdir.glob("*.fa"))
        check(len(files) == 1 and files[0].stat().st_size > 0,
              f"DAS rename {binner} output missing: {list(outdir.glob('*'))}")
        # Mutation: restoring the old dot-only regex rejects the real name.
        mut = shell.replace("[._]([_[:alnum:]]+)", "[.]([_[:alnum:]]+)")
        check(mut != shell, "DAS regex mutation anchor changed")
        p = run_shell(mut, root)
        check(p.returncode != 0, f"DAS old dot-only regex mutation not caught for {binner}")

    # Executed Fasta_to_Contig2Bin and DAS_Tool failure/success.
    shell, _ = shell_variant("dastool_fastatocontig2bin_spades_concoct", repl)
    tmp = temp_dir("g2-das-f2c-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    write_file(root, "intermediates/refinement/renamed_bins/SPAdes-CONCOCTRefined-S1/SPAdes-CONCOCTRefined-S1.1.fa",
               ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0 and (root / "intermediates/refinement/contig2bin/SPAdes-CONCOCT-S1_contiglist.tsv").stat().st_size > 0,
          f"DAS fastatocontig2bin failed: {p.stderr}")
    p = run_shell(shell, root, {"FASTA2BIN_STUB_MODE": "fail"})
    check(p.returncode != 0, "DAS fastatocontig2bin failure masked")
    check(not (root / "intermediates/refinement/contig2bin/SPAdes-CONCOCT-S1_contiglist.tsv").exists(),
          "DAS fastatocontig2bin failure left output")
    assert_clean_tmp(root)

    shell, _ = shell_variant("dastool_dastool_spades", repl)
    tmp = temp_dir("g2-das-tool-")
    root = make_workdir(tmp)
    gstubs.install_annotation_stubs(root / "stubs")
    write_file(root, "intermediates/assembly/selected/SPAdes-S1.fa", ">c1\nACGT\n>c2\nTTTT\n")
    for b in ("MetaBAT2", "MaxBin2", "CONCOCT", "COMEBin", "MetaBinner", "SemiBin2"):
        write_file(root, f"intermediates/refinement/contig2bin/SPAdes-{b}-S1_contiglist.tsv",
                   f"{b}\tc1\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"DAS_Tool rule failed: {p.stderr}")
    check((root / "intermediates/refinement/dastool/SPAdes-DASTool-S1_DASTool_bins").is_dir(),
          "DAS_Tool bin dir missing")
    p = run_shell(shell, root, {"DASTOOL_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "DAS_Tool failure masked")
    check(not (root / "intermediates/refinement/dastool/SPAdes-DASTool-S1_DASTool_bins").exists(),
          "DAS_Tool failure left output")
    assert_clean_tmp(root)


# ---------------------------------------------------------------------------
# 7. CheckM dependency in GTDB-Tk + default-shell hardening
# ---------------------------------------------------------------------------
def test_gtdbtk_dependency_and_common_shells():
    data = tomllib.loads((REPO / "modules/06_taxonomy.oxoflow").read_text())
    missing = []
    for r in data["rules"]:
        if r["name"].startswith("gtdbtk_") and "_" in r["name"][len("gtdbtk_"):]:
            suffix = r["name"][len("gtdbtk_"):]
            if suffix.startswith(("spades_", "megahit_")):
                dep = "checkm_qa_" + suffix
                if dep not in r.get("depends_on", []):
                    missing.append((r["name"], dep))
    check(not missing, f"GTDB rules missing checkm_qa dependency: {missing}")
    # Mutation self-test: the old dependency list must be detected.
    old = [r for r in data["rules"] if r["name"] == "gtdbtk_spades_metabat2"][0]
    old_deps = [d for d in old["depends_on"] if not d.startswith("checkm_qa_")]
    check("checkm_qa_spades_metabat2" not in old_deps,
          "GTDB dependency mutation anchor changed")

    # Fastp default shell: success, failure, and strict mutation.
    repl = [('input_dir = "test/fixtures/raw"', 'input_dir = "raw"')]
    shell, _ = shell_variant("fastp", repl)
    for mode, expect_ok in (("success", True), ("fail_after_output", False)):
        tmp = temp_dir(f"g2-fastp-{mode}-")
        root = make_workdir(tmp)
        gstubs.install_common_shell_stubs(root / "stubs")
        write_gz(root, "raw/S1_R1.fastq.gz", "@r\nACGT\n+\nIIII\n")
        write_gz(root, "raw/S1_R2.fastq.gz", "@r\nTGCA\n+\nIIII\n")
        p = run_shell(shell, root, {"FASTP_STUB_MODE": mode})
        out = root / "intermediates/QC_shortreads/fastp/S1_run1_fastp_1.fastp.fastq.gz"
        if expect_ok:
            check(p.returncode == 0, f"fastp failed: {p.stderr}")
            check(out.exists() and read_gz(out), "fastp fastq missing")
            check((root / "results/QC_shortreads/fastp/S1/S1_run1_fastp.fastp.json").exists(),
                  "fastp json missing")
        else:
            check(p.returncode != 0, "fastp failure masked")
            check(not out.exists(), "fastp failure published output")
        assert_clean_tmp(root)
    mut = shell.replace("set -euo pipefail", "set +e", 1)
    tmp = temp_dir("g2-fastp-mut-")
    root = make_workdir(tmp)
    gstubs.install_common_shell_stubs(root / "stubs")
    write_gz(root, "raw/S1_R1.fastq.gz", "@r\nACGT\n+\nIIII\n")
    write_gz(root, "raw/S1_R2.fastq.gz", "@r\nTGCA\n+\nIIII\n")
    p = run_shell(mut, root, {"FASTP_STUB_MODE": "fail_after_output"})
    check(p.returncode == 0, "fastp strict mutation was not caught")

    # phix_align strict/failure + output validation.
    shell, _ = shell_variant("phix_align", [])
    tmp = temp_dir("g2-phix-")
    root = make_workdir(tmp)
    gstubs.install_common_shell_stubs(root / "stubs")
    write_file(root, "intermediates/binning/phix_index/phix.rev.1.bt2", "idx")
    write_gz(root, "intermediates/QC_shortreads/fastp/S1_run1_fastp_1.fastp.fastq.gz", "@r\nACGT\n+\nIIII\n")
    write_gz(root, "intermediates/QC_shortreads/fastp/S1_run1_fastp_2.fastp.fastq.gz", "@r\nTGCA\n+\nIIII\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"phix_align failed: {p.stderr}")
    check((root / "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz").exists(),
          "phix_align output missing")
    p = run_shell(shell, root, {"BOWTIE2_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "phix_align failure masked")
    check(not (root / "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz").exists(),
          "phix_align failure left output")
    assert_clean_tmp(root)

    # quast_spades strict/failure.
    shell, _ = shell_variant("quast_spades", [])
    tmp = temp_dir("g2-quast-asm-")
    root = make_workdir(tmp)
    gstubs.install_common_shell_stubs(root / "stubs")
    write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"quast_spades failed: {p.stderr}")
    check((root / "results/Assembly/SPAdes/QC/S1/report_rawassemblies.tsv").stat().st_size > 0,
          "quast_spades report missing")
    p = run_shell(shell, root, {"QUAST_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "quast_spades failure masked")
    check(not (root / "results/Assembly/SPAdes/QC/S1").exists(),
          "quast_spades failure left output")
    assert_clean_tmp(root)

    # MultiQC strict/staging/failure.
    shell, _ = shell_variant("multiqc", [])
    tmp = temp_dir("g2-multiqc-")
    root = make_workdir(tmp)
    gstubs.install_common_shell_stubs(root / "stubs")
    for d in ("QC_shortreads", "Assembly", "GenomeBinning", "Annotation", "Taxonomy"):
        (root / "results" / d).mkdir(parents=True)
    (root / "assets").mkdir()
    write_file(root, "assets/multiqc_config.yml", "title: test\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"multiqc failed: {p.stderr}")
    check((root / "results/multiqc/multiqc_report.html").stat().st_size > 0,
          "multiqc report missing")
    p = run_shell(shell, root, {"MULTIQC_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "multiqc failure masked")
    check(not (root / "results/multiqc/multiqc_report.html").exists(),
          "multiqc failure left stale report")
    assert_clean_tmp(root)


# ---------------------------------------------------------------------------
# 8. COMEBin stats isolation and MetaBAT2 timeout wrapper removal
# ---------------------------------------------------------------------------
def test_comebin_stats_and_metabat_timeout():
    shells = render_shells("main.oxoflow", cwd=REPO, rule="comebin_spades")
    for sample in ("S1", "S2"):
        sh = shell_for(shells, "comebin_spades", sample)
        tmp = temp_dir(f"g2-comebin-{sample}-")
        root = make_workdir(tmp)
        bstubs.install_comebin(root / "stubs")
        write_file(root, f"intermediates/assembly/selected/SPAdes-{sample}.fa", ">c1\nACGT\n")
        write_file(root, f"intermediates/binning/alignments/SPAdes/SPAdes-{sample}-S1.bam", "bam1")
        write_file(root, f"intermediates/binning/alignments/SPAdes/SPAdes-{sample}-S2.bam", "bam2")
        p = run_shell(sh, root)
        check(p.returncode == 0, f"comebin {sample} failed: {p.stderr}")
        stats = root / "results/GenomeBinning/COMEBin/stats"
        check((stats / f"SPAdes-COMEBin-{sample}.comebin_res.tsv").exists(),
              f"comebin {sample} prefixed stats missing")
        check((stats / f"SPAdes-COMEBin-{sample}.comebin.log").exists(),
              f"comebin {sample} prefixed log missing")
        check(not (stats / "comebin_res.tsv").exists(),
              "comebin wrote unprefixed colliding stats")
        assert_clean_tmp(root)

    mb = shell_for(render_shells("main.oxoflow", cwd=REPO), "metabat2_spades")
    check("timeout 1200" not in mb and "timeout " not in mb.split("metabat2")[0],
          "hardcoded 20-minute MetaBAT2 timeout remains")

    # CheckM database path resolution accepts an absolute path.
    mod = (REPO / "modules/05_binqc.oxoflow").read_text()
    check('$wd/{config.checkm_db}' not in mod and 'checkm_db="{config.checkm_db}"' in mod,
          "CheckM absolute database path still workspace-prefixed")
    check('$wd/{config.checkm2_db}' not in mod and 'checkm2_db="{config.checkm2_db}"' in mod,
          "CheckM2 absolute database path still workspace-prefixed")
    pre = (REPO / "modules/01_preprocessing.oxoflow").read_text()
    check('$wd/{config.phix_reference}' not in pre and 'phix_reference="{config.phix_reference}"' in pre,
          "phiX absolute reference path still workspace-prefixed")
    check('$wd/{config.host_fasta}' not in pre and 'host_fasta="{config.host_fasta}"' in pre,
          "host absolute reference path still workspace-prefixed")


def test_resource_requests_match_upstream():
    """Full-table resource audit against nf-core/mag 5.5.0 conf/base.config.

    Every port rule is mapped to its upstream process resource tuple
    (cpus, memory, time), taking conf/base.config labels/withName overrides,
    module labels, and the single-attempt effective values. Port composites
    and local helper/guard rules are listed explicitly with their documented
    values. Any new rule must be added here so resource claims stay audited.
    """
    assemblers = ("spades", "megahit")
    binners = ("metabat2", "maxbin2", "concoct", "comebin", "metabinner", "semibin2")
    expected = {}

    def expect(names, cpus, memory, time_limit):
        for name in names:
            check(name not in expected, f"duplicate expected resource rule {name}")
            expected[name] = (str(cpus), memory, time_limit)

    # 01_preprocessing
    expect(("fastqc_raw", "fastqc_raw_sheet", "fastqc_trimmed", "fastqc_trimmed_sheet"),
           2, "12G", "4h")  # FASTQC_RAW/TRIMMED process_low
    expect(("fastp", "fastp_sheet", "fastp_single_sheet"), 6, "8G", "8h")  # FASTP
    expect(("adapterremoval_pe", "trimmomatic", "bbnorm", "bbnorm_single_sheet"),
           6, "36G", "8h")  # ADAPTERREMOVAL_PE / TRIMMOMATIC / BBMAP_BBNORM
    expect(("phix_build",), 1, "7G", "4h")  # BOWTIE2_PHIX_REMOVAL_BUILD (no label/override)
    expect(("host_removal_build",), 8, "20G", "4h")
    expect(("host_removal_align",), 8, "10G", "6h")
    expect(("phix_align", "phix_align_sheet"), 8, "2G", "6h")
    expect(("concat_lane_mate1", "concat_lane_mate2"), 1, "6G", "4h")  # CAT_FASTQ process_single
    expect(("lane_sheet_contract_guard",), 1, "1G", "10m")  # port-local guard

    # 02_assembly
    expect(("spades", "spades_bbnorm", "spades_interleaved_sheet",
            "spades_interleaved_bbnorm_sheet", "spades_hybrid"), 10, "72G", "24h")
    expect(("megahit", "megahit_bbnorm", "megahit_interleaved_sheet",
            "megahit_interleaved_bbnorm_sheet", "megahit_single_sheet",
            "megahit_single_bbnorm_sheet"), 8, "40G", "16h")
    expect(("pypolca",), 2, "12G", "8h")
    expect(("gunzip_spades", "gunzip_megahit"), 1, "6G", "4h")
    expect(("quast_spades", "quast_megahit"), 1, "7G", "4h")
    expect(("prodigal_spades", "prodigal_megahit"), 1, "4G", "4h")

    # 03_binning_prep
    expect(("bowtie2_build_spades", "bowtie2_build_megahit"), 1, "7G", "4h")
    expect(("bowtie2_align_spades", "bowtie2_align_megahit",
            "bowtie2_align_spades_sheet", "bowtie2_align_megahit_sheet"), 8, "12G", "8h")
    expect(("cohort_samples_guard",), 1, "1G", "10m")  # port-local guard

    # 04_binning
    expect(("depths_spades", "depths_megahit", "depths_spades_sheet",
            "depths_megahit_sheet"), 6, "36G", "8h")
    expect(("convert_depths_spades", "convert_depths_megahit"), 1, "7G", "4h")
    expect(("metabat2_spades", "metabat2_megahit"), 8, "20G", "8h")
    expect(("maxbin2_spades", "maxbin2_megahit",
            "semibin_spades", "semibin_megahit"), 6, "36G", "8h")
    for kind in ("cutup", "table", "merge", "extract"):
        expect((f"concoct_{kind}_spades", f"concoct_{kind}_megahit"), 1, "6G", "4h")
    expect(("concoct_spades", "concoct_megahit"), 12, "24G", "16h")
    expect(("comebin_spades", "comebin_megahit"), 12, "72G", "16h")
    for kind in ("kmer", "tooshort", "bins"):
        expect((f"metabinner_{kind}_spades", f"metabinner_{kind}_megahit"), 2, "12G", "4h")
    expect(("metabinner_run_spades", "metabinner_run_megahit"), 6, "36G", "8h")
    for a in assemblers:
        for b in ("metabat2", "maxbin2", "concoct", "comebin", "metabinner"):
            expect((f"seqkit_{a}_{b}",), 1, "1G", "4h")
        expect((f"seqkit_{a}_semibin",), 1, "1G", "4h")
    for a in assemblers:
        for b in ("metabat2", "maxbin2", "metabinner"):
            expect((f"split_fasta_{b}_{a}",), 2, "12G", "4h")

    # 05_binqc
    for a in assemblers:
        for b in binners:
            expect((f"busco_{a}_{b}",), 6, "16G", "12h")
            expect((f"mag_depths_{a}_{b}",), 1, "16G", "4h")
            expect((f"quast_bins_{a}_{b}",), 1, "2G", "4h")
            expect((f"checkm_lineagewf_{a}_{b}",), 6, "42G", "8h")
            expect((f"checkm_qa_{a}_{b}",), 2, "12G", "4h")
            expect((f"checkm2_{a}_{b}",), 6, "36G", "8h")
            expect((f"gunc_{a}_{b}",), 6, "36G", "8h")
            expect((f"gunc_mergecheckm_{a}_{b}",), 1, "6G", "4h")
    expect(("concat_busco", "concat_checkm_tsv", "concat_checkm2_tsv",
            "concat_gunc_tsv", "concat_gunc_checkm_tsv"), 1, "1G", "4h")
    expect(("mag_depths_summary",), 1, "7G", "4h")
    expect(("concat_quast",), 1, "6G", "4h")  # QSV_CAT process_single, no withName override
    expect(("ale_spades", "ale_megahit"), 1, "18G", "4h")

    # 06_taxonomy
    expect(("gtdbtk_db_preparation", "gtdbtk_summary", "bin_summary", "bigmag_summary"),
           1, "7G", "4h")
    for a in assemblers:
        for b in binners:
            expect((f"gtdbtk_{a}_{b}",), 2, "140G", "12h")
            expect((f"prokka_{a}_{b}",), 2, "4G", "4h")
    expect(("multiqc",), 1, "16G", "8h")
    expect(("prokka_compliance_guard",), 1, "1G", "10m")  # port-local guard

    # 07_refinement
    for a in assemblers:
        for b in binners:
            expect((f"dastool_rename_pre_{a}_{b}",), 1, "1G", "4h")
            expect((f"dastool_fastatocontig2bin_{a}_{b}",), 1, "6G", "4h")
        expect((f"dastool_dastool_{a}",), 6, "36G", "8h")
        expect((f"dastool_rename_post_{a}",), 1, "1G", "4h")

    # 08_domain
    expect(("tiara_tiara_spades", "tiara_tiara_megahit"), 6, "36G", "8h")
    for a in assemblers:
        for b in binners:
            expect((f"fastatocontig2bin_tiara_{a}_{b}_bins",
                    f"tiara_classify_{a}_{b}_bins"), 1, "6G", "4h")
        for b in ("metabat2", "maxbin2", "metabinner"):
            expect((f"fastatocontig2bin_tiara_{a}_{b}_unbins",
                    f"tiara_classify_{a}_{b}_unbins"), 1, "6G", "4h")
    expect(("concat_tiara_tsv",), 1, "6G", "4h")

    # 09_catpack (upstream-fed unbinned groups only)
    expect(("cat_db_preparation", "catpack_bat_summary"), 1, "6G", "4h")
    for a in assemblers:
        for b in binners:
            expect((f"catpack_bins_{a}_{b}",), 6, "120G", "8h")
            expect((f"catpack_addnames_{a}_{b}",), 1, "6G", "4h")
            expect((f"catpack_summarise_{a}_{b}",), 1, "6G", "4h")
        for b in ("metabat2", "maxbin2", "metabinner"):
            expect((f"catpack_unbinned_{a}_{b}",), 6, "60G", "8h")

    # 10_virus_identification
    expect(("genomad_db_preparation",), 1, "6G", "4h")
    expect(("genomad_spades", "genomad_megahit"), 12, "72G", "16h")

    # 11_ancient_dna
    expect(("pydamage_analyze_spades", "pydamage_analyze_megahit"), 6, "36G", "8h")
    expect(("pydamage_filter_spades", "pydamage_filter_megahit"), 1, "6G", "4h")
    # Composite FREEBAYES (1/6G/4h) + BCFTOOLS_INDEX (2/12G/4h) +
    # BCFTOOLS_VIEW/CONSENSUS (6/36G/8h each): max cpus/memory, summed time.
    expect(("ancient_consensus_spades", "ancient_consensus_megahit"),
           6, "36G", "24h")
    expect(("assembly_select_spades", "assembly_select_megahit"), 1, "2G", "1h")  # port-local selector
    expect(("pydamage_bins_summary",), 2, "12G", "4h")

    # 12_longreads (composites use max of upstream index/align; binning per upstream)
    expect(("flye_lr",), 12, "72G", "24h")
    expect(("metamdbg_lr",), 12, "64G", "24h")
    expect(("minimap2_align_lr_flye", "minimap2_align_lr_metamdbg"), 8, "32G", "16h")
    expect(("depths_lr_flye", "depths_lr_metamdbg"), 6, "36G", "8h")
    expect(("metabat2_lr_flye", "metabat2_lr_metamdbg"), 8, "20G", "8h")
    expect(("maxbin2_lr_flye", "maxbin2_lr_metamdbg"), 6, "36G", "8h")
    expect(("concoct_lr_flye", "concoct_lr_metamdbg"), 12, "24G", "16h")

    # 13_longread_qc (host removal composite uses max = MINIMAP2_HOST_ALIGN process_high)
    expect(("nanoplot_raw_lr", "nanoplot_filtered_lr", "nanoq_lr"), 2, "12G", "4h")
    expect(("porechop_lr",), 4, "30G", "4h")
    expect(("porechop_abi_lr",), 4, "64G", "8h")
    expect(("nanolyse_lr",), 2, "10G", "3h")
    expect(("filtlong_lr",), 8, "64G", "24h")
    expect(("chopper_lr",), 2, "4G", "8h")
    expect(("host_removal_lr_index",), 2, "12G", "4h")
    expect(("host_removal_lr",), 12, "72G", "16h")

    # 14_metaeuk
    expect(("metaeuk_mmseqs_db_preparation", "metaeuk_spades", "metaeuk_megahit"),
           6, "36G", "8h")

    # 15_pypolca (same upstream long-read align/depth/binning processes)
    for asm in ("flye", "metamdbg"):
        expect((f"pypolca_minimap2_{asm}",), 8, "32G", "16h")
        expect((f"pypolca_depths_{asm}",), 6, "36G", "8h")
        expect((f"pypolca_metabat2_{asm}",), 8, "20G", "8h")
        expect((f"pypolca_maxbin2_{asm}",), 6, "36G", "8h")
        expect((f"pypolca_concoct_{asm}",), 12, "24G", "16h")
        expect((f"pypolca_quast_{asm}",), 1, "7G", "4h")

    actual = {}
    for mod in sorted((REPO / "modules").glob("*.oxoflow")):
        text = mod.read_text()
        for block in re.split(r"(?=^\[\[rules\]\])", text, flags=re.M)[1:]:
            name = re.search(r'^name = "([^"]+)"', block, re.M).group(1)
            res = re.search(r"\[rules\.resources\]\n(.*?)(?=\n\[|\Z)", block, re.S)
            check(res is not None, f"{name} has no [rules.resources] table")
            body = res.group(1)
            cpus = re.search(r"^threads = (\d+)$", body, re.M).group(1)
            memory = re.search(r'^memory = "([^"]+)"$', body, re.M).group(1)
            tmatch = re.search(r'^time_limit = "([^"]+)"$', body, re.M)
            check(tmatch is not None, f"{name} has no time_limit")
            actual[name] = (cpus, memory, tmatch.group(1))
    missing = sorted(set(actual) - set(expected))
    extra = sorted(set(expected) - set(actual))
    check(not missing, f"rules missing from upstream resource audit: {missing}")
    check(not extra, f"resource audit names missing from modules: {extra}")
    mismatches = []
    for name, got in sorted(actual.items()):
        if got != expected[name]:
            mismatches.append(f"{name}: declared {got} != upstream {expected[name]}")
    check(not mismatches, "resource request mismatches vs upstream: " + "; ".join(mismatches))


def main():
    tests = [
        test_prefix_globs,
        test_multilane,
        test_longread_branch_and_qc,
        test_pydamage,
        test_metaeuk_genomad_cat,
        test_dastool,
        test_gtdbtk_dependency_and_common_shells,
        test_comebin_stats_and_metabat_timeout,
        test_resource_requests_match_upstream,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    for root in TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)
    print("All G2 audit regression tests passed")


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

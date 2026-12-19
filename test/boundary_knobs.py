#!/usr/bin/env python3
"""Executed tests for the newly wired config knobs, the default-cohort guard,
sheet-mode alignment branches, rendered-shell syntax and mutation sensitivity."""
import sys
sys.dont_write_bytecode = True
import gzip
import os
import shutil
import subprocess
import tempfile
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import boundary_stubs as stubs
from audit_testlib import (
    OXO, REPO, TestFailure, assert_clean_tmp, check, clone_repo, make_variant,
    make_workdir, mutate_rule_shell, read_gz, render_shells, run_shell,
    shell_for,
)

TEMP_ROOTS = []
_DEFAULT = None
_ALL_ON = None
_ALL_ON_ROOT = None

KNOB_REPLACEMENTS = [
    ("bin_concoct_donotconcatlast = false", "bin_concoct_donotconcatlast = true"),
    ('shortread_percentidentity = ""', 'shortread_percentidentity = "0.95"'),
    ("gtdbtk_use_full_tree = false", "gtdbtk_use_full_tree = true"),
    ("gtdbtk_place_species = false", "gtdbtk_place_species = true"),
    ("prokka_with_compliance = false", "prokka_with_compliance = true"),
    ('prokka_compliance_centre = ""', 'prokka_compliance_centre = "TEST"'),
    ("prokka_fast_mode = false", "prokka_fast_mode = true"),
]


def default_shells():
    global _DEFAULT
    if _DEFAULT is None:
        _DEFAULT = render_shells("main.oxoflow", cwd=REPO)
    return _DEFAULT


def all_on_shells():
    global _ALL_ON, _ALL_ON_ROOT
    if _ALL_ON is None:
        tmp = tempfile.mkdtemp(prefix="oxo-mag-all-on-")
        TEMP_ROOTS.append(tmp)
        _ALL_ON_ROOT = make_variant(tmp, KNOB_REPLACEMENTS)
        _ALL_ON = render_shells("main.oxoflow", cwd=_ALL_ON_ROOT)
    return _ALL_ON, _ALL_ON_ROOT


def write_file(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(data)


def write_file_gz(root, rel, data):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(p, "wb") as fh:
        fh.write(data if isinstance(data, bytes) else data.encode())


def gz_nonempty(path):
    return len(read_gz(path)) > 0


def test_render_syntax_and_contracts():
    all_shells = [("default", default_shells()), ("all-on", all_on_shells()[0])]
    for label, shells in all_shells:
        for name, shell in shells.items():
            p = subprocess.run(["bash", "-n"], input=shell, text=True, capture_output=True)
            check(p.returncode == 0, f"bash syntax error in {label}/{name}: {p.stderr}")
    # Whole 05_binqc module strict + fail-closed constructs removed.
    d5 = tomllib.loads((REPO / "modules/05_binqc.oxoflow").read_text())
    for r in d5["rules"]:
        check(r["shell"].startswith("set -euo pipefail\n"),
              f"05_binqc rule not strict at top: {r['name']}")
        for bad in ("\n    touch ", "|| true", "set +e"):
            check(bad not in r["shell"], f"05_binqc masking construct {bad!r} in {r['name']}")
    # Key binning / alignment / annotation rules strict.
    d4 = tomllib.loads((REPO / "modules/04_binning.oxoflow").read_text())
    for r in d4["rules"]:
        check(r["shell"].startswith("set -euo pipefail\n"), f"04_binning rule not strict: {r['name']}")
    d3 = tomllib.loads((REPO / "modules/03_binning_prep.oxoflow").read_text())
    for r in d3["rules"]:
        if r["name"].startswith("bowtie2_align"):
            check(r["shell"].startswith("set -euo pipefail\n"), f"{r['name']} not strict")
            check('samtools quickcheck' in r["shell"], f"{r['name']} lacks BAM header check")
    d2 = tomllib.loads((REPO / "modules/02_assembly.oxoflow").read_text())
    for r in d2["rules"]:
        if r["name"].startswith("prodigal"):
            check(r["shell"].startswith("set -euo pipefail\n"), f"{r['name']} not strict")
    d6 = tomllib.loads((REPO / "modules/06_taxonomy.oxoflow").read_text())
    for r in d6["rules"]:
        if r["name"].startswith(("prokka_", "gtdbtk_")) and r["name"] not in ("gtdbtk_db_preparation", "gtdbtk_summary"):
            check(r["shell"].startswith("set -euo pipefail\n"), f"{r['name']} not strict")
    # Previously-unused config knobs are referenced in module shells/conditions.
    module_text = "\n".join(p.read_text() for p in (REPO / "modules").glob("*.oxoflow"))
    for key in ("bin_concoct_donotconcatlast", "shortread_percentidentity",
                "gtdbtk_use_full_tree", "gtdbtk_place_species",
                "prokka_with_compliance", "prokka_compliance_centre", "prokka_fast_mode"):
        check(f"config.{key}" in module_text, f"config knob {key} is unreferenced")
    # No residual container directives.
    for p in list((REPO / "modules").glob("*.oxoflow")) + list((REPO / "envs").glob("*.yaml")):
        text = p.read_text()
        for pat in ("\ncontainer =", "\ndocker =", "\nsingularity =", "docker://", "singularity:"):
            check(pat not in text, f"residual container directive {pat!r} in {p.name}")


def test_concoct_knob():
    off = shell_for(default_shells(), "concoct_cutup_spades")
    on, _ = all_on_shells()
    on_shell = shell_for(on, "concoct_cutup_spades")
    for shell, expect_merge, label in [(off, True, "off"), (on_shell, False, "on")]:
        tmp = tempfile.mkdtemp(prefix="oxo-concoct-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"concoct cutup {label} failed: {p.stderr}")
            args = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                    if ln.startswith("cut_up_fasta.py")]
            check(len(args) == 1, "cut_up_fasta stub not called")
            tokens = args[0].split()
            check(("--merge_last" in tokens) == expect_merge,
                  f"concoct --merge_last mismatch ({label}): {tokens}")
            check((root / "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.fasta").stat().st_size > 0,
                  "concoct fasta missing")
            check((root / "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.bed").stat().st_size > 0,
                  "concoct bed missing")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_shortread_percentidentity():
    off = shell_for(default_shells(), "depths_spades")
    on, _ = all_on_shells()
    on_shell = shell_for(on, "depths_spades")
    for shell, expect_pi, label in [(off, False, "off"), (on_shell, True, "on")]:
        tmp = tempfile.mkdtemp(prefix="oxo-depths-")
        try:
            root = make_workdir(tmp)
            stubs.install_timeout_and_bgzip(root / "stubs")
            stubs.install_knob_stubs(root / "stubs")
            write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam1")
            write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S2.bam", "bam2")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"depths {label} failed: {p.stderr}")
            line = next(ln for ln in (root / "stub_args.txt").read_text().splitlines()
                        if ln.startswith("jgi "))
            tokens = line.split()
            check(("--percentIdentity" in tokens) == expect_pi,
                  f"percentIdentity presence mismatch ({label}): {tokens}")
            if expect_pi:
                idx = tokens.index("--percentIdentity")
                check(tokens[idx + 1] == "0.95", f"percentIdentity value wrong: {tokens}")
            out = root / "intermediates/binning/depths/SPAdes-S1-depth.txt.gz"
            check(gz_nonempty(out), "depth table missing")
            check(gz_nonempty(root / "results/GenomeBinning/depths/contigs/SPAdes-S1-depth.txt.gz"),
                  "published depth table missing")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_gtdbtk_knobs():
    off = shell_for(default_shells(), "gtdbtk_spades_metabat2")
    on, _ = all_on_shells()
    on_shell = shell_for(on, "gtdbtk_spades_metabat2")

    def setup(tmp):
        root = make_workdir(tmp)
        stubs.install_knob_stubs(root / "stubs")
        write_file(root, "intermediates/gtdbtk_db/database/metadata/metadata.txt", "VERSION_DATA=test\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
        write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c2\nTTTT\n")
        g1 = "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined-S1/S1-auto-busco.batch_summary.txt"
        g2 = "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined_unbinned-S1/S1-auto-busco.batch_summary.txt"
        write_file(root, g1, "Input_file\tComplete\tDuplicated\nSPAdes-MetaBAT2-S1.1.fa\t95.0\t1.0\n")
        write_file(root, g2, "Input_file\tComplete\tDuplicated\n")
        return root

    for shell, expect_flags, label in [(off, False, "off"), (on_shell, True, "on")]:
        tmp = tempfile.mkdtemp(prefix="oxo-gtdbtk-")
        try:
            root = setup(tmp)
            p = run_shell(shell, root)
            check(p.returncode == 0, f"gtdbtk {label} failed: {p.stderr}\n{p.stdout}")
            lines = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                     if ln.startswith("gtdbtk ")]
            check(len(lines) == 1, f"gtdbtk stub expected once, got {len(lines)}")
            tokens = lines[0].split()
            check(("-f" in tokens) == expect_flags, f"gtdbtk -f mismatch ({label}): {tokens}")
            check(("--place_species" in tokens) == expect_flags,
                  f"gtdbtk --place_species mismatch ({label}): {tokens}")
            check((root / "results/Taxonomy/GTDB-Tk/SPAdes/MetaBAT2/S1").is_dir(),
                  "gtdbtk output dir missing")
            check(list((root / "intermediates/binning/gtdbtk/summaries/SPAdes-MetaBAT2-S1").glob("*.summary.tsv")),
                  "gtdbtk summary missing")
            check((root / "intermediates/binning/gtdbtk/discarded/SPAdes-MetaBAT2-S1.txt").exists(),
                  "gtdbtk discarded file missing")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_prokka_knobs():
    off = shell_for(default_shells(), "prokka_spades_metabat2")
    on, _ = all_on_shells()
    on_shell = shell_for(on, "prokka_spades_metabat2")
    for shell, expect_flags, label in [(off, False, "off"), (on_shell, True, "on")]:
        tmp = tempfile.mkdtemp(prefix="oxo-prokka-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"prokka {label} failed: {p.stderr}")
            lines = [ln for ln in (root / "stub_args.txt").read_text().splitlines()
                     if ln.startswith("prokka ")]
            check(len(lines) == 1, "prokka stub not called once")
            tokens = lines[0].split()
            check(("--compliant" in tokens) == expect_flags, f"prokka --compliant mismatch ({label}): {tokens}")
            check(("--fast" in tokens) == expect_flags, f"prokka --fast mismatch ({label}): {tokens}")
            if expect_flags:
                check("--centre" in tokens and tokens[tokens.index("--centre") + 1] == "TEST",
                      f"prokka --centre missing/wrong: {tokens}")
            out = root / "results/Annotation/Prokka/SPAdes"
            check(any(out.glob("SPAdes-MetaBAT2-S1.1.*")), "prokka outputs missing")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)



def test_prokka_failclosed():
    shell = shell_for(default_shells(), "prokka_spades_metabat2")
    for mode, label in [("fail_after_output", "tool failure"), ("missing_gff", "missing GFF"),
                        ("fail_no_output", "no output")]:
        tmp = tempfile.mkdtemp(prefix="oxo-prokka-fail-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            write_file(root, "results/Annotation/Prokka/SPAdes/SPAdes-MetaBAT2-S1.old.gff", "old")
            p = run_shell(shell, root, {"PROKKA_STUB_MODE": mode})
            check(p.returncode != 0, f"prokka {label} was masked")
            check(not (root / "results/Annotation/Prokka/SPAdes/SPAdes-MetaBAT2-S1.1.gff").exists(),
                  f"prokka {label} left new output")
            check(not (root / "results/Annotation/Prokka/SPAdes/SPAdes-MetaBAT2-S1.old.gff").exists(),
                  f"prokka {label} left stale output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_gtdbtk_failclosed():
    shell = shell_for(default_shells(), "gtdbtk_spades_metabat2")
    for mode, label in [("fail_after_output", "tool failure"), ("missing_summary", "missing summary"),
                        ("fail_no_output", "no output")]:
        tmp = tempfile.mkdtemp(prefix="oxo-gtdbtk-fail-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file(root, "intermediates/gtdbtk_db/database/metadata/metadata.txt", "VERSION_DATA=test\n")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c2\nTTTT\n")
            write_file(root, "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined-S1/S1-auto-busco.batch_summary.txt",
                       "Input_file\tComplete\tDuplicated\nSPAdes-MetaBAT2-S1.1.fa\t95.0\t1.0\n")
            write_file(root, "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined_unbinned-S1/S1-auto-busco.batch_summary.txt",
                       "Input_file\tComplete\tDuplicated\n")
            write_file(root, "intermediates/binning/gtdbtk/summaries/SPAdes-MetaBAT2-S1/stale.summary.tsv", "old")
            write_file(root, "intermediates/binning/gtdbtk/discarded/SPAdes-MetaBAT2-S1.txt", "old")
            write_file(root, "results/Taxonomy/GTDB-Tk/SPAdes/MetaBAT2/S1/stale/old.txt", "old")
            p = run_shell(shell, root, {"GTDBTK_STUB_MODE": mode})
            check(p.returncode != 0, f"gtdbtk {label} was masked")
            check(not (root / "intermediates/binning/gtdbtk/summaries/SPAdes-MetaBAT2-S1").exists(),
                  f"gtdbtk {label} left summaries")
            check(not (root / "intermediates/binning/gtdbtk/discarded/SPAdes-MetaBAT2-S1.txt").exists(),
                  f"gtdbtk {label} left discarded file")
            check(not (root / "results/Taxonomy/GTDB-Tk/SPAdes/MetaBAT2/S1/stale").exists(),
                  f"gtdbtk {label} left stale taxonomy output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def test_cohort_guard():
    shells = default_shells()
    guard = shell_for(shells, "cohort_samples_guard")
    tmp = tempfile.mkdtemp(prefix="oxo-guard-")
    try:
        root = make_workdir(tmp, with_scripts=False)
        p = run_shell(guard, root)
        check(p.returncode != 0, "cohort guard did not fail closed")
        check("not supported in default paired-end mode" in p.stderr, f"guard message missing: {p.stderr}")
        check(not (root / "intermediates/binning/cohort_guard.ok").exists(), "guard created output")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    def dryrun(cwd):
        p = subprocess.run([OXO, "dry-run", "main.oxoflow", "--samples", "first:1"],
                           cwd=str(cwd), text=True, capture_output=True, timeout=120)
        check(p.returncode == 0, f"dry-run failed in {cwd}: {p.stderr[-2000:]}")
        return p.stdout + p.stderr

    out_default = dryrun(REPO)
    default_guard_lines = [ln for ln in out_default.splitlines() if "cohort_samples_guard" in ln]
    check(default_guard_lines and all("[skip" in ln for ln in default_guard_lines),
          f"default plan did not skip cohort_samples_guard: {default_guard_lines}")
    check("Plan: would run: 134" in out_default, "default plan rule count changed")
    bad_tmp = tempfile.mkdtemp(prefix="oxo-cohort-bad-")
    TEMP_ROOTS.append(bad_tmp)
    bad_root = make_variant(bad_tmp, [('cohort_samples = "S1 S2"', 'cohort_samples = "S3 S4"')])
    out_bad = dryrun(bad_root)
    bad_guard_lines = [ln for ln in out_bad.splitlines()
                       if "cohort_samples_guard" in ln and '[run' in ln]
    check(bad_guard_lines, "invalid cohort_samples did not schedule cohort_samples_guard")
    check("bowtie2_align_spades_cohort_S1" in out_bad, "align rule missing in invalid-cohort plan")


def test_sheet_align_pe_single():
    tmp = tempfile.mkdtemp(prefix="oxo-sheet-")
    TEMP_ROOTS.append(tmp)
    root = make_variant(tmp, [
        ('reads_sheet = ""', 'reads_sheet = "test/fixtures/reads_sheet.tsv"'),
        ('samples = ["S1", "S2"]', 'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
    ])
    # `oxo-flow debug` cannot evaluate metadata-gated `when` conditions; simplify
    # only that gate on a temporary copy so the unchanged sheet shell renders.
    mod = root / "modules/03_binning_prep.oxoflow"
    text = mod.read_text()
    old_when = """when = "config.reads_sheet != '' && ({meta.reads_2} != '' || {meta.reads_layout} == 'interleaved' || {meta.reads_1} == '')" """ .strip()
    new_when = """when = "config.reads_sheet != ''" """ .strip()
    assert old_when in text, "sheet when condition not found"
    text = text.replace(old_when, new_when, 1)
    mod.unlink(); mod.write_text(text)
    shells = render_shells("main.oxoflow", cwd=root, rule="bowtie2_align_spades_sheet")
    shell = shell_for(shells, "bowtie2_align_spades_sheet", "S1")
    work = tempfile.mkdtemp(prefix="oxo-sheet-run-")
    try:
        wroot = make_workdir(work)
        stubs.install_bowtie2_samtools(wroot / "stubs")
        write_file(wroot, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.1.bt2", "idx")
        write_file(wroot, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.rev.1.bt2", "idx")
        write_file_gz(wroot, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
        write_file_gz(wroot, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz", "@r\nTGCA\n+\nIIII\n")
        # Cohort member S2 has only R1 -> exercises the single-read (-U) branch.
        write_file_gz(wroot, "intermediates/QC_shortreads/remove_phix/S2_run1_phix_removed_1.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
        p = run_shell(shell, wroot)
        check(p.returncode == 0, f"sheet align PE/single failed: {p.stderr}")
        args = [ln for ln in (wroot / "stub_args.txt").read_text().splitlines() if ln.startswith("bowtie2 ")]
        check(len(args) == 2, f"expected 2 bowtie2 calls, got {len(args)}")
        check(any(" -1 " in (" " + a + " ") for a in args), "PE -1/-2 branch not invoked")
        check(any(" -U " in (" " + a + " ") for a in args), "single-read -U branch not invoked")
        for s in ("S1", "S2"):
            bam = wroot / f"intermediates/binning/alignments/SPAdes/SPAdes-S1-{s}.bam"
            check(bam.exists() and bam.stat().st_size > 0, f"sheet bam {s} missing")
        check((wroot / "results/Assembly/SPAdes/QC/S1/SPAdes-S1.bowtie2.log").stat().st_size > 0,
              "sheet own log missing")
        assert_clean_tmp(wroot)
    finally:
        shutil.rmtree(work, ignore_errors=True)


# --------------------------------------------------------------------------
# Mutation / revert-sensitivity checks
# --------------------------------------------------------------------------
def _mutated(module, rule, old, new, render_rule, sample="S1"):
    tmp = tempfile.mkdtemp(prefix="oxo-mut-")
    TEMP_ROOTS.append(tmp)
    root = clone_repo(Path(tmp) / "repo")
    mutate_rule_shell(root / module, rule, old, new)
    shells = render_shells("main.oxoflow", cwd=root, rule=render_rule)
    return shell_for(shells, render_rule, sample), root


def _setup_metabat2(tmp):
    root = make_workdir(tmp)
    stubs.install_timeout_and_bgzip(root / "stubs")
    stubs.install_metabat2(root / "stubs")
    write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\n" + "ACGT" * 600 + "\n")
    write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz", "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\n")
    return root


def test_mutations():
    fixed_metabat2 = shell_for(default_shells(), "metabat2_spades")
    mut_metabat2, _ = _mutated("modules/04_binning.oxoflow", "metabat2_spades",
                               "set -euo pipefail", "# MUTATED strict shell", "metabat2_spades")
    for label, shell, expect_fail in [("fixed", fixed_metabat2, True), ("mutant", mut_metabat2, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mb2-")
        try:
            root = _setup_metabat2(tmp)
            p = run_shell(shell, root, {"METABAT2_STUB_MODE": "fail_after_output"})
            if expect_fail:
                check(p.returncode != 0, "fixed metabat2 did not fail on stub failure")
            else:
                check(p.returncode == 0, "metabat2 strict-shell mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_bw = shell_for(default_shells(), "bowtie2_align_spades")
    mut_bw, _ = _mutated("modules/03_binning_prep.oxoflow", "bowtie2_align_spades",
                         "set -euo pipefail", "set -eu", "bowtie2_align_spades")
    for label, shell, expect_fail in [("fixed", fixed_bw, True), ("mutant", mut_bw, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-bw-")
        try:
            root = make_workdir(tmp)
            stubs.install_bowtie2_samtools(root / "stubs")
            write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.1.bt2", "idx")
            write_file(root, "intermediates/binning/assembly_index/SPAdes/SPAdes-S1.rev.1.bt2", "idx")
            for s in ("S1", "S2"):
                for mate in ("1", "2"):
                    write_file_gz(root, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_{mate}.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
            p = run_shell(shell, root, {"BOWTIE2_FAIL_ON": "S2_run1_phix_removed_1"})
            if expect_fail:
                check(p.returncode != 0, "fixed bowtie2 did not fail on pipe failure")
            else:
                check(p.returncode == 0, "bowtie2 pipefail mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_pr = shell_for(default_shells(), "prodigal_spades")
    mut_pr, _ = _mutated("modules/02_assembly.oxoflow", "prodigal_spades",
                         "set -euo pipefail", "# MUTATED strict shell", "prodigal_spades")
    for label, shell, expect_fail in [("fixed", fixed_pr, True), ("mutant", mut_pr, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-pr-")
        try:
            root = make_workdir(tmp)
            stubs.install_prodigal(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
            p = run_shell(shell, root, {"PRODIGAL_STUB_MODE": "fail_after_output"})
            if expect_fail:
                check(p.returncode != 0, "fixed prodigal did not fail on stub failure")
            else:
                check(p.returncode == 0, "prodigal strict-shell mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_cb = shell_for(default_shells(), "comebin_spades")
    mut_cb, _ = _mutated("modules/04_binning.oxoflow", "comebin_spades",
                         "set -euo pipefail", "# MUTATED strict shell", "comebin_spades")
    for label, shell, expect_fail in [("fixed", fixed_cb, True), ("mutant", mut_cb, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-cb-")
        try:
            root = make_workdir(tmp)
            stubs.install_comebin(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
            write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam1")
            p = run_shell(shell, root, {"COMEBIN_STUB_MODE": "fail_after_output"})
            if expect_fail:
                check(p.returncode != 0, "fixed comebin did not fail on stub failure")
            else:
                check(p.returncode == 0, "comebin strict-shell mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_mx = shell_for(default_shells(), "maxbin2_spades")
    mut_mx, _ = _mutated("modules/04_binning.oxoflow", "maxbin2_spades",
                         "set -euo pipefail", "# MUTATED strict shell", "maxbin2_spades")
    for label, shell, expect_fail in [("fixed", fixed_mx, True), ("mutant", mut_mx, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mx-")
        try:
            root = make_workdir(tmp)
            stubs.install_maxbin2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
            write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund", "c1\t5\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": "fail_after_output"})
            if expect_fail:
                check(p.returncode != 0, "fixed maxbin2 did not fail on stub failure")
            else:
                check(p.returncode == 0, "maxbin2 strict-shell mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_bus = shell_for(default_shells(), "busco_spades_metabat2")
    mut_bus, _ = _mutated("modules/05_binqc.oxoflow", "busco_spades_metabat2",
                          'trap \'rm -rf "$scratch"\' EXIT', '# MUTATED no trap', "busco_spades_metabat2")
    for label, shell, expect_clean in [("fixed", fixed_bus, True), ("mutant", mut_bus, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-busco-")
        try:
            root = make_workdir(tmp)
            stubs.install_busco(root / "stubs")
            (root / "augustus").mkdir()
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            p = run_shell(shell, root, {"AUGUSTUS_CONFIG_PATH": root / "augustus"})
            check(p.returncode == 0, f"{label} busco failed: {p.stderr}")
            leftovers = list((root / "tmp").iterdir())
            if expect_clean:
                check(not leftovers, "fixed busco left scratch")
            else:
                check(bool(leftovers), "busco scratch-trap mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_guard = shell_for(default_shells(), "cohort_samples_guard")
    mut_guard, _ = _mutated("modules/03_binning_prep.oxoflow", "cohort_samples_guard",
                            "exit 1", "exit 0", "cohort_samples_guard")
    gtmp1 = tempfile.mkdtemp(prefix="oxo-mut-guard-")
    gtmp2 = tempfile.mkdtemp(prefix="oxo-mut-guard-")
    TEMP_ROOTS.extend([gtmp1, gtmp2])
    check(run_shell(fixed_guard, make_workdir(gtmp1, with_scripts=False)).returncode != 0,
          "fixed guard did not fail")
    check(run_shell(mut_guard, make_workdir(gtmp2, with_scripts=False)).returncode == 0,
          "guard exit mutation was not caught")


GATED_REPLACEMENTS = [
    ("run_checkm = false", "run_checkm = true"),
    ("run_checkm2 = false", "run_checkm2 = true"),
    ("run_gunc = false", "run_gunc = true"),
    ('checkm2_db = ""', 'checkm2_db = "dummy.dmnd"'),
    ('gunc_db = ""', 'gunc_db = "dummy.dmnd"'),
]
_GATED = None
_GATED_ROOT = None


def gated_shells():
    global _GATED, _GATED_ROOT
    if _GATED is None:
        tmp = tempfile.mkdtemp(prefix="oxo-mag-gated-")
        TEMP_ROOTS.append(tmp)
        _GATED_ROOT = make_variant(tmp, GATED_REPLACEMENTS)
        _GATED = render_shells("main.oxoflow", cwd=_GATED_ROOT)
    return _GATED


def _bin_inputs(root):
    write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
    write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c2\nTTTT\n")


P1 = "SPAdes-MetaBAT2-unclassified-unrefined-S1"
P2 = "SPAdes-MetaBAT2-unclassified-unrefined_unbinned-S1"


def test_gated_binqc_branches():
    shells = gated_shells()
    # ---------------- CheckM lineage_wf + qa ----------------
    lw = shell_for(shells, "checkm_lineagewf_spades_metabat2")
    qa = shell_for(shells, "checkm_qa_spades_metabat2")
    check("set -euo pipefail" in lw and "set -euo pipefail" in qa, "CheckM shells not strict")
    tmp = tempfile.mkdtemp(prefix="oxo-checkm-ok-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm(root / "stubs")
        _bin_inputs(root)
        p = run_shell(lw, root)
        check(p.returncode == 0, f"checkm lineagewf failed: {p.stderr}")
        for pref in (P1, P2):
            d = root / f"results/GenomeBinning/QC/CheckM/{pref}_wf"
            check((d / "lineage.ms").stat().st_size > 0, f"checkm lineage.ms missing {pref}")
            check((root / f"results/GenomeBinning/QC/CheckM/{pref}_wf.tsv").stat().st_size > 0,
                  f"checkm tsv missing {pref}")
        assert_clean_tmp(root)
        p = run_shell(qa, root)
        check(p.returncode == 0, f"checkm qa failed: {p.stderr}")
        for pref in (P1, P2):
            check((root / f"results/GenomeBinning/QC/CheckM/{pref}_qa.txt").stat().st_size > 0,
                  f"checkm qa table missing {pref}")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    tmp = tempfile.mkdtemp(prefix="oxo-checkm-fail-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm(root / "stubs")
        _bin_inputs(root)
        write_file(root, f"results/GenomeBinning/QC/CheckM/{P1}_wf/stale.txt", "old")
        p = run_shell(lw, root, {"CHECKM_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, "checkm lineagewf failure was masked")
        check(not (root / f"results/GenomeBinning/QC/CheckM/{P1}_wf").exists(),
              "checkm lineagewf failure left output")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    tmp2 = tempfile.mkdtemp(prefix="oxo-checkm-qafail-")
    try:
        root2 = make_workdir(tmp2)
        stubs.install_checkm(root2 / "stubs")
        _bin_inputs(root2)
        p0 = run_shell(lw, root2)
        check(p0.returncode == 0, "checkm qa-failure setup lineagewf failed")
        p = run_shell(qa, root2, {"CHECKM_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, "checkm qa failure was masked")
        for pref in (P1, P2):
            check(not (root2 / f"results/GenomeBinning/QC/CheckM/{pref}_qa.txt").exists(),
                  "checkm qa failure left output")
        assert_clean_tmp(root2)
    finally:
        shutil.rmtree(tmp2, ignore_errors=True)

    # CheckM verified zero-input path
    tmp = tempfile.mkdtemp(prefix="oxo-checkm-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm(root / "stubs")
        p = run_shell(lw, root, {"CHECKM_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"checkm zero-input lineagewf failed: {p.stderr}")
        for pref in (P1, P2):
            check((root / f"results/GenomeBinning/QC/CheckM/{pref}_wf").is_dir(),
                  "checkm zero-input wf dir missing")
            check((root / f"results/GenomeBinning/QC/CheckM/{pref}_wf.tsv").stat().st_size == 0,
                  "checkm zero-input tsv should be empty")
        p = run_shell(qa, root, {"CHECKM_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"checkm zero-input qa failed: {p.stderr}")
        for pref in (P1, P2):
            check((root / f"results/GenomeBinning/QC/CheckM/{pref}_qa.txt").stat().st_size == 0,
                  "checkm zero-input qa should be empty")
        check(not (root / "stub_args.txt").exists(), "checkm invoked for zero-bin groups")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- CheckM2 ----------------
    c2 = shell_for(shells, "checkm2_spades_metabat2")
    check("set -euo pipefail" in c2, "CheckM2 shell not strict")
    for mode, expect_ok in [("success", True), ("fail_after_output", False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-checkm2-")
        try:
            root = make_workdir(tmp)
            stubs.install_checkm2(root / "stubs")
            _bin_inputs(root)
            p = run_shell(c2, root, {"CHECKM2_STUB_MODE": mode})
            if expect_ok:
                check(p.returncode == 0, f"checkm2 normal failed: {p.stderr}")
                for pref in (P1, P2):
                    f = root / f"results/GenomeBinning/QC/CheckM2/{pref}_checkm2_report.tsv"
                    check(f.stat().st_size > 0, "checkm2 report missing")
            else:
                check(p.returncode != 0, "checkm2 failure was masked")
                check(not (root / "results/GenomeBinning/QC/CheckM2").exists()
                      or not list((root / "results/GenomeBinning/QC/CheckM2").glob("*")),
                      "checkm2 failure left reports")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    tmp = tempfile.mkdtemp(prefix="oxo-checkm2-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm2(root / "stubs")
        p = run_shell(c2, root, {"CHECKM2_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"checkm2 zero-input failed: {p.stderr}")
        for pref in (P1, P2):
            f = root / f"results/GenomeBinning/QC/CheckM2/{pref}_checkm2_report.tsv"
            check(f.exists() and f.stat().st_size == 0, "checkm2 zero-input report should be empty")
        check(not (root / "stub_args.txt").exists(), "checkm2 invoked for zero-bin groups")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- GUNC run ----------------
    gr = shell_for(shells, "gunc_spades_metabat2")
    check("set -euo pipefail" in gr, "GUNC shell not strict")
    for mode, expect_ok, label in [("success", True, "normal"),
                                   ("no_all_levels", True, "optional all_levels"),
                                   ("fail_after_output", False, "failure")]:
        tmp = tempfile.mkdtemp(prefix="oxo-gunc-")
        try:
            root = make_workdir(tmp)
            stubs.install_gunc(root / "stubs")
            _bin_inputs(root)
            p = run_shell(gr, root, {"GUNC_STUB_MODE": mode})
            if expect_ok:
                check(p.returncode == 0, f"gunc {label} failed: {p.stderr}")
                for pref in (P1, P2):
                    d = root / f"results/GenomeBinning/QC/GUNC/raw/{pref}"
                    mc = d / f"{pref}_maxCSS_level.tsv"
                    al = d / f"{pref}_all_levels.tsv"
                    check(mc.stat().st_size > 0, f"gunc {label} maxCSS missing")
                    check(al.exists(), f"gunc {label} all_levels missing")
                    if mode == "no_all_levels":
                        check(al.stat().st_size == 0, "gunc optional all_levels should be empty")
                    else:
                        check(al.stat().st_size > 0, "gunc all_levels missing")
            else:
                check(p.returncode != 0, "gunc failure was masked")
                check(not (root / "results/GenomeBinning/QC/GUNC/raw").exists()
                      or not list((root / "results/GenomeBinning/QC/GUNC/raw").glob("*")),
                      "gunc failure left outputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    tmp = tempfile.mkdtemp(prefix="oxo-gunc-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_gunc(root / "stubs")
        p = run_shell(gr, root, {"GUNC_STUB_MODE": "forbid"})
        check(p.returncode == 0, f"gunc zero-input failed: {p.stderr}")
        for pref in (P1, P2):
            d = root / f"results/GenomeBinning/QC/GUNC/raw/{pref}"
            check((d / f"{pref}_maxCSS_level.tsv").stat().st_size == 0,
                  "gunc zero-input maxCSS should be empty")
            check((d / f"{pref}_all_levels.tsv").stat().st_size == 0,
                  "gunc zero-input all_levels should be empty")
        check(not (root / "stub_args.txt").exists(), "gunc invoked for zero-bin groups")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- GUNC merge_checkm ----------------
    gm = shell_for(shells, "gunc_mergecheckm_spades_metabat2")
    check("set -euo pipefail" in gm, "GUNC merge_checkm shell not strict")

    def setup_merge(root, g1, g2, c1, c2):
        write_file(root, f"results/GenomeBinning/QC/GUNC/raw/{P1}/{P1}_maxCSS_level.tsv", g1)
        write_file(root, f"results/GenomeBinning/QC/GUNC/raw/{P2}/{P2}_maxCSS_level.tsv", g2)
        write_file(root, f"results/GenomeBinning/QC/CheckM/{P1}_qa.txt", c1)
        write_file(root, f"results/GenomeBinning/QC/CheckM/{P2}_qa.txt", c2)

    tmp = tempfile.mkdtemp(prefix="oxo-gunc-merge-")
    try:
        root = make_workdir(tmp)
        stubs.install_gunc(root / "stubs")
        setup_merge(root, "g\n", "g\n", "c\n", "c\n")
        p = run_shell(gm, root)
        check(p.returncode == 0, f"gunc merge normal failed: {p.stderr}")
        for pref in (P1, P2):
            f = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{pref}/gunc_merge_checkm.tsv"
            check(f.stat().st_size > 0, "gunc merge output missing")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for g1, g2, c1, c2, mode, expect_ok, label in [
        ("", "", "", "", "forbid", True, "zero-bin"),
        ("g\n", "", "c\n", "", "forbid", False, "mismatched empty input"),
        ("g\n", "g\n", "c\n", "c\n", "fail_after_output", False, "tool failure"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-gunc-merge-fail-")
        try:
            root = make_workdir(tmp)
            stubs.install_gunc(root / "stubs")
            setup_merge(root, g1, g2, c1, c2)
            p = run_shell(gm, root, {"GUNC_STUB_MODE": mode})
            if expect_ok:
                check(p.returncode == 0, f"gunc merge {label} failed: {p.stderr}")
                for pref in (P1, P2):
                    f = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{pref}/gunc_merge_checkm.tsv"
                    check(f.exists() and f.stat().st_size == 0,
                          f"gunc merge {label} output should be empty")
            else:
                check(p.returncode != 0, f"gunc merge {label} was masked")
                check(not (root / "results/GenomeBinning/QC/GUNC/checkmmerged").exists()
                      or not list((root / "results/GenomeBinning/QC/GUNC/checkmmerged").glob("*")),
                      f"gunc merge {label} left outputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)



TESTS = [
    test_render_syntax_and_contracts,
    test_concoct_knob,
    test_shortread_percentidentity,
    test_gtdbtk_knobs,
    test_prokka_knobs,
    test_prokka_failclosed,
    test_gtdbtk_failclosed,
    test_gated_binqc_branches,
    test_cohort_guard,
    test_sheet_align_pe_single,
    test_mutations,
]


def main():
    failures = []
    try:
        for fn in TESTS:
            try:
                fn()
                print(f"PASS {fn.__name__}")
            except Exception as exc:
                failures.append((fn.__name__, exc))
                print(f"FAIL {fn.__name__}: {exc}")
    finally:
        for d in TEMP_ROOTS:
            shutil.rmtree(d, ignore_errors=True)
    if failures:
        print(f"\n{len(failures)} knob/branch/mutation test group(s) failed")
        return 1
    print("\nAll knob, branch and mutation tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

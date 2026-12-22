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
_GTDBTK = None
_GTDBTK_ROOT = None

KNOB_REPLACEMENTS = [
    ("bin_concoct_donotconcatlast = false", "bin_concoct_donotconcatlast = true"),
    ('shortread_percentidentity = ""', 'shortread_percentidentity = "0.95"'),
    ("gtdbtk_use_full_tree = false", "gtdbtk_use_full_tree = true"),
    ("gtdbtk_place_species = false", "gtdbtk_place_species = true"),
    ("prokka_with_compliance = false", "prokka_with_compliance = true"),
    ('prokka_compliance_centre = ""', 'prokka_compliance_centre = "TEST"'),
    ("prokka_fast_mode = false", "prokka_fast_mode = true"),
    ('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n'),
    ("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n"),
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


def gtdbtk_shells():
    global _GTDBTK, _GTDBTK_ROOT
    if _GTDBTK is None:
        tmp = tempfile.mkdtemp(prefix="oxo-mag-gtdbtk-")
        TEMP_ROOTS.append(tmp)
        _GTDBTK_ROOT = make_variant(tmp, [
            ('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n'),
            ("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n"),
        ])
        _GTDBTK = render_shells("main.oxoflow", cwd=_GTDBTK_ROOT)
    return _GTDBTK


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
    all_shells = [("default", default_shells()), ("all-on", all_on_shells()[0]),
                  ("gtdbtk", gtdbtk_shells()), ("gated", gated_shells())]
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
        if r["name"].startswith(("prokka_", "gtdbtk_")):
            check(r["shell"].startswith("set -euo pipefail\n"), f"{r['name']} not strict")
    # Previously-unused config knobs are referenced in module shells/conditions.
    module_text = "\n".join(p.read_text() for p in (REPO / "modules").glob("*.oxoflow"))
    for key in ("bin_concoct_donotconcatlast", "shortread_percentidentity",
                "gtdbtk_use_full_tree", "gtdbtk_place_species",
                "prokka_with_compliance", "prokka_compliance_centre", "prokka_fast_mode"):
        check(f"config.{key}" in module_text, f"config knob {key} is unreferenced")
    # Anchor wired knobs to actual non-comment command lines in rendered shells.
    def code_lines(shell):
        return "\n".join(ln for ln in shell.splitlines() if not ln.lstrip().startswith("#"))
    all_on = all_on_shells()[0]
    checks = [
        ("concoct_cutup_spades", default_shells(), ["cut_up_fasta.py", "$merge_last_args"], '[ "false" != "true" ]'),
        ("concoct_cutup_spades", all_on, ["cut_up_fasta.py", "$merge_last_args"], '[ "true" != "true" ]'),
        ("depths_spades", default_shells(), ["jgi_summarize_bam_contig_depths", "$pi_args"], '[ -n "" ]'),
        ("depths_spades", all_on, ["jgi_summarize_bam_contig_depths", "$pi_args"], '[ -n "0.95" ]'),
        ("gtdbtk_spades_metabat2", gtdbtk_shells(), ["gtdbtk classify_wf", "$full_tree_flag", "$place_species_flag"], '[ "false" = "true" ]'),
        ("gtdbtk_spades_metabat2", all_on, ["gtdbtk classify_wf", "$full_tree_flag", "$place_species_flag"], '[ "true" = "true" ]'),
        ("prokka_spades_metabat2", default_shells(), ["prokka --metagenome $prokka_args"], 'prokka_args=""'),
        ("prokka_spades_metabat2", all_on, ["prokka --metagenome $prokka_args"], 'prokka_args="--compliant"'),
        ("cohort_samples_guard", default_shells(), ["not supported in default paired-end mode", "exit 1"], None),
        ("prokka_compliance_guard", default_shells(), ["Invalid parameter combination", "exit 1"], None),
    ]
    for rule, shells, needles, cond in checks:
        code = code_lines(shell_for(shells, rule))
        for needle in needles:
            check(needle in code, f"{rule} rendered command line lacks {needle!r}")
        if cond is not None:
            check(cond in code, f"{rule} rendered command line lacks knob condition {cond!r}")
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

    # Verified zero-contig input: cut_up_fasta.py exits 0 with empty artifacts.
    for shell, label in [(off, "off"), (on_shell, "on")]:
        tmp = tempfile.mkdtemp(prefix="oxo-concoct-zero-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", "")
            write_file(root, "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.zero_bins.txt", "stale\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"concoct cutup zero-contig {label} failed: {p.stderr}")
            fasta = root / "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.fasta"
            bed = root / "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.bed"
            check(fasta.exists() and fasta.stat().st_size == 0, f"concoct cutup zero fasta wrong ({label})")
            check(bed.exists() and bed.stat().st_size == 0, f"concoct cutup zero bed wrong ({label})")
            marker = root / "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.zero_bins.txt"
            check(marker.exists() and "0 contigs" in marker.read_text() and "stale" not in marker.read_text(),
                  f"concoct cutup zero marker missing/not refreshed ({label})")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Non-empty outputs for a zero-contig input, and empty outputs for a
    # non-empty input, are failures and must not publish artifacts.
    for content, mode, label in [
        ("", "force_output", "zero-input-nonempty-output"),
        (">c1\nACGTACGT\n", "empty_output", "nonempty-input-empty-output"),
    ]:
        tmp = tempfile.mkdtemp(prefix="oxo-concoct-bad-")
        try:
            root = make_workdir(tmp)
            stubs.install_knob_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", content)
            p = run_shell(off, root, {"CUTUP_STUB_MODE": mode})
            check(p.returncode != 0, f"concoct cutup {label} was masked as success")
            for name in ("SPAdes-CONCOCT-S1.fasta", "SPAdes-CONCOCT-S1.bed", "SPAdes-CONCOCT-S1.zero_bins.txt"):
                check(not (root / "intermediates/binning/concoct/S1" / name).exists(),
                      f"concoct cutup {label} published {name}")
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
    off = shell_for(gtdbtk_shells(), "gtdbtk_spades_metabat2")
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



def test_prokka_compliance_requires_centre():
    # Upstream errors when compliance mode is on without a centre.
    tmp = tempfile.mkdtemp(prefix="oxo-prokka-nocentre-")
    TEMP_ROOTS.append(tmp)
    root = make_variant(tmp, [
        ("prokka_with_compliance = false", "prokka_with_compliance = true"),
    ])
    shells = render_shells("main.oxoflow", cwd=root)
    shell = shell_for(shells, "prokka_spades_metabat2")
    code = "\n".join(ln for ln in shell.splitlines() if not ln.lstrip().startswith("#"))
    check("prokka_compliance_centre" in code and "Invalid parameter combination" in code,
          "prokka shell lacks inline compliance-centre fail-fast")
    # Dry-run gating: guard scheduled in invalid config, skipped in default.
    def dryrun(cwd):
        p = subprocess.run([OXO, "dry-run", "main.oxoflow", "--samples", "first:1"],
                           cwd=str(cwd), text=True, capture_output=True, timeout=120)
        check(p.returncode == 0, f"dry-run failed in {cwd}: {p.stderr[-2000:]}")
        return p.stdout + p.stderr
    out_bad = dryrun(root)
    bad_lines = [ln for ln in out_bad.splitlines()
                 if "prokka_compliance_guard" in ln and "[run" in ln]
    check(bad_lines, "invalid prokka compliance config did not schedule prokka_compliance_guard")
    out_default = dryrun(REPO)
    def_lines = [ln for ln in out_default.splitlines()
                 if "prokka_compliance_guard" in ln and "[skip" in ln]
    check(def_lines, f"default plan did not skip prokka_compliance_guard: {out_default[-2000:]}")
    # Executed shell must fail before invoking prokka and publish nothing.
    work = tempfile.mkdtemp(prefix="oxo-prokka-nocentre-run-")
    try:
        wroot = make_workdir(work)
        stubs.install_knob_stubs(wroot / "stubs")
        write_file_gz(wroot, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
        write_file(wroot, "results/Annotation/Prokka/SPAdes/SPAdes-MetaBAT2-S1.old.gff", "old")
        p = run_shell(shell, wroot)
        check(p.returncode != 0, "prokka compliance without centre did not fail")
        check("Invalid parameter combination" in p.stderr and "prokka_compliance_centre" in p.stderr,
              f"prokka compliance-centre error message wrong: {p.stderr}")
        check(not (wroot / "stub_args.txt").exists(), "prokka tool invoked despite compliance-centre error")
        check(not (wroot / "results/Annotation/Prokka/SPAdes/SPAdes-MetaBAT2-S1.old.gff").exists(),
              "prokka compliance-centre failure did not clear stale output")
        assert_clean_tmp(wroot)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def test_gtdbtk_summary_and_dbprep():
    # ---------------- gtdbtk_summary (N3) ----------------
    shells = default_shells()
    summary = shell_for(shells, "gtdbtk_summary")
    check(summary.startswith("set -euo pipefail\n"), "gtdbtk_summary not strict")
    out_rel = "results/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv"

    def setup_summary(tmp, with_inputs=True):
        root = make_workdir(tmp)
        stubs.install_concat_ale_summary_stubs(root / "stubs")
        write_file(root, out_rel, "old-summary\n")
        if with_inputs:
            write_file(root,
                       "intermediates/binning/gtdbtk/summaries/SPAdes-MetaBAT2-S1/SPAdes-MetaBAT2-unclassified-unrefined-S1.summary.tsv",
                       "user_genome\tclassification\tclosest_genome_ani\nbin1\td__Bacteria\t95.5\n")
            write_file(root, "intermediates/binning/gtdbtk/discarded/SPAdes-MetaBAT2-S1.txt",
                       "discarded_bin.fa\n")
        return root

    for mode, expect_ok, label in [("success", True, "normal"),
                                   ("fail_after_output", False, "partial tool failure"),
                                   ("empty_output", False, "empty output"),
                                   ("fail_no_output", False, "no output")]:
        tmp = tempfile.mkdtemp(prefix="oxo-gtdbtk-summary-")
        try:
            root = setup_summary(tmp)
            p = run_shell(summary, root, {"SUMMARY_PY_MODE": mode})
            out = root / out_rel
            if expect_ok:
                check(p.returncode == 0, f"gtdbtk_summary {label} failed: {p.stderr}")
                text = out.read_text()
                check(out.stat().st_size > 0 and "95.5" in text and "bin1.fa" in text,
                      "gtdbtk_summary numeric/row assertion failed")
                check("old-summary" not in text, "gtdbtk_summary stale output not cleared")
                argsline = next(ln for ln in (root / "stub_args.txt").read_text().splitlines()
                                if ln.startswith("python summary_gtdbtk.py"))
                check("-x gz" in argsline and "-s " in argsline and "-d " in argsline,
                      f"gtdbtk_summary args missing: {argsline}")
                check("--out gtdbtk_summary.tsv" in argsline, "summary script did not target scratch temp")
            else:
                check(p.returncode != 0, f"gtdbtk_summary {label} was masked")
                check(not out.exists(), f"gtdbtk_summary {label} left public output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    tmp = tempfile.mkdtemp(prefix="oxo-gtdbtk-summary-zero-")
    try:
        root = setup_summary(tmp, with_inputs=False)
        p = run_shell(summary, root, {"SUMMARY_PY_MODE": "forbid"})
        check(p.returncode == 0, f"gtdbtk_summary zero-input failed: {p.stderr}")
        out = root / out_rel
        check(out.exists() and out.stat().st_size == 0, "gtdbtk_summary zero-input should be empty")
        check(not (root / "stub_args.txt").exists(), "summary script invoked with no inputs")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- gtdbtk_db_preparation (N3) ----------------
    for label, cfg_value, make_input, expect_ok, mode in [
        ("directory", "resources/gtdbtk_db_src", "dir", True, None),
        ("tarball", "resources/gtdbtk_db_src.tar.gz", "tar", True, None),
        ("corrupt tarball", "resources/gtdbtk_db_src.tar.gz", "corrupt", False, None),
        ("missing metadata", "resources/gtdbtk_db_src", "no_metadata", False, None),
        ("missing path", "resources/gtdbtk_db_src", "missing", False, None),
    ]:
        vtmp = tempfile.mkdtemp(prefix="oxo-gtdbtk-dbprep-var-")
        TEMP_ROOTS.append(vtmp)
        root_var = make_variant(vtmp, [('gtdb_db = ""', f'gtdb_db = "{cfg_value}"')])
        shells_v = render_shells("main.oxoflow", cwd=root_var, rule="gtdbtk_db_preparation")
        shell_v = shell_for(shells_v, "gtdbtk_db_preparation")
        work = tempfile.mkdtemp(prefix="oxo-gtdbtk-dbprep-run-")
        try:
            wroot = make_workdir(work)
            write_file(wroot, "intermediates/gtdbtk_db/database/stale/old.txt", "old")
            if make_input == "dir":
                write_file(wroot, f"{cfg_value}/metadata/metadata.txt", "VERSION_DATA=test\n")
                write_file(wroot, f"{cfg_value}/markers/a.txt", "marker\n")
            elif make_input == "tar":
                src = Path(wroot) / "tar_src" / "gtdb_root" / "metadata"
                src.mkdir(parents=True, exist_ok=True)
                (src / "metadata.txt").write_text("VERSION_DATA=test\n")
                tar_path = Path(wroot) / cfg_value
                tar_path.parent.mkdir(parents=True, exist_ok=True)
                subprocess.run(["tar", "-czf", str(tar_path), "-C", str(Path(wroot) / "tar_src"),
                                "gtdb_root"], check=True)
                shutil.rmtree(Path(wroot) / "tar_src")
            elif make_input == "corrupt":
                write_file(wroot, cfg_value, "not a gzip tar\n")
            elif make_input == "no_metadata":
                write_file(wroot, f"{cfg_value}/foo.txt", "no metadata\n")
            p = run_shell(shell_v, wroot)
            outdir = wroot / "intermediates/gtdbtk_db/database"
            if expect_ok:
                check(p.returncode == 0, f"gtdbtk_db_preparation {label} failed: {p.stderr}")
                check((outdir / "metadata/metadata.txt").stat().st_size > 0,
                      f"gtdbtk_db_preparation {label} metadata missing")
                check(not (outdir / "stale").exists(), "db_preparation stale output not cleared")
            else:
                check(p.returncode != 0, f"gtdbtk_db_preparation {label} was masked")
                check(not outdir.exists(), f"gtdbtk_db_preparation {label} published output")
            assert_clean_tmp(wroot)
        finally:
            shutil.rmtree(work, ignore_errors=True)

    # Empty config default shell fails fast before touching output.
    work = tempfile.mkdtemp(prefix="oxo-gtdbtk-dbprep-empty-")
    try:
        wroot = make_workdir(work)
        write_file(wroot, "intermediates/gtdbtk_db/database/stale/old.txt", "old")
        p = run_shell(shell_for(shells, "gtdbtk_db_preparation"), wroot)
        check(p.returncode != 0, "gtdbtk_db_preparation empty config did not fail")
        check("gtdb_db is empty" in p.stderr or "does not exist" in p.stderr,
              f"db_preparation empty-config message wrong: {p.stderr}")
        assert_clean_tmp(wroot)
    finally:
        shutil.rmtree(work, ignore_errors=True)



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
    shell = shell_for(gtdbtk_shells(), "gtdbtk_spades_metabat2")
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
    check("Plan: would run: 120" in out_default, "default plan rule count changed")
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
    old_when = """when = "config.reads_sheet != '' && ({meta.reads_1} == '' || {meta.reads_2} != '' || {meta.reads_layout} == 'interleaved') && {meta.lane_base} == ''" """ .strip()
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
def _mutated(module, rule, old, new, render_rule, sample="S1", replacements=None):
    tmp = tempfile.mkdtemp(prefix="oxo-mut-")
    TEMP_ROOTS.append(tmp)
    root = clone_repo(Path(tmp) / "repo")
    if replacements:
        main = root / "main.oxoflow"
        text = main.read_text()
        for a, b in replacements:
            assert a in text, f"mutation variant replacement not found: {a!r}"
            text = text.replace(a, b, 1)
        main.unlink()
        main.write_text(text)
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

    # MetaBAT2 2.17 must receive a FASTA file, not a directory (-i input_bins
    # loops in kseq_read forever); mutate the invocation to a directory.
    mut_mb2_dir, _ = _mutated(
        "modules/04_binning.oxoflow", "metabat2_spades",
        "-i assembly.fa", "-i .", "metabat2_spades")
    for label, shell, expect_fail in [("fixed", fixed_metabat2, True), ("mutant", mut_mb2_dir, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mb2dir-")
        try:
            root = _setup_metabat2(tmp)
            p = run_shell(shell, root)
            if expect_fail:
                check(p.returncode == 0, f"fixed metabat2 direct-file failed: {p.stderr}")
            else:
                check(p.returncode != 0, "metabat2 directory-input mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # MetaBAT2 zero-bin name-set accounting: a duplicate name replacing a
    # missing contig (same count) must fail.
    mut_mb2_acct, _ = _mutated(
        "modules/04_binning.oxoflow", "metabat2_spades",
        "cmp -s input_ids.txt accounted_ids.txt", "true",
        "metabat2_spades")

    def metabat2_acct_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mb2acct-")
        try:
            root = make_workdir(tmp)
            stubs.install_timeout_and_bgzip(root / "stubs")
            stubs.install_metabat2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                       ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
            write_file_gz(root, "intermediates/binning/depths/SPAdes-S1-depth.txt.gz",
                          "contigName\tcontigLen\ttotalAvgDepth\nc1\t2400\t5\nc2\t2400\t5\n")
            p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_duplicate"})
            return p.returncode, p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, err = metabat2_acct_scenario(fixed_metabat2)
    check(rc != 0, f"fixed metabat2 did not reject duplicate/missing contig names: rc={rc} {err}")
    rc, err = metabat2_acct_scenario(mut_mb2_acct)
    check(rc == 0, "metabat2 name-set accounting mutation was not caught")

    # MetaBinner bins name-set accounting: same-count duplicate must fail.
    fixed_mb = shell_for(default_shells(), "metabinner_bins_spades")
    mut_mb_acct, _ = _mutated(
        "modules/04_binning.oxoflow", "metabinner_bins_spades",
        "cmp -s input_ids.txt accounted_ids.txt", "true",
        "metabinner_bins_spades")

    def metabinner_acct_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mbacct-")
        try:
            root = make_workdir(tmp)
            stubs.install_metabinner(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                       ">c1\n" + "ACGT" * 600 + "\n>c2\n" + "ACGT" * 600 + "\n")
            write_file_gz(root, "intermediates/binning/metabinner/S1/SPAdes-MetaBinner-S1.tsv.gz", "")
            p = run_shell(shell, root, {"METABINNER_STUB_MODE": "no_bins_duplicate"})
            marker = root / "results/GenomeBinning/MetaBinner/discarded/SPAdes-MetaBinner-S1.zero_bins.txt"
            return p.returncode, marker.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, marker, err = metabinner_acct_scenario(fixed_mb)
    check(rc != 0 and not marker,
          f"fixed metabinner did not reject duplicate/missing contig names: rc={rc} marker={marker} {err}")
    rc, marker, err = metabinner_acct_scenario(mut_mb_acct)
    check(rc == 0 and marker, "metabinner name-set accounting mutation was not caught")

    # Global sort is required before cmp for both MetaBAT2 rules: per-file
    # sorted lists can interleave lexicographically across output files.
    for rule, asm_rel, depth_rel in [
        ("metabat2_spades", "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
         "intermediates/binning/depths/SPAdes-S1-depth.txt.gz"),
        ("metabat2_megahit", "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa",
         "intermediates/binning/depths/MEGAHIT-S1-depth.txt.gz"),
    ]:
        fixed_rule = shell_for(default_shells(), rule)
        mut_sort, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            "LC_ALL=C sort -o accounted_ids.txt accounted_ids.txt",
            "# MUTATED no global sort", rule)

        def mb2_order_scenario(shell, asm_rel=asm_rel, depth_rel=depth_rel):
            tmp = tempfile.mkdtemp(prefix="oxo-mut-mb2sort-")
            try:
                root = make_workdir(tmp)
                stubs.install_timeout_and_bgzip(root / "stubs")
                stubs.install_metabat2(root / "stubs")
                write_file(root, asm_rel,
                           ">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                           + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
                write_file_gz(root, depth_rel,
                              "contigName\tcontigLen\ttotalAvgDepth\nNODE_9\t2400\t5\nNODE_3\t2400\t5\nNODE_15\t2400\t5\n")
                p = run_shell(shell, root, {"METABAT2_STUB_MODE": "zero_bins_interleaved"})
                return p.returncode, p.stderr
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

        rc, err = mb2_order_scenario(fixed_rule)
        check(rc == 0, f"fixed {rule} interleaved-name order failed: rc={rc} {err}")
        rc, err = mb2_order_scenario(mut_sort)
        check(rc != 0, f"{rule} global-sort mutation was not caught")

    # Global sort is required before cmp for both MetaBinner bins rules.
    for rule, asm_rel, tsv_rel in [
        ("metabinner_bins_spades", "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
         "intermediates/binning/metabinner/S1/SPAdes-MetaBinner-S1.tsv.gz"),
        ("metabinner_bins_megahit", "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa",
         "intermediates/binning/metabinner/S1/MEGAHIT-MetaBinner-S1.tsv.gz"),
    ]:
        fixed_rule = shell_for(default_shells(), rule)
        mut_sort, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            "LC_ALL=C sort -o accounted_ids.txt accounted_ids.txt",
            "# MUTATED no global sort", rule)

        def mb_order_scenario(shell, asm_rel=asm_rel, tsv_rel=tsv_rel):
            tmp = tempfile.mkdtemp(prefix="oxo-mut-mbsort-")
            try:
                root = make_workdir(tmp)
                stubs.install_metabinner(root / "stubs")
                write_file(root, asm_rel,
                           ">NODE_9\n" + "ACGT" * 600 + "\n>NODE_3\n" + "ACGT" * 600
                           + "\n>NODE_15\n" + "ACGT" * 600 + "\n")
                write_file_gz(root, tsv_rel, "NODE_9\tb1\nNODE_3\tb2\nNODE_15\tb3\n")
                p = run_shell(shell, root, {"METABINNER_STUB_MODE": "success_interleaved"})
                return p.returncode, p.stderr
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

        rc, err = mb_order_scenario(fixed_rule)
        check(rc == 0, f"fixed {rule} interleaved-name order failed: rc={rc} {err}")
        rc, err = mb_order_scenario(mut_sort)
        check(rc != 0, f"{rule} global-sort mutation was not caught")

    # MetaBinner run rules must pass a scratch filtered.fa path (so fresh
    # FragGeneScan/HMM/seed sidecars are generated) and clear legacy sidecars
    # beside the declared input to avoid stale-fixture reuse.
    for rule, asm in [("metabinner_run_spades", "SPAdes"),
                      ("metabinner_run_megahit", "MEGAHIT")]:
        fixed_rule = shell_for(default_shells(), rule)
        mut_path, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            '-a "$scratch/filtered.fa"', '-a "$wd/{input[0]}"', rule)
        mut_clean, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            'rm -f "$wd/{input[0]}".frag "$wd/{input[0]}".frag.* "$wd/{input[0]}".bacar_marker.*',
            '# MUTATED no legacy sidecar cleanup', rule)

        def mb_run_scratch_scenario(shell, asm=asm):
            tmp = tempfile.mkdtemp(prefix="oxo-mut-mbrun-")
            try:
                root = make_workdir(tmp)
                stubs.install_metabinner(root / "stubs")
                input_fa = f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.1500.fa"
                write_file_gz(root, input_fa, ">c1\n" + "ACGT" * 600 + "\n")
                write_file_gz(root, f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1_kmer_4_f1500.csv.gz",
                              "contig,kmer4\nc1,ACGT\n")
                write_file_gz(root, f"intermediates/binning/depths/{asm}-S1-depth.txt.gz",
                              "contigName\tcontigLen\ttotalAvgDepth\nc1\t5000\t5\n")
                write_file(root, input_fa + ".frag.faa", "stale\n")
                write_file(root, input_fa + ".bacar_marker.hmmout", "stale\n")
                p = run_shell(shell, root)
                if p.returncode != 0:
                    return False, False, p.stderr
                args_txt = (root / "stub_args.txt").read_text()
                lines = [ln for ln in args_txt.splitlines()
                         if ln.startswith("run_metabinner.sh ")]
                if len(lines) != 1:
                    return False, False, args_txt
                toks = lines[0].split()
                a_val = toks[toks.index("-a") + 1] if "-a" in toks else ""
                scratch_ok = (a_val.endswith("/filtered.fa")
                              and str(root / "tmp") in a_val and input_fa not in a_val)
                cleanup_ok = not (root / (input_fa + ".frag.faa")).exists() and not (
                    root / (input_fa + ".bacar_marker.hmmout")).exists()
                return scratch_ok, cleanup_ok, p.stderr
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

        scratch_ok, cleanup_ok, err = mb_run_scratch_scenario(fixed_rule)
        check(scratch_ok and cleanup_ok,
              f"fixed {rule} scratch/sidecar scenario failed: scratch={scratch_ok} cleanup={cleanup_ok} {err}")
        scratch_ok, cleanup_ok, err = mb_run_scratch_scenario(mut_path)
        check(not scratch_ok, f"{rule} source-path mutation was not caught")
        scratch_ok, cleanup_ok, err = mb_run_scratch_scenario(mut_clean)
        check(not cleanup_ok, f"{rule} legacy-sidecar cleanup mutation was not caught")

    # Missing/empty assembly input guard: guard removal and weakening to -e
    # must both fail on a zero-byte input (the latter only -s catches).
    guard_messages = {
        "SPAdes": '[ -s filtered.fa ] || { echo "metabinner: missing/empty input assembly for SPAdes-MetaBinner-{sample}" 1>&2; exit 1; }',
        "MEGAHIT": '[ -s filtered.fa ] || { echo "metabinner: missing/empty input assembly for MEGAHIT-MetaBinner-{sample}" 1>&2; exit 1; }',
    }
    for rule, asm in [("metabinner_run_spades", "SPAdes"),
                      ("metabinner_run_megahit", "MEGAHIT")]:
        fixed_rule = shell_for(default_shells(), rule)
        mut_rm, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            guard_messages[asm], "# MUTATED missing/empty input guard removed", rule)
        mut_weaken, _ = _mutated(
            "modules/04_binning.oxoflow", rule,
            "[ -s filtered.fa ]", "[ -e filtered.fa ]", rule)

        def mb_input_guard_scenario(shell, asm=asm):
            tmp = tempfile.mkdtemp(prefix="oxo-mut-mbguard-")
            try:
                root = make_workdir(tmp)
                stubs.install_metabinner(root / "stubs")
                input_fa = f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.1500.fa"
                write_file_gz(root, f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1_kmer_4_f1500.csv.gz",
                              "contig,kmer4\nc1,ACGT\n")
                write_file_gz(root, f"intermediates/binning/depths/{asm}-S1-depth.txt.gz",
                              "contigName\tcontigLen\ttotalAvgDepth\nc1\t5000\t5\n")
                write_file(root, input_fa, "")
                write_file(root, input_fa + ".frag.faa", "stale\n")
                write_file(root, input_fa + ".bacar_marker.hmmout", "stale\n")
                p = run_shell(shell, root)
                expected = f"metabinner: missing/empty input assembly for {asm}-MetaBinner-S1"
                tsv = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.tsv.gz"
                log = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.metabinner.log.gz"
                marker = root / f"intermediates/binning/metabinner/S1/{asm}-MetaBinner-S1.zero_bins.txt"
                scratch_clean = not list((root / "tmp").iterdir()) if (root / "tmp").exists() else True
                ok = (p.returncode != 0 and expected in p.stderr
                      and not tsv.exists() and not log.exists() and not marker.exists()
                      and not (root / (input_fa + ".frag.faa")).exists()
                      and not (root / (input_fa + ".bacar_marker.hmmout")).exists()
                      and scratch_clean)
                return ok, p.stderr
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

        ok, err = mb_input_guard_scenario(fixed_rule)
        check(ok, f"fixed {rule} empty-input guard scenario failed: {err}")
        ok, err = mb_input_guard_scenario(mut_rm)
        check(not ok, f"{rule} empty-input guard-removal mutation was not caught")
        ok, err = mb_input_guard_scenario(mut_weaken)
        check(not ok, f"{rule} empty-input guard weaken-to-e mutation was not caught")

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

    # MaxBin2 small-dataset abort guards: exit code and log evidence are
    # both load-bearing; removing either lets a wrong failure through.
    fixed_mx = shell_for(default_shells(), "maxbin2_spades")
    mut_mx_rc, _ = _mutated(
        "modules/04_binning.oxoflow", "maxbin2_spades",
        '{ [ "$tool_rc" -eq 127 ] || [ "$tool_rc" -eq 255 ]; }', "true",
        "maxbin2_spades")
    for label, shell, expect_fail in [("fixed", fixed_mx, True), ("mutant", mut_mx_rc, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mxrc-")
        try:
            root = make_workdir(tmp)
            stubs.install_maxbin2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                       ">c1\nACGTACGT\n>c2\nACGTACGT\n")
            write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund", "c1\t5\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": "unbinnable_rc1"})
            if expect_fail:
                check(p.returncode != 0, "fixed maxbin2 did not reject rc=1 unbinnable")
            else:
                check(p.returncode == 0, "maxbin2 exit-code guard mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    mut_mx_log, _ = _mutated(
        "modules/04_binning.oxoflow", "maxbin2_spades",
        ('grep -Fqx "$unbinnable_msg" "$prefix.stdout" && ' + chr(92) * 2 + '\n'
         '           [ -s "$prefix.log" ] && grep -Fqx "$unbinnable_msg" "$prefix.log"'),
        "true", "maxbin2_spades")
    for label, shell, expect_fail in [("fixed", fixed_mx, True), ("mutant", mut_mx_log, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mxlog-")
        try:
            root = make_workdir(tmp)
            stubs.install_maxbin2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                       ">c1\nACGTACGT\n>c2\nACGTACGT\n")
            write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund", "c1\t5\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": "unbinnable_wrong_message"})
            if expect_fail:
                check(p.returncode != 0, "fixed maxbin2 did not require the abort message")
            else:
                check(p.returncode == 0, "maxbin2 abort-message guard mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # MaxBin2 documented abort with legitimate non-empty tooshort contigs:
    # the artifact must be preserved, not truncated.
    mut_mx_ts, _ = _mutated(
        "modules/04_binning.oxoflow", "maxbin2_spades",
        'if [ ! -e "$prefix.tooshort" ]; then : > "$prefix.tooshort"; fi',
        ': > "$prefix.tooshort"', "maxbin2_spades")

    def maxbin2_tooshort_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-mxts-")
        try:
            root = make_workdir(tmp)
            stubs.install_maxbin2(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa",
                       ">c1\nACGTACGT\n>c2\nACGTACGT\n")
            write_file(root, "intermediates/binning/maxbin2_abund/SPAdes/SPAdes-S1-S1.abund", "c1\t5\n")
            p = run_shell(shell, root, {"MAXBIN_STUB_MODE": "unbinnable_tooshort"})
            ts = root / "results/GenomeBinning/MaxBin2/discarded/SPAdes-MaxBin2-S1.tooshort.gz"
            preserved = ts.exists() and b">short" in read_gz(ts)
            return p.returncode, preserved, p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, preserved, err = maxbin2_tooshort_scenario(fixed_mx)
    check(rc == 0 and preserved, f"fixed maxbin2 did not preserve tooshort: rc={rc} preserved={preserved} {err}")
    rc, preserved, err = maxbin2_tooshort_scenario(mut_mx_ts)
    check(not (rc == 0 and preserved), "maxbin2 tooshort-preservation mutation was not caught")

    # SemiBin zero-bin log-evidence guard.
    fixed_sb = shell_for(default_shells(), "semibin_spades")
    mut_sb, _ = _mutated(
        "modules/04_binning.oxoflow", "semibin_spades",
        'if [ "$n_bins" -eq 0 ]; then', "if false; then", "semibin_spades")
    for label, shell, expect_fail in [("fixed", fixed_sb, True), ("mutant", mut_sb, False)]:
        tmp = tempfile.mkdtemp(prefix="oxo-mut-sbzero-")
        try:
            root = make_workdir(tmp)
            stubs.install_semibin(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGTACGT\n")
            write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam1")
            p = run_shell(shell, root, {"SEMIBIN_STUB_MODE": "zero_bins_no_log_evidence"})
            if expect_fail:
                check(p.returncode != 0, "fixed semibin did not reject unverified zero bins")
            else:
                check(p.returncode == 0, "semibin zero-bin evidence mutation was not caught")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_bus = shell_for(default_shells(), "busco_spades_metabat2")
    mut_bus, _ = _mutated("modules/05_binqc.oxoflow", "busco_spades_metabat2",
                          'cleanup_scratch() { rm -rf -- "$scratch"; }\ntrap cleanup_scratch EXIT',
                          '# MUTATED no trap', "busco_spades_metabat2")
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


    # --- B1: CONCOCT extract must create output dir and rename bins ---------
    def concoct_extract_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-cx-")
        try:
            root = make_workdir(tmp)
            stubs.install_seqkit_split_concoct_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n>c2\nTTTT\n")
            write_file(root, "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.csv",
                       "contig_id,cluster_id\nc1,1\nc2,2\n")
            write_file_gz(root, "results/GenomeBinning/CONCOCT/bins/1.fa.gz", b">stale\nA\n")
            p = run_shell(shell, root)
            outdir = root / "results/GenomeBinning/CONCOCT/bins"
            prefixed = sorted(outdir.glob("SPAdes-CONCOCT-S1_*.fa.gz"))
            unprefixed = list(outdir.glob("[0-9]*.fa.gz"))
            return p.returncode, len(prefixed), len(unprefixed), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_cx = shell_for(default_shells(), "concoct_extract_spades")
    rc, nb, nu, err = concoct_extract_scenario(fixed_cx)
    check(rc == 0 and nb == 2 and nu == 0, f"fixed concoct_extract normal failed: rc={rc} nb={nb} nu={nu} {err}")
    mut_cx_mkdir, _ = _mutated("modules/04_binning.oxoflow", "concoct_extract_spades",
                               'mkdir -p "$prefix"', "# MUTATED no mkdir", "concoct_extract_spades")
    rc, nb, nu, err = concoct_extract_scenario(mut_cx_mkdir)
    check(rc != 0 or nb != 2, "concoct_extract mkdir mutation was not caught")
    mut_cx_rename, _ = _mutated(
        "modules/04_binning.oxoflow", "concoct_extract_spades",
        '    mv "$f" "$prefix/${prefix}_${base}"\n    gzip -f "$prefix/${prefix}_${base}"',
        '    mv "$f" "$prefix/${base}"\n    gzip -f "$prefix/${base}"',
        "concoct_extract_spades")
    rc, nb, nu, err = concoct_extract_scenario(mut_cx_rename)
    check(rc != 0 or nb != 2 or nu != 0, "concoct_extract rename mutation was not caught")

    def concoct_extract_zero_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-cxz-")
        try:
            root = make_workdir(tmp)
            stubs.install_seqkit_split_concoct_stubs(root / "stubs")
            write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
            write_file(root, "intermediates/binning/concoct/S1/SPAdes-CONCOCT-S1.csv",
                       "contig_id,cluster_id\n")
            write_file(root, "results/GenomeBinning/CONCOCT/stats/SPAdes-CONCOCT-S1.zero_bins.txt",
                       "legacy\n")
            p = run_shell(shell, root)
            marker = root / "results/GenomeBinning/CONCOCT/unbinned/SPAdes-CONCOCT-S1.zero_bins.txt"
            legacy = root / "results/GenomeBinning/CONCOCT/stats/SPAdes-CONCOCT-S1.zero_bins.txt"
            return p.returncode, marker.exists(), legacy.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    fixed_cx = shell_for(default_shells(), "concoct_extract_spades")
    rc, marker, legacy, err = concoct_extract_zero_scenario(fixed_cx)
    check(rc == 0 and marker and not legacy,
          f"fixed concoct_extract zero-row failed: rc={rc} marker={marker} legacy={legacy} {err}")
    mut_cx_rows, _ = _mutated(
        "modules/04_binning.oxoflow", "concoct_extract_spades",
        'if [ "$n_rows" -ne 0 ]; then', "if true; then", "concoct_extract_spades")
    rc, marker, legacy, err = concoct_extract_zero_scenario(mut_cx_rows)
    check(rc != 0, "concoct_extract zero-row guard mutation was not caught")
    mut_cx_legacy, _ = _mutated(
        "modules/04_binning.oxoflow", "concoct_extract_spades",
        'rm -f "$wd/{config.out_dir}/GenomeBinning/CONCOCT/stats/SPAdes-CONCOCT-{sample}.zero_bins.txt"',
        "# MUTATED no legacy zero-marker cleanup", "concoct_extract_spades")
    rc, marker, legacy, err = concoct_extract_zero_scenario(mut_cx_legacy)
    check(rc == 0 and marker and legacy,
          "concoct_extract legacy stats zero-marker cleanup mutation was not caught")

    # --- B2: GUNC zero-mapping fallback removal ---------------------------
    gated = gated_shells()
    fixed_g = shell_for(gated, "gunc_spades_metabat2")
    mut_g, _ = _mutated("modules/05_binqc.oxoflow", "gunc_spades_metabat2",
                        'if [ "$n_max" -eq 0 ] && [ "$n_all" -eq 0 ]; then',
                        "if false; then", "gunc_spades_metabat2",
                        replacements=GATED_REPLACEMENTS)

    def gunc_notables_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-gunc-")
        try:
            root = make_workdir(tmp)
            stubs.install_gunc(root / "stubs")
            _bin_inputs(root)
            p = run_shell(shell, root, {"GUNC_STUB_MODE": "no_tables"})
            out1 = root / f"results/GenomeBinning/QC/GUNC/raw/{P1}/{P1}_maxCSS_level.tsv"
            out2 = root / f"results/GenomeBinning/QC/GUNC/raw/{P2}/{P2}_all_levels.tsv"
            return p.returncode, out1.exists(), out2.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, e1, e2, err = gunc_notables_scenario(fixed_g)
    check(rc == 0 and e1 and e2, f"fixed gunc no-tables fallback failed: rc={rc} {err}")
    rc, e1, e2, err = gunc_notables_scenario(mut_g)
    check(rc != 0, "gunc zero-mapping fallback mutation was not caught")

    # --- N3: gtdbtk_summary must not write declared output directly -------
    fixed_sum = shell_for(default_shells(), "gtdbtk_summary")
    mut_sum, _ = _mutated("modules/06_taxonomy.oxoflow", "gtdbtk_summary",
                          "--out gtdbtk_summary.tsv", '--out "$out"', "gtdbtk_summary")

    def summary_partial_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-sum-")
        try:
            root = make_workdir(tmp)
            stubs.install_concat_ale_summary_stubs(root / "stubs")
            write_file(root,
                       "intermediates/binning/gtdbtk/summaries/SPAdes-MetaBAT2-S1/SPAdes-MetaBAT2-unclassified-unrefined-S1.summary.tsv",
                       "user_genome\tclassification\nbin1\td__Bacteria\n")
            write_file(root, "results/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv", "old-summary\n")
            p = run_shell(shell, root, {"SUMMARY_PY_MODE": "fail_after_output"})
            out = root / "results/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv"
            return p.returncode, out.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, exists, err = summary_partial_scenario(fixed_sum)
    check(rc != 0 and not exists, f"fixed gtdbtk_summary partial-output test failed: rc={rc} exists={exists}")
    rc, exists, err = summary_partial_scenario(mut_sum)
    check(exists, "gtdbtk_summary direct-output mutation was not caught (partial public file)")

    # --- N1: cross-group staging mutation (BUSCO early publish) -----------
    fixed_bus = shell_for(default_shells(), "busco_spades_metabat2")
    old_bus = 'run_busco "$wd/{config.out_dir}/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-{sample}[._]*.fa.gz" out_bins'
    new_bus = ('run_busco "$wd/{config.out_dir}/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-{sample}[._]*.fa.gz" out_bins; '
               'mkdir -p "$wd/{config.out_dir}/GenomeBinning/QC/BUSCO"; '
               'mv out_bins "$wd/{config.out_dir}/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined-{sample}"')
    mut_bus_early, _ = _mutated("modules/05_binqc.oxoflow", "busco_spades_metabat2",
                                old_bus, new_bus, "busco_spades_metabat2")

    def busco_second_fail_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-busco2-")
        try:
            root = make_workdir(tmp)
            stubs.install_busco(root / "stubs")
            (root / "augustus").mkdir()
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz", ">c1\nACGT\n")
            write_file_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz", ">c2\nTTTT\n")
            (root / "count.txt").write_text("0")
            p = run_shell(shell, root, {"AUGUSTUS_CONFIG_PATH": root / "augustus",
                                        "BUSCO_STUB_MODE": "fail_on_second",
                                        "BUSCO_COUNT_FILE": root / "count.txt"})
            pub = root / "results/GenomeBinning/QC/BUSCO/SPAdes-MetaBAT2-unclassified-unrefined-S1"
            return p.returncode, pub.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, pub, err = busco_second_fail_scenario(fixed_bus)
    check(rc != 0 and not pub, f"fixed busco second-group staging failed: rc={rc} pub={pub}")
    rc, pub, err = busco_second_fail_scenario(mut_bus_early)
    check(pub, "busco early-publish staging mutation was not caught")


    # --- N3: gtdbtk_db_preparation must validate extracted metadata --------
    vtmp = tempfile.mkdtemp(prefix="oxo-mut-dbprep-var-")
    TEMP_ROOTS.append(vtmp)
    vroot = make_variant(vtmp, [('gtdb_db = ""', 'gtdb_db = "resources/gtdbtk_db_src"')])
    fixed_dbp = shell_for(render_shells("main.oxoflow", cwd=vroot, rule="gtdbtk_db_preparation"),
                          "gtdbtk_db_preparation")
    mut_dbp, _ = _mutated(
        "modules/06_taxonomy.oxoflow", "gtdbtk_db_preparation",
        '[ -d "$scratch/metadata" ] || { echo "gtdbtk_db_preparation: metadata directory not found in {input[0]}" 1>&2; exit 1; }\n'
        '[ -n "$(find "$scratch/metadata" -mindepth 1 -print -quit)" ] || { echo "gtdbtk_db_preparation: metadata directory is empty in {input[0]}" 1>&2; exit 1; }',
        ": # MUTATED metadata validation",
        "gtdbtk_db_preparation", replacements=[('gtdb_db = ""', 'gtdb_db = "resources/gtdbtk_db_src"')])

    def dbprep_nometa_scenario(shell):
        tmp = tempfile.mkdtemp(prefix="oxo-mut-dbp-")
        try:
            root = make_workdir(tmp)
            write_file(root, "resources/gtdbtk_db_src/foo.txt", "no metadata\n")
            p = run_shell(shell, root)
            outdir = root / "intermediates/gtdbtk_db/database"
            return p.returncode, outdir.exists(), p.stderr
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    rc, exists, err = dbprep_nometa_scenario(fixed_dbp)
    check(rc != 0 and not exists, f"fixed gtdbtk_db_preparation missing-metadata failed: rc={rc} exists={exists}")
    rc, exists, err = dbprep_nometa_scenario(mut_dbp)
    check(rc == 0 and exists, "gtdbtk_db_preparation metadata-validation mutation was not caught")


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

    # Second-group failure must not publish the first lineage_wf group.
    tmp = tempfile.mkdtemp(prefix="oxo-checkm-failsecond-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm(root / "stubs")
        _bin_inputs(root)
        write_file(root, f"results/GenomeBinning/QC/CheckM/{P1}_wf/stale.txt", "old")
        (root / "count.txt").write_text("0")
        p = run_shell(lw, root, {"CHECKM_STUB_MODE": "fail_on_second",
                                 "CHECKM_COUNT_FILE": root / "count.txt"})
        check(p.returncode != 0, "checkm second-group failure was masked")
        for pref in (P1, P2):
            check(not (root / f"results/GenomeBinning/QC/CheckM/{pref}_wf").exists(),
                  "checkm second-group failure published wf dir")
            check(not (root / f"results/GenomeBinning/QC/CheckM/{pref}_wf.tsv").exists(),
                  "checkm second-group failure published wf tsv")
        check(int((root / "count.txt").read_text()) == 2, "checkm stub did not reach second group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # qa empty output and missing-lineage.ms error paths must be explicit,
    # with the properly expanded output path (no unbound out_qa variable).
    tmp2 = tempfile.mkdtemp(prefix="oxo-checkm-qamore-")
    try:
        root2 = make_workdir(tmp2)
        stubs.install_checkm(root2 / "stubs")
        _bin_inputs(root2)
        p0 = run_shell(lw, root2)
        check(p0.returncode == 0, "checkm qa-empty setup lineagewf failed")
        p = run_shell(qa, root2, {"CHECKM_STUB_MODE": "empty_qa"})
        check(p.returncode != 0, "checkm qa empty output was masked")
        check("missing/empty output" in p.stderr and f"{P1}_qa.txt" in p.stderr,
              f"checkm qa empty-output message wrong: {p.stderr}")
        check("out_qa" not in p.stderr, f"checkm qa unbound out_qa in message: {p.stderr}")
        for pref in (P1, P2):
            check(not (root2 / f"results/GenomeBinning/QC/CheckM/{pref}_qa.txt").exists(),
                  "checkm qa empty output left public file")
        assert_clean_tmp(root2)
    finally:
        shutil.rmtree(tmp2, ignore_errors=True)

    tmp2b = tempfile.mkdtemp(prefix="oxo-checkm-qafailsecond-")
    try:
        root2b = make_workdir(tmp2b)
        stubs.install_checkm(root2b / "stubs")
        _bin_inputs(root2b)
        p0 = run_shell(lw, root2b)
        check(p0.returncode == 0, "checkm qa-second setup lineagewf failed")
        (root2b / "qcount.txt").write_text("0")
        p = run_shell(qa, root2b, {"CHECKM_STUB_MODE": "fail_on_second_qa",
                                   "CHECKM_QA_COUNT_FILE": root2b / "qcount.txt"})
        check(p.returncode != 0, "checkm qa second-group failure was masked")
        for pref in (P1, P2):
            check(not (root2b / f"results/GenomeBinning/QC/CheckM/{pref}_qa.txt").exists(),
                  "checkm qa second-group failure published qa output")
        check(int((root2b / "qcount.txt").read_text()) == 2, "checkm qa stub did not reach second group")
        assert_clean_tmp(root2b)
    finally:
        shutil.rmtree(tmp2b, ignore_errors=True)

    tmp3 = tempfile.mkdtemp(prefix="oxo-checkm-qamissing-")
    try:
        root3 = make_workdir(tmp3)
        stubs.install_checkm(root3 / "stubs")
        for pref in (P1, P2):
            d = root3 / f"results/GenomeBinning/QC/CheckM/{pref}_wf"
            d.mkdir(parents=True, exist_ok=True)
            (d / "lineage.ms").parent.mkdir(parents=True, exist_ok=True)
            (d / "partial.bin").write_text("partial")
            (root3 / f"results/GenomeBinning/QC/CheckM/{pref}_wf.tsv").write_text("Bin Id\n")
        p = run_shell(qa, root3)
        check(p.returncode != 0, "checkm qa missing lineage.ms was masked")
        check("missing lineage.ms for non-empty group" in p.stderr,
              f"checkm qa missing-lineage message wrong: {p.stderr}")
        assert_clean_tmp(root3)
    finally:
        shutil.rmtree(tmp3, ignore_errors=True)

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
    tmp = tempfile.mkdtemp(prefix="oxo-checkm2-failsecond-")
    try:
        root = make_workdir(tmp)
        stubs.install_checkm2(root / "stubs")
        _bin_inputs(root)
        (root / "count.txt").write_text("0")
        p = run_shell(c2, root, {"CHECKM2_STUB_MODE": "fail_on_second",
                                 "CHECKM2_COUNT_FILE": root / "count.txt"})
        check(p.returncode != 0, "checkm2 second-group failure was masked")
        check(not (root / "results/GenomeBinning/QC/CheckM2").exists()
              or not list((root / "results/GenomeBinning/QC/CheckM2").glob("*")),
              "checkm2 second-group failure left public report")
        check(int((root / "count.txt").read_text()) == 2, "checkm2 stub did not reach second group")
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
    for mode, expect_ok, exp_max, exp_all, label in [
        ("success", True, "nonempty", "nonempty", "normal"),
        ("no_all_levels", True, "nonempty", "empty", "optional all_levels"),
        ("no_tables", True, "empty", "empty", "zero-mapping honest fallback"),
        ("empty_maxcss", False, None, None, "empty maxCSS"),
        ("all_only", False, None, None, "partial all_levels only"),
        ("fail_after_output", False, None, None, "failure"),
    ]:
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
                    check(mc.exists(), f"gunc {label} maxCSS missing")
                    check(al.exists(), f"gunc {label} all_levels missing")
                    check((mc.stat().st_size > 0) == (exp_max == "nonempty"),
                          f"gunc {label} maxCSS size mismatch ({mc.stat().st_size})")
                    check((al.stat().st_size > 0) == (exp_all == "nonempty"),
                          f"gunc {label} all_levels size mismatch ({al.stat().st_size})")
                if mode == "no_tables":
                    check("no genes mapped" in p.stderr,
                          f"gunc zero-mapping fallback lacks explanatory summary: {p.stderr}")
            else:
                check(p.returncode != 0, f"gunc {label} was masked")
                check(not (root / "results/GenomeBinning/QC/GUNC/raw").exists()
                      or not list((root / "results/GenomeBinning/QC/GUNC/raw").glob("*")),
                      f"gunc {label} left outputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # GUNC second-group failure after first group success: no public raw outputs.
    tmp = tempfile.mkdtemp(prefix="oxo-gunc-failsecond-")
    try:
        root = make_workdir(tmp)
        stubs.install_gunc(root / "stubs")
        _bin_inputs(root)
        (root / "count.txt").write_text("0")
        p = run_shell(gr, root, {"GUNC_STUB_MODE": "fail_on_second",
                                 "GUNC_COUNT_FILE": root / "count.txt"})
        check(p.returncode != 0, "gunc second-group failure was masked")
        check(not (root / "results/GenomeBinning/QC/GUNC/raw").exists()
              or not list((root / "results/GenomeBinning/QC/GUNC/raw").glob("*")),
              "gunc second-group failure published first group")
        check(int((root / "count.txt").read_text()) == 2, "gunc stub did not reach second group")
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
        ("", "", "c\n", "c\n", "forbid", True, "gunc-empty checkm-nonempty"),
        ("g\n", "g\n", "", "", "forbid", False, "gunc-nonempty checkm-empty"),
        ("", "g\n", "c\n", "c\n", "success", True, "one-group-gunc-empty"),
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
                    check(f.exists(), f"gunc merge {label} output missing")
                if label == "gunc-empty checkm-nonempty":
                    for pref in (P1, P2):
                        f = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{pref}/gunc_merge_checkm.tsv"
                        check(f.stat().st_size == 0, "gunc-empty/checkm-nonempty output should be empty")
                    check("GUNC table empty (no genes mapped)" in p.stderr,
                          f"gunc-empty/checkm-nonempty explanatory message missing: {p.stderr}")
                elif label == "one-group-gunc-empty":
                    f1 = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{P1}/gunc_merge_checkm.tsv"
                    f2 = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{P2}/gunc_merge_checkm.tsv"
                    check(f1.stat().st_size == 0, "empty GUNC first group should yield empty merge")
                    check(f2.stat().st_size > 0, "non-empty second group merge should be non-empty")
                else:
                    for pref in (P1, P2):
                        f = root / f"results/GenomeBinning/QC/GUNC/checkmmerged/{pref}/gunc_merge_checkm.tsv"
                        check(f.stat().st_size == 0, f"gunc merge {label} output should be empty")
            else:
                check(p.returncode != 0, f"gunc merge {label} was masked")
                check(not (root / "results/GenomeBinning/QC/GUNC/checkmmerged").exists()
                      or not list((root / "results/GenomeBinning/QC/GUNC/checkmmerged").glob("*")),
                      f"gunc merge {label} left outputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # Merge second-group failure after first group success: no public outputs.
    tmp = tempfile.mkdtemp(prefix="oxo-gunc-merge-second-")
    try:
        root = make_workdir(tmp)
        stubs.install_gunc(root / "stubs")
        setup_merge(root, "g\n", "g\n", "c\n", "c\n")
        (root / "mcount.txt").write_text("0")
        p = run_shell(gm, root, {"GUNC_STUB_MODE": "fail_on_second_merge",
                                 "GUNC_MERGE_COUNT_FILE": root / "mcount.txt"})
        check(p.returncode != 0, "gunc merge second-group failure was masked")
        check(not (root / "results/GenomeBinning/QC/GUNC/checkmmerged").exists()
              or not list((root / "results/GenomeBinning/QC/GUNC/checkmmerged").glob("*")),
              "gunc merge second-group failure published first group")
        check(int((root / "mcount.txt").read_text()) == 2, "gunc merge stub did not reach second group")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)




def _all_shell_sets():
    default = default_shells()
    gated = gated_shells()
    return default, gated


def test_concat_ale_depths_summary():
    default, gated = _all_shell_sets()
    p1 = P1
    p2 = P2
    concat_cases = [
        ("concat_busco",
         [f"results/GenomeBinning/QC/BUSCO/{p1}/S1-auto-busco.batch_summary.txt",
          f"results/GenomeBinning/QC/BUSCO/{p2}/S1-auto-busco.batch_summary.txt"],
         "results/GenomeBinning/QC/busco_summary.tsv",
         ["Input_file\tComplete\tDuplicated\nbin1.fa\t95.0\t1.0\n",
          "Input_file\tComplete\tDuplicated\nbin2.fa\t88.5\t0.5\n"], ["95.0", "88.5"]),
        ("concat_quast",
         [f"results/GenomeBinning/QC/{p1}-quast_summary.tsv",
          f"results/GenomeBinning/QC/{p2}-quast_summary.tsv"],
         "results/GenomeBinning/QC/quast_bin_summary.tsv",
         ["Assembly\tlength\nA\t1000\n", "Assembly\tlength\nB\t2000\n"], ["1000", "2000"]),
        ("concat_checkm_tsv",
         [f"results/GenomeBinning/QC/CheckM/{p1}_qa.txt",
          f"results/GenomeBinning/QC/CheckM/{p2}_qa.txt"],
         "results/GenomeBinning/QC/checkm_summary.tsv",
         ["Bin Id\tCompleteness\tContamination\nbin1\t95.0\t1.0\n",
          "Bin Id\tCompleteness\tContamination\nbin2\t88.5\t0.5\n"], ["95.0", "88.5"]),
        ("concat_checkm2_tsv",
         [f"results/GenomeBinning/QC/CheckM2/{p1}_checkm2_report.tsv",
          f"results/GenomeBinning/QC/CheckM2/{p2}_checkm2_report.tsv"],
         "results/GenomeBinning/QC/checkm2_summary.tsv",
         ["Name\tCompleteness\tContamination\nbin1\t95.0\t1.0\n",
          "Name\tCompleteness\tContamination\nbin2\t88.5\t0.5\n"], ["95.0", "88.5"]),
        ("concat_gunc_tsv",
         [f"results/GenomeBinning/QC/GUNC/raw/{p1}/{p1}_maxCSS_level.tsv",
          f"results/GenomeBinning/QC/GUNC/raw/{p2}/{p2}_maxCSS_level.tsv"],
         "results/GenomeBinning/QC/gunc_summary.tsv",
         ["genome\tmaxCSS\nbin1\t0.1\n", "genome\tmaxCSS\nbin2\t0.7\n"], ["0.1", "0.7"]),
        ("concat_gunc_checkm_tsv",
         [f"results/GenomeBinning/QC/GUNC/checkmmerged/{p1}/gunc_merge_checkm.tsv",
          f"results/GenomeBinning/QC/GUNC/checkmmerged/{p2}/gunc_merge_checkm.tsv"],
         "results/GenomeBinning/QC/gunc_checkm_summary.tsv",
         ["genome\tcheckm\tgunc\nbin1\t95.0\t0.1\n",
          "genome\tcheckm\tgunc\nbin2\t88.5\t0.7\n"], ["95.0", "0.7"]),
    ]
    for rule, inputs, out_rel, contents, numeric in concat_cases:
        shells = default if rule in default else gated
        if rule not in shells and not any(k.startswith(rule) for k in shells):
            shells = gated
        shell = shell_for(shells, rule)
        for mode, expect_ok, label in [("success", True, "normal"),
                                       ("fail_after_output", False, "failure"),
                                       ("empty_output", False, "empty output")]:
            tmp = tempfile.mkdtemp(prefix=f"oxo-{rule}-")
            try:
                root = make_workdir(tmp)
                stubs.install_concat_ale_summary_stubs(root / "stubs")
                for rel, content in zip(inputs, contents):
                    write_file(root, rel, content)
                write_file(root, out_rel, "stale\n")
                p = run_shell(shell, root, {"QSV_STUB_MODE": mode})
                out = root / out_rel
                if expect_ok:
                    check(p.returncode == 0, f"{rule} {label} failed: {p.stderr}")
                    text = out.read_text()
                    check(out.stat().st_size > 0 and all(v in text for v in numeric),
                          f"{rule} {label} output numeric assertion failed: {text}")
                    check("stale" not in text, f"{rule} stale output not cleared")
                    argsline = next(ln for ln in (root / "stub_args.txt").read_text().splitlines()
                                    if ln.startswith("qsv "))
                    check("--delimiter" in argsline and "\t" in argsline,
                          f"{rule} qsv delimiter not tab: {argsline!r}")
                else:
                    check(p.returncode != 0, f"{rule} {label} was masked")
                    check(not out.exists(), f"{rule} {label} left public output")
                assert_clean_tmp(root)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)
        # zero-input path: explicit empty output, no qsv call
        tmp = tempfile.mkdtemp(prefix=f"oxo-{rule}-zero-")
        try:
            root = make_workdir(tmp)
            stubs.install_concat_ale_summary_stubs(root / "stubs")
            write_file(root, out_rel, "stale\n")
            p = run_shell(shell, root, {"QSV_STUB_MODE": "forbid"})
            check(p.returncode == 0, f"{rule} zero-input failed: {p.stderr}")
            out = root / out_rel
            check(out.exists() and out.stat().st_size == 0, f"{rule} zero-input should be empty")
            check(not (root / "stub_args.txt").exists(), f"{rule} qsv invoked with no inputs")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- mag_depths_summary ----------------
    mds = shell_for(default, "mag_depths_summary")
    check(mds.startswith("set -euo pipefail\n"), "mag_depths_summary not strict")
    mds_out = "results/GenomeBinning/depths/bins/bin_depths_summary.tsv"
    for mode, expect_ok, label in [("success", True, "normal"),
                                   ("fail_after_output", False, "failure"),
                                   ("empty_output", False, "empty output")]:
        tmp = tempfile.mkdtemp(prefix="oxo-depths-summary-")
        try:
            root = make_workdir(tmp)
            stubs.install_concat_ale_summary_stubs(root / "stubs")
            write_file(root, "intermediates/binning/depths/bins/SPAdes-MetaBAT2-S1-binDepths.tsv",
                       "bin\tS1\nbin1\t10.5\n")
            write_file(root, "intermediates/binning/depths/bins/MEGAHIT-Test-binDepths.tsv",
                       "bin\tS1\nbin2\t20.5\n")
            write_file(root, mds_out, "stale\n")
            p = run_shell(mds, root, {"DEPTHS_SUMMARY_PY_MODE": mode})
            out = root / mds_out
            if expect_ok:
                check(p.returncode == 0, f"mag_depths_summary {label} failed: {p.stderr}")
                text = out.read_text()
                check("10.5" in text and "20.5" in text, f"mag_depths_summary numeric output wrong: {text}")
                check("stale" not in text, "mag_depths_summary stale not cleared")
            else:
                check(p.returncode != 0, f"mag_depths_summary {label} was masked")
                check(not out.exists(), f"mag_depths_summary {label} left output")
            assert_clean_tmp(root)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    tmp = tempfile.mkdtemp(prefix="oxo-depths-summary-zero-")
    try:
        root = make_workdir(tmp)
        stubs.install_concat_ale_summary_stubs(root / "stubs")
        p = run_shell(mds, root, {"DEPTHS_SUMMARY_PY_MODE": "forbid"})
        check(p.returncode == 0, f"mag_depths_summary zero-input failed: {p.stderr}")
        out = root / mds_out
        check(out.exists() and out.stat().st_size == 0, "mag_depths_summary zero-input should be empty")
        check(not (root / "stub_args.txt").exists(), "depths summary script invoked with no inputs")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # ---------------- ALE (spades + megahit) ----------------
    for asm, rule, assembly in [
        ("SPAdes", "ale_spades", "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz"),
        ("MEGAHIT", "ale_megahit", "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa.gz"),
    ]:
        shell = shell_for(default, rule)
        check(shell.startswith("set -euo pipefail\n"), f"{rule} not strict")
        out_rel = f"results/Assembly/{asm}/QC/S1/ALE/S1-{asm}_ALEoutput.txt"
        for mode, expect_ok, label in [("success", True, "normal"),
                                       ("fail_after_output", False, "failure"),
                                       ("empty_output", False, "empty output")]:
            tmp = tempfile.mkdtemp(prefix=f"oxo-{rule}-")
            try:
                root = make_workdir(tmp)
                stubs.install_concat_ale_summary_stubs(root / "stubs")
                write_file(root, f"intermediates/binning/alignments/{asm}/{asm}-S1-S1.bam", "bam")
                write_file_gz(root, assembly, ">c1\nACGTACGT\n")
                write_file(root, out_rel, "stale\n")
                p = run_shell(shell, root, {"ALE_STUB_MODE": mode})
                out = root / out_rel
                if expect_ok:
                    check(p.returncode == 0, f"{rule} {label} failed: {p.stderr}")
                    text = out.read_text()
                    check("-123.45" in text, f"{rule} ALE numeric output wrong: {text}")
                    check("stale" not in text, f"{rule} stale output not cleared")
                    argsline = next(ln for ln in (root / "stub_args.txt").read_text().splitlines()
                                    if ln.startswith("ALE "))
                    check("--metagenome" in argsline and "--nout" in argsline,
                          f"{rule} ALE args wrong: {argsline}")
                else:
                    check(p.returncode != 0, f"{rule} {label} was masked")
                    check(not out.exists(), f"{rule} {label} left output")
                assert_clean_tmp(root)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)


    # Missing ALE binary fails closed with an actionable build instruction.
    shell = shell_for(default, "ale_spades")
    tmp = tempfile.mkdtemp(prefix="oxo-ale-missing-")
    try:
        root = make_workdir(tmp)
        write_file(root, "intermediates/binning/alignments/SPAdes/SPAdes-S1-S1.bam", "bam")
        write_file_gz(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz", ">c1\nACGTACGT\n")
        out_rel = "results/Assembly/SPAdes/QC/S1/ALE/S1-SPAdes_ALEoutput.txt"
        write_file(root, out_rel, "stale\n")
        p = run_shell(shell, root, {"PATH": f"{root/'stubs'}:/usr/bin:/bin:/usr/sbin:/sbin"})
        check(p.returncode != 0, "ale_spades without ALE binary did not fail")
        check("build_ale.sh" in p.stderr and "missing from the workflow's ale environment" in p.stderr,
              f"missing-ALE error not actionable: {p.stderr}")
        check(not (root / out_rel).exists(), "missing-ALE failure left stale output")
        assert_clean_tmp(root)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def test_ale_per_base_knob():
    tmp = tempfile.mkdtemp(prefix="oxo-mag-ale-pb-")
    TEMP_ROOTS.append(tmp)
    root = make_variant(tmp, [("ale_per_base_output = false", "ale_per_base_output = true")])
    for asm, rule, assembly in [
        ("SPAdes", "ale_spades", "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa.gz"),
        ("MEGAHIT", "ale_megahit", "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa.gz"),
    ]:
        out_rel = f"results/Assembly/{asm}/QC/S1/ALE/S1-{asm}_ALEoutput.txt"
        bam = f"intermediates/binning/alignments/{asm}/{asm}-S1-S1.bam"
        variants = [
            ("default(false)", shell_for(default_shells(), rule, "S1"), True),
            ("true", shell_for(render_shells("main.oxoflow", cwd=root, rule=rule), rule, "S1"), False),
        ]
        for label, shell, expect_nout in variants:
            check("{config.ale_per_base_output}" not in shell,
                  f"{rule} ({label}) has unrendered ale_per_base_output placeholder")
            tweak = tempfile.mkdtemp(prefix=f"oxo-ale-pb-{rule}-")
            try:
                wroot = make_workdir(tweak)
                stubs.install_concat_ale_summary_stubs(wroot / "stubs")
                write_file(wroot, bam, "bam")
                write_file_gz(wroot, assembly, ">c1\nACGTACGT\n")
                write_file(wroot, out_rel, "stale\n")
                p = run_shell(shell, wroot)
                check(p.returncode == 0, f"{rule} ({label}) failed: {p.stderr}")
                argsline = next(ln for ln in (wroot / "stub_args.txt").read_text().splitlines()
                                if ln.startswith("ALE "))
                toks = argsline.split()
                check("--metagenome" in toks, f"{rule} ({label}) missing --metagenome: {argsline}")
                if expect_nout:
                    check("--nout" in toks, f"{rule} ({label}) missing --nout: {argsline}")
                else:
                    check("--nout" not in toks,
                          f"{rule} ({label}) still passes --nout with per-base output: {argsline}")
                check("-123.45" in (wroot / out_rel).read_text(),
                      f"{rule} ({label}) ALE numeric output missing")
                check("stale" not in (wroot / out_rel).read_text(),
                      f"{rule} ({label}) stale output not cleared")
                assert_clean_tmp(wroot)
            finally:
                shutil.rmtree(tweak, ignore_errors=True)


def test_bowtie2_sheet_megahit_and_missing_read():
    tmp = tempfile.mkdtemp(prefix="oxo-sheet-mg-")
    TEMP_ROOTS.append(tmp)
    root = make_variant(tmp, [
        ('reads_sheet = ""', 'reads_sheet = "test/fixtures/reads_sheet.tsv"'),
        ('samples = ["S1", "S2"]', 'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
    ])
    mod = root / "modules/03_binning_prep.oxoflow"
    text = mod.read_text()
    old_when = """when = "config.reads_sheet != '' && ({meta.reads_1} == '' || {meta.reads_2} != '' || {meta.reads_layout} == 'interleaved' || {meta.reads_layout} == 'single') && {meta.lane_base} == ''" """.strip()
    new_when = """when = "config.reads_sheet != ''" """.strip()
    assert old_when in text, "megahit sheet when condition not found"
    text = text.replace(old_when, new_when, 1)
    mod.unlink(); mod.write_text(text)
    shells = render_shells("main.oxoflow", cwd=root, rule="bowtie2_align_megahit_sheet")
    shell = shell_for(shells, "bowtie2_align_megahit_sheet", "S1")
    work = tempfile.mkdtemp(prefix="oxo-sheet-mg-run-")
    try:
        wroot = make_workdir(work)
        stubs.install_bowtie2_samtools(wroot / "stubs")
        write_file(wroot, "intermediates/binning/assembly_index/MEGAHIT/MEGAHIT-S1.1.bt2", "idx")
        write_file(wroot, "intermediates/binning/assembly_index/MEGAHIT/MEGAHIT-S1.rev.1.bt2", "idx")
        for s in ("S1", "S2"):
            write_file_gz(wroot, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_1.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
            if s == "S1":
                write_file_gz(wroot, f"intermediates/QC_shortreads/remove_phix/{s}_run1_phix_removed_2.unmapped.fastq.gz", "@r\nTGCA\n+\nIIII\n")
        p = run_shell(shell, wroot)
        check(p.returncode == 0, f"megahit sheet align failed: {p.stderr}")
        for s in ("S1", "S2"):
            bam = wroot / f"intermediates/binning/alignments/MEGAHIT/MEGAHIT-S1-{s}.bam"
            check(bam.exists() and bam.stat().st_size > 0, f"megahit sheet bam {s} missing")
        check((wroot / "results/Assembly/MEGAHIT/QC/S1/MEGAHIT-S1.bowtie2.log").stat().st_size > 0,
              "megahit sheet own log missing")
        assert_clean_tmp(wroot)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    # Missing cohort read must fail the sheet alignment loop with no output residue.
    work = tempfile.mkdtemp(prefix="oxo-sheet-mg-missing-")
    try:
        wroot = make_workdir(work)
        stubs.install_bowtie2_samtools(wroot / "stubs")
        write_file(wroot, "intermediates/binning/assembly_index/MEGAHIT/MEGAHIT-S1.1.bt2", "idx")
        write_file(wroot, "intermediates/binning/assembly_index/MEGAHIT/MEGAHIT-S1.rev.1.bt2", "idx")
        write_file_gz(wroot, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz", "@r\nACGT\n+\nIIII\n")
        write_file_gz(wroot, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_2.unmapped.fastq.gz", "@r\nTGCA\n+\nIIII\n")
        # S2 R1 is missing, while cohort_samples is S1 S2
        p = run_shell(shell, wroot)
        check(p.returncode != 0, "sheet align missing cohort read was masked")
        check("missing reads" in p.stderr, f"sheet align missing-read message wrong: {p.stderr}")
        check(not list((wroot / "intermediates/binning/alignments/MEGAHIT").glob("*.bam"))
              if (wroot / "intermediates/binning/alignments/MEGAHIT").exists() else True,
              "sheet align missing read published partial bam")
        assert_clean_tmp(wroot)
    finally:
        shutil.rmtree(work, ignore_errors=True)



TESTS = [
    test_render_syntax_and_contracts,
    test_concoct_knob,
    test_shortread_percentidentity,
    test_gtdbtk_knobs,
    test_prokka_knobs,
    test_prokka_compliance_requires_centre,
    test_prokka_failclosed,
    test_gtdbtk_failclosed,
    test_gtdbtk_summary_and_dbprep,
    test_gated_binqc_branches,
    test_concat_ale_depths_summary,
    test_ale_per_base_knob,
    test_bowtie2_sheet_megahit_and_missing_read,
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

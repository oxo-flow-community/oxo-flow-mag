#!/usr/bin/env python3
"""Regression tests for the optional-any plan boundary and branch wiring in oxo-flow-mag.

Covers the oxo-flow 0.38 `optional = "any"` clean-tree plan boundary (engine
issue #1667: optional-any rules whose only inputs come from in-plan producers
were reported `[skip: optional inputs missing]`), the exclusive
`config.bbnorm` assembly twins (`spades_bbnorm` / `megahit_bbnorm`), the
static anchor inputs for the remaining optional-any rules, and the
engine-shell-validation self-test re-baselining.

All tests are offline; executed rule shells use deterministic stubs.
"""
import sys
sys.dont_write_bytecode = True

import gzip
import json
import os
import re
import shutil
import subprocess
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g2_audit_tests as g2
from audit_testlib import (
    OXO, REPO, TestFailure, assert_clean_tmp, check, clone_repo,
    make_variant, make_workdir, read_gz, render_shells, run_shell,
    shell_for, write_stub,
)

TEMP_ROOTS = []


def temp_dir(prefix):
    p = g2.temp_dir(prefix)
    TEMP_ROOTS.append(p)
    return p


def module_rules(name):
    data = tomllib.loads((REPO / "modules" / name).read_text())
    return {r["name"]: r for r in data.get("rules", [])}


OPTIONAL_ANY_EXPECTED = {
    "fastqc_raw_sheet",
    "host_removal_align",
    "phix_align",
    "spades_hybrid",
    "bin_summary",
    "multiqc",
    "assembly_select_spades",
    "assembly_select_megahit",
}
# A real, always-present anchor for each optional-any rule so the 0.38
# planner does not mark it skipped when its producer is only in-plan.
ANCHOR_TEXT = {
    "host_removal_align": "{config.host_fasta}",
    "phix_align": "{config.phix_reference}",
    "spades_hybrid": "{config.long_reads}",
    "bin_summary": "scripts/combine_tables.py",
    "multiqc": "assets/multiqc_config.yml",
    "assembly_select_spades": "scripts/select_assembly.sh",
    "assembly_select_megahit": "scripts/select_assembly.sh",
}


def optional_any_rules():
    found = {}
    for mod in sorted((REPO / "modules").glob("*.oxoflow")):
        for name, rule in module_rules(mod.name).items():
            if rule.get("optional") == "any":
                found[name] = rule
    return found


def inputs_text(rule):
    value = rule.get("input", [])
    if isinstance(value, str):
        return value
    return "\n".join(str(v) for v in value)


def static_optional_contract():
    """Return list of contract violations for the optional-any design."""
    problems = []
    found = optional_any_rules()
    if set(found) != OPTIONAL_ANY_EXPECTED:
        problems.append(
            "optional-any rule set changed: %s" % sorted(set(found) ^ OPTIONAL_ANY_EXPECTED))
    for name, anchor in ANCHOR_TEXT.items():
        if name not in found:
            problems.append(f"{name}: missing optional-any rule")
            continue
        text = inputs_text(found[name])
        if anchor not in text:
            problems.append(f"{name}: missing plan-time anchor input {anchor}")
    # spades/megahit must be split into exclusive bbnorm twins with plain
    # (non-glob) inputs; reverting either side must fail this guard.
    assembly = {**module_rules("02_assembly.oxoflow")}
    for base in ("spades", "megahit"):
        twin = base + "_bbnorm"
        if "optional" in assembly[base] or "optional" in assembly.get(twin, {}):
            problems.append(f"{base}/{twin}: optional= must not be used")
        if base not in assembly or twin not in assembly:
            problems.append(f"{base}: missing base or bbnorm twin")
            continue
        base_rule, twin_rule = assembly[base], assembly[twin]
        when_base = base_rule.get("when", "")
        when_twin = twin_rule.get("when", "")
        if "!config.bbnorm" not in when_base:
            problems.append(f"{base}: when lacks !config.bbnorm")
        if "config.bbnorm" not in when_twin or "!config.bbnorm" in when_twin:
            problems.append(f"{twin}: when lacks config.bbnorm")
        if base_rule.get("output") != twin_rule.get("output"):
            problems.append(f"{base}: twin outputs differ")
        for rname, rule in ((base, base_rule), (twin, twin_rule)):
            for entry in rule.get("input", []):
                if "*" in entry:
                    problems.append(f"{rname}: glob input remains: {entry}")
    return problems


def plan_optional_skips(plan):
    """Optional-missing skips as (rule, reason) pairs across engine versions."""
    skips = []
    for rule in plan.get("plan", []):
        if rule.get("status") != "run" and "optional" in str(rule.get("reason", "")):
            skips.append((rule["name"], rule.get("reason")))
    for item in plan.get("optional_skipped", []) or []:
        skips.append((item.get("rule"), "optional inputs missing"))
    return sorted(set(skips))


def assert_plan_clean(root, samples=None, args=None):
    plan = g2.dryrun_plan(root, samples=samples, args=args)
    skips = plan_optional_skips(plan)
    check(not skips, f"optional-missing skips in plan: {skips}")
    return plan


def run_names(plan):
    return {r["name"] for r in plan["plan"] if r["status"] == "run"}


# ---------------------------------------------------------------------------
# static contract + mutation self-tests
# ---------------------------------------------------------------------------
def test_static_optional_contract_and_mutations():
    problems = static_optional_contract()
    check(not problems, f"static optional contract failed: {problems}")

    # Mutation 1: dropping the multiqc config anchor leaves it unanchored.
    root = clone_repo(temp_dir("audit-static-mut-multiqc-") / "repo")
    mod = root / "modules/06_taxonomy.oxoflow"
    text = mod.read_text()
    old = '    "assets/multiqc_config.yml",\n'
    check(old in text, "multiqc anchor anchor missing from test source")
    mod.write_text(text.replace(old, "", 1))
    problems = static_optional_contract_at(root)
    check(any("multiqc" in p and "anchor" in p for p in problems),
          f"multiqc anchor-removal mutation not caught: {problems}")

    # Mutation 2: same for the phix reference anchor.
    root = clone_repo(temp_dir("audit-static-mut-phix-") / "repo")
    mod = root / "modules/01_preprocessing.oxoflow"
    text = mod.read_text()
    old = '    "{config.phix_reference}",\n'
    check(old in text, "phix anchor missing from test source")
    mod.write_text(text.replace(old, "", 1))
    problems = static_optional_contract_at(root)
    check(any("phix_align" in p and "anchor" in p for p in problems),
          f"phix anchor-removal mutation not caught: {problems}")

    # Mutation 3: removing the exclusive !config.bbnorm gate from spades.
    root = clone_repo(temp_dir("audit-static-mut-spades-") / "repo")
    mod = root / "modules/02_assembly.oxoflow"
    text = mod.read_text()
    old = " && !config.bbnorm"
    check(old in text, "spades bbnorm gate anchor missing")
    mod.write_text(text.replace(old, "", 1))
    problems = static_optional_contract_at(root)
    check(any("spades" in p and "bbnorm" in p for p in problems),
          f"spades twin-gate mutation not caught: {problems}")

    # Mutation 4: re-adding optional="any" to spades.
    root = clone_repo(temp_dir("audit-static-mut-opt-") / "repo")
    mod = root / "modules/02_assembly.oxoflow"
    text = mod.read_text()
    old = 'name = "spades"\n'
    check(old in text, "spades name anchor missing")
    mod.write_text(text.replace(old, old + 'optional = "any"\n', 1))
    problems = static_optional_contract_at(root)
    check(any("spades" in p and "optional" in p for p in problems),
          f"spades optional-any mutation not caught: {problems}")


def static_optional_contract_at(root):
    """Run the static contract against an arbitrary clone root."""
    found = {}
    for mod in sorted((root / "modules").glob("*.oxoflow")):
        data = tomllib.loads(mod.read_text())
        for rule in data.get("rules", []):
            if rule.get("optional") == "any":
                found[rule["name"]] = rule
    problems = []
    if set(found) != OPTIONAL_ANY_EXPECTED:
        problems.append(
            "optional-any rule set changed: %s" % sorted(set(found) ^ OPTIONAL_ANY_EXPECTED))
    for name, anchor in ANCHOR_TEXT.items():
        if name not in found:
            problems.append(f"{name}: missing optional-any rule")
            continue
        text = "\n".join(str(v) for v in found[name].get("input", []))
        if anchor not in text:
            problems.append(f"{name}: missing plan-time anchor input {anchor}")
    data = tomllib.loads((root / "modules/02_assembly.oxoflow").read_text())
    assembly = {r["name"]: r for r in data.get("rules", [])}
    for base in ("spades", "megahit"):
        twin = base + "_bbnorm"
        if "optional" in assembly.get(base, {}) or "optional" in assembly.get(twin, {}):
            problems.append(f"{base}/{twin}: optional= must not be used")
        if base not in assembly or twin not in assembly:
            problems.append(f"{base}: missing base or bbnorm twin")
            continue
        when_base = assembly[base].get("when", "")
        when_twin = assembly[twin].get("when", "")
        if "!config.bbnorm" not in when_base:
            problems.append(f"{base}: when lacks !config.bbnorm")
        if "config.bbnorm" not in when_twin or "!config.bbnorm" in when_twin:
            problems.append(f"{twin}: when lacks config.bbnorm")
        if assembly[base].get("output") != assembly[twin].get("output"):
            problems.append(f"{base}: twin outputs differ")
        for rname in (base, twin):
            for entry in assembly[rname].get("input", []):
                if "*" in entry:
                    problems.append(f"{rname}: glob input remains: {entry}")
    return problems


# ---------------------------------------------------------------------------
# plan behavior across configs (0.36.1 and 0.38 both supported)
# ---------------------------------------------------------------------------
def test_default_plan_and_engine_boundary():
    plan = assert_plan_clean(REPO, samples="first:1")
    names = run_names(plan)
    check(len(names) == 122, f"default plan run count changed: {len(names)}")
    for required in (
        "spades_cohort_S1", "megahit_cohort_S1", "phix_align_cohort_S1",
        "fastqc_trimmed_cohort_S1", "ale_spades_cohort_S1", "ale_megahit_cohort_S1",
        "multiqc",
    ):
        check(required in names, f"default plan missing {required}")
    for off in ("spades_bbnorm_cohort_S1", "megahit_bbnorm_cohort_S1",
                "gtdbtk_db_preparation", "gtdbtk_summary",
                "gtdbtk_spades_metabat2_cohort_S1"):
        check(off not in names, f"{off} should be gated off by default")
    # The engine #1667 boundary: optional-any rules are NOT reported skipped
    # any more because each carries a real static anchor input (or sheet
    # inputs that exist); 0.38's optional_skipped list must be empty when
    # the engine reports it.
    if "optional_skipped" in plan:
        check(plan["optional_skipped"] == [],
              f"0.38 optional_skipped not empty: {plan['optional_skipped']}")
        check(plan.get("runnable") is True, "default plan not runnable")


def test_gtdbtk_plan_default_off_and_enabled():
    """Default run_gtdbtk=false keeps GTDB-Tk off; enabling it with gtdb_db
    schedules db preparation, the 12 classify rules and the summary."""
    root = make_variant(temp_dir("audit-plan-gtdbtk-"), [
        ('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n'),
        ("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n"),
    ])
    plan = assert_plan_clean(root, samples="first:1")
    names = run_names(plan)
    gtdb = sorted(n for n in names if n.startswith("gtdbtk_"))
    check(len(gtdb) == 14, f"gtdbtk-enabled plan should schedule 14 rules, got {len(gtdb)}: {gtdb}")
    for required in ("gtdbtk_db_preparation", "gtdbtk_summary",
                     "gtdbtk_spades_metabat2_cohort_S1", "gtdbtk_megahit_semibin2_cohort_S1"):
        check(required in names, f"gtdbtk-enabled plan missing {required}")


def test_branch_plans_no_optional_skips():
    host = str(REPO / "test/fixtures/marker_genes.fasta")
    longreads = str(REPO / "test/fixtures/longreads_IL1.fastq.gz")

    # bbnorm: exclusive twins replace spades/megahit.
    root = make_variant(temp_dir("audit-plan-bbnorm-"),
                        [("\nbbnorm = false\n", "\nbbnorm = true\n")])
    plan = assert_plan_clean(root, samples="first:1")
    names = run_names(plan)
    for required in ("spades_bbnorm_cohort_S1", "megahit_bbnorm_cohort_S1",
                     "phix_align_cohort_S1", "multiqc"):
        check(required in names, f"bbnorm plan missing {required}")
    for off in ("spades_cohort_S1", "megahit_cohort_S1"):
        check(off not in names, f"{off} must be gated off under bbnorm=true")

    # host removal: optional-any anchored by host_fasta stays planned.
    root = make_variant(temp_dir("audit-plan-host-"),
                        [("\nhost_fasta = \"\"\n", f'\nhost_fasta = "{host}"\n')])
    plan = assert_plan_clean(root, samples="first:1")
    names = run_names(plan)
    for required in ("host_removal_build", "host_removal_align_cohort_S1",
                     "phix_align_cohort_S1", "spades_cohort_S1", "multiqc"):
        check(required in names, f"host plan missing {required}")

    # host + bbnorm combined.
    root = make_variant(temp_dir("audit-plan-host-bb-"), [
        ("\nhost_fasta = \"\"\n", f'\nhost_fasta = "{host}"\n'),
        ("\nbbnorm = false\n", "\nbbnorm = true\n"),
    ])
    plan = assert_plan_clean(root, samples="first:1")
    names = run_names(plan)
    for required in ("host_removal_align_cohort_S1", "phix_align_cohort_S1",
                     "spades_bbnorm_cohort_S1", "megahit_bbnorm_cohort_S1", "multiqc"):
        check(required in names, f"host+bbnorm plan missing {required}")

    # clip_tool variants: phix_align stays planned.
    for tool in ("adapterremoval", "trimmomatic"):
        root = make_variant(temp_dir(f"audit-plan-{tool}-"),
                            [('clip_tool = "fastp"', f'clip_tool = "{tool}"')])
        plan = assert_plan_clean(root, samples="first:1")
        check("phix_align_cohort_S1" in run_names(plan),
              f"{tool} plan missing phix_align")

    # hybrid assembly branch (long_reads + skip_spadeshybrid=false).
    root = make_variant(temp_dir("audit-plan-hybrid-"), [
        ('long_reads = ""', f'long_reads = "{longreads}"'),
        ("skip_spadeshybrid = true", "skip_spadeshybrid = false"),
    ])
    plan = assert_plan_clean(root, samples="first:1")
    names = run_names(plan)
    for required in ("spades_hybrid_cohort_S1", "megahit_cohort_S1", "multiqc"):
        check(required in names, f"hybrid plan missing {required}")
    for off in ("spades_cohort_S1", "spades_bbnorm_cohort_S1"):
        check(off not in names, f"{off} must yield to hybrid assembly")

    # reads_sheet mode including lane merge: no optional skips and merged
    # base S1 runs assembly.
    root = make_variant(temp_dir("audit-plan-sheet-"), [
        ("\nreads_sheet = \"\"\n", '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ('samples = ["S1", "S2"]',
         'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
    ])
    plan = assert_plan_clean(
        root, samples="S1,S2,SE1,IL1,S1_lane1,S1_lane2")
    names = run_names(plan)
    for required in ("concat_lane_mate1_S1", "concat_lane_mate2_S1",
                     "spades_cohort_S1", "megahit_cohort_S1",
                     "bowtie2_align_megahit_sheet_cohort_S1", "multiqc"):
        check(required in names, f"sheet plan missing {required}")


def test_custom_sheet_and_cohort_recipe():
    """The documented four-line sheet-mode edits and --samples @cohort.tsv
    allow a non-S1/S2 cohort without editing any rule."""
    sheet_text = ("sample\treads_1\treads_2\treads_layout\tlane_base\n"
                  "X1\ttest/fixtures/raw/S1_R1.fastq.gz\t"
                  "test/fixtures/raw/S1_R2.fastq.gz\tpe\t\n")
    root = clone_repo(temp_dir("audit-custom-sheet-") / "repo")
    (root / "custom_sheet.tsv").write_text(sheet_text)
    main = root / "main.oxoflow"
    text = main.read_text()
    for old, new in [
        ('metadata_file = "test/fixtures/reads_sheet.tsv"', 'metadata_file = "custom_sheet.tsv"'),
        ('\nreads_sheet = ""\n', '\nreads_sheet = "custom_sheet.tsv"\n'),
        ('cohort_samples = "S1 S2"', 'cohort_samples = "X1"'),
        ('samples = ["S1", "S2"]', 'samples = ["X1"]'),
    ]:
        check(old in text, f"custom-sheet recipe anchor missing: {old!r}")
        text = text.replace(old, new, 1)
    main.write_text(text)
    p = subprocess.run([OXO, "dry-run", "main.oxoflow", "--json"], cwd=str(root),
                       text=True, capture_output=True, timeout=180)
    check(p.returncode == 0, f"custom sheet dry-run failed: {p.stderr[-1500:]}")
    combined = p.stdout + p.stderr
    check("META-010" not in combined and "META-011" not in combined,
          f"custom sheet recipe still emits metadata warnings: {p.stderr[-800:]}")
    run = run_names(json.loads(p.stdout))
    for required in ("fastp_sheet_cohort_X1", "spades_cohort_X1",
                     "bowtie2_align_spades_sheet_cohort_X1",
                     "ale_spades_cohort_X1", "multiqc"):
        check(required in run, f"custom sheet plan missing {required}")
    for off in ("spades_cohort_S1", "spades_cohort_S2", "fastp_cohort_S1"):
        check(off not in run, f"custom sheet unexpectedly scheduled {off}")

    # Alternative documented recipe: --samples @cohort.tsv replaces the
    # inline sample group at run time (metadata_file/reads_sheet edits stay).
    root2 = clone_repo(temp_dir("audit-custom-cohort-") / "repo")
    (root2 / "custom_sheet.tsv").write_text(sheet_text)
    cohort = root2 / "cohort.tsv"
    cohort.write_text("name\tsamples\ncohort\tX1\n")
    main2 = root2 / "main.oxoflow"
    text = main2.read_text()
    for old, new in [
        ('metadata_file = "test/fixtures/reads_sheet.tsv"', 'metadata_file = "custom_sheet.tsv"'),
        ('\nreads_sheet = ""\n', '\nreads_sheet = "custom_sheet.tsv"\n'),
        ('cohort_samples = "S1 S2"', 'cohort_samples = "X1"'),
    ]:
        check(old in text, f"cohort-sheet recipe anchor missing: {old!r}")
        text = text.replace(old, new, 1)
    main2.write_text(text)
    p2 = subprocess.run([OXO, "dry-run", "main.oxoflow", "--json",
                         "--samples", f"@{cohort}"], cwd=str(root2),
                        text=True, capture_output=True, timeout=180)
    check(p2.returncode == 0, f"--samples @cohort.tsv dry-run failed: {p2.stderr[-1500:]}")
    run2 = run_names(json.loads(p2.stdout))
    for required in ("fastp_sheet_cohort_X1", "spades_cohort_X1", "multiqc"):
        check(required in run2, f"cohort sheet plan missing {required}")
    check("spades_cohort_S1" not in run2, "cohort sheet plan still scheduled S1")


def test_anchor_removal_mutation_engine_038():
    """On 0.38.0 (when optional_skipped is reported), removing an anchor
    reproduces the #1667 skip; oxo-flow 0.38.1 fixed in-plan directory
    producer crediting, so the same mutation must leave multiqc planned.
    The static guard catches a missing anchor on every engine."""
    if "optional_skipped" not in g2.dryrun_plan(REPO, samples="first:1"):
        print("  (engine has no optional_skipped field; static mutation covers)")
        return
    root = clone_repo(temp_dir("audit-plan-mut-multiqc-") / "repo")
    # Enable GTDB-Tk so every results/ directory multiqc reads has an in-plan
    # producer (with a gated-off producer the engine treats that dir as an
    # external input and does not report the optional-any skip).
    main_path = root / "main.oxoflow"
    main_text = main_path.read_text()
    main_text = main_text.replace('\ngtdb_db = ""\n', '\ngtdb_db = "test/fixtures/raw"\n', 1)
    main_text = main_text.replace("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n", 1)
    main_path.write_text(main_text)
    mod = root / "modules/06_taxonomy.oxoflow"
    text = mod.read_text()
    old = '    "assets/multiqc_config.yml",\n'
    check(old in text, "multiqc anchor anchor missing")
    mod.write_text(text.replace(old, "", 1))
    plan = g2.dryrun_plan(root, samples="first:1")
    skipped = {item.get("rule") for item in plan.get("optional_skipped", [])}
    if skipped:
        check("multiqc" in skipped,
              f"anchor mutation reproduced an unexpected optional-any skip: {skipped}")
    else:
        check("multiqc" in run_names(plan),
              "anchor mutation removed multiqc from the plan on a fixed engine")
        check(plan.get("runnable") is True,
              "anchor-mutated plan is not runnable on a fixed engine")


# ---------------------------------------------------------------------------
# executed shell tests for the new assembly twins
# ---------------------------------------------------------------------------
SPADES_STUB = r'''
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("spades.py " + " ".join(args) + "\n")
opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a == "--meta":
        opts[a] = True; i += 1; continue
    if a in ("--threads", "--memory", "-1", "-2", "-o"):
        opts[a] = args[i + 1]; i += 2; continue
    sys.stderr.write("spades.py stub: unexpected arg " + a + "\n")
    sys.exit(2)
for key in ("--meta", "--threads", "--memory", "-1", "-2", "-o"):
    if key not in opts:
        sys.stderr.write("spades.py stub: missing " + key + "\n")
        sys.exit(2)
for f in (opts["-1"], opts["-2"]):
    if not os.path.isfile(f) or os.path.getsize(f) == 0:
        sys.stderr.write("spades.py stub: missing input " + f + "\n")
        sys.exit(2)
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("spades.py input " + os.path.realpath(opts["-1"]) + " " +
             os.path.realpath(opts["-2"]) + "\n")
mode = os.environ.get("SPADES_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = opts["-o"]
os.makedirs(out, exist_ok=True)
if mode == "empty_assembly":
    open(os.path.join(out, "scaffolds.fasta"), "w").close()
else:
    open(os.path.join(out, "scaffolds.fasta"), "w").write(">c1\nACGTACGT\n")
open(os.path.join(out, "spades.log"), "w").write("spades log\n")
if mode == "fail_after_output":
    sys.exit(1)
'''

MEGAHIT_STUB = r'''
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("megahit " + " ".join(args) + "\n")
opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a in ("-m", "-t", "-1", "-2", "--out-prefix"):
        opts[a] = args[i + 1]; i += 2; continue
    sys.stderr.write("megahit stub: unexpected arg " + a + "\n")
    sys.exit(2)
for key in ("-m", "-t", "-1", "-2", "--out-prefix"):
    if key not in opts:
        sys.stderr.write("megahit stub: missing " + key + "\n")
        sys.exit(2)
for f in (opts["-1"], opts["-2"]):
    if not os.path.isfile(f) or os.path.getsize(f) == 0:
        sys.stderr.write("megahit stub: missing input " + f + "\n")
        sys.exit(2)
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("megahit input " + os.path.realpath(opts["-1"]) + " " +
             os.path.realpath(opts["-2"]) + "\n")
mode = os.environ.get("MEGAHIT_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = "megahit_out"
inter = os.path.join(out, "intermediate_contigs")
os.makedirs(inter, exist_ok=True)
prefix = opts["--out-prefix"]
open(os.path.join(out, prefix + ".contigs.fa"), "w").write(">c1\nACGTACGT\n")
open(os.path.join(inter, "inter.fa"), "w").write(">i1\nACGT\n")
open(os.path.join(out, prefix + ".log"), "w").write("megahit log\n")
if mode == "fail_after_output":
    sys.exit(1)
'''

PIGZ_STUB = r'''
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("pigz " + " ".join(args) + "\n")
for a in args:
    if not a.startswith("-") and os.path.isfile(a):
        with open(a, "rb") as fh:
            data = fh.read()
        with open(a + ".gz", "wb") as fh:
            fh.write(gzip.compress(data, mtime=0))
        os.remove(a)
'''


def install_assembly_stubs(bindir):
    write_stub(bindir, "spades.py", SPADES_STUB)
    write_stub(bindir, "megahit", MEGAHIT_STUB)
    write_stub(bindir, "pigz", PIGZ_STUB)


def test_spades_and_megahit_twin_shells():
    shells_default = render_shells("main.oxoflow", cwd=REPO)
    bb_root = make_variant(temp_dir("audit-shell-bbnorm-"),
                           [("\nbbnorm = false\n", "\nbbnorm = true\n")])
    shells_bbnorm = render_shells("main.oxoflow", cwd=bb_root)
    for base, assembler, ext, log_suffix, stub_key in (
        ("spades", "SPAdes", "scaffolds.fa.gz", ".spades.log", "SPADES_STUB_MODE"),
        ("megahit", "MEGAHIT", "contigs.fa.gz", ".log", "MEGAHIT_STUB_MODE"),
    ):
        for rule, read_rel in (
            (base, "intermediates/QC_shortreads/remove_phix/S1_run1_phix_removed_{n}.unmapped.fastq.gz"),
            (base + "_bbnorm", "intermediates/QC_shortreads/bbnorm/S1_{n}.nm.fastq.gz"),
        ):
            shells = shells_bbnorm if rule.endswith("_bbnorm") else shells_default
            shell = shell_for(shells, rule, "S1")
            root = make_workdir(temp_dir(f"audit-shell-{rule}-"))
            install_assembly_stubs(root / "stubs")
            for n in (1, 2):
                g2.write_gz(root, read_rel.format(n=n), "@r\nACGT\n+\nIIII\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"{rule} failed: {p.stderr}")
            out_gz = root / f"intermediates/assembly/{assembler}/{assembler}-S1.{ext}"
            out_log = root / f"results/Assembly/{assembler}/{assembler}-S1{log_suffix}"
            check(out_gz.exists() and read_gz(out_gz), f"{rule} output missing")
            check(out_log.exists() and out_log.stat().st_size > 0,
                  f"{rule} log missing")
            args = (root / "stub_args.txt").read_text()
            expected_input = ("bbnorm/S1_1.nm.fastq.gz" if rule == base + "_bbnorm"
                              else "remove_phix/S1_run1_phix_removed_1.unmapped.fastq.gz")
            check(expected_input in args,
                  f"{rule} stub saw unexpected read inputs: {args}")
            # Failure-on-rerun clears stale published outputs (no stale pass).
            p = run_shell(shell, root, {stub_key: "fail_after_output"})
            check(p.returncode != 0, f"{rule} failure was masked")
            check(not out_gz.exists() and not out_log.exists(),
                  f"{rule} failed rerun left stale outputs")
            assert_clean_tmp(root)
            # Empty assembly is accepted via the documented zero-contig path.
            if base == "spades":
                root2 = make_workdir(temp_dir(f"audit-shell-{rule}-empty-"))
                install_assembly_stubs(root2 / "stubs")
                for n in (1, 2):
                    g2.write_gz(root2, read_rel.format(n=n), "@r\nACGT\n+\nIIII\n")
                p = run_shell(shell, root2, {stub_key: "empty_assembly"})
                check(p.returncode == 0, f"{rule} empty assembly failed: {p.stderr}")
                out2 = root2 / f"intermediates/assembly/{assembler}/{assembler}-S1.{ext}"
                check(out2.exists() and read_gz(out2) == b"", "empty assembly not empty")
                assert_clean_tmp(root2)


def main():
    tests = [
        test_static_optional_contract_and_mutations,
        test_default_plan_and_engine_boundary,
        test_gtdbtk_plan_default_off_and_enabled,
        test_custom_sheet_and_cohort_recipe,
        test_branch_plans_no_optional_skips,
        test_anchor_removal_mutation_engine_038,
        test_spades_and_megahit_twin_shells,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    for root in TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

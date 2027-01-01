#!/usr/bin/env python3
"""User-facing documentation, metadata and sanitization guards for oxo-flow-mag."""
import json
import re
import sys
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
README = REPO / "README.md"
METADATA = REPO / "metadata.json"
MAIN = REPO / "main.oxoflow"


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def rule_block_count():
    files = [MAIN] + sorted((REPO / "modules").glob("*.oxoflow"))
    return sum(len(re.findall(r"^\[\[rules\]\]\s*$", f.read_text(), re.M)) for f in files)


def test_readme_structure_and_commands():
    text = README.read_text()
    for heading in (
        "## Overview", "## Installation", "## Usage", "### Run on your own data",
        "## Configuration", "## Outputs and QC", "## Gated branches",
        "## Upstream fidelity and limitations", "## Test", "## Source", "## License",
    ):
        check(heading in text, f"README missing section: {heading}")
    for needle in (
        "oxo-flow validate main.oxoflow",
        "oxo-flow dry-run main.oxoflow --samples first:1",
        "oxo-flow run main.oxoflow -j 8",
        "input_dir=/data/reads",
        "reads_sheet",
        "--samples @",
        "run_gtdbtk=true",
        "gtdbtk_r232_data.tar.gz",
        "scripts/build_ale.sh --print-env-name",
        "bash scripts/build_ale.sh --check",
        "bash test/run.sh",
        "preserve_outputs",
        "upstream tool versions and resource labels with documented exceptions",
        "oxo-flow >= 0.17.0",
        "v0.36.1",
    ):
        check(needle in text, f"README missing user guidance: {needle!r}")
    # Every declared [config] key must be documented in the README tables.
    config = tomllib.loads(MAIN.read_text())["config"]
    missing = [k for k in config if f"`{k}`" not in text]
    check(not missing, f"README configuration tables omit config keys: {missing}")
    # Default mode and GTDB-Tk defaults must be stated explicitly.
    check("`run_gtdbtk = false`" in text or "`run_gtdbtk=false`" in text,
          "README must state that run_gtdbtk defaults to false")
    check("`cohort_samples`" in text and '"S1 S2"' in text,
          "README must document the default S1/S2 cohort constraint")
    check("122 of 389 rules" in text, "README must state the current default/total rule counts")


def test_usability_defect_guards():
    text = README.read_text()
    # GTDB R232 download recipe must use the working full_package path and
    # write to the same path passed as gtdb_db.
    good_url = ("https://data.gtdb.ecogenomic.org/releases/release232/232.0/"
                "auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz")
    bad_url = ("https://data.gtdb.ecogenomic.org/releases/release232/232.0/"
               "auxillary_files/gtdbtk_package/gtdbtk_r232_data.tar.gz")
    check(good_url in text, "README GTDB R232 recipe must use full_package/ URL")
    check(bad_url not in text, "README still contains the 404 GTDB R232 URL")
    check("-o /data/gtdbtk_r232_data.tar.gz" in text
          and "gtdb_db=/data/gtdbtk_r232_data.tar.gz" in text,
          "README GTDB curl output path must match gtdb_db path")
    # Unported bin-size filters must be documented as no-op/not ported.
    for key in ("bin_min_size", "bin_max_size"):
        row = next((ln for ln in text.splitlines() if f"| `{key}` |" in ln), "")
        check(row, f"README missing configuration row for {key}")
        low = row.lower()
        check("no-op" in low and "not ported" in low,
              f"README must mark {key} as a no-op/not ported: {row}")
    limitations = text.split("## Upstream fidelity and limitations", 1)[1]
    limitations = limitations.split("## Test", 1)[0]
    for key in ("bin_min_size", "bin_max_size"):
        check(key in limitations and "not ported" in limitations,
              f"README limitations must mention unported {key}")
    check("not ported" in MAIN.read_text().lower(),
          "main.oxoflow bin-size comment must warn the filter is not ported")
    # ale_per_base_output must be documented as a real switch and wired into
    # both ALE rule shells.
    ale_row = next((ln for ln in text.splitlines()
                    if "| `ale_per_base_output` |" in ln), "")
    check(ale_row, "README missing ale_per_base_output configuration row")
    check("--metagenome --nout" in ale_row
          and "`true` passes `--metagenome`" in ale_row,
          f"README ale_per_base_output row must document both flag sets: {ale_row}")
    mod = (REPO / "modules" / "05_binqc.oxoflow").read_text()
    check(mod.count("config.ale_per_base_output") == 2,
          "both ALE rule shells must read config.ale_per_base_output")
    # GUNC merge table requires both run_gunc and run_checkm.
    check("`gunc_merge_checkm.tsv` (with `run_gunc=true` and `run_checkm=true`)" in text,
          "README must state gunc_merge_checkm.tsv requires run_gunc=true and run_checkm=true")
    check("`gunc_merge_checkm.tsv` (with `run_gunc=true`)" not in text,
          "README still claims gunc_merge_checkm.tsv only needs run_gunc=true")
    # Test prerequisites must mention a python executable (some rule shells
    # call `python`, not only `python3`).
    test_section = text.split("## Test", 1)[1]
    check("`python` executable" in test_section and "python3" in test_section,
          "README test prerequisites must mention the python executable requirement")


def test_metadata_consistency():
    meta = json.loads(METADATA.read_text())
    desc = meta["description"]
    check(500 <= len(desc) <= 1500, f"metadata description length unexpected: {len(desc)}")
    check(desc.count(". ") + desc.endswith(".") in range(4, 7),
          "metadata description should be 2-5 user-facing sentences")
    for bad in ("same " + "commands", "same tool versions and commands", "#1667",
                "au" + "dit", "bioinfo", "BENCH" + "_HOME", "ghfast"):
        check(bad not in desc, f"metadata description contains forbidden text: {bad}")
    inst = meta["installation"]
    check("0.17.0" in inst["engine"] and "0.36.1" in inst["engine"],
          "metadata installation.engine must state >= 0.17.0 and CI-pinned 0.36.1")
    tool = inst["toolchain"]
    for needle in ("conda or mamba", "content-addressed", "ALE", "no container layer"):
        check(needle in tool, f"metadata toolchain missing {needle!r}: {tool}")
    req = "\n".join(inst["requirements"])
    for needle in ("run_gtdbtk=true", "R232", "gtdbtk_r232_data.tar.gz",
                   "reads_sheet", "metadata_file", "scripts/build_ale.sh",
                   "env list"):
        check(needle in req, f"metadata requirements missing {needle!r}")
    check(not any("container image" in r.lower() for r in inst["requirements"]),
          "metadata requirements still describe container images")
    check(meta["rule_count"] == rule_block_count(),
          f"metadata rule_count {meta['rule_count']} != module rule blocks {rule_block_count()}")


def test_workflow_defaults():
    data = tomllib.loads(MAIN.read_text())
    cfg = data["config"]
    check(cfg["run_gtdbtk"] is False, "main.oxoflow default run_gtdbtk must be false")
    check(cfg["gtdb_db"] == "", "main.oxoflow default gtdb_db must be empty")
    check(cfg["input_dir"] == "test/fixtures/raw", "unexpected default input_dir")
    check(cfg["out_dir"] == "results", "unexpected default out_dir")
    check(cfg["reads_sheet"] == "", "unexpected default reads_sheet")
    check(cfg["cohort_samples"] == "S1 S2", "unexpected default cohort_samples")
    wf = data["workflow"]
    check(wf["metadata_file"] == "test/fixtures/reads_sheet.tsv",
          "unexpected default metadata_file")
    groups = data["sample_groups"]
    check(groups[0]["name"] == "cohort" and groups[0]["samples"] == ["S1", "S2"],
          "unexpected default sample group")
    text = MAIN.read_text()
    check("--arg metadata_file" in text and "reads_sheet" in text,
          "main.oxoflow metadata_file comment must explain the parse-time override limit")


def test_public_files_sanitized():
    public = [README, METADATA, MAIN, REPO / "NOTICE.md"]
    public += sorted((REPO / "modules").glob("*.oxoflow"))
    public += sorted((REPO / "scripts").glob("*"))
    public += sorted((REPO / "envs").glob("*.yaml"))
    forbidden = [
        "BENCH" + "_HOME", "bench" + "-slurm", "bioinfo" + "-wsx",
        "tx" + "-ubuntu", "csu" + "-bioinfo", "hpc" + "-login01",
        "ghfast" + ".top", "ghproxy", "bench " + "host", "fleet " + "bench",
        "scientific" + "-audit", "same tools, same versions, same " + "commands",
        "same " + "commands", "31.13." + "87.33", "/" + "home/", "/" + "Users/",
    ]
    for path in public:
        if not path.is_file() or path.name in ("LICENSE", "LICENSE.upstream"):
            continue
        text = path.read_text(errors="replace")
        for bad in forbidden:
            check(bad not in text, f"{path.relative_to(REPO)} contains forbidden text {bad!r}")
        if path.parent.name == "scripts":
            continue
        check("PR #" not in text, f"{path.relative_to(REPO)} contains an internal PR number")
    # README must not carry internal verification history or dated probe logs.
    readme = README.read_text()
    for bad in ("Historical live status", "Live queue", "Tiny-fixture live findings",
                "Live follow-up", "2026-12-19", "2026-12-20", "2026-12-21",
                "bioinfo", "live-verified", "G2 ", "fidelity row"):
        check(bad not in readme, f"README contains internal history text {bad!r}")
    # Test harness wiring for the new script-safety, ALE and docs guards.
    run = (REPO / "test" / "run.sh").read_text()
    for needle in ("test/lib_preserve.sh", "bash test/preserve_outputs_test.sh",
                   "python3 -B test/build_ale_test.py", "python3 -B test/usability_docs_test.py"):
        check(needle in run, f"test/run.sh missing guard invocation: {needle}")


def main():
    for fn in (test_readme_structure_and_commands, test_usability_defect_guards,
               test_metadata_consistency, test_workflow_defaults,
               test_public_files_sanitized):
        fn()
        print(f"  ok {fn.__name__}")
    print("PASS usability docs/metadata guards: structure, commands, config coverage, defaults, sanitization")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

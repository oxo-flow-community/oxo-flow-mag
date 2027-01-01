#!/usr/bin/env python3
"""Validate every rendered rule shell through the pinned oxo-flow engine.

The workflow's offline suite renders shells and runs them under bash directly;
this test additionally invokes the real pinned `oxo-flow run` engine against
one synthetic probe rule per rule template, using a fake conda backend so the
engine reaches its shell validation path without executing tools. The engine
must not report `Shell command blocked` / `unparseable recursive deletion`
for any rule shell.
"""
import sys
sys.dont_write_bytecode = True

import json
import os
import re
import shutil
import subprocess
import tempfile
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_testlib import (
    OXO, REPO, TestFailure, check, make_variant, render_shells, write_sh_stub,
)

TEMP_ROOTS = []


def temp_dir(prefix):
    p = Path(tempfile.mkdtemp(prefix=prefix))
    TEMP_ROOTS.append(p)
    return p


def all_rule_names():
    names = set()
    for f in sorted((REPO / "modules").glob("*.oxoflow")):
        names |= {r["name"] for r in tomllib.loads(f.read_text()).get("rules", [])}
    return names


BASE_REPLACEMENTS = [
    ("\nbbnorm = false\n", "\nbbnorm = true\n"),
    ("\nhost_fasta = \"\"\n", f'\nhost_fasta = "{REPO / "test/fixtures/marker_genes.fasta"}"\n'),
    ("\nrefine_bins_dastool = false\n", "\nrefine_bins_dastool = true\n"),
    ("\nrun_checkm = false\n", "\nrun_checkm = true\n"),
    ("\ncheckm_db = \"\"\n", '\ncheckm_db = "resources/checkm"\n'),
    ("\nrun_checkm2 = false\n", "\nrun_checkm2 = true\n"),
    ("\ncheckm2_db = \"\"\n", '\ncheckm2_db = "resources/checkm2"\n'),
    ("\nrun_gunc = false\n", "\nrun_gunc = true\n"),
    ("\ngunc_db = \"\"\n", '\ngunc_db = "resources/gunc"\n'),
    ("\ncat_db = \"\"\n", '\ncat_db = "resources/CAT"\n'),
    ("\ncat_classify_unbinned = false\n", "\ncat_classify_unbinned = true\n"),
    ("\ngenerate_bigmag_file = false\n", "\ngenerate_bigmag_file = true\n"),
    ("\nancient_dna = false\n", "\nancient_dna = true\n"),
    ("\nlong_reads = \"\"\n", '\nlong_reads = "test/fixtures/longreads_IL1.fastq.gz"\n'),
    ("\nlong_reads_qc = false\n", "\nlong_reads_qc = true\n"),
    ("\nskip_spadeshybrid = true\n", "\nskip_spadeshybrid = false\n"),
    ("\nrun_pypolca = false\n", "\nrun_pypolca = true\n"),
    ("\nrun_virus_identification = false\n", "\nrun_virus_identification = true\n"),
    ("\ngenomad_db = \"\"\n", '\ngenomad_db = "resources/genomad"\n'),
    ("\nmetaeuk_db = \"\"\n", '\nmetaeuk_db = "resources/metaeuk"\n'),
    ("\nbin_domain_classification = false\n", "\nbin_domain_classification = true\n"),
    ("\ngtdb_db = \"\"\n", '\ngtdb_db = "resources/gtdb"\n'),
    ("\nrun_gtdbtk = false\n", "\nrun_gtdbtk = true\n"),
]

VARIANTS = [
    ("default", []),
    # bbnorm-only variant: spades_bbnorm is gated off in all-on by the
    # hybrid-assembly precedence, so render it explicitly here.
    ("bbnorm", [("\nbbnorm = false\n", "\nbbnorm = true\n")]),
    ("all-on", BASE_REPLACEMENTS),
    ("sheet", BASE_REPLACEMENTS + [
        ("\nreads_sheet = \"\"\n", '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ("\nsamples = [\"S1\", \"S2\"]\n",
         '\nsamples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]\n'),
    ]),
    # Sheet variant without bbnorm renders the unnormalized sheet assembly
    # templates (the bbnorm variants above render their *_bbnorm twins).
    ("sheet-plain", [
        ("\nreads_sheet = \"\"\n", '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ("\nsamples = [\"S1\", \"S2\"]\n",
         '\nsamples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]\n'),
    ]),
]


def collect_shells():
    rule_names = all_rule_names()
    chosen = {}
    seen = set()
    for label, repl in VARIANTS:
        root = make_variant(str(temp_dir(f"engvar-{label}-")), repl)
        shells = render_shells("main.oxoflow", cwd=root)
        for key, shell in shells.items():
            matches = [r for r in rule_names if key == r or key.startswith(r + "_")]
            if not matches:
                continue
            rule = max(matches, key=len)
            seen.add(rule)
            if rule not in chosen:
                chosen[rule] = (key, shell)
    missing = sorted(rule_names - seen)
    check(not missing, f"config variants did not render rule templates: {missing}")
    return chosen


def main():
    chosen = collect_shells()
    wd = temp_dir("engine-shell-validation-")
    (wd / "env.yaml").write_text("name: probe\ndependencies:\n  - python=3.12\n")
    fakebin = wd / "fakebin"
    write_sh_stub(fakebin, "conda", r"""
#!/usr/bin/env bash
case "$*" in
  --version) echo "conda 24.1.0" ;;
  *"info --base"*) echo "/tmp/oxo-fake-conda-base" ;;
  *"info --json"*) echo '{"root_prefix":"/tmp/oxo-fake-conda-base"}' ;;
  *"env list"*) echo '{"envs":["/tmp/oxo-fake-conda-base"]}' ;;
esac
exit 0
""")
    lines = [
        '[workflow]',
        'name = "engine-shell-probe"',
        '[defaults]',
        'threads = 1',
        'memory = "1G"',
    ]
    order = sorted(chosen)
    for i, rule in enumerate(order):
        key, shell = chosen[rule]
        pname = f"probe_{i:03d}"
        lines += [
            '[[rules]]',
            f'name = "{pname}"',
            f'output = ["{pname}.out"]',
            f'shell = {json.dumps(shell)}',
            '[rules.environment]',
            'conda = "env.yaml"',
        ]
    workflow = wd / "probe.oxoflow"
    workflow.write_text("\n".join(lines) + "\n")
    env = os.environ.copy()
    for key in ("CONDA_EXE", "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_SHLVL",
                "MAMBA_EXE", "CONDA_PYTHON_EXE"):
        env.pop(key, None)
    env["PATH"] = f"{fakebin}:{env.get('PATH', '')}"
    p = subprocess.run(
        [OXO, "run", str(workflow), "--workdir", str(wd / "work"),
         "--skip-env-setup", "--no-ai-recover", "-k", "-j", "8"],
        cwd=str(wd), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, timeout=300,
    )
    out = p.stdout
    blocked = [ln for ln in out.splitlines()
               if "Shell command blocked" in ln or "unparseable recursive deletion" in ln]
    check(not blocked,
          f"pinned engine rejected shell(s): {blocked[:5]}")
    # Confirm every probe reached the engine execution/validation path.
    attempted = set(re.findall(r"rule '?(probe_\d+)'? failed", out))
    if len(attempted) < len(order):
        attempted |= set(re.findall(r'"rule":"(probe_\d+)"', out))
    check(len(attempted) == len(order),
          f"only {len(attempted)}/{len(order)} probe rules reached engine validation")
    # Mutation self-test: the engine's shell validation path must still
    # reject a clearly dangerous recursive deletion. Use a fixed /tmp probe
    # path rather than a variable/trap pattern: oxo-flow 0.38 now accepts
    # quoted `trap 'rm -rf "$scratch"' EXIT` (safe mktemp temp cleanup), so
    # the old self-test pattern is no longer a valid rejection probe. A
    # fixed absolute path is rejected by both v0.36.1 and 0.38.0 (and is
    # harmless even if a future engine ever stopped rejecting it).
    bad = wd / "bad.oxoflow"
    bad.write_text(
        '[workflow]\nname = "bad-trap"\n[defaults]\nthreads = 1\nmemory = "1G"\n'
        '[[rules]]\nname = "bad"\noutput = ["bad.out"]\n'
        'shell = ' + json.dumps("rm -rf /tmp/oxo-mag-fixed-probe; echo hi > bad.out") + '\n'
        '[rules.environment]\nconda = "env.yaml"\n')
    q = subprocess.run(
        [OXO, "run", str(bad), "--workdir", str(wd / "badwork"),
         "--skip-env-setup", "--no-ai-recover"],
        cwd=str(wd), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, timeout=120,
    )
    check("Shell command blocked" in q.stdout,
          "engine validation self-test failed to reject unsafe recursive deletion")
    print(f"PASS engine shell validation: {len(order)} rendered rule shells accepted by {OXO}")
    for root in TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

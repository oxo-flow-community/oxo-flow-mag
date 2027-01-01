#!/usr/bin/env python3
"""Shared offline helpers for the oxo-flow-mag audit/boundary tests."""
import os
import re
import shutil
import subprocess
import tempfile
import textwrap
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO", "oxo-flow")
EXCLUDE = {".git", "results", ".oxo-flow", "logs", "__pycache__"}


class TestFailure(AssertionError):
    pass


def check(cond, msg):
    if not cond:
        raise TestFailure(msg)


def render_shells(workflow="main.oxoflow", cwd=None, rule=None, env=None):
    """Run oxo-flow debug and return {rule_instance_name: expanded_shell}."""
    cwd = Path(cwd or REPO)
    cmd = [OXO, "debug", str(workflow)]
    if rule:
        cmd += ["-r", rule]
    e = os.environ.copy()
    if env:
        e.update(env)
    p = subprocess.run(cmd, cwd=str(cwd), env=e, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=120)
    if p.returncode != 0:
        raise TestFailure(f"oxo-flow debug failed: {p.stdout[-3000:]}")
    out = p.stdout
    shells = {}
    parts = re.split(r"^── Rule: (\S+) ──\s*$", out, flags=re.M)
    for i in range(1, len(parts) - 1, 2):
        name, body = parts[i], parts[i + 1]
        m = re.search(r"^  Shell \(expanded\): ", body, flags=re.M)
        if not m:
            continue
        rest = body[m.end():]
        dep = re.search(r"\n  Dependencies: ", rest)
        shell = rest[:dep.start()] if dep else rest
        if shell.endswith("\n"):
            shell = shell[:-1]
        shells[name] = shell
    if not shells:
        raise TestFailure(f"no rendered shells for {workflow} rule={rule}")
    return shells


def shell_for(shells, rule, sample="S1"):
    for cand in (f"{rule}_cohort_{sample}", f"{rule}_{sample}", rule):
        if cand in shells:
            return shells[cand]
    matches = [k for k in shells if k == rule or k.startswith(rule + "_")]
    for m in matches:
        if m.endswith(f"_cohort_{sample}") or m.endswith(f"_{sample}"):
            return shells[m]
    if len(matches) == 1:
        return shells[matches[0]]
    raise TestFailure(f"no rendered shell for {rule} sample {sample}; got {sorted(shells)[:8]}")


def clone_repo(dst):
    """Copy the repo working tree (excluding run state/.git) to dst."""
    dst = Path(dst)
    dst.mkdir(parents=True, exist_ok=True)
    for root, dirs, files in os.walk(REPO):
        dirs[:] = [d for d in dirs if d not in EXCLUDE]
        rel = os.path.relpath(root, REPO)
        target = dst if rel == "." else dst / rel
        target.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(Path(root) / f, target / f)
    return dst


def mutate_rule_shell(module_path, rule_name, old, new):
    """Replace `old` with `new` inside the shell block of one rule."""
    text = Path(module_path).read_text()
    starts = [m.start() for m in re.finditer(r"^\[\[rules\]\]\s*$", text, re.M)]
    starts.append(len(text))
    for i in range(len(starts) - 1):
        chunk = text[starts[i]:starts[i + 1]]
        mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
        if not mname or mname.group(1) != rule_name:
            continue
        m = re.search(r'shell = """\n.*?\n"""', chunk, re.M | re.S)
        if not m:
            raise TestFailure(f"no shell block for {rule_name}")
        block = m.group(0)
        if old not in block:
            raise TestFailure(f"mutation target not found in {rule_name}: {old!r}")
        new_block = block.replace(old, new, 1)
        out = text[:starts[i]] + chunk[:m.start()] + new_block + chunk[m.end():] + text[starts[i + 1]:]
        Path(module_path).unlink()
        Path(module_path).write_text(out)
        return
    raise TestFailure(f"rule {rule_name} not found in {module_path}")


def make_variant(tmpdir, replacements, module_patches=None):
    """Clone the repo, apply line-level main.oxoflow replacements, optionally patch modules."""
    root = clone_repo(Path(tmpdir) / "repo")
    main = root / "main.oxoflow"
    text = main.read_text()
    for old, new in replacements:
        if old not in text:
            raise TestFailure(f"variant replacement not found: {old!r}")
        text = text.replace(old, new, 1)
    main.unlink()
    main.write_text(text)
    for module, rule, old, new in (module_patches or []):
        mutate_rule_shell(root / module, rule, old, new)
    return root


def write_stub(bindir, name, code):
    bindir = Path(bindir)
    bindir.mkdir(parents=True, exist_ok=True)
    path = bindir / name
    path.write_text("#!/usr/bin/env python3\n" + textwrap.dedent(code).lstrip("\n"))
    path.chmod(0o755)
    return path


def write_sh_stub(bindir, name, code):
    bindir = Path(bindir)
    bindir.mkdir(parents=True, exist_ok=True)
    path = bindir / name
    path.write_text("#!/usr/bin/env bash\n" + textwrap.dedent(code).lstrip("\n"))
    path.chmod(0o755)
    return path


def make_workdir(tmp, with_scripts=True):
    root = Path(tmp)
    root.mkdir(parents=True, exist_ok=True)
    (root / "tmp").mkdir(exist_ok=True)
    (root / "stubs").mkdir(exist_ok=True)
    if with_scripts:
        (root / "scripts").symlink_to(REPO / "scripts")
    return root


def run_shell(shell, root, env_extra=None, timeout=60):
    root = Path(root)
    env = os.environ.copy()
    env["PATH"] = f"{root / 'stubs'}:{env.get('PATH', '')}"
    env["TMPDIR"] = str(root / "tmp")
    env["STUB_ARGS"] = str(root / "stub_args.txt")
    if env_extra:
        env.update({k: str(v) for k, v in env_extra.items()})
    p = subprocess.run(["bash", "-c", shell], cwd=str(root), env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=timeout)
    return p


def read_gz(path):
    import gzip
    with gzip.open(path, "rb") as fh:
        return fh.read()


def assert_clean_tmp(root):
    leftovers = list((Path(root) / "tmp").iterdir())
    check(not leftovers, f"TMPDIR scratch leftovers: {leftovers}")


# Exact flat file set produced by `genomad download-database` (geNomad v1.11.2,
# mirrored by nf-core/mag 5.5.0 GENOMAD_DOWNLOAD stub plus version.txt).
GENOMAD_FLAT_DB_FILES = (
    "version.txt",
    "genomad_db", "genomad_db.dbtype", "genomad_db.index",
    "genomad_db.lookup", "genomad_db.source", "genomad_db_h",
    "genomad_db_h.dbtype", "genomad_db_h.index", "genomad_db_mapping",
    "genomad_db_taxonomy",
    "genomad_integrase_db", "genomad_integrase_db.dbtype",
    "genomad_integrase_db.index", "genomad_integrase_db.lookup",
    "genomad_integrase_db.source", "genomad_integrase_db_h",
    "genomad_integrase_db_h.dbtype", "genomad_integrase_db_h.index",
    "genomad_marker_metadata.tsv",
    "genomad_mini_db", "genomad_mini_db.dbtype", "genomad_mini_db.index",
    "genomad_mini_db.lookup", "genomad_mini_db.source", "genomad_mini_db_h",
    "genomad_mini_db_h.dbtype", "genomad_mini_db_h.index",
    "genomad_mini_db_mapping", "genomad_mini_db_taxonomy",
    "mini_set_ids", "names.dmp", "nodes.dmp",
    "plasmid_hallmark_annotation.txt", "virus_hallmark_annotation.txt",
)


def write_genomad_flat_db(path):
    """Create a minimal flat geNomad download-database directory fixture."""
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    for name in GENOMAD_FLAT_DB_FILES:
        (p / name).write_text("1.7\n" if name == "version.txt" else "stub\n")
    return p

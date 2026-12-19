#!/usr/bin/env python3
"""Offline conda env-spec / container-directive audit for oxo-flow-mag.

Checks every envs/*.yaml file:
  * name matches the file stem, channels are conda-forge/bioconda only
  * every dependency is an exact `name=version` pin (no ranges, wildcards,
    URLs, git refs, or pip blocks); the only documented exception is the
    ALE source-build toolchain (make/gcc/zlib) in envs/ale.yaml
  * every env spec is referenced by a rule and every rule's conda spec exists
  * no residual docker/singularity/container directives in workflow/env files
"""
import sys
sys.dont_write_bytecode = True
import re
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ALLOWED_CHANNELS = {"conda-forge", "bioconda"}
# envs/ale.yaml builds the pinned ALE source tag with a compiler toolchain;
# documented in README ("ALE (one-time source build)").
UNPINNED_ALLOWLIST = {("envs/ale.yaml", "make"), ("envs/ale.yaml", "gcc"),
                      ("envs/ale.yaml", "zlib")}
PIN_RE = re.compile(r"^(?:[A-Za-z0-9_.-]+::)?[A-Za-z0-9_.+-]+=[0-9][A-Za-z0-9_.+-]*$")


class AuditError(AssertionError):
    pass


def parse_env(path):
    text = path.read_text()
    name = None
    channels = []
    deps = []
    section = None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        if line.startswith("name:"):
            name = line.split(":", 1)[1].strip()
            section = None
        elif line.startswith("channels:"):
            section = "channels"
        elif line.startswith("dependencies:"):
            section = "dependencies"
        elif line.startswith(" ") and line.strip().startswith("- "):
            item = line.strip()[2:].strip()
            if section == "channels":
                channels.append(item)
            elif section == "dependencies":
                deps.append(item)
    return name, channels, deps, text


def main():
    root = REPO
    errors = []
    env_files = sorted((root / "envs").glob("*.yaml"))
    if not env_files:
        errors.append("no envs/*.yaml files found")
    referenced = set()
    for f in sorted((root / "modules").glob("*.oxoflow")) + [root / "main.oxoflow"]:
        text = f.read_text()
        for m in re.finditer(r'conda\s*=\s*"([^"]+)"', text):
            referenced.add(m.group(1))
        for pat in (r"(?m)^\s*container\s*[:=]", r"(?m)^\s*docker\s*[:=]",
                    r"(?m)^\s*singularity\s*[:=]", r"docker://", r"singularity:"):
            if re.search(pat, text):
                errors.append(f"residual container directive {pat!r} in {f.relative_to(root)}")
    total_deps = 0
    exact_deps = 0
    exceptions = []
    fully_pinned_specs = 0
    for path in env_files:
        rel = str(path.relative_to(root))
        name, channels, deps, text = parse_env(path)
        if name != path.stem:
            errors.append(f"{rel}: name {name!r} does not match stem {path.stem!r}")
        if not channels or any(c not in ALLOWED_CHANNELS for c in channels):
            errors.append(f"{rel}: invalid channels {channels}")
        if not deps:
            errors.append(f"{rel}: no dependencies")
        lowered = text.lower()
        for banned in ("pip:", "git+", "http://", "https://"):
            if banned in lowered:
                errors.append(f"{rel}: banned dependency source {banned!r}")
        spec_exact = True
        for dep in deps:
            total_deps += 1
            if PIN_RE.match(dep):
                exact_deps += 1
                continue
            if (rel, dep) in UNPINNED_ALLOWLIST:
                exceptions.append(f"{rel}:{dep}")
                spec_exact = False
                continue
            errors.append(f"{rel}: dependency is not an exact pin: {dep!r}")
            spec_exact = False
        if spec_exact:
            fully_pinned_specs += 1
        if ("conda = " in text) or ("container:" in text):
            errors.append(f"{rel}: unexpected conda/container directive")
    env_set = {f"envs/{p.name}" for p in env_files}
    if referenced != env_set:
        errors.append(f"env reference mismatch: unused={sorted(env_set-referenced)} missing={sorted(referenced-env_set)}")
    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1
    exc = ", ".join(sorted(exceptions)) if exceptions else "none"
    print(
        f"PASS env-pin audit: {len(env_files)} specs, {total_deps} direct deps "
        f"({exact_deps} exact pins, {len(exceptions)} documented exceptions: {exc}); "
        f"{fully_pinned_specs}/{len(env_files)} specs fully exact-pinned; "
        f"{len(referenced)} rule references; 0 container directives; "
        "NOT full exact closure (see documented exceptions)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Offline tests for the ALE build script and workflow ALE/GTDB-Tk wiring."""
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "scripts" / "build_ale.sh"
ENV_SPEC = REPO / "envs" / "ale.yaml"
TEMP_ROOTS = []


def temp_dir(prefix):
    p = Path(tempfile.mkdtemp(prefix=prefix))
    TEMP_ROOTS.append(p)
    return p


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def expected_env_name(spec_path):
    raw = Path(spec_path).read_bytes()
    m = re.search(r"^[ \t]*name[ \t]*:[ \t]*(.+?)[ \t]*$", raw.decode(), re.M)
    base = m.group(1).strip().strip('"').strip("'") if m else Path(spec_path).stem
    return f"{base}-{hashlib.sha256(raw).hexdigest()[:8]}"


def write_stub(path, body):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body)
    path.chmod(0o755)


def make_sandbox():
    root = temp_dir("mag-ale-test-")
    home, tmp, fakebin = root / "home", root / "tmp", root / "fakebin"
    for d in (home, tmp, fakebin):
        d.mkdir(parents=True, exist_ok=True)
    return root, home, tmp, fakebin


def install_conda_stub(fakebin, envs_json):
    write_stub(fakebin / "conda", f"""#!/usr/bin/env bash
if [ "${{1:-}}" = "env" ] && [ "${{2:-}}" = "list" ]; then
    cat "{envs_json}"
    exit 0
fi
exit 1
""")


def clean_env(root, home, tmp, fakebin, extra=None):
    env = os.environ.copy()
    for key in ("CONDA_PREFIX", "CONDA_EXE", "CONDA_DEFAULT_ENV", "CONDA_SHLVL",
                "MAMBA_EXE", "ALE_ENV_PREFIX", "ALE_TARBALL"):
        env.pop(key, None)
    env["HOME"] = str(home)
    env["TMPDIR"] = str(tmp)
    env["PATH"] = f"{fakebin}:/usr/bin:/bin:/usr/sbin:/sbin"
    if extra:
        env.update({k: str(v) for k, v in extra.items()})
    return env


def run_script(script, args, env, cwd=None, timeout=60):
    return subprocess.run(
        ["bash", str(script)] + list(args), cwd=str(cwd or REPO), env=env,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout,
    )


def make_env(root, name, binaries=("ALE", "synthReadGen")):
    prefix = root / "conda" / "envs" / name
    bin_dir = prefix / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for b in binaries:
        write_stub(bin_dir / b, "#!/bin/sh\nexit 0\n")
    return prefix


def make_toolchain(prefix, make_log):
    write_stub(prefix / "bin" / "make", f"""#!/usr/bin/env bash
set -euo pipefail
mkdir -p src
printf '#!/bin/sh\\necho ALE\\n' > src/ALE
printf '#!/bin/sh\\nexit 0\\n' > src/synthReadGen
printf 'print("ok")\\n' > src/helper.py
chmod +x src/ALE src/synthReadGen
echo built >> "{make_log}"
""")
    write_stub(prefix / "bin" / "gcc", "#!/bin/sh\nexit 0\n")


def test_static_and_defaults():
    text = SCRIPT.read_text()
    forbidden_terms = ("ghfast" + ".top", "ghproxy", "BENCH" + "_HOME",
                       "failure catalog", "bioinfo" + "-wsx", "tx" + "-ubuntu")
    for forbidden in forbidden_terms:
        check(forbidden not in text, f"build_ale.sh contains forbidden text: {forbidden}")
    check('https://github.com/sc932/ALE/archive/${ALE_TAG}.tar.gz' in text,
          "build_ale.sh must fetch the pinned upstream GitHub tarball")
    check("ALE_SHA=\"123457834c173f10710a0b4c2fcefd8c6fa62af11f6ad311f199c242c49e8f68\"" in text,
          "ALE tarball SHA-256 pin missing")
    check('"$actual" != "$ALE_SHA"' in text, "SHA-256 verification branch missing")
    check("envs/ale.yaml" in text and "content-addressed" in text,
          "build_ale.sh must target the env derived from envs/ale.yaml")

    main = (REPO / "main.oxoflow").read_text()
    m = re.search(r"^run_gtdbtk\s*=\s*(true|false)\s*$", main, re.M)
    check(m and m.group(1) == "false", "main.oxoflow default run_gtdbtk must be false")
    m = re.search(r'^gtdb_db\s*=\s*"([^"]*)"\s*$', main, re.M)
    check(m and m.group(1) == "", "main.oxoflow gtdb_db default must stay empty")
    check("--arg metadata_file" in main and "reads_sheet" in main,
          "metadata_file comment must document the reads_sheet switch and --arg limitation")
    mod = (REPO / "modules" / "05_binqc.oxoflow").read_text()
    check(mod.count('conda = "envs/ale.yaml"') == 2,
          "both ALE rules must declare envs/ale.yaml")
    for rule in ("ale_spades", "ale_megahit"):
        block = mod.split(f'name = "{rule}"', 1)[1].split("[[rules]]", 1)[0]
        check("build_ale.sh" in block, f"{rule} shell must point at build_ale.sh when ALE is missing")


def test_print_env_name():
    root, home, tmp, fakebin = make_sandbox()
    p = run_script(SCRIPT, ["--print-env-name"], clean_env(root, home, tmp, fakebin))
    check(p.returncode == 0, f"--print-env-name failed: {p.stderr}")
    expected = expected_env_name(ENV_SPEC)
    check(p.stdout.strip() == expected,
          f"expected env name {expected!r}, got {p.stdout.strip()!r}")


def make_isolated_build_repo(root):
    """Copy the build script/spec into a sandbox with a synthetic tarball."""
    root = Path(root)
    repo = root / "repo"
    (repo / "scripts").mkdir(parents=True)
    (repo / "envs").mkdir(parents=True)
    (repo / "envs" / "ale.yaml").write_bytes(ENV_SPEC.read_bytes())
    tarball = repo / "ALE-20180904.tar.gz"
    with tarfile.open(tarball, "w:gz") as tf:
        data = b"CFLAGS := -g -O3\nall:\n\t@true\n"
        ti = tarfile.TarInfo("ALE-20180904/src/makefile")
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))
    new_sha = sha256_file(tarball)
    script = repo / "scripts" / "build_ale.sh"
    script_text = re.sub(r'ALE_SHA="[0-9a-f]{64}"', f'ALE_SHA="{new_sha}"',
                         SCRIPT.read_text(), count=1)
    script.write_text(script_text)
    script.chmod(0o755)
    expected = expected_env_name(repo / "envs" / "ale.yaml")
    check(expected == expected_env_name(ENV_SPEC), "copied spec changed env name")
    return repo, tarball, expected


def test_help_complete():
    root, home, tmp, fakebin = make_sandbox()
    p = run_script(SCRIPT, ["--help"], clean_env(root, home, tmp, fakebin))
    check(p.returncode == 0, f"--help failed: {p.stderr}")
    out = p.stdout
    for needle in (
        "Usage:",
        "bash scripts/build_ale.sh [--env-prefix DIR] [--check|--print-env-name] [--force]",
        "ALE_ENV_PREFIX=/path/to/ale-<hash8> bash scripts/build_ale.sh",
        "ALE_TARBALL=/path/to/ALE-20180904.tar.gz bash scripts/build_ale.sh",
        "bash scripts/build_ale.sh --check",
    ):
        check(needle in out, f"--help missing usage example {needle!r}: {out}")
    last = out.rstrip().splitlines()[-1].strip()
    check(last == "bash scripts/build_ale.sh --check   # verify ALE + synthReadGen are installed",
          f"--help output appears truncated; last line: {last!r}")


def test_relative_paths_canonicalized():
    # Relative --env-prefix must resolve before the scratch build cd.
    for label, use_flag in (("--env-prefix", True), ("ALE_ENV_PREFIX", False)):
        root, home, tmp, fakebin = make_sandbox()
        repo, tarball, expected = make_isolated_build_repo(root)
        prefix = repo / "conda" / "envs" / expected
        (prefix / "bin").mkdir(parents=True)
        json_path = root / "envs.json"
        json_path.write_text(json.dumps({"envs": []}))
        install_conda_stub(fakebin, json_path)
        make_log = root / "make.log"
        make_toolchain(prefix, make_log)
        rel_prefix = f"conda/envs/{expected}"
        env = clean_env(root, home, tmp, fakebin, {"ALE_TARBALL": str(tarball)})
        if use_flag:
            args = ["--env-prefix", rel_prefix]
        else:
            env["ALE_ENV_PREFIX"] = rel_prefix
            args = []
        p = run_script(repo / "scripts" / "build_ale.sh", args, env, cwd=repo)
        check(p.returncode == 0,
              f"relative {label} build failed: {p.stderr}")
        check((prefix / "bin" / "ALE").is_file(),
              f"relative {label} did not install ALE into the prefix")
        check((prefix / "bin" / "synthReadGen").is_file(),
              f"relative {label} did not install synthReadGen")
        check(make_log.read_text().count("built") == 1,
              f"relative {label} make invocation count wrong")

    # Relative ALE_TARBALL must resolve against the caller's cwd.
    root, home, tmp, fakebin = make_sandbox()
    repo, tarball, expected = make_isolated_build_repo(root)
    prefix = repo / "conda" / "envs" / expected
    (prefix / "bin").mkdir(parents=True)
    json_path = root / "envs.json"
    json_path.write_text(json.dumps({"envs": []}))
    install_conda_stub(fakebin, json_path)
    make_log = root / "make.log"
    make_toolchain(prefix, make_log)
    env = clean_env(root, home, tmp, fakebin,
                    {"ALE_TARBALL": tarball.name})
    p = run_script(repo / "scripts" / "build_ale.sh",
                   ["--env-prefix", str(prefix)], env, cwd=repo)
    check(p.returncode == 0, f"relative ALE_TARBALL build failed: {p.stderr}")
    check((prefix / "bin" / "ALE").is_file(),
          "relative ALE_TARBALL build did not install ALE")
    check(make_log.read_text().count("built") == 1,
          "relative ALE_TARBALL make invocation count wrong")

    # A missing relative tarball fails clearly with the original path.
    root, home, tmp, fakebin = make_sandbox()
    repo, _tarball, expected = make_isolated_build_repo(root)
    prefix = repo / "conda" / "envs" / expected
    (prefix / "bin").mkdir(parents=True)
    json_path = root / "envs.json"
    json_path.write_text(json.dumps({"envs": []}))
    install_conda_stub(fakebin, json_path)
    make_toolchain(prefix, root / "make.log")
    env = clean_env(root, home, tmp, fakebin,
                    {"ALE_TARBALL": "missing-ale.tar.gz"})
    p = run_script(repo / "scripts" / "build_ale.sh",
                   ["--env-prefix", str(prefix)], env, cwd=repo)
    check(p.returncode != 0, "missing relative ALE_TARBALL should fail")
    check("ALE_TARBALL not found: missing-ale.tar.gz" in p.stderr,
          f"missing relative ALE_TARBALL error unclear: {p.stderr}")
    check(not (prefix / "bin" / "ALE").exists(),
          "missing ALE_TARBALL installed ALE")


def cd_succeeds(path):
    return subprocess.run(
        ["bash", "-c", 'cd "$1"', "sh", str(path)],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    ).returncode == 0


def test_inaccessible_env_prefix_fails_closed():
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        print("  SKIP test_inaccessible_env_prefix_fails_closed (running as root)")
        return
    root, home, tmp, fakebin = make_sandbox()
    expected = expected_env_name(ENV_SPEC)
    json_path = root / "envs.json"
    install_conda_stub(fakebin, json_path)
    prefix = make_env(root, expected, binaries=())
    make_log = root / "make.log"
    make_toolchain(prefix, make_log)

    def assert_fails_closed(label, args, env):
        os.chmod(prefix, 0)
        try:
            if cd_succeeds(prefix):
                return False
            p = run_script(SCRIPT, args, env)
            check(p.returncode != 0, f"{label}: inaccessible prefix must fail")
            check("cannot access" in p.stderr and "canonicaliz" in p.stderr,
                  f"{label}: error must explain the inaccessible prefix: {p.stderr}")
            check("--env-prefix ''" not in p.stderr
                  and "ALE is not built in  (" not in p.stderr,
                  f"{label}: must not continue with an empty prefix: {p.stderr}")
            check("not found" not in p.stderr,
                  f"{label}: must not misreport an inaccessible prefix as not found: {p.stderr}")
            return True
        finally:
            os.chmod(prefix, 0o755)

    checked = 0
    env = clean_env(root, home, tmp, fakebin)
    if assert_fails_closed("--env-prefix --check",
                           ["--env-prefix", str(prefix), "--check"], env):
        checked += 1
    env_build = clean_env(root, home, tmp, fakebin,
                          {"ALE_TARBALL": "missing.tar.gz"})
    if assert_fails_closed("--env-prefix build",
                           ["--env-prefix", str(prefix)], env_build):
        checked += 1
    env_conda = clean_env(root, home, tmp, fakebin,
                          {"CONDA_PREFIX": str(prefix)})
    if assert_fails_closed("CONDA_PREFIX --check", ["--check"], env_conda):
        checked += 1
    json_path.write_text(json.dumps({"envs": [str(prefix)]}))
    env_discovered = clean_env(root, home, tmp, fakebin)
    if assert_fails_closed("conda env list --check", ["--check"], env_discovered):
        checked += 1
    check(checked == 4,
          f"inaccessible-prefix canonicalization test exercised {checked}/4 branches")
    check(not make_log.exists(), "inaccessible prefix must fail before invoking make")


def test_missing_env_actionable():
    root, home, tmp, fakebin = make_sandbox()
    json_path = root / "envs.json"
    json_path.write_text('{"envs": []}')
    install_conda_stub(fakebin, json_path)
    curl_log = root / "curl.log"
    write_stub(fakebin / "curl", f"#!/usr/bin/env bash\necho called >> \"{curl_log}\"\nexit 7\n")
    expected = expected_env_name(ENV_SPEC)
    p = run_script(SCRIPT, ["--check"], clean_env(root, home, tmp, fakebin))
    check(p.returncode != 0, "missing env should fail")
    check(expected in p.stderr, "missing-env error must name the expected env")
    check(f"conda env create -n {expected} -f envs/ale.yaml" in p.stderr,
          "missing-env error must show how to create the content-addressed env")
    check("build_ale.sh --check" in p.stderr, "missing-env error must show verification command")
    check(not curl_log.exists(), "missing env must fail before any download")


def test_env_prefix_checks():
    root, home, tmp, fakebin = make_sandbox()
    expected = expected_env_name(ENV_SPEC)
    json_path = root / "envs.json"
    json_path.write_text('{"envs": []}')
    install_conda_stub(fakebin, json_path)

    wrong = make_env(root, "ale")
    env = clean_env(root, home, tmp, fakebin)
    p = run_script(SCRIPT, ["--env-prefix", str(wrong), "--check"], env)
    check(p.returncode != 0 and "content-addressed environment" in p.stderr,
          "explicit prefix with a non-declared env name must be refused")

    prefix = make_env(root, expected, binaries=("ALE",))
    p = run_script(SCRIPT, ["--env-prefix", str(prefix), "--check"], env)
    check(p.returncode != 0 and "synthReadGen" in p.stderr,
          "--check must fail closed when synthReadGen is missing")
    write_stub(prefix / "bin" / "synthReadGen", "#!/bin/sh\nexit 0\n")
    p = run_script(SCRIPT, ["--env-prefix", str(prefix), "--check"], env)
    check(p.returncode == 0 and "ALE ready" in p.stdout, f"--check should pass: {p.stderr}")

    # An unrelated active CONDA_PREFIX (base env) must not block discovery.
    json_path.write_text(json.dumps({"envs": [str(prefix)]}))
    env_base = clean_env(root, home, tmp, fakebin, {"CONDA_PREFIX": str(root / "base")})
    p = run_script(SCRIPT, ["--check"], env_base)
    check(p.returncode == 0, f"unrelated CONDA_PREFIX should be ignored: {p.stderr}")
    # A matching active CONDA_PREFIX is used directly.
    env_act = clean_env(root, home, tmp, fakebin, {"CONDA_PREFIX": str(prefix)})
    p = run_script(SCRIPT, ["--check"], env_act)
    check(p.returncode == 0, f"matching CONDA_PREFIX should work: {p.stderr}")


def test_build_flow_isolated_repo():
    root, home, tmp, fakebin = make_sandbox()
    repo = root / "repo"
    (repo / "scripts").mkdir(parents=True)
    (repo / "envs").mkdir(parents=True)
    spec = ENV_SPEC.read_bytes()
    (repo / "envs" / "ale.yaml").write_bytes(spec)
    # Deterministic synthetic tarball with the expected top-level layout.
    tarball = root / "ALE-20180904.tar.gz"
    with tarfile.open(tarball, "w:gz") as tf:
        data = b"CFLAGS := -g -O3\nall:\n\t@true\n"
        ti = tarfile.TarInfo("ALE-20180904/src/makefile")
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))
    new_sha = sha256_file(tarball)
    script_text = SCRIPT.read_text()
    script_text = re.sub(r'ALE_SHA="[0-9a-f]{64}"', f'ALE_SHA="{new_sha}"', script_text, count=1)
    script = repo / "scripts" / "build_ale.sh"
    script.write_text(script_text)
    script.chmod(0o755)
    expected = expected_env_name(repo / "envs" / "ale.yaml")
    check(expected == expected_env_name(ENV_SPEC), "copied spec changed env name")

    json_path = root / "envs.json"
    install_conda_stub(fakebin, json_path)
    prefix = root / "conda" / "envs" / expected
    (prefix / "bin").mkdir(parents=True)
    json_path.write_text(json.dumps({"envs": [str(prefix)]}))
    make_log = root / "make.log"
    make_toolchain(prefix, make_log)
    curl_log = root / "curl.log"
    write_stub(fakebin / "curl", f"#!/usr/bin/env bash\necho called > \"{curl_log}\"\nexit 7\n")
    env = clean_env(root, home, tmp, fakebin, {
        "ALE_TARBALL": str(tarball), "FAKE_MAKE_LOG": str(make_log),
    })
    p = run_script(script, [], env, cwd=repo)
    check(p.returncode == 0, f"offline build failed: {p.stderr}")
    check((prefix / "bin" / "ALE").is_file(), "ALE not installed")
    check((prefix / "bin" / "synthReadGen").is_file(), "synthReadGen not installed")
    check(os.access(prefix / "bin" / "ALE", os.X_OK), "ALE not executable")
    check((prefix / "bin" / "helper.py").is_file(), "helper python not installed")
    check(make_log.read_text().count("built") == 1, "make not called exactly once")
    check(not curl_log.exists(), "local ALE_TARBALL must not invoke curl")
    p = run_script(script, ["--check"], env, cwd=repo)
    check(p.returncode == 0 and "ALE ready" in p.stdout, f"post-build check failed: {p.stderr}")
    p = run_script(script, [], env, cwd=repo)
    check(p.returncode == 0 and "already built" in p.stdout, "idempotent rebuild should skip make")
    check(make_log.read_text().count("built") == 1, "idempotent run re-ran make")
    p = run_script(script, ["--force"], env, cwd=repo)
    check(p.returncode == 0, f"--force rebuild failed: {p.stderr}")
    check(make_log.read_text().count("built") == 2, "--force did not rebuild")


def test_checksum_mismatch_and_download():
    root, home, tmp, fakebin = make_sandbox()
    expected = expected_env_name(ENV_SPEC)
    prefix = make_env(root, expected, binaries=())
    make_toolchain(prefix, root / "make.log")
    json_path = root / "envs.json"
    json_path.write_text(json.dumps({"envs": [str(prefix)]}))
    install_conda_stub(fakebin, json_path)
    bad = root / "bad.tar.gz"
    bad.write_bytes(b"not the pinned ALE tarball\n")
    env = clean_env(root, home, tmp, fakebin, {"ALE_TARBALL": str(bad)})
    p = run_script(SCRIPT, ["--env-prefix", str(prefix)], env)
    check(p.returncode != 0 and "SHA-256 mismatch" in p.stderr,
          f"bad local tarball must fail checksum verification: {p.stderr}")
    check(not (prefix / "bin" / "ALE").exists(), "checksum failure installed ALE")
    check(not (root / "make.log").exists(), "checksum failure invoked make")

    # Download path: stub curl writes garbage and records its URL arguments.
    curl_log = root / "curl-args.log"
    write_stub(fakebin / "curl", f"""#!/usr/bin/env bash
set -euo pipefail
echo "$*" >> "{curl_log}"
out=""
while [ $# -gt 0 ]; do
    if [ "$1" = "-o" ]; then out="$2"; shift 2; else shift; fi
done
[ -n "$out" ] || exit 2
printf 'garbage\\n' > "$out"
""")
    p = run_script(SCRIPT, ["--env-prefix", str(prefix)], clean_env(root, home, tmp, fakebin))
    check(p.returncode != 0 and "SHA-256 mismatch" in p.stderr,
          f"download path checksum failure not reported: {p.stderr}")
    calls = curl_log.read_text().strip().splitlines()
    check(len(calls) == 1, f"expected exactly one upstream fetch attempt, got {calls}")
    check("https://github.com/sc932/ALE/archive/20180904.tar.gz" in calls[0],
          f"unexpected download URL: {calls[0]}")
    for mirror in ("ghfast", "ghproxy", "mirror"):
        check(mirror not in calls[0], f"mirror domain used: {calls[0]}")


def main():
    tests = [
        test_static_and_defaults,
        test_help_complete,
        test_print_env_name,
        test_missing_env_actionable,
        test_inaccessible_env_prefix_fails_closed,
        test_env_prefix_checks,
        test_relative_paths_canonicalized,
        test_build_flow_isolated_repo,
        test_checksum_mismatch_and_download,
    ]
    for fn in tests:
        fn()
        print(f"  ok {fn.__name__}")
    for root in TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)
    print("PASS build_ale tests: env-name derivation, fail-actionable paths, isolated offline build, idempotence, checksum gate, upstream-only download")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

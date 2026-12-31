#!/usr/bin/env python3
"""Deterministic stubs for test/branch_coverage_phase1_tests.py."""
from audit_testlib import write_stub


def install_fastqc_stub(bindir):
    write_stub(bindir, "fastqc", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("fastqc " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("fastqc stub: " + msg + "\n")
    sys.exit(2)

opts = {}
quiet = False
files = []
i = 0
while i < len(args):
    a = args[i]
    if a == "--quiet":
        if quiet:
            fail("duplicate --quiet")
        quiet = True
        i += 1
    elif a in ("--threads", "--memory"):
        if a in opts or i + 1 >= len(args) or not args[i + 1].isdigit():
            fail("bad " + a)
        opts[a] = args[i + 1]
        i += 2
    elif a.startswith("-"):
        fail("unexpected option " + a)
    else:
        files.append(a)
        i += 1
if not quiet:
    fail("missing --quiet")
if "--threads" not in opts or not (1 <= int(opts["--threads"]) <= 256):
    fail("threads out of range")
if "--memory" not in opts or not (100 <= int(opts["--memory"]) <= 10000):
    fail("memory out of range (upstream clamp 100-10000 MB)")
if not files or len(files) > 2:
    fail("expected one or two FASTQ inputs, got " + repr(files))

def seq_count(path):
    n = 0
    with gzip.open(path, "rt") as fh:
        for idx, _ in enumerate(fh):
            if idx % 4 == 0:
                n += 1
    return n

mode = os.environ.get("FASTQC_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
meta = []
for f in files:
    base = os.path.basename(f)
    if not base.endswith(".fastq.gz"):
        fail("input is not a .fastq.gz name: " + base)
    if not os.path.isfile(f) or os.path.getsize(f) == 0:
        fail("missing/empty input " + f)
    stem = base[:-len(".fastq.gz")]
    count = seq_count(f)
    meta.append(f"{stem}|{os.path.realpath(f)}|{count}")
    html = (f"<html><head><title>{stem}</title></head><body>"
            f"<div>Total Sequences: {count}</div></body></html>\n")
    target = stem + "_fastqc.html"
    if mode == "missing_first" and f == files[0]:
        continue
    if mode == "missing_second" and len(files) > 1 and f == files[1]:
        continue
    if mode == "empty_first" and f == files[0]:
        open(target, "w").write("")
        continue
    if mode == "empty_second" and len(files) > 1 and f == files[1]:
        open(target, "w").write("")
        continue
    open(target, "w").write(html)
    open(stem + "_fastqc.zip", "wb").write(b"PK\x03\x04stubzip")
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("fastqc_meta " + ";".join(meta) + "\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_spades_sheet_stub(bindir):
    write_stub(bindir, "spades.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("spades.py " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("spades.py stub: " + msg + "\n")
    sys.exit(2)

opts = {}
meta = False
i = 0
while i < len(args):
    a = args[i]
    if a == "--meta":
        if meta:
            fail("duplicate --meta")
        meta = True
        i += 1
    elif a in ("--threads", "--memory", "--12", "-o"):
        if a in opts or i + 1 >= len(args):
            fail("bad " + a)
        opts[a] = args[i + 1]
        i += 2
    else:
        fail("unexpected argument: " + repr(a))
if not meta:
    fail("missing --meta")
for key in ("--threads", "--memory", "--12", "-o"):
    if key not in opts:
        fail("missing " + key)
if opts["--12"] != "reads.fastq.gz":
    fail("expected --12 reads.fastq.gz, got " + repr(opts["--12"]))
if opts["-o"] != "./":
    fail("expected -o ./")
for key in ("--threads", "--memory"):
    if not opts[key].isdigit() or int(opts[key]) <= 0:
        fail(key + " requires a positive numeric value")
f = opts["--12"]
if not os.path.isfile(f) or os.path.getsize(f) == 0:
    fail("missing/empty interleaved input " + f)
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("spades.py input " + os.path.realpath(f) + "\n")
mode = os.environ.get("SPADES_SHEET_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = opts["-o"]
os.makedirs(out, exist_ok=True)
if mode == "no_scaffolds":
    open(os.path.join(out, "spades.log"), "w").write("SPAdes: 0 contigs, 0 bp\n")
    sys.exit(0)
if mode == "empty_assembly":
    open(os.path.join(out, "scaffolds.fasta"), "w").close()
else:
    open(os.path.join(out, "scaffolds.fasta"), "w").write(">contig_1\nACGTACGT\n")
if mode != "missing_log":
    log = "" if mode == "empty_log" else "SPAdes: 1 contigs, 8 bp\n"
    open(os.path.join(out, "spades.log"), "w").write(log)
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_megahit_sheet_stub(bindir):
    write_stub(bindir, "megahit", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("megahit " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("megahit stub: " + msg + "\n")
    sys.exit(2)

opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a in ("-m", "-t", "--12", "-r", "--out-prefix"):
        if a in opts or i + 1 >= len(args):
            fail("bad " + a)
        opts[a] = args[i + 1]
        i += 2
    else:
        fail("unexpected argument: " + repr(a))
if "--out-prefix" not in opts:
    fail("missing --out-prefix")
for key in ("-m", "-t"):
    if key not in opts or not opts[key].isdigit() or int(opts[key]) <= 0:
        fail(key + " requires a positive numeric value")
has_interleaved = "--12" in opts
has_single = "-r" in opts
if has_interleaved == has_single:
    fail("expected exactly one of --12 or -r")
if opts.get("--12", opts.get("-r")) != "reads.fastq.gz":
    fail("expected reads.fastq.gz input")
expect = os.environ.get("MEGAHIT_EXPECT_MODE", "")
if expect == "interleaved" and not has_interleaved:
    fail("expected --12 interleaved branch")
if expect == "single" and not has_single:
    fail("expected -r single branch")
f = opts.get("--12", opts.get("-r"))
if not os.path.isfile(f) or os.path.getsize(f) == 0:
    fail("missing/empty input " + f)
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("megahit input " + os.path.realpath(f) + "\n")
mode = os.environ.get("MEGAHIT_SHEET_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = "megahit_out"
inter = os.path.join(out, "intermediate_contigs")
os.makedirs(inter, exist_ok=True)
prefix = opts["--out-prefix"]
if mode != "missing_contigs":
    data = b""
    if mode != "empty_contigs":
        data = b">k1\nACGTACGT\n"
    open(os.path.join(out, prefix + ".contigs.fa"), "wb").write(data)
if mode != "missing_log":
    log = "" if mode == "empty_log" else "megahit log: 1 contig, 8 bp\n"
    open(os.path.join(out, prefix + ".log"), "w").write(log)
open(os.path.join(inter, "inter.fa"), "w").write(">i1\nACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_pigz_stub(bindir):
    write_stub(bindir, "pigz", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("pigz " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("pigz stub: " + msg + "\n")
    sys.exit(2)

no_name = False
threads = None
files = []
i = 0
while i < len(args):
    a = args[i]
    if a == "--no-name":
        if no_name:
            fail("duplicate --no-name")
        no_name = True
        i += 1
    elif a == "-p":
        if threads is not None or i + 1 >= len(args) or not args[i + 1].isdigit():
            fail("bad -p")
        threads = args[i + 1]
        i += 2
    elif a.startswith("-"):
        fail("unexpected option " + a)
    else:
        files.append(a)
        i += 1
if not no_name:
    fail("missing --no-name")
if threads is None or int(threads) <= 0:
    fail("missing/invalid -p")
if not files:
    fail("no input files")
if os.environ.get("PIGZ_STUB_MODE", "success") == "fail":
    sys.exit(1)
for f in files:
    if not os.path.isfile(f):
        fail("missing input " + f)
    data = open(f, "rb").read()
    open(f + ".gz", "wb").write(gzip.compress(data, mtime=0))
    os.remove(f)
""")


def install_bowtie2_build_stub(bindir):
    write_stub(bindir, "bowtie2-build", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bowtie2-build " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("bowtie2-build stub: " + msg + "\n")
    sys.exit(2)

threads = None
pos = []
i = 0
while i < len(args):
    a = args[i]
    if a == "--threads":
        if threads is not None or i + 1 >= len(args) or not args[i + 1].isdigit():
            fail("bad --threads")
        threads = args[i + 1]
        i += 2
    elif a.startswith("-"):
        fail("unexpected option " + a)
    else:
        pos.append(a)
        i += 1
if threads is None or int(threads) <= 0:
    fail("missing/invalid --threads")
if len(pos) != 2:
    fail("expected reference and index prefix, got " + repr(pos))
ref, prefix = pos
if not os.path.isabs(ref):
    fail("reference path is not absolute: " + ref)
if not os.path.isfile(ref) or os.path.getsize(ref) == 0:
    fail("missing/empty reference " + ref)
if os.path.basename(prefix) != prefix:
    fail("index prefix must be a local name: " + prefix)
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bowtie2-build input " + os.path.realpath(ref) + "\n")
mode = os.environ.get("BOWTIE2_BUILD_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
exts = ["1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"]
size = os.path.getsize(ref)
for ext in exts:
    if mode == "missing_2" and ext == "2.bt2":
        continue
    payload = b"BT2|" + f"{prefix}|{ext}|{threads}|{size}\n".encode()
    if mode == "empty_rev2" and ext == "rev.2.bt2":
        payload = b""
    open(prefix + "." + ext, "wb").write(payload)
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_quast_stub(bindir):
    write_stub(bindir, "metaquast.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaquast " + " ".join(args) + "\n")

def fail(msg):
    sys.stderr.write("metaquast.py stub: " + msg + "\n")
    sys.exit(2)

threads = None
label = None
out = None
pos = []
i = 0
while i < len(args):
    a = args[i]
    if a == "--threads":
        threads = args[i + 1]
        i += 2
    elif a == "--rna-finding":
        i += 1
    elif a == "--max-ref-number":
        if args[i + 1] != "0":
            fail("expected --max-ref-number 0")
        i += 2
    elif a == "-l":
        label = args[i + 1]
        i += 2
    elif a == "-o":
        out = args[i + 1]
        i += 2
    elif a.startswith("-"):
        fail("unexpected option " + a)
    else:
        pos.append(a)
        i += 1
if threads is None or not threads.isdigit():
    fail("missing --threads")
if label is None or out is None:
    fail("missing -l or -o")
if pos != ["assembly.fa"]:
    fail("expected assembly.fa input, got " + repr(pos))
if not os.path.isfile("assembly.fa") or os.path.getsize("assembly.fa") == 0:
    fail("missing/empty assembly.fa")
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaquast input " + os.path.realpath("assembly.fa") + " label=" + label + "\n")
mode = os.environ.get("QUAST_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
os.makedirs(os.path.join(out, "basic_stats"), exist_ok=True)
report = "Assembly\tlength\n" + label + "\t100\n"
open(os.path.join(out, "report.tsv"), "w").write(report)
open(os.path.join(out, "report.html"), "w").write(
    "" if mode == "empty_html" else "<html>quast " + label + "</html>\n")
open(os.path.join(out, "transposed_report.tsv"), "w").write(report)
if mode == "missing_report":
    os.remove(os.path.join(out, "report.tsv"))
if mode == "fail_after_output":
    sys.exit(1)
""")

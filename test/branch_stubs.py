#!/usr/bin/env python3
"""Deterministic stubs for the G2 residual-gated branch tests."""
from audit_testlib import write_stub, write_sh_stub


def install_bowtie2_build_stub(bindir):
    write_stub(bindir, "bowtie2-build", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bowtie2-build " + " ".join(args) + "\n")
mode = os.environ.get("BOWTIE2_BUILD_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
ref = args[-2]
prefix = args[-1]
open(prefix + ".1.bt2", "wb").write(b"BT2")
open(prefix + ".rev.1.bt2", "wb").write(b"BT2")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_preprocessing_branch_stubs(bindir):
    write_sh_stub(bindir, "bbnorm.sh", r"""
set -euo pipefail
out=""
out1=""
out2=""
in=""
in2=""
for a in "$@"; do
  case "$a" in
    in=*) in="${a#in=}" ;;
    in2=*) in2="${a#in2=}" ;;
    out=*) out="${a#out=}" ;;
    out1=*) out1="${a#out1=}" ;;
    out2=*) out2="${a#out2=}" ;;
  esac
done
echo "bbnorm.sh $*" >> "${STUB_ARGS:-/dev/null}"
if [ -n "$in" ]; then [ -s "$in" ] || exit 1; fi
if [ -n "$in2" ]; then [ -s "$in2" ] || exit 1; fi
if [ -n "$out" ]; then
  if [ -n "$out1" ] || [ -n "$out2" ] || [ -n "$in2" ]; then
    echo "bbnorm stub: single-end out= mixed with paired args" 1>&2
    exit 2
  fi
else
  if [ -z "$out1" ] || [ -z "$out2" ] || [ -z "$in" ] || [ -z "$in2" ]; then
    echo "bbnorm stub: paired mode requires in/in2/out1/out2" 1>&2
    exit 2
  fi
fi
if [ "${BBNORM_STUB_MODE:-success}" = fail_no_output ]; then exit 1; fi
if [ -n "$out" ]; then
  printf '@r\nACGT\n+\nIIII\n' | gzip -n > "$out"
else
  printf '@r\nACGT\n+\nIIII\n' | gzip -n > "$out1"
  printf '@r\nTGCA\n+\nIIII\n' | gzip -n > "$out2"
fi
echo "bbnorm log"
if [ "${BBNORM_STUB_MODE:-success}" = fail_after_output ]; then exit 1; fi
""")
    write_stub(bindir, "AdapterRemoval", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("AdapterRemoval " + " ".join(args) + "\n")
mode = os.environ.get("ADAPTER_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
base = args[args.index("--basename") + 1]
for i in ("1", "2"):
    open(f"{base}.pair{i}.truncated.gz", "wb").write(
        gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
open(base + ".settings", "w").write("settings\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "trimmomatic", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("trimmomatic " + " ".join(args) + "\n")
mode = os.environ.get("TRIM_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
trimlog = args[args.index("-trimlog") + 1]
for name in ("paired_1.fastq.gz", "paired_2.fastq.gz",
             "unpaired_1.fastq.gz", "unpaired_2.fastq.gz"):
    open(name, "wb").write(gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
open(trimlog, "w").write("trim log\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_ancient_stubs(bindir):
    write_stub(bindir, "pydamage", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("pydamage " + " ".join(args) + "\n")
mode = os.environ.get("PYDAMAGE_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
os.makedirs("pydamage_results", exist_ok=True)
if "analyze" in args:
    open("pydamage_results/pydamage_results.csv", "w").write(
        "reference,mean,std\nc1,1.0,0.2\nc2,3.0,0.4\n")
elif "filter" in args:
    open("pydamage_results/pydamage_filtered_results.csv", "w").write(
        "reference,mean,std\nc1,1.0,0.2\n")
else:
    sys.exit(2)
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "freebayes", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("freebayes " + " ".join(args) + "\n")
mode = os.environ.get("FREEBAYES_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if mode != "empty_output":
    sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
if mode in ("fail_after_output", "empty_output") and mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "bgzip", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bgzip " + " ".join(args) + "\n")
mode = os.environ.get("BGZIP_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
data = open(args[-1], "rb").read()
sys.stdout.buffer.write(gzip.compress(data, mtime=0))
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "tabix", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("tabix " + " ".join(args) + "\n")
mode = os.environ.get("TABIX_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
open(args[-1] + ".tbi", "wb").write(b"TBI")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "bcftools", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bcftools " + " ".join(args) + "\n")
mode = os.environ.get("BCFTOOLS_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if not args:
    sys.exit(2)
sub = args[0]
if sub == "index":
    if "-t" not in args:
        sys.exit(3)
    vcf = args[-1]
    if not os.path.isfile(vcf):
        sys.exit(4)
    open(vcf + ".tbi", "wb").write(b"TBI\n")
    if mode == "fail_after_output":
        sys.exit(1)
elif sub == "view":
    out = args[args.index("--output") + 1]
    vcf = args[-1]
    if not os.path.isfile(vcf) or not os.path.isfile(vcf + ".tbi"):
        sys.exit(4)
    if "-Oz" not in args or "-W=tbi" not in args:
        sys.exit(3)
    try:
        body = gzip.open(vcf, "rb").read()
    except Exception:
        body = open(vcf, "rb").read()
    open(out, "wb").write(gzip.compress(body, mtime=0))
    if "-W=tbi" in args:
        open(out + ".tbi", "wb").write(b"TBI\n")
    if mode == "fail_after_output":
        sys.exit(1)
elif sub == "consensus":
    vcf = args[-1]
    if not os.path.isfile(vcf) or not os.path.isfile(vcf + ".tbi"):
        sys.exit(4)
    ref = sys.stdin.buffer.read()
    if not ref:
        sys.exit(4)
    sys.stdout.buffer.write(ref)
    if mode == "fail_after_output":
        sys.exit(1)
else:
    sys.exit(2)
""")


def install_tiara_stubs(bindir):
    write_stub(bindir, "tiara", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("tiara " + " ".join(args) + "\n")
mode = os.environ.get("TIARA_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("-o") + 1]
open(out, "w").write("sequence_id\tarc\tbac\teuk\torg\tunk1\nc1\t0.1\t0.8\t0.05\t0.01\t0.04\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "domain_classification.R", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("domain_classification.R " + " ".join(args) + "\n")
mode = os.environ.get("DOMAIN_CLASSIFY_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[args.index("--output_prefix") + 1]
c2b = args[args.index("--contig_to_bin") + 1]
data = open(c2b).read().strip()
if not data:
    sys.exit(3)
bin_id = data.splitlines()[0].split("\t")[-1]
open(prefix + ".binclassification.tsv", "w").write(
    "BinID\tclassification\n" + bin_id + "\tprokarya\n")
open("bin2classification.tsv", "w").write(bin_id + "\tprokarya\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_hybrid_stubs(bindir):
    write_stub(bindir, "spades.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("spades.py " + " ".join(args) + "\n")


def fail(msg):
    sys.stderr.write("spades.py stub: invalid CLI: " + msg + "\n")
    sys.exit(2)


# SPAdes 4.1.0 contract: --meta is a flag; --nanopore/--pacbio each take a
# long-read filename value (nargs=1); -1/-2/-o take values; no positionals.
opts = {}
lr_opt = None
i = 0
while i < len(args):
    arg = args[i]
    if arg == "--meta":
        if opts.get("meta"):
            fail("duplicate --meta")
        opts["meta"] = True
        i += 1
    elif arg in ("--nanopore", "--pacbio"):
        if lr_opt is not None:
            fail("multiple long-read platform options")
        if i + 1 >= len(args) or args[i + 1].startswith("-"):
            fail(arg + " requires a long-read filename value")
        val = args[i + 1]
        if val != "lr.fastq.gz":
            fail("unexpected long-read filename for " + arg + ": " + repr(val))
        lr_opt = arg
        i += 2
    elif arg in ("--threads", "--memory", "-1", "-2", "-o"):
        if arg in opts:
            fail("duplicate " + arg)
        if i + 1 >= len(args) or not args[i + 1]:
            fail(arg + " requires a value")
        opts[arg] = args[i + 1]
        i += 2
    else:
        fail("unexpected argument (positional or unknown): " + repr(arg))
if opts.get("meta") is not True:
    fail("missing --meta")
if lr_opt is None:
    fail("missing --nanopore/--pacbio with long-read filename value")
expect_mode = os.environ.get("SPADES_EXPECT_MODE", "")
if expect_mode and lr_opt != "--" + expect_mode:
    fail("expected --" + expect_mode + ", got " + lr_opt)
if opts.get("-1") != "r1.fastq.gz" or opts.get("-2") != "r2.fastq.gz":
    fail("expected -1 r1.fastq.gz -2 r2.fastq.gz")
if opts.get("-o") != "./":
    fail("expected -o ./")
for key in ("--threads", "--memory"):
    if key not in opts or not opts[key].isdigit():
        fail(key + " requires a numeric value")
for fname in (opts["-1"], opts["-2"], "lr.fastq.gz"):
    if not os.path.isfile(fname) or os.path.getsize(fname) == 0:
        fail("missing/empty input " + fname)
mode = os.environ.get("SPADES_HYBRID_STUB_MODE", "success")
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
""")
    write_stub(bindir, "pypolca", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("pypolca " + " ".join(args) + "\n")
mode = os.environ.get("PYPOLCA_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("-o") + 1]
prefix = args[args.index("--prefix") + 1]
os.makedirs(out, exist_ok=True)
if mode != "missing_corrected":
    open(os.path.join(out, prefix + "_corrected.fasta"), "w").write(">c1\nACGTACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_bigmag_python_stub(bindir):
    write_stub(bindir, "python", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("python " + " ".join(args) + "\n")
mode = os.environ.get("BIGMAG_PY_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if "--out" not in args:
    sys.exit(2)
out = args[args.index("--out") + 1]
open(out, "w").write("genome\tcompleteness\nbin1\t95\n" if mode != "empty_output" else "")
if mode == "fail_after_output":
    sys.exit(1)
""")

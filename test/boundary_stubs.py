#!/usr/bin/env python3
"""Deterministic boundary-stub tool scripts used by boundary_tests.py."""
from audit_testlib import write_stub, write_sh_stub


def install_timeout_and_bgzip(bindir):
    write_stub(bindir, "timeout", r"""
import os, sys, subprocess
args = sys.argv[1:]
if args and args[0].replace('.', '', 1).isdigit():
    args = args[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("timeout " + " ".join(args) + "\n")
if os.environ.get("TIMEOUT_STUB_RC"):
    sys.exit(int(os.environ["TIMEOUT_STUB_RC"]))
if not args:
    sys.exit(2)
p = subprocess.run(args)
sys.exit(p.returncode)
""")
    write_stub(bindir, "bgzip", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bgzip " + " ".join(args) + "\n")
files = [a for a in args if not a.startswith("-") and not a.isdigit()]
for path in files:
    data = open(path, "rb").read()
    with gzip.open(path + ".gz", "wb") as fh:
        fh.write(data)
    os.remove(path)
""")
    write_stub(bindir, "python3-wrapper", r"""
import subprocess, sys
sys.exit(subprocess.run(["python3"] + sys.argv[1:]).returncode)
""")


def install_metabat2(bindir):
    write_stub(bindir, "metabat2", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metabat2 " + " ".join(args) + "\n")
mode = os.environ.get("METABAT2_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
prefix = args[args.index("-o") + 1]
inf = args[args.index("-i") + 1]
if os.path.isdir(inf):
    sys.stderr.write("metabat2 stub: -i must be a FASTA file, got directory " + inf + "\n")
    sys.exit(98)
if mode in ("fail_no_output", "exit_124"):
    sys.exit(124 if mode == "exit_124" else 1)
ids = []
with open(inf) as fh:
    for line in fh:
        if line.startswith(">"):
            ids.append(line[1:].split()[0])
def write_fa(path, names):
    with open(path, "w") as fh:
        for name in names:
            fh.write(">" + name + "\nTTTT\n")
if mode == "zero_bins_drop":
    write_fa(prefix + ".unbinned.fa", ids[:1])
    open(prefix + ".tooShort.fa", "w").close()
    sys.exit(0)
if mode == "zero_bins_duplicate":
    write_fa(prefix + ".unbinned.fa", (ids[:1] * 2))
    open(prefix + ".tooShort.fa", "w").close()
    sys.exit(0)
if mode == "zero_bins_tooshort":
    open(prefix + ".unbinned.fa", "w").close()
    write_fa(prefix + ".tooShort.fa", ids)
    sys.exit(0)
if mode == "zero_bins":
    write_fa(prefix + ".unbinned.fa", ids)
    open(prefix + ".tooShort.fa", "w").close()
    sys.exit(0)
if mode == "zero_bins_interleaved":
    # Deliberately split IDs across files so per-file sorted concatenation
    # is not globally sorted; input order is [NODE_9, NODE_3, NODE_15].
    write_fa(prefix + ".unbinned.fa", [ids[i] for i in (0, 2) if i < len(ids)])
    write_fa(prefix + ".tooShort.fa", ids[1:2])
    sys.exit(0)
if mode == "zero_bins_empty":
    open(prefix + ".unbinned.fa", "w").close()
    open(prefix + ".tooShort.fa", "w").close()
    sys.exit(0)
if mode == "empty_bin":
    open(prefix + ".1.fa", "w").close()
    write_fa(prefix + ".unbinned.fa", ids)
    open(prefix + ".tooShort.fa", "w").close()
    sys.exit(0)
with open(prefix + ".1.fa", "w") as fh:
    fh.write(">bin1\nACGTACGT\n")
with open(prefix + ".unbinned.fa", "w") as fh:
    fh.write(">unb\nTTTT\n")
with open(prefix + ".tooShort.fa", "w") as fh:
    fh.write(">short\nA\n")
with open(prefix + ".lowDepth.fa", "w") as fh:
    fh.write(">low\nAA\n")
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_maxbin2(bindir):
    write_stub(bindir, "run_MaxBin.pl", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("run_MaxBin.pl " + " ".join(args) + "\n")
mode = os.environ.get("MAXBIN_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
prefix = args[args.index("-out") + 1]
if mode == "fail_no_output":
    sys.exit(1)
UNBINNABLE = "Marker gene search reveals that the dataset cannot be binned (the medium of marker gene number <= 1). Program stop."
if mode.startswith("unbinnable_"):
    rc = 127
    if mode.endswith("_255"):
        rc = 255
    elif mode.endswith("_rc1"):
        rc = 1
    msg = UNBINNABLE
    if mode == "unbinnable_wrong_message":
        msg = "Marker gene search shows this dataset cannot be binned. Program stop."
    print(msg)
    if mode != "unbinnable_no_log":
        with open(prefix + ".log", "w") as fh:
            fh.write(msg + "\n")
    if mode == "unbinnable_tooshort":
        with open(prefix + ".tooshort", "w") as fh:
            fh.write(">short\nA\n")
    else:
        open(prefix + ".tooshort", "w").close()
    if mode == "unbinnable_partial_bin":
        with open(prefix + ".001.fasta", "w") as fh:
            fh.write(">partial\nACGT\n")
    if mode == "unbinnable_partial_summary":
        with open(prefix + ".summary", "w") as fh:
            fh.write("partial summary\n")
    sys.exit(rc)
if mode == "zero_bins_rc0":
    with open(prefix + ".summary", "w") as fh:
        fh.write("MaxBin2 summary: 0 bins\n")
    with open(prefix + ".log", "w") as fh:
        fh.write("maxbin log: zero bins\n")
    with open(prefix + ".marker", "w") as fh:
        fh.write("marker\tcontig\n")
    open(prefix + ".noclass", "w").close()
    open(prefix + ".tooshort", "w").close()
    sys.exit(0)
if mode != "missing_summary":
    with open(prefix + ".summary", "w") as fh:
        fh.write("MaxBin2 summary\n")
with open(prefix + ".noclass", "w") as fh:
    fh.write(">nc\nACGT\n")
with open(prefix + ".tooshort", "w") as fh:
    fh.write(">ts\nA\n")
with open(prefix + ".log", "w") as fh:
    fh.write("maxbin log\n")
with open(prefix + ".marker", "w") as fh:
    fh.write("marker\tcontig\n")
if mode != "missing_bin":
    with open(prefix + ".001.fasta", "w") as fh:
        fh.write(">bin1\nACGTACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_comebin(bindir):
    write_stub(bindir, "run_comebin.sh", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("run_comebin.sh " + " ".join(args) + "\n")
mode = os.environ.get("COMEBIN_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
if mode == "no_outputs":
    print("Missing quality table for weight_seed_kmeans_k_0_result.tsv.")
    sys.exit(0)
os.makedirs("comebin_res/comebin_res_bins", exist_ok=True)
if mode == "no_bins":
    open("comebin_res/comebin_res.tsv", "w").close()
    with open("comebin_res/comebin.log", "w") as fh:
        fh.write("comebin run log: zero bins (all clusters filtered)\n")
    sys.exit(0)
if mode == "partial_tsv_no_bins":
    with open("comebin_res/comebin_res.tsv", "w") as fh:
        fh.write("contig\tbin\nc1\tbin1\n")
    with open("comebin_res/comebin.log", "w") as fh:
        fh.write("comebin run log\n")
    sys.exit(0)
if mode == "empty_bin":
    open("comebin_res/comebin_res_bins/1.fa", "w").close()
else:
    with open("comebin_res/comebin_res_bins/1.fa", "w") as fh:
        fh.write(">bin1\nACGTACGT\n")
with open("comebin_res/comebin_res.tsv", "w") as fh:
    fh.write("contig\tbin\nc1\tbin1\n")
with open("comebin_res/comebin.log", "w") as fh:
    fh.write("comebin run log\n")
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_semibin(bindir):
    write_stub(bindir, "SemiBin2", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("SemiBin2 " + " ".join(args) + "\n")
mode = os.environ.get("SEMIBIN_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("--output") + 1]
tag = args[args.index("--tag-output") + 1]
ZERO_LOG = (
    "[2026-12-19 09:13:21,026] INFO: Number of bins prior to reclustering: 0\n"
    "[2026-12-19 09:13:21,027] WARNING: No bins were created. Please check your input data.\n"
    "[2026-12-19 09:13:21,027] INFO: Number of bins after reclustering: 0\n"
    "[2026-12-19 09:13:21,029] INFO: Binning finished\n"
)
zero_modes = (
    "zero_bins", "zero_bins_no_log_evidence",
    "zero_bins_missing_output_bins", "zero_bins_unexpected_file",
)
if mode in zero_modes:
    os.makedirs(out, exist_ok=True)
    if mode != "zero_bins_missing_output_bins":
        os.makedirs(out + "/output_bins", exist_ok=True)
    if mode == "zero_bins_unexpected_file":
        with open(out + "/output_bins/notes.txt", "w") as fh:
            fh.write("unexpected\n")
    with open(out + "/SemiBinRun.log", "w") as fh:
        fh.write("SemiBin run log\n" if mode == "zero_bins_no_log_evidence" else ZERO_LOG)
    sys.exit(0)
os.makedirs(out + "/output_bins", exist_ok=True)
if mode == "empty_bin":
    with gzip.open(out + "/output_bins/" + tag + "_SemiBin_0.fa.gz", "wb") as fh:
        fh.write(b"")
else:
    with gzip.open(out + "/output_bins/" + tag + "_SemiBin_0.fa.gz", "wb") as fh:
        fh.write(b">bin1\nACGTACGT\n")
with gzip.open(out + "/output_bins/" + tag + "_unbinned.fa.gz", "wb") as fh:
    fh.write(b">unb\nTTTT\n")
with open(out + "/SemiBinRun.log", "w") as fh:
    fh.write("SemiBin run log\n")
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_metabinner(bindir):
    # `python` dispatches the helper scripts by basename.
    write_stub(bindir, "python", r"""
import gzip, os, sys
script = os.path.basename(sys.argv[1])
args = sys.argv[2:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("python " + script + " " + " ".join(args) + "\n")
mode = os.environ.get("METABINNER_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(2)
if script == "gen_kmer.py":
    if mode == "fail_after_output":
        sys.exit(1)
    min_len = args[1]
    with open(f"assembly_kmer_4_f{min_len}.csv", "w") as fh:
        fh.write("contig,kmer4\ncontig1,ACGT\n")
elif script == "Filter_tooshort.py":
    if mode == "fail_after_output":
        sys.exit(1)
    min_len = args[1]
    with open(f"assembly_{min_len}.fa", "w") as fh:
        fh.write(">contig1\nACGTACGT\n")
elif script == "create_metabinner_bins.py":
    membership, assembly, bins, prefix, min_len = args[:5]
    os.makedirs(bins, exist_ok=True)
    ids = []
    with open(assembly) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    def write_bin(names, fh):
        for name in names:
            fh.write((">" + name + "\nACGTACGT\n").encode())
    def write_gz(path, names):
        with gzip.open(path, "wb") as fh:
            write_bin(names, fh)
    if mode == "empty_bin":
        with gzip.open(os.path.join(bins, prefix + ".001.fa.gz"), "wb") as fh:
            fh.write(b"")
    elif mode in ("success", "fail_after_output"):
        write_gz(os.path.join(bins, prefix + ".001.fa.gz"), ids[:1])
        if len(ids) > 1:
            write_gz(prefix + ".unbinned.fa.gz", ids[1:])
    elif mode == "no_unbinned":
        write_gz(os.path.join(bins, prefix + ".001.fa.gz"), ids)
    elif mode == "success_interleaved":
        # Input IDs [NODE_9, NODE_3, NODE_15]: put one in each of
        # bin/tooShort/unbinned so per-file sorted concatenation is not
        # globally sorted and the rule's global LC_ALL=C sort is required.
        write_gz(os.path.join(bins, prefix + ".001.fa.gz"), ids[:1])
        if len(ids) > 1:
            write_gz(prefix + ".tooShort.fa.gz", ids[1:2])
        if len(ids) > 2:
            write_gz(prefix + ".unbinned.fa.gz", ids[2:3])
    elif mode == "no_bins":
        write_gz(prefix + ".tooShort.fa.gz", ids)
    elif mode == "no_bins_unbinned_only":
        write_gz(prefix + ".unbinned.fa.gz", ids)
    elif mode == "no_bins_drop":
        write_gz(prefix + ".unbinned.fa.gz", ids[:1])
    elif mode == "no_bins_duplicate":
        write_gz(prefix + ".unbinned.fa.gz", ids[:1] * 2)
    elif mode == "no_bins_no_artifacts":
        pass
    else:
        sys.exit(5)
    if mode == "fail_after_output":
        sys.exit(1)
else:
    sys.exit(3)
sys.exit(0)
""")
    # rule_metabinner_run invokes `bash "$metabinner_run"` -> real bash script.
    write_sh_stub(bindir, "run_metabinner.sh", r"""
set -euo pipefail
out=""
prev=""
for a in "$@"; do
    if [ "$prev" = "-o" ]; then out="$a"; fi
    prev="$a"
done
printf '%s\n' "run_metabinner.sh $*" >> "$STUB_ARGS"
mode="${METABINNER_RUN_STUB_MODE:-success}"
if [ "$mode" = "forbid" ]; then exit 77; fi
if [ "$mode" = "fail_no_output" ]; then exit 1; fi
mkdir -p "$out/metabinner_res"
if [ "$mode" = "zero_bins" ] || [ "$mode" = "empty_no_finished" ]; then
    : > "$out/metabinner_res/metabinner_result.tsv"
    printf 'metabinner log\n' > "$out/metabinner_res/result.log"
    if [ "$mode" = "zero_bins" ]; then echo "Binning Finished!"; fi
    exit 0
fi
printf 'contig\tbin\nc1\tb1\n' > "$out/metabinner_res/metabinner_result.tsv"
printf 'metabinner log\n' > "$out/metabinner_res/result.log"
if [ "$mode" = "fail_after_output" ]; then exit 1; fi
exit 0
""")
    write_stub(bindir, "zcat", r"""
import gzip, sys
for path in sys.argv[1:]:
    with gzip.open(path, "rb") as fh:
        sys.stdout.buffer.write(fh.read())
""")
    scripts = bindir / "scripts"
    scripts.mkdir(exist_ok=True)
    for name in ("gen_kmer.py", "Filter_tooshort.py"):
        p = scripts / name
        p.write_text("# stub helper; dispatched by the python stub\n")
        p.chmod(0o755)


def install_bowtie2_samtools(bindir):
    write_stub(bindir, "bowtie2", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bowtie2 " + " ".join(args) + "\n")
mode = os.environ.get("BOWTIE2_STUB_MODE", "success")
fail_on = os.environ.get("BOWTIE2_FAIL_ON", "")
if fail_on and any(fail_on in a for a in args):
    mode = "fail_after_output"
sam = "@HD\tVN:1.6\nr1\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
if mode == "fail_no_output":
    sys.exit(1)
if mode == "no_header":
    sys.stderr.write("bowtie2 log without header\n")
    sys.stdout.write("r1\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n")
    sys.exit(0)
sys.stderr.write("@HD\tVN:1.6\tSO:unsorted\nbowtie2 stub log\n")
sys.stdout.write(sam)
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")
    write_stub(bindir, "samtools", r"""
import os, sys
args = sys.argv[1:]
sub = args[0] if args else ""
if sub == "view":
    sys.stdout.buffer.write(sys.stdin.buffer.read())
elif sub == "sort":
    out = args[args.index("-o") + 1]
    data = sys.stdin.buffer.read()
    with open(out, "wb") as fh:
        fh.write(data)
elif sub == "index":
    path = args[-1]
    with open(path + ".bai", "wb") as fh:
        fh.write(b"BAI1")
elif sub == "quickcheck":
    path = args[-1]
    data = open(path, "rb").read()
    if not data.startswith(b"@HD"):
        sys.stderr.write("quickcheck: missing BAM header\n")
        sys.exit(1)
else:
    sys.stderr.write("unstubbed samtools subcommand: " + " ".join(args) + "\n")
    sys.exit(2)
""")


def install_prodigal(bindir):
    write_stub(bindir, "pigz", r"""
import gzip, os, subprocess, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("pigz " + " ".join(args) + "\n")
if "-cdf" in args:
    path = args[-1]
    try:
        with gzip.open(path, "rb") as fh:
            data = fh.read()
    except OSError:
        data = open(path, "rb").read()
    sys.stdout.buffer.write(data)
elif "-nm" in args:
    files = [a for a in args if not a.startswith("-")]
    for path in files:
        subprocess.run(["gzip", "-n", "-f", path], check=True)
else:
    sys.exit(2)
""")
    write_stub(bindir, "prodigal", r"""
import os, sys
args = sys.argv[1:]
sys.stdin.buffer.read()
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("prodigal " + " ".join(args) + "\n")
mode = os.environ.get("PRODIGAL_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1]
out = {
    opt("-d"): ">gene1\nACGTACGT\n" if mode != "empty_faa" else "",
    opt("-o"): "##gff-version 3\ncontig\tprodigal\tCDS\t1\t8\t.\t+\t0\tID=1\n",
    opt("-a"): ">gene1\nMKKK\n" if mode != "empty_faa" else "",
    opt("-s"): "gene\tstart\tend\n1\t1\t8\n",
}
for path, content in out.items():
    with open(path, "w") as fh:
        fh.write(content)
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_busco(bindir):
    write_stub(bindir, "busco", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("busco " + " ".join(args) + "\n")
mode = os.environ.get("BUSCO_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("--out") + 1]
count_file = os.environ.get("BUSCO_COUNT_FILE")
n = 1
if count_file:
    try:
        n = int(open(count_file).read()) + 1
    except Exception:
        n = 1
    open(count_file, "w").write(str(n))
if mode == "fail_on_second" and n >= int(os.environ.get("BUSCO_FAIL_ON", "2")):
    mode = "fail_after_output"
os.makedirs(out, exist_ok=True)
if mode == "missing_summary":
    sys.exit(0)
if mode == "run_failed":
    with open(out + "/batch_summary.txt", "w") as fh:
        fh.write("Input_file\tComplete\tDuplicated\n")
        fh.write("bin1\tRun failed; check logs\tRun failed; check logs\n")
    os.makedirs(out + "/logs", exist_ok=True)
    with open(out + "/logs/busco.log", "w") as fh:
        fh.write("BUSCO run failed log\n")
    sys.exit(0)
with open(out + "/batch_summary.txt", "w") as fh:
    fh.write("Input_file\tComplete\tDuplicated\n")
    fh.write("bin1.fa\t95.0\t1.0\n")
os.makedirs(out + "/run_auto", exist_ok=True)
with open(out + "/run_auto/short_summary.S1.txt", "w") as fh:
    fh.write("short summary\n")
with open(out + "/run_auto/short_summary.S1.json", "w") as fh:
    fh.write("{}\n")
os.makedirs(out + "/logs", exist_ok=True)
with open(out + "/logs/busco.log", "w") as fh:
    fh.write("BUSCO stub log\n")
if mode == "fail_after_output":
    sys.exit(1)
sys.exit(0)
""")


def install_quast(bindir):
    write_stub(bindir, "metaquast.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaquast " + " ".join(args) + "\n")
mode = os.environ.get("QUAST_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
label = args[args.index("-l") + 1] if "-l" in args else "sample"
out = args[args.index("-o") + 1]
count_file = os.environ.get("QUAST_COUNT_FILE")
n = 1
if count_file:
    try:
        n = int(open(count_file).read()) + 1
    except Exception:
        n = 1
    open(count_file, "w").write(str(n))
if mode == "fail_after_output" or (mode == "fail_on_second" and n >= int(os.environ.get("QUAST_FAIL_ON", "2"))):
    os.makedirs(out, exist_ok=True)
    with open(out + "/transposed_report.tsv", "w") as fh:
        fh.write("Assembly\tlength\n" + label + "\t100\n")
    sys.exit(1)
if mode == "fail_first" or mode == "missing_report":
    if mode == "missing_report":
        sys.exit(0)
    sys.exit(1)
os.makedirs(out, exist_ok=True)
with open(out + "/transposed_report.tsv", "w") as fh:
    fh.write("Assembly\tlength\n" + label + "\t100\n")
sys.exit(0)
""")


def install_knob_stubs(bindir, extra=None):
    write_stub(bindir, "cut_up_fasta.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("cut_up_fasta.py " + " ".join(args) + "\n")
mode = os.environ.get("CUTUP_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
bed = args[args.index("-b") + 1]
with open(args[0]) as fh:
    has_record = any(line.startswith(">") for line in fh)
if mode == "force_output":
    has_record = True
if mode == "empty_output":
    has_record = False
if not has_record:
    open(bed, "w").close()
    sys.exit(0)
with open(bed, "w") as fh:
    fh.write("contig\tstart\tend\n")
sys.stdout.write(">chunk1\nACGTACGT\n")
""")
    write_stub(bindir, "jgi_summarize_bam_contig_depths", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("jgi " + " ".join(args) + "\n")
out = args[args.index("--outputDepth") + 1]
with open(out, "w") as fh:
    fh.write("contigName\tcontigLen\ttotalAvgDepth\tSPAdes-S1-S1.bam\tSPAdes-S1-S1.bam-var\n")
    fh.write("c1\t5000\t10.0\t10.0\t0.0\n")
""")
    write_stub(bindir, "gtdbtk", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("gtdbtk " + " ".join(args) + "\n")
mode = os.environ.get("GTDBTK_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("--out_dir") + 1]
prefix = args[args.index("--prefix") + 1]
os.makedirs(out + "/classify", exist_ok=True)
with open(out + "/gtdbtk.log", "w") as fh:
    fh.write("gtdbtk log\n")
if mode != "missing_summary":
    with open(out + "/gtdbtk.warnings.log", "w") as fh:
        fh.write("gtdbtk warnings\n")
    with open(out + "/classify/" + prefix + ".summary.tsv", "w") as fh:
        fh.write("user_genome\tclassification\nbin1\td__Bacteria\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "prokka", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("prokka " + " ".join(args) + "\n")
mode = os.environ.get("PROKKA_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[args.index("--prefix") + 1]
os.makedirs(prefix, exist_ok=True)
for suffix in (".gff", ".faa", ".ffn", ".fna", ".tbl", ".tsv", ".txt"):
    if mode == "missing_gff" and suffix == ".gff":
        continue
    with open(prefix + "/" + prefix + suffix, "w") as fh:
        fh.write("prokka output\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_sh_stub(bindir, "python", r"""
exec python3 "$@"
""")


def install_checkm(bindir):
    write_stub(bindir, "checkm", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("checkm " + " ".join(args) + "\n")
mode = os.environ.get("CHECKM_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
if args[0] == "lineage_wf":
    count_file = os.environ.get("CHECKM_COUNT_FILE")
    n = 1
    if count_file:
        try:
            n = int(open(count_file).read()) + 1
        except Exception:
            n = 1
        open(count_file, "w").write(str(n))
    if mode == "fail_on_second" and n >= int(os.environ.get("CHECKM_FAIL_ON", "2")):
        mode = "fail_after_output"
    outdir = args[-1]
    tsv = args[args.index("-f") + 1]
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "lineage.ms"), "w") as fh:
        fh.write("marker lineage.ms\n")
    with open(tsv, "w") as fh:
        fh.write("Bin Id\tMarker lineage\tCompleteness\tContamination\n")
        fh.write("bin1\tBacteria\t95.0\t1.0\n")
    if mode == "fail_after_output":
        sys.exit(1)
elif args[0] == "qa":
    count_file = os.environ.get("CHECKM_QA_COUNT_FILE")
    n = 1
    if count_file:
        try:
            n = int(open(count_file).read()) + 1
        except Exception:
            n = 1
        open(count_file, "w").write(str(n))
    if mode == "fail_on_second_qa" and n >= int(os.environ.get("CHECKM_QA_FAIL_ON", "2")):
        mode = "fail_after_output"
    qfile = args[args.index("--file") + 1]
    if mode == "empty_qa":
        open(qfile, "w").close()
        sys.exit(0)
    with open(qfile, "w") as fh:
        fh.write("Bin Id\tCompleteness\tContamination\n")
        fh.write("bin1\t95.0\t1.0\n")
    if mode == "fail_after_output":
        sys.exit(1)
else:
    sys.exit(2)
""")
def install_checkm2(bindir):
    write_stub(bindir, "checkm2", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("checkm2 " + " ".join(args) + "\n")
mode = os.environ.get("CHECKM2_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
count_file = os.environ.get("CHECKM2_COUNT_FILE")
n = 1
if count_file:
    try:
        n = int(open(count_file).read()) + 1
    except Exception:
        n = 1
    open(count_file, "w").write(str(n))
if mode == "fail_on_second" and n >= int(os.environ.get("CHECKM2_FAIL_ON", "2")):
    mode = "fail_after_output"
out = args[args.index("--output-directory") + 1]
os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "quality_report.tsv"), "w") as fh:
    fh.write("Name\tCompleteness\tContamination\n")
    fh.write("bin1\t95.0\t1.0\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_gunc(bindir):
    write_stub(bindir, "gunc", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("gunc " + " ".join(args) + "\n")
mode = os.environ.get("GUNC_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
if args[0] == "run":
    count_file = os.environ.get("GUNC_COUNT_FILE")
    n = 1
    if count_file:
        try:
            n = int(open(count_file).read()) + 1
        except Exception:
            n = 1
        open(count_file, "w").write(str(n))
    if mode == "fail_on_second" and n >= int(os.environ.get("GUNC_FAIL_ON", "2")):
        mode = "fail_after_output"
    if mode == "no_tables":
        sys.exit(0)
    if mode == "empty_maxcss":
        open("gunc_db_maxCSS_level.tsv", "w").close()
        if os.environ.get("GUNC_ALL_LEVELS_MODE") != "absent":
            with open("gunc_db_all_levels.tsv", "w") as fh:
                fh.write("genome\tlevel\nbin1\t0.1\n")
        sys.exit(0)
    if mode == "all_only":
        with open("gunc_db_all_levels.tsv", "w") as fh:
            fh.write("genome\tlevel\nbin1\t0.1\n")
        sys.exit(0)
    with open("gunc_db_maxCSS_level.tsv", "w") as fh:
        fh.write("genome\tmaxCSS\nbin1\t0.1\n")
    if mode != "no_all_levels":
        with open("gunc_db_all_levels.tsv", "w") as fh:
            fh.write("genome\tlevel\nbin1\t0.1\n")
    if mode == "fail_after_output":
        sys.exit(1)
elif args[0] == "merge_checkm":
    merge_count = os.environ.get("GUNC_MERGE_COUNT_FILE")
    mn = 1
    if merge_count:
        try:
            mn = int(open(merge_count).read()) + 1
        except Exception:
            mn = 1
        open(merge_count, "w").write(str(mn))
    if mode == "fail_on_second_merge" and mn >= int(os.environ.get("GUNC_MERGE_FAIL_ON", "2")):
        mode = "fail_after_output"
    with open("gunc_merge_checkm.tsv", "w") as fh:
        fh.write("genome\tcheckm\tgunc\nbin1\t95.0\t0.1\n")
    if mode == "fail_after_output":
        sys.exit(1)
else:
    sys.exit(2)
""")


def install_seqkit_split_concoct_stubs(bindir):
    write_stub(bindir, "seqkit", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("seqkit " + " ".join(args) + "\n")
mode = os.environ.get("SEQKIT_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
sys.stdout.write("file\tformat\ttype\tnum_seqs\nbin1.fa.gz\tFASTA\tDNA\t1\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "python", r"""
import gzip, os, sys
script = os.path.basename(sys.argv[1])
args = sys.argv[2:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("python " + script + " " + " ".join(args) + "\n")
mode = os.environ.get("SPLIT_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
if script != "split_fasta.py":
    sys.exit(3)
infile = args[0]
out_base = infile.replace(".gz", "")
for ext in (".fasta", ".fa", ".fna"):
    if out_base.endswith(ext):
        out_base = out_base[: -len(ext)]
        break
with open(out_base + ".pooled.fa", "w") as fh:
    fh.write(">pooled\nACGT\n")
with open(out_base + ".remaining.fa", "w") as fh:
    fh.write(">remaining\nTTTT\n")
if mode not in ("no_chunks",):
    with open(out_base + ".1.fa", "w") as fh:
        fh.write(">chunk1\nACGTACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "extract_fasta_bins.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("extract_fasta_bins.py " + " ".join(args) + "\n")
mode = os.environ.get("CONCOCT_EXTRACT_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("--output_path") + 1]
# Real CONCOCT 1.1.0 extract_fasta_bins.py does NOT mkdir output_path,
# requires contig_id/cluster_id CSV columns, and writes <cluster_id>.fa.
if not os.path.isdir(out):
    sys.stderr.write("extract_fasta_bins: output_path directory does not exist: " + out + "\n")
    sys.exit(1)
csv_path = args[1]
with open(csv_path) as fh:
    rows = [line.rstrip("\n").split(",") for line in fh if line.strip()]
if not rows or rows[0] not in (["contig_id", "cluster_id"], ["contig_id", "cluster_id", ""]):
    if not rows or rows[0][:2] != ["contig_id", "cluster_id"]:
        sys.stderr.write("extract_fasta_bins: CSV header must be contig_id,cluster_id; got " + repr(rows[:1]) + "\n")
        sys.exit(1)
clusters = []
for row in rows[1:]:
    if len(row) >= 2 and row[1] not in clusters:
        clusters.append(row[1])
if mode == "no_bins":
    clusters = []
if mode == "partial_cluster":
    clusters = clusters[:1]
for cid in clusters:
    with open(os.path.join(out, cid + ".fa"), "w") as fh:
        fh.write(">cluster_" + cid + "\nACGTACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_concat_ale_summary_stubs(bindir):
    write_stub(bindir, "qsv", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("qsv " + " ".join(args) + "\n")
mode = os.environ.get("QSV_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
if "cat" not in args or "--delimiter" not in args:
    sys.exit(2)
out = args[args.index("-o") + 1]
files = []
skip_next = False
for i, a in enumerate(args):
    if skip_next:
        skip_next = False
        continue
    if a in ("-o", "--delimiter"):
        skip_next = True
        continue
    if a == "cat" or a == "rowskey" or a.startswith("--"):
        continue
    if os.path.isfile(a):
        files.append(a)
lines = []
for path in files:
    data = open(path).read().splitlines()
    if not data:
        continue
    if not lines:
        lines.extend(data)
    else:
        lines.extend(data[1:] if len(data) > 1 else [])
if mode == "empty_output":
    open(out, "w").close()
    sys.exit(0)
with open(out, "w") as fh:
    fh.write("\n".join(lines) + ("\n" if lines else ""))
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "ALE", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("ALE " + " ".join(args) + "\n")
mode = os.environ.get("ALE_STUB_MODE", "success")
if mode == "forbid":
    sys.exit(77)
if mode == "fail_no_output":
    sys.exit(1)
out = args[-1]
if mode == "empty_output":
    open(out, "w").close()
    sys.exit(0)
with open(out, "w") as fh:
    fh.write("ALE score -123.45\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "python", r"""
import os, sys
script = os.path.basename(sys.argv[1])
args = sys.argv[2:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("python " + script + " " + " ".join(args) + "\n")
def opt(name):
    return args[args.index(name) + 1]
if script == "summary_gtdbtk.py":
    mode = os.environ.get("SUMMARY_PY_MODE", "success")
    if mode == "forbid":
        sys.exit(77)
    if mode == "fail_no_output":
        sys.exit(1)
    out = opt("--out")
    if mode == "empty_output":
        open(out, "w").close()
        sys.exit(0)
    with open(out, "w") as fh:
        fh.write("user_genome\tclassification\tclosest_genome_ani\n")
        fh.write("bin1.fa\td__Bacteria\t95.5\n")
    if mode == "fail_after_output":
        sys.exit(1)
elif script == "get_mag_depths_summary.py":
    mode = os.environ.get("DEPTHS_SUMMARY_PY_MODE", "success")
    if mode == "forbid":
        sys.exit(77)
    if mode == "fail_no_output":
        sys.exit(1)
    out = opt("--out")
    if mode == "empty_output":
        open(out, "w").close()
        sys.exit(0)
    depths = args[args.index("--depths") + 1:args.index("--out")]
    rows = ["bin\tS1"]
    for path in depths:
        try:
            data = open(path).read().splitlines()
        except OSError:
            continue
        for line in data[1:]:
            if line.strip():
                rows.append(line)
    with open(out, "w") as fh:
        fh.write("\n".join(rows) + "\n")
    if mode == "fail_after_output":
        sys.exit(1)
else:
    sys.exit(3)
""")

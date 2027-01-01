#!/usr/bin/env python3
"""Deterministic tool stubs for the G2 audit regression tests."""
import gzip
from audit_testlib import write_stub, write_sh_stub


def install_lr_binning_stubs(bindir):
    write_stub(bindir, "flye", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("flye " + " ".join(args) + "\n")
mode = os.environ.get("FLYE_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
outdir = args[args.index("--out-dir") + 1] if "--out-dir" in args else "."
os.makedirs(outdir, exist_ok=True)
open(os.path.join(outdir, "assembly.fasta"), "w").write(">c1\nACGTACGTACGT\n>c2\nTTTTTTTT\n")
open(os.path.join(outdir, "assembly_info.txt"), "w").write("contig\tlength\nc1\t12\n")
open(os.path.join(outdir, "assembly_graph.gfa"), "w").write("H\tVN:Z:1.0\nS\t1\tACGT\n")
open(os.path.join(outdir, "assembly_graph.gv"), "w").write("graph { 1 -- 2 }\n")
open(os.path.join(outdir, "params.json"), "w").write("{\"stub\": true}\n")
open(os.path.join(outdir, "flye.log"), "w").write("flye stub log\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "metaMDBG", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaMDBG " + " ".join(args) + "\n")
mode = os.environ.get("METAMDBG_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
outdir = args[args.index("--out-dir") + 1] if "--out-dir" in args else "."
os.makedirs(outdir, exist_ok=True)
with gzip.open(os.path.join(outdir, "contigs.fasta.gz"), "wb") as fh:
    fh.write(b">c1\nACGTACGT\n>c2\nTTTT\n")
open(os.path.join(outdir, "metaMDBG.log"), "w").write("metamdbg stub log\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "minimap2", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("minimap2 " + " ".join(args) + "\n")
mode = os.environ.get("MINIMAP2_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if "-d" in args:
    out = args[args.index("-d") + 1]
    open(out, "wb").write(b"MMI2")
    sys.exit(0)
sam = "@HD\tVN:1.6\tSO:unsorted\nr1\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
sys.stdout.write(sam)
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "samtools", r"""
import gzip, os, sys
args = sys.argv[1:]
sub = args[0] if args else ""
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("samtools " + " ".join(args) + "\n")
mode = os.environ.get("SAMTOOLS_STUB_MODE", "success")
if sub == "view":
    files = [a for a in args[1:] if not a.startswith("-") and a != "-"]
    if files and os.path.isfile(files[-1]):
        data = open(files[-1], "rb").read()
    else:
        data = sys.stdin.buffer.read()
    if "-o" in args:
        open(args[args.index("-o") + 1], "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
elif sub == "sort":
    out = args[args.index("-o") + 1]
    open(out, "wb").write(sys.stdin.buffer.read())
elif sub == "index":
    open(args[-1] + ".bai", "wb").write(b"BAI1")
elif sub == "quickcheck":
    data = open(args[-1], "rb").read()
    if not data.startswith(b"@HD"):
        sys.exit(1)
elif sub == "stats":
    if mode == "missing_stats":
        sys.exit(0)
    if mode == "fail_stats":
        sys.exit(1)
    sys.stdout.write("SN\traw total sequences:\t1\n")
elif sub == "fastq":
    out = args[args.index("-0") + 1] if "-0" in args else None
    sys.stdin.buffer.read()
    if mode == "fail_fastq":
        sys.exit(1)
    data = gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0)
    if out:
        open(out, "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
elif sub == "faidx":
    target = args[-1]
    open(target + ".fai", "w").write("c1\t8\t4\t8\t9\n")
else:
    sys.exit(2)
""")
    write_stub(bindir, "jgi_summarize_bam_contig_depths", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("jgi " + " ".join(args) + "\n")
mode = os.environ.get("JGI_STUB_MODE", "success")
if mode == "fail":
    sys.exit(1)
out = args[args.index("--outputDepth") + 1]
open(out, "w").write("contigName\tcontigLen\ttotalAvgDepth\nc1\t12\t5.0\nc2\t8\t3.0\n")
""")
    write_stub(bindir, "metabat2", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metabat2 " + " ".join(args) + "\n")
mode = os.environ.get("METABAT2_LR_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[args.index("-o") + 1]
inf = args[args.index("-i") + 1]
ids = []
with open(inf) as fh:
    for line in fh:
        if line.startswith(">"):
            ids.append(line[1:].split()[0])
os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
if mode == "zero_bins":
    with open(prefix + ".unbinned.fa", "w") as fh:
        for cid in ids:
            fh.write(">" + cid + "\nTTTT\n")
    open(prefix + ".tooShort.fa", "w").close()
    open(prefix + ".lowDepth.fa", "w").close()
else:
    open(prefix + ".1.fa", "w").write(">" + ids[0] + "\nACGT\n")
    with open(prefix + ".unbinned.fa", "w") as fh:
        for cid in ids[1:]:
            fh.write(">" + cid + "\nTTTT\n")
    open(prefix + ".tooShort.fa", "w").close()
    open(prefix + ".lowDepth.fa", "w").close()
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "run_MaxBin.pl", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("run_MaxBin.pl " + " ".join(args) + "\n")
mode = os.environ.get("MAXBIN2_LR_MODE", "success")
prefix = args[args.index("-out") + 1]
os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
if mode == "fail_no_output":
    sys.exit(1)
if mode == "unbinnable":
    msg = "Marker gene search reveals that the dataset cannot be binned (the medium of marker gene number <= 1). Program stop.\n"
    sys.stdout.write(msg)
    open(prefix + ".log", "w").write(msg)
    sys.exit(127)
inf = args[args.index("-contig") + 1]
abund = args[args.index("-abund") + 1]
alines = open(abund).read().splitlines()
if not alines or any(len(ln.split("\t")) != 2 for ln in alines):
    sys.stderr.write("maxbin2 stub: -abund must be headerless two-column TSV\n")
    sys.exit(97)
if alines[0].split("\t")[0] == "contigName":
    sys.stderr.write("maxbin2 stub: -abund received raw jgi depth table header\n")
    sys.exit(97)
cap = os.environ.get("MAXBIN2_ABUND_CAPTURE")
if cap:
    open(cap, "w").write(open(abund).read())
ids = [ln[1:].split()[0] for ln in open(inf) if ln.startswith(">")]
open(prefix + ".001.fasta", "w").write(">" + ids[0] + "\nACGT\n")
noclass_ids = ids if mode == "zero_bins" else ids[1:]
open(prefix + ".noclass", "w").write("".join(">" + c + "\nTTTT\n" for c in noclass_ids))
open(prefix + ".tooshort", "w").close()
open(prefix + ".summary", "w").write("summary\n")
open(prefix + ".log", "w").write("log\n")
open(prefix + ".marker", "w").write("marker\n")
if mode == "zero_bins":
    os.remove(prefix + ".001.fasta")
if mode == "drop_contig":
    open(prefix + ".noclass", "w").write("")
    with open(prefix + ".001.fasta", "w") as fh:
        fh.write(">" + ids[0] + "\nACGT\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "cut_up_fasta.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("cut_up_fasta.py " + " ".join(args) + "\n")
if os.environ.get("CONCOCT_LR_MODE") == "fail_no_output":
    sys.exit(1)
bed = args[args.index("-b") + 1]
open(bed, "w").write("contig_id\tstart\tend\nc1\t0\t8\n")
sys.stdout.write(">c1_0\nACGTACGT\n")
""")
    write_stub(bindir, "concoct_coverage_table.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("concoct_coverage_table.py " + " ".join(args) + "\n")
sys.stdout.write("contig_id\tlib1\nc1_0\t5.0\n")
""")
    write_stub(bindir, "concoct", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("concoct " + " ".join(args) + "\n")
if os.environ.get("CONCOCT_LR_MODE") == "fail_no_output":
    sys.exit(1)
base = args[args.index("-b") + 1]
open(base + "_clustering_gt1000.csv", "w").write("contig_id,cluster_id\nc1_0,1\n")
if os.environ.get("CONCOCT_LR_MODE") == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "merge_cutup_clustering.py", r"""
import os, sys
data = open(sys.argv[1]).read()
if os.environ.get("CONCOCT_LR_MODE") == "zero_rows":
    sys.stdout.write("contig_id,cluster_id\n")
elif "cluster_id" in data:
    sys.stdout.write("contig_id,cluster_id\nc1,1\n")
else:
    sys.stdout.write("contig_id,cluster_id\n")
""")
    write_stub(bindir, "extract_fasta_bins.py", r"""
import os, sys
args = sys.argv[1:]
out = args[args.index("--output_path") + 1]
os.makedirs(out, exist_ok=True)
if os.environ.get("CONCOCT_LR_MODE") == "zero_rows":
    sys.exit(0)
open(os.path.join(out, "1.fa"), "w").write(">c1\nACGT\n")
""")


def install_lr_qc_stubs(bindir):
    write_stub(bindir, "NanoPlot", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("NanoPlot " + " ".join(args) + "\n")
mode = os.environ.get("NANOPLOT_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[args.index("-p") + 1] if "-p" in args else ""
out = args[args.index("-o") + 1] if "-o" in args else "."
name = prefix + ("NanoPlot.html" if mode == "old_name" else "NanoPlot-report.html")
open(os.path.join(out, name), "w").write("<html>nanoplot</html>\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    for tool in ("porechop", "porechop_abi"):
        write_stub(bindir, tool, r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write(os.path.basename(sys.argv[0]) + " " + " ".join(args) + "\n")
mode = os.environ.get("PORECHOP_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("-o") + 1]
open(out, "wb").write(gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "NanoLyse", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("NanoLyse " + " ".join(args) + "\n")
mode = os.environ.get("NANOLYSE_STUB_MODE", "success")
sys.stdin.buffer.read()
if mode == "fail":
    open("NanoLyse.log", "w").write("nanolyse log\n")
    sys.exit(1)
sys.stdout.buffer.write(b"@r\nACGT\n+\nIIII\n")
open("NanoLyse.log", "w").write("nanolyse log\n")
""")
    write_stub(bindir, "chopper", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("chopper " + " ".join(args) + "\n")
mode = os.environ.get("CHOPPER_STUB_MODE", "success")
sys.stdin.buffer.read()
if mode == "fail":
    sys.exit(1)
sys.stdout.buffer.write(b"@r\nACGT\n+\nIIII\n")
""")
    write_stub(bindir, "filtlong", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("filtlong " + " ".join(args) + "\n")
if os.environ.get("FILTLONG_STUB_MODE") == "fail":
    sys.exit(1)
path = [a for a in args if not a.startswith("-")][-1]
open(path, "rb").read()
sys.stdout.buffer.write(b"@r\nACGT\n+\nIIII\n")
""")
    write_stub(bindir, "nanoq", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("nanoq " + " ".join(args) + "\n")
mode = os.environ.get("NANOQ_STUB_MODE", "success")
if mode == "fail":
    sys.exit(1)
out = args[args.index("-o") + 1]
rep = args[args.index("-r") + 1]
open(out, "wb").write(gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
open(rep, "w").write("reads\t1\n")
""")


def install_annotation_stubs(bindir):
    write_stub(bindir, "metaeuk", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaeuk " + " ".join(args) + "\n")
mode = os.environ.get("METAEUK_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[3]
for suffix in (".fas", ".codon.fas", ".headersMap.tsv", ".gff"):
    if mode == "missing_gff" and suffix == ".gff":
        continue
    open(prefix + suffix, "w").write("metaeuk output\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "genomad", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("genomad " + " ".join(args) + "\n")
mode = os.environ.get("GENOMAD_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if len(args) < 4 or args[0] != "end-to-end":
    sys.stderr.write("genomad stub: unexpected invocation: %r\n" % (args,))
    sys.exit(7)
db_dir = args[3]
if not (os.path.isfile(os.path.join(db_dir, "version.txt"))
        and os.path.isfile(os.path.join(db_dir, "genomad_db"))):
    sys.stderr.write("genomad stub: expected flat download-database dir, got %s\n" % db_dir)
    sys.exit(7)
fasta = args[1]
prefix = os.path.basename(fasta).rsplit(".fa", 1)[0]
summary_dir = prefix + "_summary"
if mode == "missing_summary":
    sys.exit(0)
os.makedirs(summary_dir, exist_ok=True)
os.makedirs(prefix + "_annotate", exist_ok=True)
open(os.path.join(prefix + "_annotate", prefix + "_annotations.tsv"), "w").write("seq\ttype\n")
rows = "virus_id\tscore\n" if mode.startswith("zero") else "virus_id\tscore\nv1\t0.9\n"
open(os.path.join(summary_dir, prefix + "_virus_summary.tsv"), "w").write(rows)
if mode == "empty_gzip":
    # Simulates a non-conforming producer writing 0-byte .gz placeholders.
    open(os.path.join(summary_dir, prefix + "_virus.fna.gz"), "wb").close()
    open(os.path.join(summary_dir, prefix + "_virus_proteins.faa.gz"), "wb").close()
elif mode == "zero":
    # Real geNomad 1.11.2 writes uncompressed FASTAs (empty for zero viruses);
    # the rule is responsible for gzipping them.
    open(os.path.join(summary_dir, prefix + "_virus.fna"), "w").close()
    open(os.path.join(summary_dir, prefix + "_virus_proteins.faa"), "w").close()
elif mode == "success":
    # Real geNomad 1.11.2 output: uncompressed .fna/.faa. Upstream
    # GENOMAD_ENDTOEND runs `gzip ./**/*.fna` and `gzip ./**/*.faa`.
    open(os.path.join(summary_dir, prefix + "_virus.fna"), "w").write(">v1\nACGT\n")
    open(os.path.join(summary_dir, prefix + "_virus_proteins.faa"), "w").write(">v1\nMKK\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "CAT_pack", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("CAT_pack " + " ".join(args) + "\n")
mode = os.environ.get("CAT_STUB_MODE", "success")
cmd = args[0] if args else ""
if mode == "fail_no_output":
    sys.exit(1)
if cmd == "bins":
    prefix = args[args.index("-o") + 1]
    open(prefix + ".bin2classification.txt", "w").write("bin\tclassification\n")
    open(prefix + ".ORF2LCA.txt", "w").write("ORF\tLCA\n")
    open(prefix + ".log", "w").write("cat log\n")
elif cmd == "contigs":
    prefix = args[args.index("--out_prefix") + 1]
    fasta = args[args.index("--contigs_fasta") + 1]
    seqs = [line[1:].split()[0] for line in open(fasta) if line.startswith(">")]
    open(prefix + ".contig2classification.txt", "w").write(
        "contig\tclassification\n" + "".join("%s\tBacteria\n" % s for s in seqs))
    open(prefix + ".ORF2LCA.txt", "w").write("ORF\tLCA\n")
    open(prefix + ".log", "w").write("cat log\n")
    open(prefix + ".diamond", "w").write("diamond\n")
elif cmd == "add_names":
    out = args[args.index("-o") + 1]
    infile = args[args.index("-i") + 1]
    lines = open(infile).read().splitlines()
    open(out, "w").write("lineage\tclassification\n" + "".join(
        "%s\t%s\n" % (ln.split("\t", 1)[0], ln.split("\t", 1)[1] if "\t" in ln else "")
        for ln in lines[1:]))
elif cmd == "summarise":
    out = args[args.index("-o") + 1]
    data = "summary\n"
    if "-c" in args:
        contigs = args[args.index("-c") + 1]
        ok = os.path.isfile(contigs) and os.path.getsize(contigs) > 0
        data += "contigs:%s\n" % ("present" if ok else "missing")
    open(out, "w").write(data)
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_sh_stub(bindir, "Fasta_to_Contig2Bin.sh", r"""
if [ "${FASTA2BIN_STUB_MODE:-success}" = fail ]; then exit 1; fi
for f in *.fa; do
  [ -e "$f" ] || continue
  id=$(awk '/^>/{print substr($1,2); exit}' "$f")
  printf '%s\t%s\n' "$id" "${f%.fa}.fa"
done
""")
    write_stub(bindir, "DAS_Tool", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("DAS_Tool " + " ".join(args) + "\n")
mode = os.environ.get("DASTOOL_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
prefix = args[args.index("-o") + 1]
os.makedirs(prefix + "_DASTool_bins", exist_ok=True)
bin_name = prefix.replace("-DASTool-", "-MetaBAT2Refined-") + ".1.fa"
bin_fa = os.path.join(prefix + "_DASTool_bins", bin_name)
open(bin_fa, "w").write(">c1\nACGT\n")
open(os.path.join(prefix + "_DASTool_bins", "unbinned.fa"), "w").write(
    "" if mode == "empty_unbinned" else ">c2\nTTTT\n")
open(prefix + "_DASTool_summary.tsv", "w").write("bin\tscore\nbin1\t0.9\n")
open(prefix + "_DASTool.log", "w").write("DAS_Tool log\n")
if mode == "fail_after_output":
    sys.exit(1)
""")


def install_common_shell_stubs(bindir):
    write_stub(bindir, "fastp", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("fastp " + " ".join(args) + "\n")
mode = os.environ.get("FASTP_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
for flag, payload in (("--json", "{}\n"), ("--html", "<html></html>\n")):
    if flag in args:
        open(args[args.index(flag) + 1], "w").write(payload)
if "--stdout" in args:
    sys.stdout.buffer.write(b"@r\nACGT\n+\nIIII\n")
    if mode == "fail_after_output":
        sys.exit(1)
    sys.exit(0)
for flag in ("--out1", "--out2"):
    if flag in args:
        open(args[args.index(flag) + 1], "wb").write(
            gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "bowtie2", r"""
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("bowtie2 " + " ".join(args) + "\n")
mode = os.environ.get("BOWTIE2_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
if "--un-conc-gz" in args:
    pat = args[args.index("--un-conc-gz") + 1]
    for i in ("1", "2"):
        open(pat.replace("%", i), "wb").write(gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
if "--un-gz" in args:
    open(args[args.index("--un-gz") + 1], "wb").write(
        gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
if "--al-gz" in args:
    open(args[args.index("--al-gz") + 1], "wb").write(
        gzip.compress(b"@r\nACGT\n+\nIIII\n", mtime=0))
sys.stderr.write("bowtie2 stub log\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "metaquast.py", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("metaquast " + " ".join(args) + "\n")
mode = os.environ.get("QUAST_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
out = args[args.index("-o") + 1]
lab = args[args.index("-l") + 1] if "-l" in args else "asm"
os.makedirs(os.path.join(out, "basic_stats"), exist_ok=True)
open(os.path.join(out, "report.tsv"), "w").write("Assembly\tlength\n" + lab + "\t100\n")
open(os.path.join(out, "report.html"), "w").write("<html>quast</html>\n")
open(os.path.join(out, "transposed_report.tsv"), "w").write("Assembly\tlength\n" + lab + "\t100\n")
if mode == "fail_after_output":
    sys.exit(1)
""")
    write_stub(bindir, "multiqc", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ.get("STUB_ARGS", "/dev/null"), "a") as fh:
    fh.write("multiqc " + " ".join(args) + "\n")
mode = os.environ.get("MULTIQC_STUB_MODE", "success")
if mode == "fail_no_output":
    sys.exit(1)
open("multiqc_report.html", "w").write("<html>multiqc</html>\n")
os.makedirs("multiqc_data", exist_ok=True)
open("multiqc_data/multiqc_general_stats.txt", "w").write("Sample\tmetric\nS1\t1\n")
os.makedirs("multiqc_plots", exist_ok=True)
open("multiqc_plots/plot.txt", "w").write("plot\n")
if mode == "fail_after_output":
    sys.exit(1)
""")

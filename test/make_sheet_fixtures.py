#!/usr/bin/env python3
"""Build the reads-sheet test fixtures deterministically from raw FASTQs.

Derived fixtures:
- interleaved_IL1.fastq.gz: complete R1/R2 FASTQ records alternating per pair
  (fastp --interleaved_in requires R1 then R2 per pair, not all R1 then all R2)
- S1_lane{1,2}_R{1,2}.fastq.gz: complete FASTQ records split by pair parity
  (lane 1 gets pairs 0,2,4,...; lane 2 gets pairs 1,3,5,...)
- reads_sheet.tsv: samplesheet with repo-relative fixture paths.
"""
import gzip
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
RAW_REL = "test/fixtures/raw"
FIX_REL = "test/fixtures"


def read_fastq(path):
    try:
        text = gzip.open(path, "rt").read()
    except (OSError, EOFError) as exc:
        raise SystemExit(f"cannot read gzipped FASTQ {path}: {exc}")
    lines = text.splitlines()
    if not lines or len(lines) % 4:
        raise SystemExit(f"{path}: line count {len(lines)} is not a positive multiple of 4")
    records = []
    for i in range(0, len(lines), 4):
        header, seq, plus, qual = lines[i:i + 4]
        if not header.startswith("@") or not plus.startswith("+"):
            raise SystemExit(f"{path}: malformed FASTQ record at line {i + 1}")
        if len(seq) != len(qual) or not seq:
            raise SystemExit(f"{path}: sequence/quality length mismatch at line {i + 1}")
        records.append([header, seq, plus, qual])
    return records


def check_pair(r1, r2, source):
    h1, h2 = r1[0], r2[0]
    if not h1.endswith("/1") or not h2.endswith("/2"):
        raise SystemExit(f"{source}: pair headers lack /1 /2 suffixes: {h1!r} {h2!r}")
    if h1[:-2] != h2[:-2]:
        raise SystemExit(f"{source}: pair headers do not match: {h1!r} {h2!r}")


def write_gz_records(path, records):
    text = "".join("\n".join(rec) + "\n" for rec in records)
    data = gzip.compress(text.encode("ascii"), compresslevel=9, mtime=0)
    with open(path, "wb") as fh:
        fh.write(data)


def build(repo_root):
    repo = Path(repo_root)
    raw = repo / RAW_REL
    fix = repo / FIX_REL
    fix.mkdir(parents=True, exist_ok=True)
    r1 = read_fastq(raw / "S1_R1.fastq.gz")
    r2 = read_fastq(raw / "S1_R2.fastq.gz")
    if len(r1) != len(r2):
        raise SystemExit(f"S1 raw FASTQ pair count mismatch: {len(r1)} vs {len(r2)}")
    for i, (a, b) in enumerate(zip(r1, r2)):
        check_pair(a, b, f"S1 raw pair {i}")

    interleaved = []
    for a, b in zip(r1, r2):
        interleaved.extend([a, b])
    write_gz_records(fix / "interleaved_IL1.fastq.gz", interleaved)

    for lane in (1, 2):
        keep = [i for i in range(len(r1)) if i % 2 == lane - 1]
        write_gz_records(fix / f"S1_lane{lane}_R1.fastq.gz", [r1[i] for i in keep])
        write_gz_records(fix / f"S1_lane{lane}_R2.fastq.gz", [r2[i] for i in keep])

    rows = [
        "sample\treads_1\treads_2\treads_layout\tlane_base",
        f"S2\t{RAW_REL}/S2_R1.fastq.gz\t{RAW_REL}/S2_R2.fastq.gz\tpe\t",
        f"SE1\t{RAW_REL}/S1_R1.fastq.gz\t\tsingle\t",
        f"IL1\t{FIX_REL}/interleaved_IL1.fastq.gz\t\tinterleaved\t",
        f"S1_lane1\t{FIX_REL}/S1_lane1_R1.fastq.gz\t{FIX_REL}/S1_lane1_R2.fastq.gz\tpe\tS1",
        f"S1_lane2\t{FIX_REL}/S1_lane2_R1.fastq.gz\t{FIX_REL}/S1_lane2_R2.fastq.gz\tpe\tS1",
    ]
    with open(fix / "reads_sheet.tsv", "w", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")
    return {
        "interleaved_records": len(interleaved),
        "lane1_records": (len(r1) + 1) // 2,
        "lane2_records": len(r1) // 2,
    }


def main():
    root = HERE.parent
    stats = build(root)
    print(f"sheet fixtures regenerated: {stats}")


if __name__ == "__main__":
    main()

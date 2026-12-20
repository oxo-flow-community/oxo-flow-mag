#!/usr/bin/env python3
"""Offline fixture-integrity checks for oxo-flow-mag.

No conda environments, network, or assembler are needed. This verifies the
committed raw/derived FASTQ fixtures, marker CDS file, reads sheet, and
generator reproducibility, and proves corrupted copies are rejected.
"""
import sys
sys.dont_write_bytecode = True
import gzip
import importlib.util
import os
import shutil
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
FIX = REPO / "test/fixtures"
RAW = FIX / "raw"
EXPECTED_PAIRS = 13999
EXPECTED_READ_LEN = 150
STOP_CODONS = {"TAA", "TAG", "TGA"}
START_CODONS = {"ATG", "GTG", "TTG"}


class FixtureError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise FixtureError(msg)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_fastq_records(path):
    try:
        with gzip.open(path, "rt", newline="") as fh:
            text = fh.read()
    except (OSError, EOFError, ValueError) as exc:
        raise FixtureError(f"{path}: unreadable gzip FASTQ: {exc}")
    require("\r" not in text, f"{path}: CR characters in FASTQ")
    require(text.endswith("\n"), f"{path}: missing trailing newline")
    lines = text[:-1].split("\n")
    require(len(lines) > 0 and len(lines) % 4 == 0,
            f"{path}: line count {len(lines)} is not a positive multiple of 4")
    records = []
    for i in range(0, len(lines), 4):
        header, seq, plus, qual = lines[i:i + 4]
        require(header.startswith("@") and len(header) > 1,
                f"{path}: bad FASTQ header at line {i + 1}")
        require(plus == "+", f"{path}: plus line is not '+' at line {i + 3}")
        require(seq and len(seq) == len(qual),
                f"{path}: sequence/quality length mismatch at line {i + 1}")
        records.append((header, seq, qual))
    return records


def check_read(rec, label, seq_len=None):
    header, seq, qual = rec
    require(set(seq) <= set("ACGT"), f"{label}: non-ACGT bases in {header}")
    if seq_len is not None:
        require(len(seq) == seq_len, f"{label}: {header} length {len(seq)} != {seq_len}")
    require(all(33 <= ord(c) <= 73 for c in qual),
            f"{label}: {header} quality outside Phred+33 range")


def check_pair(r1, r2, label):
    check_read(r1, label, EXPECTED_READ_LEN)
    check_read(r2, label, EXPECTED_READ_LEN)
    require(r1[0].endswith("/1") and r2[0].endswith("/2"),
            f"{label}: pair headers lack /1 /2: {r1[0]!r} {r2[0]!r}")
    require(r1[0][:-2] == r2[0][:-2],
            f"{label}: pair headers differ: {r1[0]!r} {r2[0]!r}")


def validate_raw_pair(path1, path2, sample, count=EXPECTED_PAIRS):
    r1 = read_fastq_records(path1)
    r2 = read_fastq_records(path2)
    require(len(r1) == count and len(r2) == count,
            f"raw {sample}: expected {count} pairs, got {len(r1)}/{len(r2)}")
    for i, (a, b) in enumerate(zip(r1, r2)):
        check_pair(a, b, f"raw {sample} pair {i}")
        require(a[0].startswith(f"@{sample}_"), f"raw {sample} pair {i}: unexpected header {a[0]}")
    require(len(set(x[0][:-2] for x in r1)) == count,
            f"raw {sample}: duplicate pair ids")
    return r1, r2


def validate_lane_pair(path1, path2, raw1, raw2, parity, label):
    r1 = read_fastq_records(path1)
    r2 = read_fastq_records(path2)
    expected = [i for i in range(len(raw1)) if i % 2 == parity]
    require(len(r1) == len(expected) and len(r2) == len(expected),
            f"{label}: expected {len(expected)} records, got {len(r1)}/{len(r2)}")
    for j, idx in enumerate(expected):
        a, b = r1[j], r2[j]
        check_pair(a, b, f"{label} record {j}")
        require(a == raw1[idx] and b == raw2[idx],
                f"{label}: record {j} does not match raw pair {idx}")


def validate_interleaved(path, raw1, raw2):
    recs = read_fastq_records(path)
    require(len(recs) == 2 * len(raw1),
            f"interleaved: expected {2 * len(raw1)} records, got {len(recs)}")
    for i in range(len(raw1)):
        a, b = recs[2 * i], recs[2 * i + 1]
        check_pair(a, b, f"interleaved pair {i}")
        require(a == raw1[i] and b == raw2[i],
                f"interleaved pair {i}: differs from raw S1 pair {i}")


def validate_longreads(path):
    recs = read_fastq_records(path)
    require(len(recs) == 30, f"longreads: expected 30 records, got {len(recs)}")
    headers = set()
    for rec in recs:
        check_read(rec, "longreads")
        headers.add(rec[0])
    require(len(headers) == len(recs), "longreads: duplicate headers")


def validate_gzip_mtime_zero(paths):
    for path in paths:
        data = Path(path).read_bytes()[:10]
        require(data[:2] == b"\x1f\x8b", f"{path}: not gzip")
        require(data[4:8] == b"\0\0\0\0", f"{path}: gzip mtime is not zero")


def parse_markers(path):
    groups = {"G1": [], "G2": [], "G3": []}
    headers = []
    name, buf = None, []

    def flush():
        if name is not None:
            headers.append(name)
            parts = name.split("|")
            require(len(parts) >= 2 and parts[0] in groups,
                    f"marker header malformed or unknown group: {name!r}")
            seq = "".join(buf).upper()
            require(seq and set(seq) <= set("ACGT"),
                    f"marker {name}: empty or non-ACGT sequence")
            require(len(seq) <= 1800 and len(seq) % 3 == 0,
                    f"marker {name}: length {len(seq)} not a CDS <=1800 bp")
            require(seq[:3] in START_CODONS, f"marker {name}: bad start codon {seq[:3]}")
            require(seq[-3:] in STOP_CODONS, f"marker {name}: bad stop codon {seq[-3:]}")
            for i in range(0, len(seq) - 3, 3):
                require(seq[i:i + 3] not in STOP_CODONS,
                        f"marker {name}: internal stop codon at codon {i // 3}")
            groups[parts[0]].append(seq)

    try:
        text = Path(path).read_text()
    except OSError as exc:
        raise FixtureError(f"cannot read marker file {path}: {exc}")
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(("#", ";")):
            continue
        if line.startswith(">"):
            flush()
            name, buf = line[1:].strip(), []
        else:
            require(name is not None, f"{path}: sequence before header")
            buf.append(line)
    flush()
    require(len(headers) == 201, f"marker file: expected 201 records, got {len(headers)}")
    require(len(set(headers)) == len(headers), "marker file: duplicate headers")
    for g in ("G1", "G2", "G3"):
        require(len(groups[g]) == 67, f"marker {g}: expected 67 CDS, got {len(groups[g])}")
        require(len(set(groups[g])) == 67, f"marker {g}: duplicate sequences")
    return groups


def validate_genome_design(gf, marker_groups):
    require(gf.GENOME_LEN == 70000, "generator genome length is not 70000")
    require(len(gf.SPECIES) == 3, "generator must have 3 species")
    require(len(gf.FRAGMENT_LENGTHS) == 35, "generator must have 35 fragments/genome")
    require(sum(gf.FRAGMENT_LENGTHS) == gf.GENOME_LEN, "fragment lengths do not sum to genome")
    require(all(n >= 1500 for n in gf.FRAGMENT_LENGTHS),
            "generator has a fragment below min_contig_size 1500")
    require(sum(1 for n in gf.FRAGMENT_LENGTHS if n >= 4000) == 1,
            "generator must have exactly one >=4000 bp fragment per genome")
    require(3 * len(gf.FRAGMENT_LENGTHS) == 105, "expected 105 fragments across 3 genomes")
    genomes = gf.build_genomes(marker_groups)
    require(set(genomes) == {"G1", "G2", "G3"}, "generator genomes are not G1/G2/G3")
    for name, gc, _, _ in gf.SPECIES:
        seq = genomes[name]
        require(len(seq) == gf.GENOME_LEN, f"genome {name}: length {len(seq)}")
        actual_gc = (seq.count("G") + seq.count("C")) / len(seq)
        require(abs(actual_gc - gc) <= 0.03,
                f"genome {name}: GC {actual_gc:.3f} too far from target {gc}")
        genes = marker_groups[name]
        require(len(genes) == 67, f"genome {name}: expected 67 marker CDS")
        require(all(seq.count(gseq) == 1 for gseq in genes),
                f"genome {name}: marker CDS not embedded exactly once")


def validate_sheet(sheet_path, repo_root):
    expected = {
        "S2": ("test/fixtures/raw/S2_R1.fastq.gz", "test/fixtures/raw/S2_R2.fastq.gz", "pe", ""),
        "SE1": ("test/fixtures/raw/S1_R1.fastq.gz", "", "single", ""),
        "IL1": ("test/fixtures/interleaved_IL1.fastq.gz", "", "interleaved", ""),
        "S1_lane1": ("test/fixtures/S1_lane1_R1.fastq.gz", "test/fixtures/S1_lane1_R2.fastq.gz", "pe", "S1"),
        "S1_lane2": ("test/fixtures/S1_lane2_R1.fastq.gz", "test/fixtures/S1_lane2_R2.fastq.gz", "pe", "S1"),
    }
    lines = Path(sheet_path).read_text().splitlines()
    require(lines and lines[0] == "sample\treads_1\treads_2\treads_layout\tlane_base",
            "reads_sheet: bad header")
    rows = {}
    for ln in lines[1:]:
        parts = ln.split("\t")
        require(len(parts) == 5, f"reads_sheet: malformed row {ln!r}")
        sample, r1, r2, layout, lane_base = parts
        require(sample not in rows, f"reads_sheet: duplicate sample {sample}")
        require(layout in {"pe", "single", "interleaved"},
                f"reads_sheet: bad layout {layout} for {sample}")
        if "_lane" in sample:
            require(layout == "pe" and lane_base,
                    f"reads_sheet: lane row {sample} requires pe + lane_base")
            require(sample.startswith(lane_base + "_lane"),
                    f"reads_sheet: lane_base {lane_base!r} does not match {sample}")
        else:
            require(not lane_base, f"reads_sheet: non-lane row {sample} carries lane_base")
        for p in (r1, r2):
            if p:
                require(not os.path.isabs(p) and not p.startswith("/") and "\\" not in p,
                        f"reads_sheet: non-relative path {p!r} for {sample}")
                require(".." not in Path(p).parts,
                        f"reads_sheet: parent traversal in {p!r}")
                require(p.startswith("test/fixtures/"),
                        f"reads_sheet: path outside test/fixtures: {p!r}")
                require((Path(repo_root) / p).is_file(),
                        f"reads_sheet: missing path {p!r} for {sample}")
        if layout == "pe":
            require(r1 and r2, f"reads_sheet: pe row {sample} lacks mate")
        else:
            require(r1 and not r2, f"reads_sheet: {layout} row {sample} must have only reads_1")
        rows[sample] = (r1, r2, layout, lane_base)
    require(rows == expected, f"reads_sheet: rows differ from expected: {rows}")


def validate_reproducible(gf, sf, marker_path):
    with tempfile.TemporaryDirectory(prefix="oxo-fix-repro-") as td:
        td = Path(td)
        raw_a, raw_b = td / "raw_a", td / "raw_b"
        gf.generate(raw_dir=raw_a, marker_path=marker_path)
        gf.generate(raw_dir=raw_b, marker_path=marker_path)
        for f in ("S1_R1.fastq.gz", "S1_R2.fastq.gz", "S2_R1.fastq.gz", "S2_R2.fastq.gz"):
            pa, pb, pc = raw_a / f, raw_b / f, RAW / f
            require(pa.read_bytes() == pb.read_bytes(),
                    f"generator raw {f} is not byte-deterministic")
            require(gzip.decompress(pa.read_bytes()) == gzip.decompress(pc.read_bytes()),
                    f"generator raw {f} content differs from committed fixture")
            require(pc.read_bytes()[4:8] == b"\0\0\0\0",
                    f"committed raw {f} gzip mtime is not zero")
        tmp_repo = td / "repo"
        tmp_raw = tmp_repo / "test/fixtures/raw"
        tmp_raw.mkdir(parents=True)
        for f in RAW.glob("*.fastq.gz"):
            shutil.copyfile(f, tmp_raw / f.name)
        sf.build(tmp_repo)
        for f in ("interleaved_IL1.fastq.gz", "S1_lane1_R1.fastq.gz",
                  "S1_lane1_R2.fastq.gz", "S1_lane2_R1.fastq.gz", "S1_lane2_R2.fastq.gz"):
            gen = tmp_repo / "test/fixtures" / f
            committed = FIX / f
            require(gzip.decompress(gen.read_bytes()) == gzip.decompress(committed.read_bytes()),
                    f"derived fixture {f} content differs from committed")
            require(committed.read_bytes()[4:8] == b"\0\0\0\0",
                    f"committed derived fixture {f} gzip mtime is not zero")
        require((tmp_repo / "test/fixtures/reads_sheet.tsv").read_text() ==
                (FIX / "reads_sheet.tsv").read_text(),
                "derived reads_sheet.tsv differs from committed")


def expect_failure(fn, label):
    try:
        fn()
    except FixtureError:
        return
    raise FixtureError(f"mutation self-test {label} was not caught")


def mutation_self_tests(gf, raw1, raw2):
    with tempfile.TemporaryDirectory(prefix="oxo-fix-mut-") as td:
        td = Path(td)
        bad_marker = td / "bad_markers.fasta"
        bad_marker.write_text(
            ">G1|NC_TEST|P1|tag\n" + "AAA" * 100 + "\n"
            ">G2|NC_TEST|P2|tag\n" + "AAA" * 100 + "\n"
            ">G3|NC_TEST|P3|tag\n" + "AAA" * 100 + "\n")
        expect_failure(lambda: parse_markers(bad_marker), "destroyed marker_genes.fasta")

        bad_start = td / "bad_start.fasta"
        text = (FIX / "marker_genes.fasta").read_text()
        bad_start.write_text(text.replace("ATG", "AAA", 1))
        expect_failure(lambda: parse_markers(bad_start), "marker start-codon mutation")

        empty_raw = td / "empty_R1.fastq.gz"
        empty_raw.write_bytes(gzip.compress(b"", mtime=0))
        expect_failure(lambda: validate_raw_pair(empty_raw, RAW / "S1_R2.fastq.gz", "S1"),
                       "truncated raw FASTQ")

        bad_inter = td / "bad_interleaved.fastq.gz"
        recs = []
        for a, b in zip(raw1[:3], raw2[:3]):
            recs.append("\n".join([a[0], a[1], "+", a[2]]))
        for a, b in zip(raw1[:3], raw2[:3]):
            recs.append("\n".join([b[0], b[1], "+", b[2]]))
        bad_inter.write_bytes(gzip.compress(("\n".join(recs) + "\n").encode(), mtime=0))
        expect_failure(lambda: validate_interleaved(bad_inter, raw1, raw2),
                       "non-alternating interleaved FASTQ")

        bad_lane = td / "bad_lane_R1.fastq.gz"
        lane1 = [raw1[i] for i in range(0, len(raw1), 2)]
        lines = ["\n".join([r[0], r[1], "+", r[2]]) for r in lane1[:-1]]
        bad_lane.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))
        expect_failure(
            lambda: validate_lane_pair(bad_lane, FIX / "S1_lane1_R2.fastq.gz",
                                       raw1, raw2, 0, "lane1-mutation"),
            "truncated lane FASTQ")

        bad_sheet = td / "bad_sheet.tsv"
        bad_sheet.write_text((FIX / "reads_sheet.tsv").read_text().replace(
            "test/fixtures/raw/S2_R1.fastq.gz", "/tmp/absolute/S2_R1.fastq.gz", 1))
        expect_failure(lambda: validate_sheet(bad_sheet, REPO), "absolute sheet path")

        bad_lane_base = td / "bad_lane_base.tsv"
        bad_lane_base.write_text((FIX / "reads_sheet.tsv").read_text().replace(
            "S1_lane1\ttest/fixtures/S1_lane1_R1.fastq.gz\ttest/fixtures/S1_lane1_R2.fastq.gz\tpe\tS1",
            "S1_lane1\ttest/fixtures/S1_lane1_R1.fastq.gz\ttest/fixtures/S1_lane1_R2.fastq.gz\tpe\t", 1))
        expect_failure(lambda: validate_sheet(bad_lane_base, REPO), "missing lane_base")

        bad_mtime = td / "bad_mtime.fastq.gz"
        data = bytearray((FIX / "S1_lane1_R1.fastq.gz").read_bytes())
        data[4:8] = b"\x01\x00\x00\x00"
        bad_mtime.write_bytes(bytes(data))
        expect_failure(lambda: validate_gzip_mtime_zero([bad_mtime]), "nonzero gzip mtime")


def main():
    gf = load_module("mag_generate_fixtures", FIX / "generate_fixtures.py")
    sf = load_module("mag_make_sheet_fixtures", REPO / "test/make_sheet_fixtures.py")

    s1r1, s1r2 = validate_raw_pair(RAW / "S1_R1.fastq.gz", RAW / "S1_R2.fastq.gz", "S1")
    validate_raw_pair(RAW / "S2_R1.fastq.gz", RAW / "S2_R2.fastq.gz", "S2")
    validate_interleaved(FIX / "interleaved_IL1.fastq.gz", s1r1, s1r2)
    validate_lane_pair(FIX / "S1_lane1_R1.fastq.gz", FIX / "S1_lane1_R2.fastq.gz",
                       s1r1, s1r2, 0, "S1_lane1")
    validate_lane_pair(FIX / "S1_lane2_R1.fastq.gz", FIX / "S1_lane2_R2.fastq.gz",
                       s1r1, s1r2, 1, "S1_lane2")
    validate_longreads(FIX / "longreads_IL1.fastq.gz")
    validate_gzip_mtime_zero(
        list(RAW.glob("*.fastq.gz")) +
        [FIX / "interleaved_IL1.fastq.gz",
         FIX / "S1_lane1_R1.fastq.gz", FIX / "S1_lane1_R2.fastq.gz",
         FIX / "S1_lane2_R1.fastq.gz", FIX / "S1_lane2_R2.fastq.gz"])
    marker_groups = parse_markers(FIX / "marker_genes.fasta")
    validate_genome_design(gf, marker_groups)
    validate_sheet(FIX / "reads_sheet.tsv", REPO)
    validate_reproducible(gf, sf, FIX / "marker_genes.fasta")
    mutation_self_tests(gf, s1r1, s1r2)
    print("PASS fixture integrity: raw/lane/interleaved FASTQ pairs, marker CDS, "
          "genome design/embedding, relative sheet, gzip mtime=0, reproducibility, "
          "and 8 mutation self-tests")


if __name__ == "__main__":
    try:
        main()
    except FixtureError as exc:
        print(f"FAIL fixture integrity: {exc}", file=sys.stderr)
        sys.exit(1)

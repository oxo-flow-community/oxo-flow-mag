#!/usr/bin/env python3
"""Generate the synthetic metagenome fixtures for oxo-flow-mag.

The shipped fixtures are a small but REAL marker-bearing metagenome:
three 70 kb genomes (G1 35% GC, G2 50% GC, G3 65% GC), each split into 35
unlinked fragments (32 x 1935 bp, 2 x 1940 bp, and 1 x 4200 bp; 70 kb total)
so assembly yields ~105 contigs per sample. The script is deterministic
(SEED=42) and makes 150 bp paired-end reads at ~300 bp inserts with 0.5%
sequencing error and Illumina-like declining qualities. Per-base coverage is
uniform across fragments. S1 abundances are G1 30x, G2 20x, G3 10x; S2 is
G1 10x, G2 20x, G3 30x; the species sequences are SHARED across samples
(only abundance differs), so cross-sample alignments and depth matrices have
real signal.

Why 105 contigs, a 4.2 kb fragment, and real marker genes:
- COMEBin 1.0.4 queries 101 HNSW neighbors (`max_edges=100`); with fewer
  than 101 contigs hnswlib raises "ef or M is too small" and its wrapper
  returns 0 with missing outputs. >100 contigs lets the real tool finish.
- SemiBin2 2.2.0 computes a must-link split threshold of max(2% cumulative
  contig length, 4000 bp) and crashes in self-supervised training when no
  contig reaches the 4000 bp threshold (empty data_split.csv, ValueError in
  train_self). One 4200 bp fragment per genome keeps training data non-empty
  while the other 34 fragments stay near 1.94 kb, so the community stays 210 kb.
- MetaBinner runs CheckM on component bins (SEL_MIN_COMP=50%); random
  sequence has no bacterial marker genes, so seeds/bins were absent. Each
  genome therefore embeds intact, translatable marker CDS for 37-38
  COMEBin bacar-marker models plus public CheckM marker genes covering
  45/58 bacterial marker sets (77.6% of the 58 marker sets; host-measured
  weighted CheckM completeness was 69.5%, which is not offline
  reproducible), separated by species-GC random spacers. Marker CDS are
  read from the committed fixture data `marker_genes.fasta` (public RefSeq
  genomes: S. aureus N315 NC_002745.2, E. coli K-12 MG1655 NC_000913.3,
  P. aeruginosa PAO1 NC_002516.2; fixture data only, not a runtime
  reference database).
- Every fragment (>=1935 bp) keeps the selected marker genes intact (max CDS
  length 1800 bp) while giving MetaBAT2/COMEBin/CONCOCT/SemiBin2 real
  composition and coverage signal. Total community size is 210 kb, but
  each 70 kb genome cluster is below MetaBAT2's min bin size and COMEBin's
  filter_small_bins (200 kb), so they legitimately report zero bins;
  MetaBinner outputs tool-emitted bins when CheckM completeness allows. All contigs
  exceed the 1500 bp minimum (MetaBAT2/MetaBinner/SemiBin2).
- No contaminants beyond the three genomes, so phiX removal is a no-op
  (exercises the rule without eating reads).

Regenerate with:
  python3 test/fixtures/generate_fixtures.py
  bash test/make_sheet_fixtures.sh   # rebuild interleaved/lane + relative sheet
"""
import gzip
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
MARKERS = os.path.join(HERE, "marker_genes.fasta")
READ_LEN = 150
INSERT = 300
ERROR_RATE = 0.005
SEED = 42

# species -> (GC target, abundance in S1, abundance in S2)
SPECIES = [
    ("G1", 0.35, 30, 10),
    ("G2", 0.50, 20, 20),
    ("G3", 0.65, 10, 30),
]
GENOME_LEN = 70000
FRAGMENTS = 35
# 32 x 1935 + 2 x 1940 + 1 x 4200 = 70000 bp. The 4200 bp fragment keeps
# SemiBin2's 4000 bp must-link threshold satisfied; the others stay >= 1500 bp
# (config.min_contig_size) and fit every marker CDS (max 1800 bp).
FRAGMENT_LENGTHS = [4200] + [1935] * 32 + [1940, 1940]
PACK_MARGIN = 90
MIN_GAP = 100


def load_marker_genes(path=MARKERS):
    """Read fixture marker CDS grouped by G1/G2/G3, preserving FASTA order."""
    groups = {"G1": [], "G2": [], "G3": []}
    name, buf = None, []
    def flush():
        if name:
            groups[name.split("|", 1)[0]].append("".join(buf))
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith("#"):
                continue
            if line.startswith(">"):
                flush()
                name = line[1:].strip()
                buf = []
            else:
                buf.append(line)
    flush()
    for g, genes in groups.items():
        if not genes:
            raise SystemExit(f"no marker genes for {g} in {path}")
        for seq in genes:
            if len(seq) > 1800 or len(seq) % 3 or seq[:3] not in ("ATG", "GTG", "TTG") \
                    or seq[-3:] not in ("TAA", "TAG", "TGA"):
                raise SystemExit(f"invalid marker CDS in {path} for {g}")
    return groups


def random_region(rng, n, gc):
    if n <= 0:
        return ""
    p = {"A": (1 - gc) / 2, "C": gc / 2, "G": gc / 2, "T": (1 - gc) / 2}
    return "".join(rng.choices("ACGT", weights=[p[b] for b in "ACGT"], k=n))


def pack_genes(genes):
    """Spread marker CDS over FRAGMENTS bins, each <= fragment length - margin."""
    if sum(FRAGMENT_LENGTHS) != GENOME_LEN or len(FRAGMENT_LENGTHS) != FRAGMENTS:
        raise SystemExit("FRAGMENT_LENGTHS must contain FRAGMENTS entries summing to GENOME_LEN")
    caps = [flen - PACK_MARGIN for flen in FRAGMENT_LENGTHS]
    bins = [[] for _ in range(FRAGMENTS)]
    loads = [0] * FRAGMENTS
    for seq in sorted(genes, key=lambda s: -len(s)):
        placed = False
        for i in sorted(range(FRAGMENTS), key=lambda j: loads[j]):
            cost = len(seq) + (MIN_GAP if bins[i] else 0)
            if loads[i] + cost <= caps[i]:
                bins[i].append(seq)
                loads[i] += cost
                placed = True
                break
        if not placed:
            raise SystemExit("could not pack marker CDS into fragments")
    return bins


def build_genomes(markers=None):
    if markers is None:
        markers = load_marker_genes()
    genomes = {}
    for name, gc, _, _ in SPECIES:
        bins = pack_genes(markers[name])
        fragments = []
        for fi, items in enumerate(bins):
            target_len = FRAGMENT_LENGTHS[fi]
            rng = random.Random(1000 * (ord(name[-1]) - 64) + fi)
            seq = [random_region(rng, 40 + (fi * 7) % 40, gc)]
            for gi, gseq in enumerate(items):
                if gi:
                    seq.append(random_region(rng, MIN_GAP, gc))
                seq.append(gseq)
            body = "".join(seq)
            if len(body) > target_len:
                raise SystemExit(f"marker overflow in {name} fragment {fi}")
            body += random_region(rng, target_len - len(body), gc)
            fragments.append(body)
        genomes[name] = "".join(fragments)
    return genomes


def reverse_complement(seq):
    comp = str.maketrans("ACGT", "TGCA")
    return seq[::-1].translate(comp)


def qualities(length, rng):
    """Illumina-like Phred+33 string: high at the 5' end, declining
    towards the tail. Uniform quality chars make SPAdes' offset
    detection fail ('Failed to determine offset!' — live)."""
    qs = []
    for i in range(length):
        q = 38 - 15 * (i / length) + rng.gauss(0, 1.5)
        qs.append(chr(33 + int(max(2, min(40, round(q))))))
    return "".join(qs)


def make_reads(fragment, n_pairs, rng):
    """150 bp PE reads from one circular fragment at ~300 bp inserts."""
    length = len(fragment)
    out1, out2 = [], []
    for _ in range(n_pairs):
        start = rng.randrange(length)
        insert = max(READ_LEN, rng.randint(INSERT - 100, INSERT + 100))
        end = start + insert
        read1 = (fragment[start:end] if end <= length
                 else fragment[start:] + fragment[: end - length])
        read2 = reverse_complement(read1[insert - READ_LEN : insert])
        read1 = read1[:READ_LEN]
        read1 = "".join(
            c if rng.random() > ERROR_RATE else rng.choice([b for b in "ACGT" if b != c])
            for c in read1
        )
        read2 = "".join(
            c if rng.random() > ERROR_RATE else rng.choice([b for b in "ACGT" if b != c])
            for c in read2
        )
        out1.append(f"@{_}/1\n{read1}\n+\n{qualities(READ_LEN, rng)}")
        out2.append(f"@{_}/2\n{read2}\n+\n{qualities(READ_LEN, rng)}")
    return out1, out2


def write_gzip_text(path, text):
    """Write deterministic gzip (mtime=0, no embedded filename)."""
    data = text.encode("ascii")
    with open(path, "wb") as fh:
        fh.write(gzip.compress(data, compresslevel=9, mtime=0))


def write_sample(sample, genomes, abundances, rng, raw_dir=RAW):
    r1, r2 = [], []
    pair_id = 0
    total_len = sum(FRAGMENT_LENGTHS)
    for name, _, _, _ in SPECIES:
        genome = genomes[name]
        cov = abundances[name]
        n_pairs = total_len * cov // (2 * READ_LEN)
        # Distribute pairs proportional to fragment length so per-base
        # coverage is uniform across the 1.94 kb and 4.2 kb fragments.
        per_fragment = [n_pairs * flen // total_len for flen in FRAGMENT_LENGTHS]
        leftover = n_pairs - sum(per_fragment)
        for fi in sorted(range(FRAGMENTS), key=lambda i: -FRAGMENT_LENGTHS[i])[:leftover]:
            per_fragment[fi] += 1
        offset = 0
        for frag_i, flen in enumerate(FRAGMENT_LENGTHS):
            fragment = genome[offset:offset + flen]
            offset += flen
            a, b = make_reads(fragment, per_fragment[frag_i], rng)
            for read1, read2 in zip(a, b):
                header = f"@{sample}_{name}_{pair_id}"
                r1.append(header + read1[read1.index("/"):])
                r2.append(header + read2[read2.index("/"):])
                pair_id += 1
    order = list(range(pair_id))
    rng.shuffle(order)
    r1 = [r1[i] for i in order]
    r2 = [r2[i] for i in order]
    for suffix, reads in (("R1", r1), ("R2", r2)):
        write_gzip_text(os.path.join(raw_dir, f"{sample}_{suffix}.fastq.gz"),
                        "\n".join(reads) + "\n")
    return pair_id


def generate(raw_dir=RAW, marker_path=MARKERS):
    os.makedirs(raw_dir, exist_ok=True)
    rng = random.Random(SEED)
    genomes = build_genomes(load_marker_genes(marker_path))
    counts = {}
    for sample in ("S1", "S2"):
        ab = {name: (a if sample == "S1" else b) for name, _, a, b in SPECIES}
        counts[sample] = write_sample(sample, genomes, ab, rng, raw_dir=raw_dir)
    return counts


def main():
    counts = generate()
    for sample, n in counts.items():
        print(f"{sample}: {n} pairs")
    print(f"mag fixtures regenerated: 3x{GENOME_LEN // 1000}kb marker-bearing community, "
          f"{3 * FRAGMENTS} fragments, 150bp PE, differential abundance")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Executed branch tests for G2 annotation/taxonomy/refinement/common fixes.

Covers MetaEuk MMseqs database prep + shell resolution, geNomad database prep
and stale-output failure, CAT_pack add_names/summarise/bat_summary, DAS Tool
rename for all six binners and both assemblers plus rename_post, fastp sheet
variants (paired/single/interleaved) and stale rerun, and pydamage wiring into
bin_summary.
"""
import sys
sys.dont_write_bytecode = True

import os
import shutil
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g2_audit_tests as g2
import g2_stubs as gstubs
from audit_testlib import (
    REPO, TestFailure, assert_clean_tmp, check, make_variant, make_workdir,
    read_gz, render_shells, run_shell, shell_for, write_genomad_flat_db,
    write_stub,
)


def fresh(prefix, *installers):
    root = make_workdir(g2.temp_dir(prefix))
    for installer in installers:
        installer(root / "stubs")
    return root


def test_mmseqs_and_genomad_db_preparation():
    # MMseqs database directory -> prep publishes intermediates/metaeuk_db/db.
    dbdir = g2.temp_dir("g2-mmseqs-dir-")
    (dbdir / "db.version").write_text("1\n")
    (dbdir / "db").write_text("DB\n")
    repl = [('metaeuk_mmseqs_db = ""', f'metaeuk_mmseqs_db = "{dbdir}"')]
    prep, _ = g2.shell_variant("metaeuk_mmseqs_db_preparation", repl)
    root = make_workdir(g2.temp_dir("g2-mmseqs-prep-dir-"))
    p = run_shell(prep, root)
    check(p.returncode == 0, f"mmseqs db prep directory failed: {p.stderr}")
    outroot = root / "intermediates/metaeuk_db/db"
    check((outroot / "db.version").exists() and (outroot / "db").exists(),
          "mmseqs directory prep output missing")

    # Archive branch.
    tar_path = g2.temp_dir("g2-mmseqs-tar-") / "db.tar.gz"
    src = g2.temp_dir("g2-mmseqs-src-")
    (src / "db.version").write_text("1\n")
    (src / "db").write_text("DB\n")
    with tarfile.open(tar_path, "w:gz") as tf:
        tf.add(src / "db.version", arcname="db.version")
        tf.add(src / "db", arcname="db")
    repl_tar = [('metaeuk_mmseqs_db = ""', f'metaeuk_mmseqs_db = "{tar_path}"')]
    prep_tar, _ = g2.shell_variant("metaeuk_mmseqs_db_preparation", repl_tar)
    root = make_workdir(g2.temp_dir("g2-mmseqs-prep-tar-"))
    p = run_shell(prep_tar, root)
    check(p.returncode == 0, f"mmseqs db prep archive failed: {p.stderr}")
    check((root / "intermediates/metaeuk_db/db/db").exists(),
          "mmseqs archive prep output missing")

    # MetaEuk shell uses the prepared MMseqs DB path.
    shell, _ = g2.shell_variant("metaeuk_spades", repl)
    root = fresh("g2-metaeuk-mmseqs-", gstubs.install_annotation_stubs)
    (root / "intermediates/metaeuk_db/db").mkdir(parents=True)
    (root / "intermediates/metaeuk_db/db/db.version").write_text("1\n")
    (root / "intermediates/metaeuk_db/db/db").write_text("DB\n")
    g2.write_gz(root, "results/GenomeBinning/MetaBAT2/bins/SPAdes-MetaBAT2-S1.1.fa.gz",
                ">c1\nACGT\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"metaeuk mmseqs shell failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check(str(root / "intermediates/metaeuk_db/db/db") in args,
          f"MetaEuk did not resolve MMseqs DB prefix: {args}")
    # Missing prepared DB fails closed.
    root2 = fresh("g2-metaeuk-mmseqs-missing-", gstubs.install_annotation_stubs)
    p = run_shell(shell, root2)
    check(p.returncode != 0, "MetaEuk accepted missing MMseqs DB")

    # geNomad db prep: flat `genomad download-database` layout (v1.11.2):
    # directory success, archive success, missing required file, legacy
    # markers/trained_models layout, bad version, empty config and stale clear.
    gdb = g2.temp_dir("g2-genomad-src-")
    write_genomad_flat_db(gdb)
    virus_repl = [("run_virus_identification = false", "run_virus_identification = true"),
                  ('genomad_db = ""', f'genomad_db = "{gdb}"')]
    prep, _ = g2.shell_variant("genomad_db_preparation", virus_repl)
    root = make_workdir(g2.temp_dir("g2-genomad-prep-"))
    p = run_shell(prep, root)
    check(p.returncode == 0, f"genomad db prep failed: {p.stderr}")
    outdb = root / "intermediates/genomad_db/db"
    for name in ("version.txt", "genomad_db", "nodes.dmp", "names.dmp",
                 "genomad_mini_db", "genomad_integrase_db",
                 "genomad_marker_metadata.tsv",
                 "virus_hallmark_annotation.txt"):
        check((outdb / name).is_file() and (outdb / name).stat().st_size > 0,
              f"genomad db prep output missing {name}")
    check((outdb / "version.txt").read_text().strip() == "1.7",
          "genomad db prep altered version.txt")

    # Archive branch: `genomad download-database` tarball extracts a single
    # flat root (`genomad_db/` inside the tarball) and publishes its files.
    gtar = g2.temp_dir("g2-genomad-tar-") / "genomad_db.tar.gz"
    tsrc = g2.temp_dir("g2-genomad-tar-src-") / "genomad_db"
    write_genomad_flat_db(tsrc)
    with tarfile.open(gtar, "w:gz") as tf:
        tf.add(tsrc, arcname="genomad_db")
    prep_tar, _ = g2.shell_variant(
        "genomad_db_preparation",
        [("run_virus_identification = false", "run_virus_identification = true"),
         ('genomad_db = ""', f'genomad_db = "{gtar}"')])
    troot = make_workdir(g2.temp_dir("g2-genomad-prep-tar-"))
    p = run_shell(prep_tar, troot)
    check(p.returncode == 0, f"genomad db prep archive failed: {p.stderr}")
    check((troot / "intermediates/genomad_db/db/genomad_db").is_file()
          and (troot / "intermediates/genomad_db/db/version.txt").is_file(),
          "genomad archive prep output missing flat DB files")
    assert_clean_tmp(troot)

    # Empty config must fail fast before copying the workspace (even when a
    # markers/ directory exists under the workdir).
    empty_prep, _ = g2.shell_variant(
        "genomad_db_preparation",
        [("run_virus_identification = false", "run_virus_identification = true")])
    eroot = make_workdir(g2.temp_dir("g2-genomad-empty-"))
    (eroot / "markers").mkdir()
    (eroot / "markers" / "fake.txt").write_text("x\n")
    p = run_shell(empty_prep, eroot)
    check(p.returncode != 0, "genomad db prep accepted empty genomad_db")
    check("genomad_db is empty" in p.stderr, f"empty-config error unclear: {p.stderr}")
    check(not (eroot / "intermediates/genomad_db/db").exists(),
          "empty-config geNomad prep published workspace as DB")
    assert_clean_tmp(eroot)

    # Each required flat file is enforced; failure clears stale output.
    saved = (gdb / "nodes.dmp").read_text()
    (gdb / "nodes.dmp").unlink()
    p = run_shell(prep, root)
    check(p.returncode != 0, "genomad db prep accepted nodes.dmp-less database")
    check("nodes.dmp" in p.stderr, f"missing-file error did not name nodes.dmp: {p.stderr}")
    check(not outdb.exists(), "genomad db prep left stale output after missing nodes.dmp")
    (gdb / "nodes.dmp").write_text(saved)
    assert_clean_tmp(root)

    # Legacy synthetic markers/trained_models layout must be rejected.
    write_genomad_flat_db(gdb)
    (gdb / "markers").mkdir()
    (gdb / "markers" / "marker.txt").write_text("marker\n")
    (gdb / "trained_models").mkdir()
    (gdb / "trained_models" / "model.txt").write_text("model\n")
    p = run_shell(prep, root)
    check(p.returncode != 0, "genomad db prep accepted legacy markers/trained_models layout")
    check("markers/trained_models" in p.stderr, f"legacy layout error unclear: {p.stderr}")
    check(not outdb.exists(), "genomad db prep left stale output after legacy layout")
    shutil.rmtree(gdb / "markers")
    shutil.rmtree(gdb / "trained_models")

    # Bad version.txt must fail closed (geNomad reads it as a float).
    (gdb / "version.txt").write_text("not-a-version\n")
    p = run_shell(prep, root)
    check(p.returncode != 0, "genomad db prep accepted non-numeric version.txt")
    check(not outdb.exists(), "genomad db prep left stale output after bad version.txt")
    (gdb / "version.txt").write_text("1.7\n")
    assert_clean_tmp(root)

    # geNomad spades/megahit: upstream flat-DB argv, shared sample dir
    # coexistence, rule-scoped stale clearing, corrupt/empty gzip rejection.
    write_genomad_flat_db(gdb)
    spades_shell, _ = g2.shell_variant("genomad_spades", virus_repl)
    megahit_shell, _ = g2.shell_variant("genomad_megahit", virus_repl)
    root = fresh("g2-genomad-coexist-", gstubs.install_annotation_stubs)
    write_genomad_flat_db(root / "intermediates/genomad_db/db")
    g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
    g2.write_file(root, "intermediates/assembly/MEGAHIT/MEGAHIT-S1.contigs.fa", ">c2\nTGCA\n")
    outdir = root / "results/VirusIdentification/geNomad/S1"
    spades_prefix = "SPAdes-S1.scaffolds"
    megahit_prefix = "MEGAHIT-S1.contigs"

    p = run_shell(spades_shell, root)
    check(p.returncode == 0, f"geNomad spades success failed: {p.stderr}")
    p = run_shell(megahit_shell, root)
    check(p.returncode == 0, f"geNomad megahit success failed: {p.stderr}")
    for prefix in (spades_prefix, megahit_prefix):
        sdir = outdir / f"{prefix}_summary"
        check((sdir / f"{prefix}_virus_summary.tsv").is_file(),
              f"geNomad coexistence missing {prefix} summary")
        check((outdir / f"{prefix}_annotate" / f"{prefix}_annotations.tsv").is_file(),
              f"geNomad coexistence missing {prefix} annotate output")
        check(read_gz(sdir / f"{prefix}_virus.fna.gz") == b">v1\nACGT\n",
              f"geNomad {prefix} did not gzip real uncompressed .fna")
        check(read_gz(sdir / f"{prefix}_virus_proteins.faa.gz") == b">v1\nMKK\n",
              f"geNomad {prefix} did not gzip real uncompressed .faa")
        check(not list(sdir.glob(f"{prefix}_*.fna"))
              and not list(sdir.glob(f"{prefix}_*.faa")),
              f"geNomad {prefix} left uncompressed .fna/.faa published")
    args = (root / "stub_args.txt").read_text()
    db_path = str((root / "intermediates/genomad_db/db").resolve())
    for prefix in (spades_prefix, megahit_prefix):
        line = [ln for ln in args.splitlines()
                if ln.startswith(f"genomad end-to-end {prefix}.fa ./ {db_path} ")]
        check(len(line) == 1, f"geNomad {prefix} did not pass flat DB dir directly: {args}")
        for flag in ("--cleanup", "--min-score 0.7", "--splits 1", "--threads"):
            check(flag in line[0], f"geNomad {prefix} argv missing {flag}: {line[0]}")

    # Mutation: with the realistic uncompressed geNomad stub, disabling the
    # rule's gzip step must fail closed (uncompressed leftover) and publish
    # nothing. A stub that pre-gzipped outputs could not catch this.
    mut = spades_shell.replace('gzip -n "$raw"', 'true', 1)
    check(mut != spades_shell, "geNomad gzip mutation anchor missing")
    mut_root = fresh("g2-genomad-gzip-mut-", gstubs.install_annotation_stubs)
    write_genomad_flat_db(mut_root / "intermediates/genomad_db/db")
    g2.write_file(mut_root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
    p = run_shell(mut, mut_root)
    check(p.returncode != 0,
          "geNomad rule accepted uncompressed .fna/.faa after gzip removal")
    check("uncompressed" in p.stderr.lower(),
          f"geNomad gzip-removal mutation failed for the wrong reason: {p.stderr}")
    mut_out = mut_root / "results/VirusIdentification/geNomad/S1"
    check(not mut_out.exists() or not list(mut_out.rglob("*")),
          "geNomad gzip-removal mutation published outputs")
    assert_clean_tmp(mut_root)

    # Spades rerun failure clears only SPAdes-* outputs; MEGAHIT-* survives.
    p = run_shell(spades_shell, root, {"GENOMAD_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "geNomad spades rerun failure masked")
    check(not list(outdir.glob(spades_prefix + "*")),
          "geNomad spades failure left stale SPAdes outputs")
    check((outdir / f"{megahit_prefix}_summary" / f"{megahit_prefix}_virus_summary.tsv").is_file()
          and (outdir / f"{megahit_prefix}_annotate" / f"{megahit_prefix}_annotations.tsv").is_file(),
          "geNomad spades failure wiped sibling MEGAHIT outputs")
    p = run_shell(spades_shell, root)
    check(p.returncode == 0, f"geNomad spades re-success failed: {p.stderr}")
    # Megahit rerun failure clears only MEGAHIT-* outputs; SPAdes-* survives.
    p = run_shell(megahit_shell, root, {"GENOMAD_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "geNomad megahit rerun failure masked")
    check(not list(outdir.glob(megahit_prefix + "*")),
          "geNomad megahit failure left stale MEGAHIT outputs")
    check((outdir / f"{spades_prefix}_summary" / f"{spades_prefix}_virus_summary.tsv").is_file(),
          "geNomad megahit failure wiped sibling SPAdes outputs")
    p = run_shell(megahit_shell, root)
    check(p.returncode == 0, f"geNomad megahit re-success failed: {p.stderr}")

    # Corrupt gzip with non-empty summary, and empty gzip for zero-virus path.
    p = run_shell(spades_shell, root, {"GENOMAD_STUB_MODE": "empty_gzip"})
    check(p.returncode != 0, "geNomad accepted 0-byte gzip with non-empty summary")
    check(not list(outdir.glob(spades_prefix + "*")),
          "geNomad empty_gzip failure left stale SPAdes outputs")
    p = run_shell(megahit_shell, root, {"GENOMAD_STUB_MODE": "zero"})
    check(p.returncode == 0, f"geNomad zero-virus path failed: {p.stderr}")
    zdir = outdir / f"{megahit_prefix}_summary"
    zfna = zdir / f"{megahit_prefix}_virus.fna.gz"
    check(zfna.stat().st_size > 0 and read_gz(zfna) == b"",
          "geNomad zero-virus path did not publish valid empty gzip")
    check(read_gz(zdir / f"{megahit_prefix}_virus_proteins.faa.gz") == b"",
          "geNomad zero-virus protein archive not valid empty gzip")
    check(not list(zdir.glob(f"{megahit_prefix}_*.fna"))
          and not list(zdir.glob(f"{megahit_prefix}_*.faa")),
          "geNomad zero-virus path left uncompressed .fna/.faa")
    assert_clean_tmp(root)

    # Static guard: neither geNomad rule may wipe the shared sample directory.
    virus_mod = (REPO / "modules/10_virus_identification.oxoflow").read_text()
    check('rm -rf "$wd/{config.out_dir}/VirusIdentification/geNomad/{sample}"' not in virus_mod
          and 'rm -rf "$outdir"' not in virus_mod
          and 'rm -rf "${outdir}"' not in virus_mod,
          "geNomad module still contains a shared sample-dir wipe")

def test_catpack_auxiliary_rules():
    # cat_db_preparation: directory copy + missing tax/ failure.
    cdb = g2.temp_dir("g2-cat-db-src-")
    (cdb / "db").mkdir()
    (cdb / "tax").mkdir()
    repl_db = [('cat_db = ""', f'cat_db = "{cdb}"')]
    prep, _ = g2.shell_variant("cat_db_preparation", repl_db)
    root = make_workdir(g2.temp_dir("g2-cat-db-prep-"))
    p = run_shell(prep, root)
    check(p.returncode == 0, f"cat_db_preparation failed: {p.stderr}")
    check((root / "intermediates/cat_db/db/db").is_dir(), "cat db prep output missing")
    shutil.rmtree(cdb / "tax")
    p = run_shell(prep, root)
    check(p.returncode != 0, "cat_db_preparation accepted database without tax/")
    check(not (root / "intermediates/cat_db/db").exists(),
          "cat_db_preparation left stale output on failure")

    cat_repl = [('cat_db = ""', 'cat_db = "resources/CAT"')]
    # add_names success/failure + stale clearing.
    shell, _ = g2.shell_variant("catpack_addnames_spades_metabat2", cat_repl)
    root = fresh("g2-cat-addnames-", gstubs.install_annotation_stubs)
    (root / "intermediates/cat_db/db/tax").mkdir(parents=True)
    outdir = root / "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/bins"
    outdir.mkdir(parents=True)
    (outdir / "SPAdes-MetaBAT2-S1-bins.bin2classification.txt").write_text("bin\tclassification\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"catpack add_names failed: {p.stderr}")
    names = outdir / "SPAdes-MetaBAT2-S1-bins_bin2classification.names.txt"
    check(names.stat().st_size > 0, "CAT add_names output missing")
    p = run_shell(shell, root, {"CAT_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "CAT add_names failure masked")
    check(not names.exists(), "CAT add_names failure left stale output")
    assert_clean_tmp(root)

    # summarise success/failure.
    shell, _ = g2.shell_variant("catpack_summarise_spades_metabat2", cat_repl)
    root = fresh("g2-cat-summarise-", gstubs.install_annotation_stubs)
    outdir = root / "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/bins"
    outdir.mkdir(parents=True)
    names = outdir / "SPAdes-MetaBAT2-S1-bins_bin2classification.names.txt"
    names.write_text("bin\tclassification\nb1\tBacteria\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"catpack summarise failed: {p.stderr}")
    summary = outdir / "SPAdes-MetaBAT2-S1-bins_summary.txt"
    check(summary.stat().st_size > 0, "CAT summarise output missing")
    p = run_shell(shell, root, {"CAT_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "CAT summarise failure masked")
    check(not summary.exists(), "CAT summarise failure left stale output")
    assert_clean_tmp(root)

    # bat_summary keeps one header and sorts rows.
    shell, _ = g2.shell_variant("catpack_bat_summary", cat_repl)
    root = make_workdir(g2.temp_dir("g2-cat-bat-"))
    for rel, rows in (
        ("SPAdes/MetaBAT2/S1", "b2\tBacteria\nb1\tArchaea\n"),
        ("MEGAHIT/MaxBin2/S2", "b3\tEukaryota\n"),
    ):
        pdir = root / "results/Taxonomy/CAT" / rel / "bins"
        pdir.mkdir(parents=True)
        (pdir / "test-bin2classification.names.txt").write_text("bin\tclassification\n" + rows)
    p = run_shell(shell, root)
    check(p.returncode == 0, f"catpack bat_summary failed: {p.stderr}")
    lines = (root / "results/Taxonomy/CAT/bat_summary.tsv").read_text().splitlines()
    check(lines[0] == "bin\tclassification", f"bat_summary header wrong: {lines}")
    check(lines[1:] == ["b1\tArchaea", "b2\tBacteria", "b3\tEukaryota"],
          f"bat_summary rows not sorted/unique: {lines}")
    assert_clean_tmp(root)



def test_catpack_unbinned_contigs_pipeline():
    # P1-7: upstream CONCAT_UNBINS -> CATPACK_UNBINS (CAT_pack contigs) ->
    # CATPACK_ADDNAMES_UNBINS -> CATPACK_SUMMARISE_UNBINS, with upstream
    # output names under Taxonomy/CAT/{asm}/{binner}/{sample}/unbins/.
    import tomllib
    cat_mod = tomllib.loads((REPO / "modules/09_catpack.oxoflow").read_text())
    unb_rules = [r for r in cat_mod["rules"] if r["name"].startswith("catpack_unbinned_")]
    expected_groups = {
        f"catpack_unbinned_{asm}_{binner}"
        for asm in ("spades", "megahit")
        for binner in ("metabat2", "maxbin2", "metabinner")
    }
    check(len(unb_rules) == 6, f"expected 6 CAT unbinned rules, got {len(unb_rules)}")
    check({r["name"] for r in unb_rules} == expected_groups,
          f"CAT unbinned rules must be exactly upstream-fed groups: "
          f"{sorted(r['name'] for r in unb_rules)}")
    for r in unb_rules:
        for needle in ("CAT_pack contigs", "CAT_pack add_names", "CAT_pack summarise",
                       "--contigs_fasta", "--database_folder", "--taxonomy_folder",
                       "--out_prefix", "--only_official", "-unbins"):
            check(needle in r["shell"], f"{r['name']} shell missing {needle!r}")
        check("/unbins" in r["output"][0], f"{r['name']} output not under unbins/: {r['output']}")
        check("bin2classification" not in r["shell"], f"{r['name']} still runs CAT_pack bins")
        check("-unbinned" not in r["shell"], f"{r['name']} still uses old -unbinned prefix")

    base_repl = [
        ('cat_db = ""', 'cat_db = "resources/CAT"'),
        ('cat_classify_unbinned = false', 'cat_classify_unbinned = true'),
    ]
    shell, _ = g2.shell_variant("catpack_unbinned_spades_metabat2", base_repl)
    root = fresh("g2-cat-unbins-", gstubs.install_annotation_stubs)
    (root / "intermediates/cat_db/db/db").mkdir(parents=True)
    (root / "intermediates/cat_db/db/tax").mkdir(parents=True)
    g2.write_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz",
                ">c1\nACGT\n")
    g2.write_gz(root, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.2.fa.gz",
                ">c2\nTTTT\n")
    outdir = root / "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/unbins"
    prefix = "SPAdes-MetaBAT2-S1-unbins"
    # Stale pre-existing output must be cleared before publish.
    g2.write_file(root, f"results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/unbins/{prefix}.ORF2LCA.txt", "stale\n")
    g2.write_file(root, "results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/unbins/SPAdes-MetaBAT2-S1-unbinned.bin2classification.txt",
                  "old\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"CAT unbinned pipeline failed: {p.stderr}")
    expected = [
        f"{prefix}.contig2classification.txt",
        f"{prefix}.ORF2LCA.txt",
        f"{prefix}.log",
        f"{prefix}_contig2classification.names.txt",
        f"{prefix}_summary.txt",
    ]
    for rel in expected:
        f = outdir / rel
        check(f.is_file() and f.stat().st_size > 0, f"CAT unbinned output missing/empty: {rel}")
    check(not (outdir / "SPAdes-MetaBAT2-S1-unbinned.bin2classification.txt").exists(),
          "CAT unbinned old-prefix output not cleared")
    cls = (outdir / f"{prefix}.contig2classification.txt").read_text()
    check("c1\tBacteria" in cls and "c2\tBacteria" in cls,
          f"CAT_pack contigs did not classify both concatenated unbinned chunks: {cls!r}")
    check("stale" not in (outdir / f"{prefix}.ORF2LCA.txt").read_text(),
          "CAT unbinned stale output survived rerun")
    summary = (outdir / f"{prefix}_summary.txt").read_text()
    check("contigs:present" in summary,
          f"CAT_pack summarise did not receive -c concatenated FASTA: {summary!r}")

    args = (root / "stub_args.txt").read_text().splitlines()
    check(not any("CAT_pack bins" in ln for ln in args), f"CAT unbinned ran bins: {args}")
    contigs = [ln for ln in args if ln.startswith("CAT_pack contigs ")]
    check(len(contigs) == 1, f"expected one CAT_pack contigs call, got: {args}")
    db_dir = str((root / "intermediates/cat_db/db/db").resolve())
    tax_dir = str((root / "intermediates/cat_db/db/tax").resolve())
    for token in ("--nproc 6", "--contigs_fasta SPAdes-MetaBAT2-S1-unbins.fasta",
                  f"--database_folder {db_dir}", f"--taxonomy_folder {tax_dir}",
                  "--out_prefix SPAdes-MetaBAT2-S1-unbins"):
        check(token in contigs[0], f"CAT_pack contigs argv missing {token!r}: {contigs[0]}")
    adds = [ln for ln in args if ln.startswith("CAT_pack add_names ")]
    check(len(adds) == 1 and "--only_official" in adds[0]
          and "-i SPAdes-MetaBAT2-S1-unbins.contig2classification.txt" in adds[0]
          and "-o SPAdes-MetaBAT2-S1-unbins_contig2classification.names.txt" in adds[0],
          f"CAT_pack add_names argv wrong: {adds}")
    sums = [ln for ln in args if ln.startswith("CAT_pack summarise ")]
    check(len(sums) == 1 and "-i SPAdes-MetaBAT2-S1-unbins_contig2classification.names.txt" in sums[0]
          and "-c SPAdes-MetaBAT2-S1-unbins.fasta" in sums[0]
          and "-o SPAdes-MetaBAT2-S1-unbins_summary.txt" in sums[0],
          f"CAT_pack summarise argv wrong: {sums}")

    # Failure after tool output must fail closed and clear stale published files.
    p = run_shell(shell, root, {"CAT_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "CAT unbinned failure masked")
    check(not list(outdir.rglob("*")) if outdir.exists() else True,
          f"CAT unbinned failure left stale outputs: {list(outdir.rglob('*'))}")
    assert_clean_tmp(root)

    # Mutation: dropping -c from CAT_pack summarise must be detectable.
    mut = shell.replace('-c "$concat"', '', 1)
    check(mut != shell, "CAT summarise -c mutation anchor missing")
    mroot = fresh("g2-cat-unbins-mut-", gstubs.install_annotation_stubs)
    (mroot / "intermediates/cat_db/db/db").mkdir(parents=True)
    (mroot / "intermediates/cat_db/db/tax").mkdir(parents=True)
    g2.write_gz(mroot, "results/GenomeBinning/MetaBAT2/unbinned/SPAdes-MetaBAT2-S1.unbinned.1.fa.gz",
                ">c1\nACGT\n")
    p = run_shell(mut, mroot)
    check(p.returncode == 0, f"CAT unbinned -c mutation run failed unexpectedly: {p.stderr}")
    msum = (mroot / f"results/Taxonomy/CAT/SPAdes/MetaBAT2/S1/unbins/{prefix}_summary.txt").read_text()
    check("contigs:present" not in msum,
          f"CAT summarise -c mutation not reflected in stub output: {msum!r}")
    assert_clean_tmp(mroot)

    # cat_allow_unofficial_lineages=true: add_names without --only_official and
    # summarise is not run.
    flag_repl = base_repl + [('cat_allow_unofficial_lineages = false',
                              'cat_allow_unofficial_lineages = true')]
    fshell, _ = g2.shell_variant("catpack_unbinned_megahit_maxbin2", flag_repl)
    froot = fresh("g2-cat-unbins-flag-", gstubs.install_annotation_stubs)
    (froot / "intermediates/cat_db/db/db").mkdir(parents=True)
    (froot / "intermediates/cat_db/db/tax").mkdir(parents=True)
    g2.write_gz(froot, "results/GenomeBinning/MaxBin2/unbinned/MEGAHIT-MaxBin2-S1.noclass.1.fa.gz",
                ">c9\nGGGG\n")
    p = run_shell(fshell, froot)
    check(p.returncode == 0, f"CAT unbinned unofficial branch failed: {p.stderr}")
    fout = froot / "results/Taxonomy/CAT/MEGAHIT/MaxBin2/S1/unbins"
    fprefix = "MEGAHIT-MaxBin2-S1-unbins"
    check((fout / f"{fprefix}_contig2classification.names.txt").stat().st_size > 0,
          "CAT unbinned unofficial names output missing")
    check(not (fout / f"{fprefix}_summary.txt").exists(),
          "CAT summarise ran despite cat_allow_unofficial_lineages=true")
    fargs = (froot / "stub_args.txt").read_text().splitlines()
    fadds = [ln for ln in fargs if ln.startswith("CAT_pack add_names ")]
    check(len(fadds) == 1 and "--only_official" not in fadds[0],
          f"CAT add_names used --only_official with unofficial lineages: {fadds}")
    check(not any(ln.startswith("CAT_pack summarise ") for ln in fargs),
          f"CAT summarise called with cat_allow_unofficial_lineages=true: {fargs}")
    assert_clean_tmp(froot)

    # Zero matched chunks (S10 present, S1 rule): explicit zero marker, no tool call.
    zshell, _ = g2.shell_variant("catpack_unbinned_spades_metabinner", base_repl)
    zroot = fresh("g2-cat-unbins-zero-", gstubs.install_annotation_stubs)
    (zroot / "intermediates/cat_db/db/db").mkdir(parents=True)
    (zroot / "intermediates/cat_db/db/tax").mkdir(parents=True)
    g2.write_gz(zroot, "results/GenomeBinning/MetaBinner/unbinned/SPAdes-MetaBinner-S10.1.fa.gz",
                ">c10\nACGT\n")
    p = run_shell(zshell, zroot, {"CAT_STUB_MODE": "fail_no_output"})
    check(p.returncode == 0, f"CAT unbinned zero-input path failed: {p.stderr}")
    zout = zroot / "results/Taxonomy/CAT/SPAdes/MetaBinner/S1/unbins"
    zprefix = "SPAdes-MetaBinner-S1-unbins"
    check(list(zout.glob(f"{zprefix}.zero_bins.txt")), "CAT unbinned zero marker missing")
    check(not list(zout.glob("*S10*")), "CAT unbinned S1 rule matched S10")
    for rel in (f"{zprefix}.contig2classification.txt", f"{zprefix}.ORF2LCA.txt",
                f"{zprefix}.log", f"{zprefix}_contig2classification.names.txt",
                f"{zprefix}_summary.txt"):
        check((zout / rel).exists(), f"CAT unbinned zero path missing declared artifact {rel}")
    check(not (zroot / "stub_args.txt").exists()
          or not any("CAT_pack" in ln for ln in (zroot / "stub_args.txt").read_text().splitlines()),
          "CAT_pack called on zero-input unbinned path")
    assert_clean_tmp(zroot)

def test_dastool_all_binners_and_rename_post():
    repl = [("refine_bins_dastool = false", "refine_bins_dastool = true")]
    vroot = make_variant(g2.temp_dir("g2-das-variant-"), repl)
    shells = render_shells("main.oxoflow", cwd=vroot)
    binners = [
        ("metabat2", "MetaBAT2", "MetaBAT2", "SPAdes-MetaBAT2-S1.1.fa.gz"),
        ("maxbin2", "MaxBin2", "MaxBin2", "SPAdes-MaxBin2-S1.001.fa.gz"),
        ("concoct", "CONCOCT", "CONCOCT", "SPAdes-CONCOCT-S1_1.fa.gz"),
        ("comebin", "COMEBin", "COMEBin", "SPAdes-COMEBin-S1.1.fa.gz"),
        ("metabinner", "MetaBinner", "MetaBinner", "SPAdes-MetaBinner-S1.1.fa.gz"),
        ("semibin2", "SemiBin2", "SemiBin2", "SPAdes-SemiBin2-S1_SemiBin_0.fa.gz"),
    ]
    for asm, assembler in (("spades", "SPAdes"), ("megahit", "MEGAHIT")):
        for key, label, dirname, fname in binners:
            rule = f"dastool_rename_pre_{asm}_{key}"
            shell = shell_for(shells, rule, "S1")
            root = make_workdir(g2.temp_dir(f"g2-das-{asm}-{key}-"))
            g2.write_gz(root, f"results/GenomeBinning/{dirname}/bins/{fname.replace('SPAdes', assembler)}",
                        ">c1\nACGT\n")
            p = run_shell(shell, root)
            check(p.returncode == 0, f"DAS rename {asm}/{key} failed: {p.stderr}")
            outdir = root / f"intermediates/refinement/renamed_bins/{assembler}-{label}Refined-S1"
            fields = list(outdir.glob("*.fa"))
            check(len(fields) == 1 and fields[0].stat().st_size > 0,
                  f"DAS rename {asm}/{key} output missing: {list(outdir.glob('*'))}")
            if key in ("concoct", "semibin2"):
                mut = shell.replace("[._]([_[:alnum:]]+)", "[.]([_[:alnum:]]+)")
                check(mut != shell, f"DAS regex mutation anchor changed for {key}")
                p = run_shell(mut, root)
                check(p.returncode != 0, f"DAS dot-only regex mutation not caught for {asm}/{key}")
            assert_clean_tmp(root)

    # rename_post: normal, empty unbinned, and stale cleanup on failure.
    rule = "dastool_rename_post_spades"
    shell = shell_for(shells, rule, "S1")
    for unbinned in (">c2\nTTTT\n", ""):
        root = make_workdir(g2.temp_dir("g2-das-post-"))
        indir = root / "intermediates/refinement/dastool/SPAdes-DASTool-S1_DASTool_bins"
        indir.mkdir(parents=True)
        (indir / "SPAdes-MetaBAT2Refined-S1.1.fa").write_text(">c1\nACGT\n")
        (indir / "unbinned.fa").write_text(unbinned)
        p = run_shell(shell, root)
        check(p.returncode == 0, f"DAS rename_post failed: {p.stderr}")
        out_bins = root / "results/GenomeBinning/DASTool/bins"
        out_unb = root / "results/GenomeBinning/DASTool/unbinned"
        bins = list(out_bins.glob("SPAdes-*Refined-S1.*.fa.gz"))
        check(len(bins) == 1 and read_gz(bins[0]), "DAS rename_post bin missing/empty")
        check((out_unb / "SPAdes-DASToolUnbinned-S1.fa.gz").exists(),
              "DAS rename_post unbinned archive missing")
        assert_clean_tmp(root)
    root = make_workdir(g2.temp_dir("g2-das-post-fail-"))
    indir = root / "intermediates/refinement/dastool/SPAdes-DASTool-S1_DASTool_bins"
    indir.mkdir(parents=True)
    (indir / "SPAdes-MetaBAT2Refined-S1.1.fa").write_text("")
    stale = root / "results/GenomeBinning/DASTool/bins/SPAdes-MetaBAT2Refined-S1.9.fa.gz"
    stale.parent.mkdir(parents=True)
    stale.write_bytes(b"stale")
    p = run_shell(shell, root)
    check(p.returncode != 0, "DAS rename_post accepted empty bin")
    check(not stale.exists(), "DAS rename_post failure left stale bin")
    assert_clean_tmp(root)

    # DAS_Tool main rule for both assemblers.
    for asm, assembler, asm_name in (("spades", "SPAdes", "SPAdes"),
                                     ("megahit", "MEGAHIT", "MEGAHIT")):
        shell = shell_for(shells, f"dastool_dastool_{asm}", "S1")
        root = fresh(f"g2-das-main-{asm}-", gstubs.install_annotation_stubs)
        g2.write_file(root, f"intermediates/assembly/selected/{assembler}-S1.fa",
                      ">c1\nACGT\n")
        for b in ("MetaBAT2", "MaxBin2", "CONCOCT", "COMEBin", "MetaBinner", "SemiBin2"):
            g2.write_file(root,
                          f"intermediates/refinement/contig2bin/{assembler}-{b}-S1_contiglist.tsv",
                          f"{b}\tc1\n")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"DAS_Tool {asm} failed: {p.stderr}")
        check((root / f"intermediates/refinement/dastool/{assembler}-DASTool-S1_DASTool_bins").is_dir(),
              f"DAS_Tool {asm} bin dir missing")
        assert_clean_tmp(root)


def test_fastp_sheet_variants_and_stale():
    repl = [
        ('\nreads_sheet = ""\n', '\nreads_sheet = "test/fixtures/reads_sheet.tsv"\n'),
        ('samples = ["S1", "S2"]',
         'samples = ["S1", "S2", "SE1", "IL1", "S1_lane1", "S1_lane2"]'),
    ]
    vroot = make_variant(g2.temp_dir("g2-fastp-sheet-variant-"), repl)
    sheet_shells = render_shells("main.oxoflow", cwd=vroot, rule="fastp_sheet")
    single_shells = render_shells("main.oxoflow", cwd=vroot, rule="fastp_single_sheet")
    cases = [
        ("fastp_sheet", shell_for(sheet_shells, "fastp_sheet", "S2"), "S2", False),
        ("fastp_single_sheet", shell_for(single_shells, "fastp_single_sheet", "SE1"), "SE1", False),
        ("fastp_single_sheet", shell_for(single_shells, "fastp_single_sheet", "IL1"), "IL1", True),
    ]
    for rule, shell, sample, interleaved in cases:
        root = fresh(f"g2-fastp-sheet-{sample}-", gstubs.install_common_shell_stubs)
        os.symlink(REPO / "test", root / "test")
        p = run_shell(shell, root)
        check(p.returncode == 0, f"{rule} {sample} failed: {p.stderr}")
        out = root / f"intermediates/QC_shortreads/fastp/{sample}_run1_fastp_1.fastp.fastq.gz"
        check(out.exists() and read_gz(out), f"{rule} {sample} fastq missing")
        args = (root / "stub_args.txt").read_text()
        check(("--interleaved_in" in args) == interleaved,
              f"{rule} {sample} interleaved flag mismatch: {args}")
        # Stale outputs exist from success; a failing rerun must clear them.
        p = run_shell(shell, root, {"FASTP_STUB_MODE": "fail_after_output"})
        check(p.returncode != 0, f"{rule} {sample} failure masked")
        check(not out.exists(), f"{rule} {sample} failure left stale output")
        assert_clean_tmp(root)


def test_bin_summary_pydamage_wiring():
    shell = shell_for(render_shells("main.oxoflow", rule="bin_summary"), "bin_summary")
    root = make_workdir(g2.temp_dir("g2-binsum-"))
    write_stub(root / "stubs", "python", r"""
import os, sys
args = sys.argv[1:]
with open(os.environ["STUB_ARGS"], "a") as fh:
    fh.write("python " + " ".join(args) + "\n")
if "--pydamagebins_summary" not in args:
    sys.exit(1)
out = args[args.index("--out") + 1]
open(out, "w").write("bin_id\tdamage\nb1\t0.1\n")
""")
    g2.write_file(root, "results/GenomeBinning/depths/bins/bin_depths_summary.tsv",
                  "bin_id\tdepth\nb1\t5\n")
    g2.write_file(root, "results/GenomeBinning/QC/pydamage_bins_summary.tsv",
                  "bin_id\tmean\nb1\t1.0\n")
    p = run_shell(shell, root)
    check(p.returncode == 0, f"bin_summary wiring failed: {p.stderr}")
    args = (root / "stub_args.txt").read_text()
    check("--pydamagebins_summary" in args,
          f"bin_summary did not pass --pydamagebins_summary: {args}")
    check((root / "results/GenomeBinning/bin_summary.tsv").stat().st_size > 0,
          "bin_summary output missing")
    assert_clean_tmp(root)


def main():
    tests = [
        test_mmseqs_and_genomad_db_preparation,
        test_catpack_auxiliary_rules,
        test_catpack_unbinned_contigs_pipeline,
        test_dastool_all_binners_and_rename_post,
        test_fastp_sheet_variants_and_stale,
        test_bin_summary_pydamage_wiring,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    for root in g2.TEMP_ROOTS:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    try:
        main()
    except TestFailure as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)

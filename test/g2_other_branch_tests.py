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
    read_gz, render_shells, run_shell, shell_for, write_stub,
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

    # geNomad db prep: directory success, missing markers fails and clears stale.
    gdb = g2.temp_dir("g2-genomad-src-")
    (gdb / "markers").mkdir()
    (gdb / "trained_models").mkdir()
    (gdb / "markers" / "marker.txt").write_text("marker\n")
    (gdb / "trained_models" / "model.txt").write_text("model\n")
    virus_repl = [("run_virus_identification = false", "run_virus_identification = true"),
                  ('genomad_db = ""', f'genomad_db = "{gdb}"')]
    prep, _ = g2.shell_variant("genomad_db_preparation", virus_repl)
    root = make_workdir(g2.temp_dir("g2-genomad-prep-"))
    p = run_shell(prep, root)
    check(p.returncode == 0, f"genomad db prep failed: {p.stderr}")
    check((root / "intermediates/genomad_db/db/markers").is_dir(),
          "genomad db prep output missing")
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
    # Missing trained_models/ must fail closed.
    shutil.rmtree(gdb / "trained_models")
    p = run_shell(prep, root)
    check(p.returncode != 0, "genomad db prep accepted trained_models-less database")
    check(not (root / "intermediates/genomad_db/db").exists(),
          "genomad db prep left stale output after missing trained_models")
    (gdb / "trained_models").mkdir()
    (gdb / "trained_models" / "model.txt").write_text("model\n")
    shutil.rmtree(gdb / "markers")
    p = run_shell(prep, root)
    check(p.returncode != 0, "genomad db prep accepted markers-less database")
    check(not (root / "intermediates/genomad_db/db").exists(),
          "genomad db prep left stale output after failure")

    # geNomad failure after success clears stale published output; corrupt gzip
    # with a non-empty summary is rejected.
    (gdb / "markers").mkdir()
    (gdb / "markers" / "marker.txt").write_text("marker\n")
    shell, _ = g2.shell_variant("genomad_spades", virus_repl)
    root = fresh("g2-genomad-stale-", gstubs.install_annotation_stubs)
    g2.write_file(root, "intermediates/assembly/SPAdes/SPAdes-S1.scaffolds.fa", ">c1\nACGT\n")
    (root / "intermediates/genomad_db/db/markers").mkdir(parents=True)
    p = run_shell(shell, root)
    check(p.returncode == 0, f"geNomad success failed: {p.stderr}")
    outdir = root / "results/VirusIdentification/geNomad/S1"
    check(outdir.exists(), "geNomad success output missing")
    p = run_shell(shell, root, {"GENOMAD_STUB_MODE": "fail_after_output"})
    check(p.returncode != 0, "geNomad rerun failure masked")
    check(not outdir.exists(), "geNomad failure left stale output")
    p = run_shell(shell, root, {"GENOMAD_STUB_MODE": "empty_gzip"})
    check(p.returncode != 0, "geNomad accepted 0-byte gzip with non-empty summary")
    assert_clean_tmp(root)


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
        if asm == "spades":
            g2.write_gz(root, f"intermediates/assembly/{assembler}/{assembler}-S1.scaffolds.fa.gz",
                        ">c1\nACGT\n")
        else:
            g2.write_gz(root, f"intermediates/assembly/{assembler}/{assembler}-S1.contigs.fa.gz",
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

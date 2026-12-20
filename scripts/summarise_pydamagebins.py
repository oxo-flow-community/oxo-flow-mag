#!/usr/bin/env python3

## summarise_pydamagebins.py
## Originally written by James Fellows Yates and released under the MIT license.
## See git repository (https://github.com/nf-core/mag) for full license text.
##
## Standard-library implementation (no pandas requirement): merges the
## assembly/contig-to-bin map with pyDamage contig reports and emits per-bin
## medians to --output.

import argparse
import csv
import os
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

MAP_COLUMNS = ["assembly_id", "contig_id", "binner", "bin_id"]
REPORT_SUFFIX = "_pydamage_results.csv"


def parse_args(args=None):
    parser = argparse.ArgumentParser(
        description="Summarise pyDamage contig statistics per bin (median)."
    )
    parser.add_argument(
        "-c", "--contig-to-bin-map", required=True, metavar="FILE",
        help="TSV with header assembly_id, contig_id, binner, bin_id.",
    )
    parser.add_argument(
        "-o", "--output", default="pydamage_bins_summary.tsv", metavar="FILE",
        help="Output TSV path (default: pydamage_bins_summary.tsv).",
    )
    parser.add_argument(
        "--per-bin-dir", default=None, metavar="DIR",
        help="Optional directory for per-bin *_pydamage_bin_results.tsv files.",
    )
    parser.add_argument(
        "-v", "--verbose", action=argparse.BooleanOptionalAction,
        help="Print progress to stderr.",
    )
    parser.add_argument("--version", action="version", version="%(prog)s 0.0.3")
    parser.add_argument(
        "pydamage_reports_input", nargs="*",
        help="pyDamage report CSV files (one per assembly).",
    )
    return parser.parse_args(args)


def fail(message):
    print(f"[summarise_pydamagebins.py] ERROR: {message}", file=sys.stderr)
    return 1


def strip_token(value):
    return (value or "").strip().split()[0] if (value or "").strip() else ""


def load_map(path):
    try:
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = reader.fieldnames or []
            missing = [c for c in MAP_COLUMNS if c not in fields]
            if missing:
                raise ValueError(
                    "contig-to-bin map must have columns "
                    f"{','.join(MAP_COLUMNS)}; missing {','.join(missing)}"
                )
            rows = []
            seen = set()
            for raw in reader:
                row = {c: (raw.get(c) or "").strip() for c in MAP_COLUMNS}
                if not row["assembly_id"] or not row["bin_id"]:
                    continue
                row["reference"] = strip_token(row["contig_id"])
                if not row["reference"]:
                    continue
                key = tuple(row[c] for c in MAP_COLUMNS)
                if key not in seen:
                    seen.add(key)
                    rows.append(row)
            return rows
    except FileNotFoundError as exc:
        raise ValueError(f"missing contig-to-bin map: {path}") from exc


def load_reports(paths, verbose=False):
    reports = []
    numeric_columns = []
    for report in paths:
        path = Path(report)
        if verbose:
            print(f"[summarise_pydamagebins.py] loading {path}", file=sys.stderr)
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing/empty pydamage report: {path}")
        if not path.name.endswith(REPORT_SUFFIX):
            raise ValueError(
                f"pydamage report name must end with {REPORT_SUFFIX}: {path}"
            )
        assembly_id = path.name[: -len(REPORT_SUFFIX)]
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh)
            fields = reader.fieldnames or []
            if "reference" not in fields:
                raise ValueError(
                    f"pydamage report {path} lacks required 'reference' column"
                )
            rows = []
            candidates = set()
            for raw in reader:
                ref = strip_token(raw.get("reference"))
                if not ref:
                    continue
                rec = {"assembly_id": assembly_id, "reference": ref}
                for key, val in raw.items():
                    if key is None or key == "reference":
                        continue
                    rec[key] = (val or "").strip()
                    try:
                        float(rec[key])
                        candidates.add(key)
                    except (TypeError, ValueError):
                        pass
                rows.append(rec)
        if not rows:
            raise ValueError(f"pydamage report {path} contains no contig rows")
        # Columns numeric in every report are fit for median aggregation.
        numeric_columns = sorted(candidates) if not numeric_columns else [
            c for c in numeric_columns if c in candidates
        ]
        reports.extend(rows)
    if not numeric_columns:
        raise ValueError("pydamage reports contain no numeric statistic columns")
    return reports, numeric_columns


def safe_name(value):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value))


def main(args=None):
    args = parse_args(args)
    try:
        contig_map = load_map(args.contig_to_bin_map)
        reports, numeric_columns = load_reports(
            args.pydamage_reports_input, args.verbose
        )
    except ValueError as exc:
        return fail(str(exc))

    report_index = defaultdict(list)
    for rec in reports:
        report_index[(rec["assembly_id"], rec["reference"])].append(rec)

    merged = []
    for row in contig_map:
        for rec in report_index.get((row["assembly_id"], row["reference"]), []):
            item = {
                "assembly_id": row["assembly_id"],
                "contig_id": row["contig_id"],
                "binner": row["binner"],
                "bin_id": row["bin_id"],
                "reference": row["reference"],
            }
            for col in numeric_columns:
                item[col] = rec.get(col, "")
            merged.append(item)
    merged.sort(key=lambda r: (r["bin_id"], r["assembly_id"], r["binner"], r["reference"]))

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if args.per_bin_dir:
        per_bin_dir = Path(args.per_bin_dir)
        per_bin_dir.mkdir(parents=True, exist_ok=True)
        for old in per_bin_dir.glob("*_pydamage_bin_results.tsv"):
            old.unlink()

    grouped = defaultdict(list)
    for row in merged:
        grouped[row["bin_id"]].append(row)

    if args.per_bin_dir:
        for bin_id, rows in sorted(grouped.items()):
            filename = f"{safe_name(Path(str(bin_id)).stem)}_pydamage_bin_results.tsv"
            with open(Path(args.per_bin_dir) / filename, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)

    with open(output_path, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["bin_id", *numeric_columns], delimiter="\t"
        )
        writer.writeheader()
        for bin_id in sorted(grouped):
            out = {"bin_id": bin_id}
            for col in numeric_columns:
                values = []
                for row in grouped[bin_id]:
                    val = row.get(col, "")
                    if val != "":
                        values.append(float(val))
                out[col] = statistics.median(values) if values else ""
            writer.writerow(out)

    if not output_path.is_file() or output_path.stat().st_size == 0:
        return fail(f"failed to write non-empty summary at {output_path}")
    if args.verbose:
        print(
            f"[summarise_pydamagebins.py] wrote {len(grouped)} bin row(s) to {output_path}",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Create a local K-MetStat TSV from an EpiCypher-distributed shell script.

The repository does not bundle or relicense vendor barcode sequences.
Obtain the original script from EpiCypher and supply it to this converter.
"""
import argparse
import csv
import re
from pathlib import Path


def parse_vendor_script(path):
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if "# Barcode identities" not in text or "# template loop begin ##" not in text:
        raise ValueError("Unexpected vendor format: barcode identities block not found")
    block = text.split("# Barcode identities", 1)[1].split("# template loop begin ##", 1)[0]
    rows = []
    current_target = None
    next_id = "A"
    for line in block.splitlines():
        group = re.match(r"#\s*(.+?)\s+\(A\s*&\s*B\)\s*$", line)
        if group:
            current_target = group.group(1).strip()
            next_id = "A"
            continue
        seq = re.match(r"#\s*([ACGT]{22})\s*$", line)
        if seq and current_target:
            rows.append((current_target, next_id, seq.group(1)))
            next_id = "B"
    if len(rows) != 32 or len({x[0] for x in rows}) != 16:
        raise ValueError(f"Expected 32 barcodes in 16 groups; found {len(rows)} barcodes")
    counts = {group: [r[1] for r in rows if r[0] == group] for group in {r[0] for r in rows}}
    if any(sorted(ids) != ["A", "B"] for ids in counts.values()):
        raise ValueError("One or more groups lacks an A or B barcode")
    if len({r[2] for r in rows}) != 32:
        raise ValueError("Expected 32 distinct sequences")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vendor_shell_script", help="Shell script downloaded from EpiCypher")
    parser.add_argument("--output", default="kmetstat_barcodes.tsv", help="Path for locally generated table")
    args = parser.parse_args()
    rows = parse_vendor_script(args.vendor_shell_script)
    out = Path(args.output)
    if out.exists():
        raise SystemExit(f"Refusing to overwrite existing file: {out}")
    with out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["target", "barcode_id", "sequence"])
        writer.writerows(rows)
    print(f"Wrote {len(rows)} records to {out}")


if __name__ == "__main__":
    main()

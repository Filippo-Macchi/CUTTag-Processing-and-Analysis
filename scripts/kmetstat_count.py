#!/usr/bin/env python3

import argparse
import csv
import gzip
from collections import OrderedDict


TRUE_VALUES = {"1", "true", "yes", "y", "on"}


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def count_fastq_records(fq_path: str) -> int:
    n_lines = 0
    with open_text(fq_path) as fh:
        for n_lines, _ in enumerate(fh, start=1):
            pass
    return n_lines // 4 if n_lines else 0


def scan_fastq_sequences(fq_path: str, barcodes):
    counts_by_seq = OrderedDict((seq, 0) for _, seq in barcodes)
    with open_text(fq_path) as fh:
        for i, line in enumerate(fh, start=1):
            if i % 4 == 2:
                seq_line = line.strip()
                for _, bc in barcodes:
                    if bc in seq_line:
                        counts_by_seq[bc] += 1
    return counts_by_seq


def merge_counts(counts_a, counts_b):
    merged = OrderedDict()
    for key in counts_a:
        merged[key] = counts_a.get(key, 0) + counts_b.get(key, 0)
    return merged


def normalize_use_kmetstat(value: str) -> bool:
    return str(value).strip().lower() in TRUE_VALUES


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1", required=True)
    parser.add_argument("--r2", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--barcodes", required=True)
    parser.add_argument("--detail-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--scale-out", required=True)
    parser.add_argument("--effective-scale-out", required=True)
    args = parser.parse_args()

    meta = {}
    with open(args.metadata, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            meta[row["sample_id"]] = row

    if args.sample not in meta:
        raise SystemExit(f"Sample {args.sample} not found in metadata file")

    display_name = meta[args.sample].get("display_name", args.sample)
    expected_ptm = meta[args.sample].get("expected_ptm", "NA")
    use_kmetstat_raw = meta[args.sample].get("use_kmetstat", "0")
    use_kmetstat = normalize_use_kmetstat(use_kmetstat_raw)

    barcodes = []
    ptm_order = []
    with open(args.barcodes, "r") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ptm = row["target"]
            seq = row["sequence"].strip()
            barcodes.append((ptm, seq))
            if ptm not in ptm_order:
                ptm_order.append(ptm)

    total_trimmed_read_ends = count_fastq_records(args.r1) + count_fastq_records(args.r2)

    counts_r1 = scan_fastq_sequences(args.r1, barcodes)
    counts_r2 = scan_fastq_sequences(args.r2, barcodes)
    counts_by_seq = merge_counts(counts_r1, counts_r2)

    counts_by_ptm = OrderedDict((ptm, 0) for ptm in ptm_order)
    for ptm, bc in barcodes:
        counts_by_ptm[ptm] += counts_by_seq[bc]

    total_barcode_read_ends = sum(counts_by_ptm.values())

    pct_total_barcode_read_ends = (
        total_barcode_read_ends / total_trimmed_read_ends * 100.0
        if total_trimmed_read_ends > 0 else 0.0
    )

    scale_support = (
        1.0 / pct_total_barcode_read_ends
        if pct_total_barcode_read_ends > 0 else 0.0
    )

    if use_kmetstat:
        scale_effective = scale_support
        kmetstat_status = "applied" if scale_support > 0 else "applied_zero_barcode_fraction"
    else:
        scale_effective = 1.0
        kmetstat_status = "disabled_use_kmetstat_0"

    with open(args.detail_out, "w") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "sample_id",
            "display_name",
            "expected_ptm",
            "target",
            "barcode_sequence",
            "barcode_positive_read_ends",
        ])
        for ptm, bc in barcodes:
            writer.writerow([
                args.sample,
                display_name,
                expected_ptm,
                ptm,
                bc,
                counts_by_seq[bc],
            ])

    with open(args.summary_out, "w") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        header = [
            "sample_id",
            "display_name",
            "expected_ptm",
            "use_kmetstat",
            "kmetstat_status",
            "total_trimmed_read_ends",
            "total_barcode_read_ends",
            "pct_total_barcode_read_ends",
            "scale_support",
            "scale_effective",
        ] + ptm_order
        writer.writerow(header)
        writer.writerow([
            args.sample,
            display_name,
            expected_ptm,
            use_kmetstat_raw,
            kmetstat_status,
            total_trimmed_read_ends,
            total_barcode_read_ends,
            f"{pct_total_barcode_read_ends:.6f}",
            f"{scale_support:.12f}",
            f"{scale_effective:.12f}",
            *[counts_by_ptm[ptm] for ptm in ptm_order],
        ])

    with open(args.scale_out, "w") as fh:
        fh.write(f"{scale_support:.12f}\n")

    with open(args.effective_scale_out, "w") as fh:
        fh.write(f"{scale_effective:.12f}\n")


if __name__ == "__main__":
    main()

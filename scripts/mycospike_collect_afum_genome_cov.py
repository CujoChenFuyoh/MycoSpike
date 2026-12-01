#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Collect one independently named Afum genome-coverage read population.

Run this after Step 5 (or the combined Step 4+5 wrapper) has completed. This is
a collector only: the mapping and coverage calculations are performed by
``mycospike_step5_afum_target_reads_genome_cov.sh``.
"""

import argparse
import csv
import json
from pathlib import Path

from mycospike_genome_coverage import sha, kv


def validated_mixed_row(path):
    """Accept only successful current-generation mixed summaries, never partials."""
    path = Path(path)
    prefix = str(path).removesuffix(".summary.tsv")
    marker = json.loads(Path(prefix + ".complete.json").read_text())
    if marker["signature"]["branch"] != "mixed":
        raise ValueError("Not a mixed-genome completion marker: " + prefix)
    generation = kv(path.parent.parent / "design/read_mix_audit.tsv")["mix_generation_id"]
    if marker["signature"]["generation"] != generation:
        raise ValueError("Stale mixed-genome generation: " + prefix)
    for suffix, checksum in marker["outputs"].items():
        if sha(prefix + suffix) != checksum:
            raise ValueError("Changed mixed-genome result: " + prefix + suffix)
    if marker["outputs"].get(".summary.tsv") != sha(path):
        raise ValueError("Unverified mixed-genome summary: " + str(path))
    with path.open(encoding="utf-8", newline="") as handle:
        row, = list(csv.DictReader(handle, delimiter="\t"))
    return row


def parse_args():
    parser = argparse.ArgumentParser(
        description="Collect simulated Afum target-only reads to genome coverage summaries."
    )
    parser.add_argument("--root", default="temp/mycospike_permutation")
    parser.add_argument("--read-set", choices=("target-only", "mixed"), default="target-only")
    parser.add_argument(
        "--out",
        default=None,
    )
    return parser.parse_args()


def main():
    args = parse_args()
    folder, stem = (("mixed_readmap", "afum_mixed_reads_to_genome") if args.read_set == "mixed"
                    else ("target_readmap", "afum_target_reads_to_genome"))
    files = sorted(Path(args.root).glob(f"*/{folder}/{stem}.summary.tsv"))
    if not files:
        raise SystemExit(
            "[ERROR] No {} summaries found under {}".format(folder, args.root)
        )

    rows = []
    fields = None
    for path in files:
        if args.read_set == "mixed":
            try:
                row = validated_mixed_row(path)
            except (OSError, ValueError, KeyError) as exc:
                raise SystemExit("[ERROR] " + str(exc)) from exc
            fields = fields or list(row)
            rows.append(row)
            continue
        with path.open(newline="", errors="ignore") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                if fields is None:
                    fields = reader.fieldnames
                rows.append(row)

    # Never coerce missing samples into zero coverage. The all-figure collector
    # checks these RunIDs against the exact plan before accepting a full cohort.
    if not rows or len({row["RunID"] for row in rows}) != len(rows):
        raise SystemExit("[ERROR] Empty or duplicate genome-coverage rows")
    out = Path(args.out or f"result/mycospike_afum_{'mixed' if args.read_set == 'mixed' else 'target'}_reads_genome_coverage_summary.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    print("[OK] collected {} summaries".format(len(rows)))
    print("[OK] wrote {}".format(out))


if __name__ == "__main__":
    main()

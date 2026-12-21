#!/usr/bin/env python3

# ============================================================
# Script Name: restore_exome_source_AF.py
# Author: Maha Jahangir (CRLB-GMEL)
# Date: 2026-12-09
# Purpose: Restore the nine gnomAD exome AF fields to the
#          precision used by the external reference.
# IMPORTANT: Preserve every variant, AF_int, functional
#            annotation, pathogenicity and LOFTEE field.
# ============================================================

import os
import sys
import csv
import tempfile
import subprocess

from pathlib import Path
from decimal import Decimal
from collections import Counter

path = Path(sys.argv[1])
chromosome = int(sys.argv[2])
vcf_dir = Path(sys.argv[3])
bcftools = sys.argv[4]
report = Path(sys.argv[5])

assert 1 <= chromosome <= 22

AF = [
    "AF_nfe", "AF_afr", "AF_sas",
    "AF_eas", "AF_amr", "AF_asj",
    "AF_fin", "AF_mid", "AF_remaining"
]

vcf = (
    vcf_dir
    / (
        "gnomad.renamed.autosomes.PASS."
        "indelaligned.multiallelicbreak."
        f"exomes.v4.1.sites.chr{chromosome}.vcf.bgz"
    )
)

def number(x):

    if x.lower() in {".", "na", "nan", "-nan", ""}:
        return None

    value = Decimal(x)

    assert value.is_finite()
    assert 0 <= value <= 1

    return value

# Identify complete allele keys before the original
# RV-EXCALIBER indel ID abbreviation.

targets = set()

with path.open() as f:

    reader = csv.reader(f, delimiter="\t")

    header = next(reader)

    assert len(header) == 25

    required = [
        "Chr", "Pos", "Ref", "Alt", "AF_int", *AF
    ]

    assert set(required) <= set(header)

    idx = {field: header.index(field) for field in required}

    def key(row):

        return (
            row[idx["Chr"]].removeprefix("chr"),
            row[idx["Pos"]],
            row[idx["Ref"]],
            row[idx["Alt"]]
        )

    for row in reader:

        assert len(row) == len(header)

        k = key(row)

        assert k[0] == str(chromosome)
        assert k not in targets

        targets.add(k)

assert targets, "No internal annotation variants"

# Query the same standardized gnomAD VCF used to
# construct the external reference. Match full alleles,
# not only position or abbreviated indel identifiers.

fmt = (
    r"%CHROM\t%POS\t%REF\t%ALT"
    + "".join(r"\t%INFO/" + field for field in AF)
    + r"\n"
)

source = {}

process = subprocess.Popen(
    [bcftools, "query", "-f", fmt, str(vcf)],
    stdout=subprocess.PIPE,
    text=True
)

try:

    for line in process.stdout:

        fields = line.rstrip("\n").split("\t")

        assert len(fields) == 13

        k = (
            fields[0].removeprefix("chr"),
            fields[1],
            fields[2],
            fields[3]
        )

        if k not in targets:
            continue

        assert k not in source

        source[k] = fields[4:]

    assert process.wait() == 0

finally:

    if process.poll() is None:
        process.terminate()
        process.wait()

assert set(source) == targets, (
    f"Unmatched internal alleles: {len(targets-set(source))}"
)

# Replace only the nine external AF fields. Retain
# missing AFs as missing; do not impute missing values.
# Unexpected missingness differences or differences
# larger than rounding tolerance require review.

thresholds = [
    Decimal("0.01"),
    Decimal("0.001"),
    Decimal("0.0001")
]

stats = Counter()

stats["Variants"] = len(targets)
stats["Source_matches"] = len(source)

fd, name = tempfile.mkstemp(
    prefix=path.name + ".",
    suffix=".tmp",
    dir=path.parent
)

os.close(fd)

tmp = Path(name)

details = report.with_name(
    report.stem + "_unexpected_values.tsv"
)

try:

    with path.open() as src, tmp.open("w") as dst, details.open("w") as df:

        reader = csv.reader(src, delimiter="\t")

        writer = csv.writer(
            dst, delimiter="\t", lineterminator="\n"
        )

        detail_writer = csv.writer(
            df, delimiter="\t", lineterminator="\n"
        )

        detail_writer.writerow([
            "Variant_ID", "AF_field",
            "ANNOVAR_AF", "Source_AF", "Issue"
        ])

        assert next(reader) == header

        writer.writerow(header)

        written = 0

        for row in reader:

            original = row.copy()

            k = key(row)

            before = [
                number(row[idx[field]])
                for field in AF
            ]

            after = [
                number(value) for value in source[k]
            ]

            for threshold in thresholds:

                was_rare = all(
                    x is not None and x < threshold
                    for x in before
                )

                now_rare = all(
                    x is not None and x < threshold
                    for x in after
                )

                if was_rare != now_rare:

                    stats[
                        f"Rarity_crossings_{threshold}"
                    ] += 1

            for i, field in enumerate(AF):

                old = before[i]
                new = after[i]

                stats["AF_cells_compared"] += 1

                if old == new:
                    continue

                stats["AF_cells_corrected"] += 1

                issue = None

                if old is None or new is None:

                    stats["Missingness_discrepancies"] += 1
                    issue = "Missingness_difference"

                elif abs(old-new) > Decimal("0.00005"):

                    stats["Beyond_rounding_tolerance"] += 1
                    issue = "Beyond_rounding_tolerance"

                if issue:

                    detail_writer.writerow([
                        ":".join(k),
                        field,
                        row[idx[field]],
                        source[k][i],
                        issue
                    ])

                row[idx[field]] = source[k][i]

            # Confirm that no other annotation changed.

            for j, field in enumerate(header):

                if field not in AF:
                    assert row[j] == original[j]

            writer.writerow(row)

            written += 1

    assert written == len(targets)

    with report.open("w") as f:

        writer = csv.writer(
            f, delimiter="\t", lineterminator="\n"
        )

        writer.writerow(["Metric", "Count"])

        for metric in [
            "Variants",
            "Source_matches",
            "AF_cells_compared",
            "AF_cells_corrected",
            "Missingness_discrepancies",
            "Beyond_rounding_tolerance",
            "Rarity_crossings_0.01",
            "Rarity_crossings_0.001",
            "Rarity_crossings_0.0001"
        ]:

            writer.writerow([metric, stats[metric]])

    assert stats["Missingness_discrepancies"] == 0, (
        "Unexpected AF missingness differences; see audit"
    )

    assert stats["Beyond_rounding_tolerance"] == 0, (
        "AF differences exceed rounding tolerance; see audit"
    )

    tmp.chmod(path.stat().st_mode)

    tmp.replace(path)

finally:

    if tmp.exists():
        tmp.unlink()

print("===== SOURCE-PRECISION AF RESTORATION =====")

for metric, count in sorted(stats.items()):

    print(metric, count)

print("[PASS] Complete allele matching")
print("[PASS] Non-AF columns unchanged")
print("[PASS] Internal AF unchanged")
print("[PASS] Variant membership unchanged")
print("[PASS] Source-precision external AF restoration")

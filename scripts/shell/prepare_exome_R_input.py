#!/usr/bin/env python3

# ============================================================
# Script Name: prepare_exome_R_input.py
# Author: Maha Jahangir (CRLB-GMEL)
# Date: 2026-12-09
# Purpose: Retrieve validated exome annotations and integrate
#          internal allele frequencies.
# IMPORTANT: Match complete allele keys before abbreviating
#            variant identifiers.
# ============================================================

import sys
import csv
import gzip
import math
import os
import tempfile

from pathlib import Path
from collections import Counter

AF = [
    "AF_nfe", "AF_afr", "AF_sas", "AF_eas", "AF_amr",
    "AF_asj", "AF_fin", "AF_mid", "AF_remaining"
]

HEADER = [
    "Chr", "Pos", "Ref", "Alt", "Alt2",
    "Func.refGene", "Gene.refGene", "ExonicFunc.refGene",
    *AF[:5],
    "MCAP_score", "REVEL_score", "PrimateAI_score",
    "CADDphred_score", "RovHer_score", "PrimateAI3D_score",
    "LOFTEE_annotation",
    *AF[5:]
]

OUT_HEADER = HEADER[:13] + ["AF_int"] + HEADER[13:]

bim, freq, reference, output, audit = map(
    Path, sys.argv[1:]
)

def chrom(x):
    return x.removeprefix("chr")

def validate_af(x):

    if x.lower() in {".", "na", "nan", "-nan"}:
        return "NA"

    value = float(x)

    assert math.isfinite(value)
    assert 0 <= value <= 1

    return x

records = []
targets = {}
used = Counter()
aliases = set()

with bim.open() as f:

    for line in f:

        row = line.split()

        assert len(row) == 6

        c, old_id, cm, pos, alt, ref = row

        c = chrom(c)

        key = (c, pos, ref, alt)
        full = ":".join(key)

        assert old_id == full, (
            "Unexpected BIM ID: " + old_id
        )

        assert key not in targets, (
            "Duplicate full allele key: " + full
        )

        if len(alt) > len(ref):

            short = (
                c, pos, "I", str(len(alt)-len(ref))
            )

        elif len(ref) > len(alt):

            short = (
                c, pos, "D", str(len(ref)-len(alt))
            )

        else:

            short = key

        base = ":".join(short)

        index = used[base]
        used[base] += 1

        alias = base if index == 0 else (
            base + "_var_" + str(index)
        )

        assert alias not in aliases

        aliases.add(alias)

        targets[key] = alias

        records.append((row, key, alias))

assert records, "Empty BIM"

# Verify PLINK AF allele orientation.

internal_af = {}

with freq.open() as f:

    header = f.readline().split()

    required = [
        "#CHROM", "ID", "REF", "ALT", "ALT_FREQS"
    ]

    assert set(required) <= set(header), (
        "Unexpected PLINK frequency header: "
        + str(header)
    )

    ix = {name: header.index(name) for name in required}

    for line in f:

        row = line.split()

        key = tuple(row[ix["ID"]].split(":"))

        assert len(key) == 4
        assert key in targets
        assert key not in internal_af

        assert chrom(row[ix["#CHROM"]]) == key[0]
        assert row[ix["REF"]] == key[2]
        assert row[ix["ALT"]] == key[3]

        internal_af[key] = validate_af(
            row[ix["ALT_FREQS"]]
        )

assert set(internal_af) == set(targets)

# Retrieve existing validated reference annotations.

matched = {}

af_indices = [
    HEADER.index(name) for name in AF
]

with gzip.open(reference, "rt") as f:

    reader = csv.reader(f, delimiter="\t")

    assert next(reader) == HEADER

    for row in reader:

        assert len(row) == 24

        key = (
            chrom(row[0]), row[1], row[2], row[3]
        )

        if key not in targets:
            continue

        assert key not in matched, (
            "Duplicate reference allele: "
            + ":".join(key)
        )

        assert row[4] == key[3]

        for index in af_indices:
            validate_af(row[index])

        matched[key] = row

assert matched, "No eligible reference variants matched"

# Save complete matching audit.

with audit.open("w") as f:

    f.write(
        "Full_variant_ID\tAbbreviated_ID\tStatus\n"
    )

    for row, key, alias in records:

        status = (
            "MATCHED"
            if key in matched
            else "ABSENT_FINAL_ELIGIBLE_REFERENCE"
        )

        f.write(
            ":".join(key) + "\t"
            + alias + "\t"
            + status + "\n"
        )

def temporary_for(path):

    fd, name = tempfile.mkstemp(
        prefix=path.name + ".",
        suffix=".tmp",
        dir=path.parent
    )

    os.close(fd)

    return Path(name)

out_tmp = temporary_for(output)
bim_tmp = temporary_for(bim)

try:

    written = 0

    with gzip.open(out_tmp, "wt") as f:

        writer = csv.writer(
            f, delimiter="\t", lineterminator="\n"
        )

        writer.writerow(OUT_HEADER)

        for row, key, alias in records:

            if key not in matched:
                continue

            annotation = matched[key].copy()

            annotation[:4] = alias.split(":")

            output_row = (
                annotation[:13]
                + [internal_af[key]]
                + annotation[13:]
            )

            assert len(output_row) == 25

            writer.writerow(output_row)

            written += 1

    assert written == len(matched)

    with bim_tmp.open("w") as f:

        for row, key, alias in records:

            updated = row.copy()
            updated[1] = alias

            f.write("\t".join(updated) + "\n")

    bim_tmp.chmod(bim.stat().st_mode)

    os.replace(out_tmp, output)
    os.replace(bim_tmp, bim)

finally:

    for path in [out_tmp, bim_tmp]:

        if path.exists():
            path.unlink()

print("Internal variants:", len(records))
print("Matched eligible variants:", len(matched))
print("Absent eligible reference:", len(records)-len(matched))
print("Internal annotation columns: 25")
print("External AF fields: 9")
print("PLINK frequency orientation: PASS")
print("BIM and annotation IDs: PASS")

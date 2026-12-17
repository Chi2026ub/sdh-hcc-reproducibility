"""Compare three frozen SDH modalities with a public MaxQuant reprocessing."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import zipfile

GENES = {"SDHA": "P31040", "SDHB": "P21912", "SDHC": "Q99643", "SDHD": "O14521"}
CONTRASTS = ("CA", "CB", "CD", "AB", "AD", "BD")
MODALITIES = ("RNA", "CDAP", "MaxQuant", "DIA")
FROZEN_MODALITIES = {"RNA": "RNA", "TMT": "CDAP", "DIA_final_PG": "DIA"}
MISSING = {"", "NA", "NaN", "nan", "null", "NULL"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def numeric(token):
    if token.strip() in MISSING:
        return None
    value = float(token)
    require(math.isfinite(value), f"Unrecognized non-finite token: {token!r}")
    return value


def read_maxquant(path, sample_ids):
    require(path.stat().st_size == 205126023, "Wrong complete archive size")
    require(sha(path, "sha1") == "d0df1443772afbf44e456326443d373d3a98084a", "Official iProX SHA-1 mismatch")
    gene_rows = defaultdict(list)
    with zipfile.ZipFile(path) as archive:
        require(archive.namelist() == ["ALL_PRO_PROJECT_RATIO_maxquant_20220316.txt"], "Unexpected archive members")
        entry = archive.infolist()[0]
        require(entry.file_size == 479634487, "Unexpected uncompressed member length")
        with archive.open(entry) as records, io.TextIOWrapper(records, encoding="utf-8-sig", newline="") as source:
            matrix = csv.reader(source, delimiter="\t")
            columns = next(matrix)
            require(len(columns) == len(set(columns)), "Duplicate matrix column")
            require(sample_ids <= set(columns), "Missing mapped HCC sample columns")
            sample_offsets = {name: columns.index(name) for name in sorted(sample_ids)}
            gene_offset = columns.index("gene_symbol")
            accession_offset = columns.index("proID")
            rows_read = 0
            for row in matrix:
                rows_read += 1
                gene = row[gene_offset]
                if gene in GENES:
                    require(len(row) == len(columns), f"Wrong field count for {gene}")
                    gene_rows[gene].append((row[accession_offset], {name: row[offset] for name, offset in sample_offsets.items()}))
        # Reading through EOF checks the member's CRC.
    require(all([entry[0] for entry in gene_rows[gene]] == [accession] for gene, accession in GENES.items()),
            f"SDH rows do not map uniquely to the canonical accessions: { {gene: [r[0] for r in hits] for gene, hits in gene_rows.items()} }")
    return {gene: hits[0][1] for gene, hits in gene_rows.items()}, rows_read, entry.CRC


def sign(value):
    if abs(value) <= 1e-12:
        return 0
    return 1 if value > 0 else -1


def contrast_value(values, patient, modality, contrast):
    a, b = (f"SDH{letter}" for letter in contrast)
    delta_a = values[patient, modality, "T", a] - values[patient, modality, "N", a]
    delta_b = values[patient, modality, "T", b] - values[patient, modality, "N", b]
    return delta_a - delta_b


def save_tsv(path, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--linked-source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sources = [row for row in rows(args.linked_source) if row["in_platform_44"] == "True"]
    patients = {row["pdc_case_id"] for row in sources}
    require(len(patients) == 44, "Unexpected size of v30 population")
    values = {}
    for row in sources:
        modality = FROZEN_MODALITIES.get(row["modality"])
        if modality is None:
            continue
        key = (row["pdc_case_id"], modality, row["tissue"], row["gene"])
        require(key not in values, f"Duplicate v30 input {key}")
        values[key] = numeric(row["native_log_value"])
    require(len(values) == 44 * 3 * 2 * 4 and all(value is not None for value in values.values()),
            "Frozen RNA/CDAP/DIA cells are incomplete")
    frozen_pairs = [("RNA", "CDAP"), ("RNA", "DIA"), ("CDAP", "DIA")]
    original_opposition = [
        sum(sign(contrast_value(values, patient, left, "CD")) *
            sign(contrast_value(values, patient, right, "CD")) == -1 for patient in patients)
        for left, right in frozen_pairs
    ]
    require(original_opposition == [37, 12, 35], "v30 baseline focal oppositions do not reconcile")
    bridge = {}
    for row in rows(args.bridge):
        if row["status"] == "agrees_pdc_primary" and row["pdc_case_id"] in patients:
            key = (row["pdc_case_id"], row["pdc_tissue"])
            require(key not in bridge, f"Duplicate bridge {key}")
            bridge[key] = row["hu_sample"]
    require(len(bridge) == 88, "Incomplete bridge for the frozen cohort")
    maxquant, matrix_rows, member_crc = read_maxquant(args.archive, set(bridge.values()))
    missing = []
    for (patient, tissue), sample in bridge.items():
        for gene in GENES:
            token = maxquant[gene][sample]
            value = numeric(token)
            values[patient, "MaxQuant", tissue, gene] = value
            if value is None:
                missing.append({"patient": patient, "tissue": tissue, "gene": gene, "sample": sample, "token": token})
    complete = sorted(
        patient for patient in patients if all(
            values.get((patient, modality, tissue, gene)) is not None
            for modality, tissue, gene in itertools.product(MODALITIES, ("T", "N"), GENES)
        )
    )
    summaries = []
    per_patient = []
    for contrast in CONTRASTS:
        signs = defaultdict(list)
        for patient in complete:
            record = {"contrast": contrast, "pdc_case_id": patient}
            for modality in MODALITIES:
                effect = contrast_value(values, patient, modality, contrast)
                record[modality] = effect
                signs[modality].append(sign(effect))
            per_patient.append(record)
        for left, right in itertools.combinations(MODALITIES, 2):
            counts = Counter(zip(signs[left], signs[right], strict=True))
            summaries.append({
                "contrast": contrast, "left": left, "right": right, "n": len(complete),
                "left_positive": sum(value == 1 for value in signs[left]),
                "right_positive": sum(value == 1 for value in signs[right]),
                "opposite_left_pos_right_neg": counts[1, -1],
                "opposite_left_neg_right_pos": counts[-1, 1],
                "strict_opposite": counts[1, -1] + counts[-1, 1],
                "zero_left": signs[left].count(0), "zero_right": signs[right].count(0),
            })
    switches = Counter(
        (
            sign(record["RNA"]) * sign(record["CDAP"]) == -1,
            sign(record["RNA"]) * sign(record["MaxQuant"]) == -1,
        )
        for record in per_patient if record["contrast"] == "CD"
    )
    args.out.mkdir(parents=True, exist_ok=True)
    if complete:
        save_tsv(args.out / "all_six_contrasts.tsv", summaries)
        save_tsv(args.out / "patient_contrasts.tsv", per_patient)
    receipt = {
        "scope": "Same-Gao TMT published export comparison; sample/run channel bridge; no cell-level upstream imputation mask",
        "archive_sha256": sha(args.archive),
        "bridge_sha256": sha(args.bridge),
        "linked_source_sha256": sha(args.linked_source),
        "matrix_rows_read": matrix_rows,
        "member_crc32_verified": f"{member_crc:08x}",
        "canonical_gene_rows": GENES,
        "mapped_samples": len(bridge),
        "missing_export_cells": missing,
        "maxquant_export_zero_cells": sum(numeric(token) == 0 for entries in maxquant.values() for token in entries.values()),
        "complete_patients": len(complete),
        "focal": [summary for summary in summaries if summary["contrast"] == "CD"],
        "focal_rna_opposition": {
            "CDAP_only": switches[True, False],
            "MaxQuant_only": switches[False, True],
            "both": switches[True, True],
            "neither": switches[False, False],
        },
    }
    (args.out / "hu_abundance_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()

"""Compare frozen v31 SDH contrasts with PDC CDAP all and unshared exports."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


GENES = ("SDHA", "SDHB", "SDHC", "SDHD")
CONTRASTS = ("CA", "CB", "CD", "AB", "AD", "BD")
GROUPS = {"DIA44": 44, "outside_DIA44": 108}
STUDY = "f14e4c61-106f-11ea-9bfa-0a42f3c845fe"
EXPECTED_PROTOCOL = "51e8f3384f019c681096ace111b66b4dd86222f237f5316902d08951a34242e6"
EXPECTED_EXPORTS = {
    "all_peptide": "7e7fd35a2613bd052641e63faa8243ff809a0744e9019171b921dbae32625330",
    "unshared": "efbdc1b1a6fbf92d9450e603ff70facf2dc6ce8b79708fd78b45d77a17bade62",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def unique(rows, keys):
    index = {}
    for row in rows:
        key = tuple(row[name] for name in keys)
        require(key not in index, f"Duplicate key {key}")
        index[key] = row
    return index


def official_matrix(path, digest):
    require(sha256(path) == digest, f"Unexpected official matrix revision: {path.name}")
    matrix = json.loads(path.read_text(encoding="utf-8"))["data"]["quantDataMatrix"]
    header, *body = matrix
    require(header[0] == "Gene/Aliquot" and len(header) == 331 and len(set(header)) == 331,
            f"Unexpected matrix columns: {path.name}")
    focus = {}
    for row in body:
        gene = row[0]
        if gene in GENES:
            require(gene not in focus and len(row) == len(header), f"Invalid matrix gene row: {gene}")
            focus[gene] = dict(zip(header[1:], row[1:], strict=True))
    require(set(focus) == set(GENES), "Missing SDH matrix gene")
    return set(header[1:]), len(body), focus


def value(token):
    if token is None or str(token).strip().lower() in ("", "na", "nan"):
        return None
    result = float(token)
    require(math.isfinite(result), "Unexpected nonfinite input")
    return result


def sign(number):
    return int(number > 1e-12) - int(number < -1e-12)


def summarize(group, contrast, margin, patient_rows):
    rows = [row for row in patient_rows if (row["group"], row["contrast"]) == (group, contrast)]
    selected = [row for row in rows if margin == 0 or min(abs(row[branch]) for branch in ("CDAP_all", "CDAP_unshared", "MaxQuant")) > margin]
    counts = Counter()
    transitions = Counter()
    all_gaps, unshared_gaps, within_cdap = [], [], []
    for row in selected:
        rna, all_peptide, unshared, maxquant = [sign(row[name]) for name in ("RNA", "CDAP_all", "CDAP_unshared", "MaxQuant")]
        for name, flags in {
            "all_vs_maxquant": all_peptide * maxquant == -1,
            "unshared_vs_maxquant": unshared * maxquant == -1,
            "all_vs_unshared": all_peptide * unshared == -1,
            "rna_vs_all": rna * all_peptide == -1,
            "rna_vs_unshared": rna * unshared == -1,
            "rna_vs_maxquant": rna * maxquant == -1,
        }.items():
            counts[name] += flags
        transitions[all_peptide * maxquant == -1, unshared * maxquant == -1] += 1
        all_gaps.append(abs(row["CDAP_all"] - row["MaxQuant"]))
        unshared_gaps.append(abs(row["CDAP_unshared"] - row["MaxQuant"]))
        within_cdap.append(abs(row["CDAP_all"] - row["CDAP_unshared"]))
    return {
        "group": group,
        "contrast": contrast,
        "protein_magnitude_margin": margin,
        "complete_cases": len(rows),
        "joint_margin_eligible": len(selected),
        "CDAP_all_MaxQuant_opposite": counts["all_vs_maxquant"],
        "CDAP_unshared_MaxQuant_opposite": counts["unshared_vs_maxquant"],
        "CDAP_all_unshared_opposite": counts["all_vs_unshared"],
        "MaxQuant_disagreement_resolved": transitions[True, False],
        "MaxQuant_disagreement_introduced": transitions[False, True],
        "MaxQuant_disagreement_both": transitions[True, True],
        "MaxQuant_disagreement_neither_eligible": transitions[False, False],
        "RNA_CDAP_all_opposite": counts["rna_vs_all"],
        "RNA_CDAP_unshared_opposite": counts["rna_vs_unshared"],
        "RNA_MaxQuant_opposite": counts["rna_vs_maxquant"],
        **{name + "_zero_all_cases": sum(sign(row[name]) == 0 for row in rows)
           for name in ("RNA", "CDAP_all", "CDAP_unshared", "MaxQuant")},
        "median_abs_CDAP_all_MaxQuant": median(all_gaps) if all_gaps else None,
        "median_abs_CDAP_unshared_MaxQuant": median(unshared_gaps) if unshared_gaps else None,
        "median_abs_CDAP_all_unshared": median(within_cdap) if within_cdap else None,
        "max_abs_CDAP_all_unshared": max(within_cdap) if within_cdap else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(sha256(args.protocol) == EXPECTED_PROTOCOL, "The pre-outcome protocol hash is incorrect")
    project = args.project
    legacy = project / "outputs/sdh-hcc-relative-v02"
    v31 = project / "continuation_outputs/manuscript_v31_same_TMT_extension_20261201/final/source_data"
    frozen = v31 / "Table_S17_same_TMT_patient_contrasts.tsv"
    scope = v31 / "Table_S18_same_TMT_case_coverage.tsv"
    linkage = legacy / "evidence_revision_v08/gao_matched/inputs/specimen_linkage.tsv"
    pdc_metadata = legacy / "protein_sources/processed/Gao2019/sample_metadata_log2_ratio.tsv"
    pdc_original = legacy / "protein_sources/downloads/Gao2019"
    matrix_files = {
        "all_peptide": pdc_original / "quant_log2_ratio.json",
        "unshared": pdc_original / "quant_unshared_log2_ratio.json",
    }
    matrices = {mode: official_matrix(path, EXPECTED_EXPORTS[mode])
                for mode, path in matrix_files.items()}
    require(matrices["all_peptide"][:2] == matrices["unshared"][:2],
            "CDAP matrices do not share sample inventory and row count")

    crosswalk = unique((row for row in read_tsv(linkage) if row["primary_eligible"] == "True"), ("pdc_case_id",))
    metadata = unique(read_tsv(pdc_metadata), ("sample_id",))
    scope_rows = read_tsv(scope)
    scope_index = unique(scope_rows, ("pdc_case_id",))
    contrast_rows = read_tsv(frozen)
    contrast_index = unique(contrast_rows, ("pdc_case_id", "contrast"))
    cases_by_group = defaultdict(set)
    for row in contrast_rows:
        cases_by_group[row["group"]].add(row["pdc_case_id"])
    require({group: len(cases) for group, cases in cases_by_group.items()} == GROUPS,
            "Frozen incidence or group sizes do not match v31")
    require(len(contrast_index) == sum(GROUPS.values()) * len(CONTRASTS) and
            not (cases_by_group["DIA44"] & cases_by_group["outside_DIA44"]), "Frozen groups are incomplete or overlap")
    require({case for (case,), row in scope_index.items() if row["complete"] == "True"} ==
            cases_by_group["DIA44"] | cases_by_group["outside_DIA44"], "v31 scope differs from v31 contrasts")

    coverage = []
    patients = []
    reconciled = 0
    max_reconciliation_difference = 0
    for group in GROUPS:
        for case in sorted(cases_by_group[group]):
            link = crosswalk[(case,)]
            selection = scope_index[(case,)]
            require(link["plex"] == selection["plex"] and link["pdc_patient_id"] == selection["pdc_patient_id"]
                    and link["rna_patient_id"] == selection["rna_patient_id"] and selection["group"] == group,
                    "Patient, RNA ID, group or plex disagrees with frozen linkage")
            all_values, unshared_values = {}, {}
            missing = []
            for tissue, name in (("T", "pdc_tumour_sample_id"), ("N", "pdc_normal_sample_id")):
                specimen = link[name]
                source = metadata[(specimen,)]
                column = source["matrix_column"]
                require(source["case_id"] == case and source["plex"] == link["plex"] and
                        source["patient_id"] == selection["pdc_patient_id"] and source["tissue"] == tissue and
                        source["study_id"] == STUDY and source["primary_pair_eligible"] == "True" and
                        source["matrix_vs_biospecimen_tissue_agrees"] == "True" and
                        column in matrices["all_peptide"][0] and column.split(":", 1)[1] == specimen,
                        f"Specimen identity verification failed for {specimen}")
                for gene in GENES:
                    for mode, values in (("all_peptide", all_values), ("unshared", unshared_values)):
                        current = value(matrices[mode][2][gene][column])
                        values[tissue, gene] = current
                        if current is None:
                            missing.append(f"{mode}:{tissue}:{gene}")
            coverage.append({"group": group, "pdc_case_id": case, "plex": link["plex"],
                             "tumour": link["pdc_tumour_sample_id"], "adjacent": link["pdc_normal_sample_id"],
                             "complete": not missing, "missing_cells": ";".join(missing)})
            if missing:
                continue
            for contrast in CONTRASTS:
                verified = contrast_index[case, contrast]
                require(verified["group"] == group and verified["plex"] == link["plex"], "Contrast group or plex changed")
                first, second = (f"SDH{letter}" for letter in contrast)

                def scale(values):
                    return (values["T", first] - values["N", first]) - (values["T", second] - values["N", second])

                all_contrast = scale(all_values)
                unshared_contrast = scale(unshared_values)
                difference = abs(all_contrast - float(verified["CDAP"]))
                require(difference <= 1e-12, "Recalculated CDAP all-peptide value disagrees with v31")
                max_reconciliation_difference = max(difference, max_reconciliation_difference)
                reconciled += 1
                patients.append({"group": group, "pdc_case_id": case, "plex": link["plex"], "contrast": contrast,
                                 "RNA": value(verified["RNA"]), "CDAP_all": all_contrast,
                                 "CDAP_unshared": unshared_contrast, "MaxQuant": value(verified["MaxQuant"])})

    summaries = [summarize(group, contrast, margin, patients) for group in GROUPS
                 for contrast in CONTRASTS for margin in (0, 0.1, 0.2)]
    receipt = {
        "scope": "PDC study version 1, workflows all-peptide and unshared-peptide",
        "protocol_sha256": EXPECTED_PROTOCOL,
        "inputs_sha256": {path.name: sha256(path) for path in (frozen, scope, linkage, pdc_metadata, *matrix_files.values())},
        "both_matrices": {"specimens": len(matrices["all_peptide"][0]), "genes": matrices["all_peptide"][1]},
        "linked_specimens_verified": 2 * len(coverage),
        "all_peptide_values_reconciled_to_v31": reconciled,
        "max_abs_all_peptide_difference_from_v31": max_reconciliation_difference,
        "group_counts": {
            group: {"eligible": GROUPS[group], "complete": sum(row["complete"] for row in coverage if row["group"] == group)}
            for group in GROUPS
        },
        "focal": [row for row in summaries if row["contrast"] == "CD"],
    }
    args.output.mkdir(parents=True, exist_ok=False)
    write_tsv(args.output / "summary_all_six.tsv", summaries)
    write_tsv(args.output / "patient_contrasts.tsv", patients)
    write_tsv(args.output / "coverage.tsv", coverage)
    (args.output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()

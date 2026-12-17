"""Compare the public MaxQuant and frozen CDAP exports in two fixed Gao subsets."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

from compare_hu_abundance import GENES, numeric, read_maxquant, require, rows, save_tsv, sha, sign


CONTRASTS = ("CA", "CB", "CD", "AB", "AD", "BD")
MARGINS = (0, 0.1, 0.2)
GROUPS = ("DIA44", "outside_DIA44")


def compact(label):
    first, second = label.split(" - ")
    return first[-1] + second[-1]


def frozen_cases(path):
    contrasts = {}
    cases = {}
    for row in rows(path):
        case = row["pdc_case_id"]
        label = compact(row["contrast"])
        identifiers = (row["pdc_patient_id"], row["plex"], row["rna_patient_id"])
        require(cases.setdefault(case, identifiers) == identifiers, "Frozen identifiers vary within patient")
        key = (case, label)
        require(key not in contrasts, "Duplicate contrast in frozen Gao input")
        rna, cdap = float(row["RNA_D"]), float(row["protein_D"])
        require((sign(rna), sign(cdap)) == (int(row["RNA_sign"]), int(row["protein_sign"])),
                "Archived sign differs from frozen value")
        contrasts[key] = rna, cdap
    require(len(cases) == 156 and set(contrasts) == set(product(cases, CONTRASTS)),
            "Frozen Gao156 input is incomplete")
    for index in range(3):
        expected = 33 if index == 1 else 156
        require(len({identifiers[index] for identifiers in cases.values()}) == expected, "Unexpected case identity count")
    return cases, contrasts


def bridge_cases(path, cases):
    bridge = defaultdict(dict)
    for row in rows(path):
        case = row["pdc_case_id"]
        if case not in cases or row["status"] != "agrees_pdc_primary":
            continue
        patient, plex, _ = cases[case]
        require((row["pdc_patient"], row["plex"], row["pdc_tissue"]) ==
                (patient, plex, row["hu_tissue"]) and row["hu_patient"] == patient,
                "Hu mapping disagrees with the frozen identity")
        tissue = row["pdc_tissue"]
        require(tissue in ("T", "N") and tissue not in bridge[case], "Invalid or duplicate tissue row")
        bridge[case][tissue] = row["hu_sample"]
    samples = [sample for tissues in bridge.values() for sample in tissues.values()]
    require(len(samples) == len(set(samples)), "A MaxQuant column maps to multiple frozen cases")
    return bridge, set(samples)


def summarize(records, group, contrast, margin):
    subset = [record for record in records if record["group"] == group and record["contrast"] == contrast]
    cells = Counter()
    processed = 0
    protein_opposition = 0
    for row in subset:
        rna, cdap, maxquant = (row[key] for key in ("RNA", "CDAP", "MaxQuant"))
        eligible = margin == 0 or (abs(cdap) > margin and abs(maxquant) > margin)
        processed += eligible
        first = eligible and sign(rna) * sign(cdap) == -1
        second = eligible and sign(rna) * sign(maxquant) == -1
        cells[first, second] += 1
        protein_opposition += eligible and sign(cdap) * sign(maxquant) == -1
    total = len(subset)
    return {
        "group": group, "contrast": contrast, "protein_magnitude_margin": margin,
        "n_complete": total, "n_passing_protein_margin": processed,
        "RNA_CDAP_opposite": cells[True, False] + cells[True, True],
        "RNA_MaxQuant_opposite": cells[False, True] + cells[True, True],
        "CDAP_MaxQuant_opposite": protein_opposition,
        "opposite_with_CDAP_only": cells[True, False],
        "opposite_with_MaxQuant_only": cells[False, True],
        "opposite_with_both": cells[True, True], "opposite_with_neither": cells[False, False],
        "RNA_zero": sum(sign(row["RNA"]) == 0 for row in subset),
        "CDAP_zero": sum(sign(row["CDAP"]) == 0 for row in subset),
        "MaxQuant_zero": sum(sign(row["MaxQuant"]) == 0 for row in subset),
        "net_reduction_pp": 100 * (cells[True, False] - cells[False, True]) / total if total else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--protocol", required=True, type=Path)
    args = parser.parse_args()
    protocol_sha256 = sha(args.protocol)
    require(protocol_sha256 == "c5702e1325354d635f02b5ea55ebf6c5986931709ecceef773dca8b0e5c7f901",
            "Protocol does not match the pre-analysis seal")
    continuation = args.project / "continuation_outputs"
    deepening = continuation / "sdh_deepening_20261201"
    v30 = continuation / "manuscript_v30_editorial_integrity_20261201"
    frozen = v30 / "github-reproduction/inputs/analysis/gao156_contrasts.tsv"
    linked = v30 / "final/source_data/Table_S13_source_gene_values.tsv"
    bridge_path = deepening / "hu_bridge_final/hu_bridge_one_based_with_pdc_131_label.tsv"
    archive = deepening / "inputs/Hu_abundance_20220316.zip"
    previous = deepening / "hu_abundance_results/patient_contrasts.tsv"
    cases, contrasts = frozen_cases(frozen)
    candidates = {row["pdc_case_id"] for row in rows(linked)}
    dia = {row["pdc_case_id"] for row in rows(linked) if row["in_platform_44"] == "True"}
    additional = cases.keys() - dia
    require(len(candidates) == 46 and dia <= candidates <= cases.keys() and len(dia) == 44 and len(additional) == 112,
            "Frozen DIA/complement membership does not reconcile")
    bridge, samples = bridge_cases(bridge_path, cases)
    maxquant, matrix_rows, crc32 = read_maxquant(archive, samples)
    earlier = {(row["pdc_case_id"], row["contrast"]): row for row in rows(previous)}
    require(set(earlier) == set(product(dia, CONTRASTS)), "Previous DIA44 result inventory disagrees")

    case_records = []
    patient_records = []
    for case in sorted(cases):
        group = GROUPS[0] if case in dia else GROUPS[1]
        patient, plex, rna_id = cases[case]
        tissue_samples = bridge[case]
        missing_roles = sorted({"T", "N"} - tissue_samples.keys())
        values = {(tissue, gene): numeric(maxquant[gene][sample])
                  for tissue, sample in tissue_samples.items() for gene in GENES}
        missing_cells = sorted(f"{gene}:{tissue}" for (tissue, gene), value in values.items() if value is None)
        complete = not (missing_roles or missing_cells)
        case_records.append({
            "group": group, "pdc_case_id": case, "pdc_patient_id": patient, "rna_patient_id": rna_id,
            "plex": plex, "in_DIA46_candidate_list": case in candidates, "complete": complete,
            "missing_export_roles": ";".join(missing_roles), "missing_export_cells": ";".join(missing_cells),
            "MaxQuant_zero_cells": sum(value == 0 for value in values.values()),
        })
        if not complete:
            continue
        changes = {gene: values["T", gene] - values["N", gene] for gene in GENES}
        for label in CONTRASTS:
            rna, cdap = contrasts[case, label]
            a, b = label
            value = changes["SDH" + a] - changes["SDH" + b]
            if case in dia:
                expected = earlier[case, label]
                require(all(abs(found - float(expected[method])) <= 1e-12
                            for method, found in (("RNA", rna), ("CDAP", cdap), ("MaxQuant", value))),
                        "DIA44 RNA/CDAP/MaxQuant calculation does not match previous results")
            patient_records.append({
                "group": group, "pdc_case_id": case, "plex": plex, "contrast": label,
                "RNA": rna, "CDAP": cdap, "MaxQuant": value,
            })
    outputs = [summarize(patient_records, group, contrast, margin)
               for group, contrast, margin in product(GROUPS, CONTRASTS, MARGINS)]
    require(sum(row["complete"] for row in case_records if row["group"] == "DIA44") == 44,
            "Previously complete DIA44 members did not all reconcile")
    receipt = {
        "protocol_sha256": protocol_sha256,
        "inputs_sha256": {p.name: sha(p) for p in (frozen, linked, bridge_path, archive, previous)},
        "matrix_rows_verified": matrix_rows, "matrix_member_crc32": f"{crc32:08x}",
        "DIA44_plexes": len({cases[case][1] for case in dia}),
        "additional_plexes": len({cases[case][1] for case in additional}),
        "shared_plexes": len({cases[case][1] for case in dia} & {cases[case][1] for case in additional}),
        "additional_cases_in_DIA46_candidates": len(additional & candidates),
        "focal": [row for row in outputs if row["contrast"] == "CD"],
        "scope": "Disjoint patient selections within one recruitment cohort; processed export comparison",
    }
    args.output.mkdir(parents=True, exist_ok=True)
    save_tsv(args.output / "Table_S16_same_TMT_source_summaries.tsv", outputs)
    save_tsv(args.output / "Table_S17_same_TMT_patient_contrasts.tsv", patient_records)
    save_tsv(args.output / "Table_S18_same_TMT_case_coverage.tsv", case_records)
    (args.output / "extension_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()

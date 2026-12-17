"""Recover relative gene-gap order from the complete six-contrast series."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median

from compare_sources import digest, read_tsv, require, write_tsv


GENES = tuple("ABCD")
ORIENTATIONS = {"CA", "CB", "CD", "AB", "AD", "BD"}
TOLERANCE = 1e-12


def assign(groups, group, case, contrast, value):
    row = groups[group, case]
    require(contrast not in row, "Repeated patient contrast")
    row[contrast] = value


def gap_values(rows):
    require(rows.keys() == ORIENTATIONS, "Incomplete six contrasts")
    gaps = {gene: rows[gene + "D"] for gene in "ABC"} | {"D": 0.0}
    require(all(abs(rows[a + b] - (gaps[a] - gaps[b])) <= 1e-10
                for a, b in ORIENTATIONS), "Gene-gap triangle failed")
    return gaps


def isolated_extreme(gaps, low):
    extreme = min(gaps.values()) if low else max(gaps.values())
    genes = [gene for gene, value in gaps.items() if abs(value - extreme) <= TOLERANCE]
    return genes[0] if len(genes) == 1 else "tie"


def build(project, protocol, output):
    seal = protocol.with_suffix(".sha256").read_text(encoding="utf-8").strip()
    require(digest(protocol) == seal, "Gap protocol differs from its seal")
    data = project / "continuation_outputs/manuscript_v31_same_TMT_extension_20261201/final/source_data"
    inputs = {
        "tmt": data / "Table_S17_same_TMT_patient_contrasts.tsv",
        "dia": data / "Table_S6B_six_pair_gap_values.tsv",
        "link": data / "Table_S13_source_gene_values.tsv",
    }
    groups = defaultdict(dict)
    tmt_44 = set()
    for row in read_tsv(inputs["tmt"]):
        case = row["pdc_case_id"]
        group = row["group"]
        assign(groups, f"MaxQuant_minus_CDAP_{group}", case, row["contrast"],
               float(row["MaxQuant"]) - float(row["CDAP"]))
        if group == "DIA44":
            tmt_44.add(case)

    case_map = {}
    for row in read_tsv(inputs["link"]):
        if row["in_platform_44"] == "True":
            patient, case = row["rna_patient_id"], row["pdc_case_id"]
            require(case_map.setdefault(patient, case) == case, "Gao IDs do not agree")
    require(len(case_map) == 44 and set(case_map.values()) == tmt_44, "DIA and TMT comparators differ")
    for row in read_tsv(inputs["dia"]):
        first, second = row["contrast"].split("-")
        assign(groups, "DIA_minus_CDAP_DIA44", case_map[row["patient"]],
               first[-1] + second[-1], float(row["source_pair_gap"]))

    quantities = defaultdict(list)
    for (group, case), rows in sorted(groups.items()):
        gaps = gap_values(rows)
        quantities[group].append((isolated_extreme(gaps, True), isolated_extreme(gaps, False), gaps))
    require({group: len(values) for group, values in quantities.items()} == {
        "DIA_minus_CDAP_DIA44": 44, "MaxQuant_minus_CDAP_DIA44": 44, "MaxQuant_minus_CDAP_outside_DIA44": 108,
    }, "One population changed")

    summary = []
    for group, values in quantities.items():
        for gene in GENES:
            residual = [gaps[gene] - median(gaps[other] for other in GENES if other != gene)
                        for _, _, gaps in values]
            summary.append({
                "comparison_group": group, "gene": "SDH" + gene, "n": len(values),
                "strictly_lowest": sum(low == gene for low, _, _ in values),
                "strictly_highest": sum(high == gene for _, high, _ in values),
                "lowest_ties_in_group": sum(low == "tie" for low, _, _ in values),
                "highest_ties_in_group": sum(high == "tie" for _, high, _ in values),
                "gap_minus_median_other_three_negative": sum(value < -TOLERANCE for value in residual),
                "gap_minus_median_other_three_median": median(residual),
            })
    require(next(row for row in summary if (row["comparison_group"], row["gene"]) ==
                 ("DIA_minus_CDAP_DIA44", "SDHD"))["strictly_lowest"] == 34, "DIA SDHD anchor does not reconcile")
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "relative_gap_order.tsv", summary)
    receipt = {
        "protocol_sha256": seal, "input_sha256": {key: digest(path) for key, path in inputs.items()},
        "checked_gene_gap_triangles": len(groups),
        "endpoint": "Rank of each gene's cross-source gap; no absolute gap needed",
    }
    (output / "relative_gap_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "protocol", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    build(args.project, args.protocol, args.output)


if __name__ == "__main__":
    main()

"""Transfer the fixed liver01 reporter estimator to a source-qualified discordant plex."""

import argparse
from collections import Counter
import json
from pathlib import Path

from reporter_core import (
    CHANNELS,
    GENES,
    checksum,
    ledger,
    load_cases,
    load_matrix,
    load_psm,
    log_contrast,
    protein_map,
    require,
    rows,
    save,
    selection,
    sign,
    summarize,
    tissue_effect,
)


PROTOCOL_SHA256 = "b49f73e3441f9f3b095f5d6a0701af9bb4153dcf748ca59c5a08063a9c44491c"
FOCAL = ("SDHC", "SDHD")


def no_sequence_checks(records, expected, bridge, stage_results):
    chosen, _, _ = selection(records, corrected=True, purity=0, collapse=True)
    original = {row["case"]: row for row in stage_results
                if row["branch"] == "nnls_ion_clipped" and row["contrast"] == "CD"}
    results = []
    for case, pairing in sorted(bridge.items()):
        tumour, adjacent = (CHANNELS.index(pairing[role]["channel"]) for role in ("T", "N"))
        effects = {}
        kept = {}
        for gene in FOCAL:
            filtered = tissue_effect(chosen, gene, tumour, adjacent, "corrected", True)
            effect, _, _, _, t_rows, n_rows = filtered
            effects[gene] = effect
            kept[gene] = {row["sequence"] for row in t_rows + n_rows}
        baseline = log_contrast(effects, "CD")
        require(baseline == original[case]["reconstructed"], "Focal branch does not reconcile")
        for gene in FOCAL:
            for omitted in sorted(kept[gene]):
                unchanged = [row for row in chosen if row["sequence"] != omitted]
                effect, common, *_ = tissue_effect(unchanged, gene, tumour, adjacent, "corrected", True)
                amended = log_contrast({**effects, gene: effect}, "CD")
                cdap = float(expected[case]["CD"]["CDAP"])
                hu = float(expected[case]["CD"]["MaxQuant"])
                results.append({
                    "case": case, "removed_gene": gene, "removed_sequence": omitted,
                    "retained_two_tissue_sequences": len(common), "baseline_C_D": baseline,
                    "without_sequence_C_D": amended,
                    "shift_from_baseline": amended - baseline if amended is not None and baseline is not None else None,
                    "sign": sign(amended), "original_CDAP_sign": sign(cdap), "original_MaxQuant_sign": sign(hu),
                    "original_workflow_signs_opposed": sign(cdap) * sign(hu) == -1,
                })
    return results


def by_case_flags(expected):
    flags = {}
    for case, contrasts in sorted(expected.items()):
        cdap = sign(float(contrasts["CD"]["CDAP"]))
        hu = sign(float(contrasts["CD"]["MaxQuant"]))
        flags[case] = {
            "group": contrasts["CD"]["group"], "CDAP_sign": cdap, "MaxQuant_sign": hu,
            "known_opposed": cdap * hu == -1,
            "known_same_nonzero": cdap == hu and cdap != 0,
        }
    require(any(flag["known_opposed"] for flag in flags.values()) and
            any(flag["known_same_nonzero"] for flag in flags.values()),
            "Plex does not have both required types of case")
    return flags


def verify_selection(path, plex, flags, inventory):
    seal = path.with_suffix(".sha256").read_text(encoding="utf-8").strip()
    require(checksum(path) == seal, "Plex selection differs from its seal")
    plan = json.loads(path.read_text(encoding="utf-8"))
    counts = plan["eligible_plex_counts"]
    require(plex == plan["selected_plex"] == min(counts, key=lambda name: (-counts[name], name)),
            "Chosen plex does not match the pre-retrieval availability rank")
    previous_flags = {row["pdc_case_id"]: row["CDAP_Hu_strict_sign_opposition"]
                      for row in plan["frozen_case_flags"]}
    require(previous_flags == {case: row["known_opposed"] for case, row in flags.items()},
            "Plex patient flags disagree with the pre-retrieval seal")
    expected = {(row["file_name"], row["file_id"], row["bytes"], row["md5"]) for row in plan["fractions"]}
    inventory_rows = list(rows(inventory))
    observed = {(row["file_name"], row["file_id"], int(row["official_bytes"]), row["official_md5"])
                for row in inventory_rows}
    require(len(expected) == 48 and len(inventory_rows) == 48 and expected == observed,
            "The complete verified inventory does not match the frozen official files")
    qualified = sum(row["pass"] == "True" for row in inventory_rows)
    require(qualified == 48, f"Only {qualified}/48 official PSM files qualify; reconstruction requires all 48")


def build(project, plex, inventory, protocol, eligibility, output):
    require(checksum(protocol) == PROTOCOL_SHA256, "Protocol does not match its seal")
    require(not output.exists() or not any(output.iterdir()), "Choose an empty output directory")
    continuation = project / "continuation_outputs"
    qc = project / "outputs/sdh-hcc-relative-v02/protein_qc_public_v14"
    converter = continuation / (
        "20261020_completion/reviewed_v22_package/validation_extension_v18_20261010/"
        "protein_requantification/current_converter_audit"
    )
    inputs = {
        "PSM_inventory": inventory, "plex_selection": eligibility,
        "peptide_map": qc / "public_reports/Zhou_Liver_Cancer_Proteome.peptides.tsv",
        "sample_design": qc / "public_reports/Zhou_Liver_Cancer_Proteome.sample.txt",
        "bridge": qc / "patient_channel_bridge.tsv",
        "published_TMT11": qc / "public_reports/Zhou_Liver_Cancer_Proteome.tmt11.tsv",
        "v31": continuation / "manuscript_v31_same_TMT_extension_20261201/final/source_data/Table_S17_same_TMT_patient_contrasts.tsv",
        "converter_receipt": converter / "current_coefficient_contract_audit.json",
    }
    expected, bridge, published, design = load_cases(
        inputs["bridge"], inputs["sample_design"], inputs["v31"], inputs["published_TMT11"], plex,
    )
    flags = by_case_flags(expected)
    verify_selection(eligibility, plex, flags, inventory)
    inputs["lot_matrix"] = converter / (design["LabelReagent"].replace("+", "_") + "_current_matrix.tsv")
    matrix = load_matrix(inputs["lot_matrix"], inputs["converter_receipt"])
    records, files = load_psm(inputs["PSM_inventory"], protein_map(inputs["peptide_map"]), matrix, plex)
    contrasts, channels, selections = summarize(records, expected, bridge, published)
    def labelled(row):
        return {**row, "original_workflow_signs_opposed": flags[row["case"]]["known_opposed"]}

    leave_out = no_sequence_checks(records, expected, bridge, contrasts)
    output.mkdir(parents=True, exist_ok=True)
    save(output / "validated_fraction_inventory.tsv", files)
    save(output / "target_reporter_ledger.tsv", ledger(records))
    save(output / "stage_channel_coverage.tsv", channels)
    save(output / "stage_selections.tsv", selections)
    save(output / "stage_contrasts.tsv", map(labelled, contrasts))
    if leave_out:
        save(output / "focal_leave_one_sequence_out.tsv", leave_out)
    receipt = {
        "plex": plex, "protocol_sha256": PROTOCOL_SHA256,
        "input_sha256": {name: checksum(path) for name, path in inputs.items()},
        "official_PSM_fractions": len(files), "PSM_bytes": sum(row["bytes"] for row in files),
        "PSM_rows": sum(row["psm_rows_read"] for row in files), "lot": design["LabelReagent"],
        "cases": flags, "target_records": {gene: sum(gene in record["genes"] for record in records) for gene in GENES},
        "focal_stages": [labelled(row) for row in contrasts if row["contrast"] == "CD"],
        "leave_one_sequence_out": dict(Counter(row["removed_gene"] for row in leave_out)),
        "scope": "Transfer of the fixed CDAP-side reporter estimator, no Hu contributor or raw search replay",
    }
    (output / "reporter_reconstruction_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plex", required=True)
    for name in ("project", "inventory", "protocol", "eligibility", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    build(args.project, args.plex, args.inventory, args.protocol, args.eligibility, args.output)


if __name__ == "__main__":
    main()

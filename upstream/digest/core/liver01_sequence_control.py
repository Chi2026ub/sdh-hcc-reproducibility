"""Reproduce the liver01 baseline before perturbing individual SDHC/SDHD sequences."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import reporter_core as core
from run_discordant_plex import no_sequence_checks


def compare_archive(current, previous):
    lookup = {(row["branch"], row["case"], row["contrast"]): row for row in previous}
    core.require(len(current) == len(lookup) == 168, "Incomplete liver01 baseline")
    for row in current:
        archived = lookup[row["branch"], row["case"], row["contrast"]]
        expected = str(row["reconstructed"]) if row["reconstructed"] is not None else ""
        core.require(archived["reconstructed"] == expected and
                     archived["reconstructed_sign"] == str(row["reconstructed_sign"]),
                     "Transferred estimator differs from the earlier liver01 baseline")


def summarize(omissions):
    grouped = defaultdict(list)
    for row in omissions:
        grouped[row["case"], row["removed_gene"]].append(row)
    summary = []
    for (case, gene), rows in sorted(grouped.items()):
        values = [row for row in rows if row["without_sequence_C_D"] is not None]
        shifts = [abs(row["shift_from_baseline"]) for row in values]
        summary.append({
            "case": case, "deleted_gene": gene, "n_omissions": len(rows), "n_with_sufficient_evidence": len(values),
            "n_strict_reversals": sum(core.sign(row["baseline_C_D"]) * row["sign"] == -1 for row in values),
            "max_abs_shift": max(shifts) if shifts else None,
            "min_C_D": min(row["without_sequence_C_D"] for row in values) if values else None,
            "max_C_D": max(row["without_sequence_C_D"] for row in values) if values else None,
        })
    return summary


def load_control(project, protocol):
    seal = protocol.with_suffix(".sha256").read_text(encoding="utf-8").strip()
    core.require(core.checksum(protocol) == seal, "Control protocol failed its seal")
    parent = project / "continuation_outputs"
    qc = project / "outputs/sdh-hcc-relative-v02/protein_qc_public_v14"
    reports = qc / "public_reports"
    converter = parent / (
        "20261020_completion/reviewed_v22_package/validation_extension_v18_20261010/"
        "protein_requantification/current_converter_audit"
    )
    inputs = {
        "inventory": parent / "sdh_processing_specificity_20261202/unshared/liver01_PSM_local_receipt.tsv",
        "peptide_map": reports / "Zhou_Liver_Cancer_Proteome.peptides.tsv",
        "sample_design": reports / "Zhou_Liver_Cancer_Proteome.sample.txt",
        "bridge": qc / "patient_channel_bridge.tsv",
        "published": reports / "Zhou_Liver_Cancer_Proteome.tmt11.tsv",
        "v31": parent / "manuscript_v31_same_TMT_extension_20261201/final/source_data/Table_S17_same_TMT_patient_contrasts.tsv",
        "archived_baseline": parent / "sdh_kirc_and_reporter_reconstruction_20261202/plex/results/stage_contrasts.tsv",
        "matrix": converter / "RK239879_SG253828_current_matrix.tsv",
        "matrix_receipt": converter / "current_coefficient_contract_audit.json",
    }
    expected, bridge, archive, _ = core.load_cases(
        inputs["bridge"], inputs["sample_design"], inputs["v31"], inputs["published"], "liver01",
    )
    core.require(len(bridge) == 4, "Unexpected stable control roster")
    matrix = core.load_matrix(inputs["matrix"], inputs["matrix_receipt"])
    records, fractions = core.load_psm(inputs["inventory"], core.protein_map(inputs["peptide_map"]), matrix, "liver01")
    contrasts, _, _ = core.summarize(records, expected, bridge, archive)
    compare_archive(contrasts, core.rows(inputs["archived_baseline"]))
    return inputs, seal, records, fractions, expected, bridge, contrasts


def run(project, protocol, output):
    inputs, seal, records, fractions, expected, bridge, contrasts = load_control(project, protocol)
    omissions = no_sequence_checks(records, expected, bridge, contrasts)
    summary = summarize(omissions)
    output.mkdir(parents=True, exist_ok=True)
    core.save(output / "liver01_sequence_omissions.tsv", omissions)
    core.save(output / "liver01_sequence_omission_summary.tsv", summary)
    receipt = {
        "protocol_sha256": seal, "input_sha256": {name: core.checksum(path) for name, path in inputs.items()},
        "fractions": len(fractions), "archived_baseline_values_reconciled": len(contrasts),
        "n_omissions": len(omissions),
        "n_with_sufficient_evidence": sum(row["n_with_sufficient_evidence"] for row in summary),
        "n_strict_reversals": sum(row["n_strict_reversals"] for row in summary),
        "max_abs_shift": max(row["max_abs_shift"] for row in summary if row["max_abs_shift"] is not None),
        "scope": "Sensitivity of the concordant liver01 control and a fixed selected-ion estimate",
    }
    (output / "liver01_sequence_control_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "protocol", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    run(args.project, args.protocol, args.output)


if __name__ == "__main__":
    main()

"""Independently replay the fixed-ion restriction from the archived reporter ledger."""

import argparse
import csv
import hashlib
import json
from math import isclose, log2
from pathlib import Path
import re
from statistics import mean, pstdev

import numpy as np
from scipy.optimize import nnls


EXPECTED = {"P31040": "SDHA", "P21912": "SDHB", "Q99643": "SDHC", "O14521": "SDHD"}
RESTRICTED = {"unrestricted": set(), "restrict_SDHC": {"SDHC"},
              "restrict_SDHD": {"SDHD"}, "restrict_all": set(EXPECTED.values())}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def digest(path):
    library = {}
    with path.open(encoding="utf-8") as stream:
        entries = stream.read().split("\n>")
    for entry in entries:
        parts = entry.splitlines()
        if not parts:
            continue
        header = parts[0].lstrip(">")
        if not header.startswith("sp|"):
            continue
        accession = header.split("|")[1]
        if accession not in EXPECTED:
            continue
        sequence = "".join(parts[1:])
        fragments = re.split(r"(?<=[KR])(?!P)", sequence)
        fragments = [fragment for fragment in fragments if fragment]
        peptides = {"".join(fragments[i:i + n]) for n in (1, 2, 3) for i in range(len(fragments) - n + 1)}
        library[EXPECTED[accession]] = {sequence for sequence in peptides if 7 <= len(sequence) <= 30}
    check(library.keys() == set(EXPECTED.values()), "Incomplete canonical digest")
    return library


def read_selected(ledger_file, selection_file, matrix_file):
    branch, = [row for row in tsv(selection_file) if row["branch"] == "nnls_ion_clipped"]
    keyset = set(branch["selected_scan_keys"].split(";"))
    rows = tsv(matrix_file)
    channels = list(rows[0])[1:]
    coeff = np.array([[float(row[channel]) for channel in channels] for row in rows])
    check(channels[0] == "126C" and len(channels) == len(rows) == 11, "Invalid archive isotope matrix")
    chosen = []
    for row in tsv(ledger_file):
        key = row["file"] + ":" + row["scan"]
        if key not in keyset:
            continue
        intensities = np.array([float(row["reporter_" + channel].split("/")[0]) for channel in channels])
        adjusted = nnls(coeff, intensities)[0]
        adjusted[np.logical_or(adjusted < adjusted.max() / 1024, intensities <= 0)] = 0
        residual = coeff @ adjusted - intensities
        check((residual < 0.05 * intensities.max()).all() and np.linalg.norm(residual) < 0.10 * intensities.sum(),
              "The previously selected precursor fails the purity correction gate")
        chosen.append((key, row["genes"], row["sequence"], dict(zip(channels, adjusted, strict=True))))
    check(len(chosen) == len(keyset) == int(branch["after_selection"]), "Archived fixed ion ledger is not one-to-one")
    return chosen


def clipped(subset, channel):
    valid = [(seq, log2(values[channel] / values["126C"])) for _, _, seq, values in subset
             if values["126C"] > 0 and values[channel] > 0]
    if not valid:
        return None, 0, []
    effects = [effect for _, effect in valid]
    centre, scale = mean(effects), pstdev(effects)
    kept = [(seq, effect) for seq, effect in valid if abs(effect - centre) <= 2 * scale]
    return mean(effect for _, effect in kept), len(valid), [seq for seq, _ in kept]


def number(field):
    return float(field) if field else None


def equals(estimate, field):
    expected = number(field)
    if estimate is None or expected is None:
        return estimate is expected
    return isclose(estimate, expected, abs_tol=1e-12, rel_tol=0)


def sign(estimate):
    return "" if estimate is None else str(int(estimate > 1e-12) - int(estimate < -1e-12))


def run(project, output):
    archive = project / "continuation_outputs"
    source = archive / "sdh_kirc_and_reporter_reconstruction_20261202/plex/results"
    fasta = archive / ("sdh_library_and_fraction_followup_20261204/basel_library/"
                       "uniprotkb_reviewed_true_AND_model_organ_2025_08_16.fasta")
    matrix = archive / ("20261020_completion/reviewed_v22_package/validation_extension_v18_20261010/"
                        "protein_requantification/current_converter_audit/RK239879_SG253828_current_matrix.tsv")
    ledger, selection = source / "target_reporter_ledger.tsv", source / "stage_selections.tsv"
    old_coverage = [row for row in tsv(source / "stage_channel_coverage.tsv") if row["branch"] == "nnls_ion_clipped"]
    old = {(row["case"], row["gene"]): row for row in old_coverage}
    chosen = read_selected(ledger, selection, matrix)
    valid = digest(fasta)
    evidence = tsv(output / "gene_evidence.tsv")
    measured = {}
    for row in evidence:
        branch, case, gene = row["branch"], row["case"], row["gene"]
        original = old[case, gene]
        subset = [item for item in chosen if item[1] == gene and (gene not in RESTRICTED[branch] or item[2] in valid[gene])]
        t, before_t, keep_t = clipped(subset, original["tumour_channel"])
        n, before_n, keep_n = clipped(subset, original["adjacent_channel"])
        common = sorted(set(keep_t) & set(keep_n))
        check(";".join(common) == row["common_sequences"] and len(common) == int(row["common_count"]) and
              (len(keep_t), len(keep_n), before_t, before_n) == tuple(int(row[key]) for key in
                  ("after_clip_t", "after_clip_n", "before_clip_t", "before_clip_n")), "Sequence coverage differs")
        expected = t - n if len(common) >= 2 else None
        check(equals(expected, row["effect_log2"]), "Direct reporter recalculation differs")
        if branch == "unrestricted":
            check(equals(expected, original["gene_log2_change_uncentred"]), "Ledger baseline disagrees with archive")
        measured[branch, case, gene] = expected
    check(len(measured) == len(evidence) == 64, "Expected four branches of four genes in four cases")

    peptide_rows = tsv(output / "peptide_classification.tsv")
    check(all((row["sequence"] in valid[row["gene"]]) == (row["fully_tryptic_eligible"] == "True")
              for row in peptide_rows), "Independent digest disagrees on a precursor's sequence eligibility")
    contrast_rows = tsv(output / "contrasts.tsv")
    seen = set()
    for row in contrast_rows:
        branch, case, pair = row["branch"], row["case"], row["contrast"]
        left_gene, right_gene = ("SDH" + letter for letter in pair)
        a, b = measured[branch, case, left_gene], measured[branch, case, right_gene]
        before = measured["unrestricted", case, left_gene] - measured["unrestricted", case, right_gene]
        after = None if a is None or b is None else a - b
        shift = None if after is None else after - before
        reversed_sign = "" if after is None else str(int(sign(before)) * int(sign(after)) == -1)
        check(equals(before, row["baseline_log2"]) and equals(after, row["restricted_log2"]) and
              equals(shift, row["shift_log2"]) and sign(after) == row["restricted_sign"] and
              reversed_sign == row["strict_sign_reversal"], "A contrast fails the independent calculation")
        seen.add((branch, case, pair))
    check(len(seen) == len(contrast_rows) == 96, "Expected six contrasts for each branch and case")
    verification = {"ledger_sha256": hashlib.sha256(ledger.read_bytes()).hexdigest(), "ledger_ion_winners": len(chosen),
                    "gene_rows_checked": len(evidence), "digestion_labels_checked": len(peptide_rows),
                    "contrast_rows_checked": len(contrast_rows), "status": "PASS"}
    (output / "validation_receipt.json").write_text(json.dumps(verification, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.project, args.output)

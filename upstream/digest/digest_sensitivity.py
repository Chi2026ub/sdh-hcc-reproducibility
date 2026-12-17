"""Apply one fixed digestion rule to the archived liver01 TMT reporter inputs."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import sys


ACCESSIONS = {"P31040": "SDHA", "P21912": "SDHB", "Q99643": "SDHC", "O14521": "SDHD"}
SUBSETS = {
    "unrestricted": (),
    "restrict_SDHC": ("SDHC",),
    "restrict_SDHD": ("SDHD",),
    "restrict_all": tuple(ACCESSIONS.values()),
}
PRIMARY = "nnls_ion_clipped"
FASTA_FILE = "uniprotkb_reviewed_true_AND_model_organ_2025_08_16.fasta"
FASTA_HEADER = re.compile(r"^>sp\|([^|]+)\|.*\bOX=9606\b.*\bGN=(SDH[ABCD])\b")


def canonical_sequences(path):
    lines = {}
    current = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(">"):
                header = FASTA_HEADER.match(line)
                current = None
                if header and ACCESSIONS.get(header[1]) == header[2]:
                    current = header[2]
                    if current in lines:
                        raise ValueError(f"Repeated canonical sequence {current}")
                    lines[current] = []
            elif current is not None:
                lines[current].append(line.strip())
    if set(lines) != set(ACCESSIONS.values()):
        raise ValueError("Some expected canonical human sequences are absent")
    return {gene: "".join(parts) for gene, parts in lines.items()}


def cut_after(sequence):
    internal = [i for i in range(1, len(sequence)) if sequence[i - 1] in "KR" and sequence[i] != "P"]
    return {0, len(sequence), *internal}


def classify(sequence, peptide):
    cuts = cut_after(sequence)
    starts, starts_tryptic = [], []
    start = sequence.find(peptide)
    while start >= 0:
        end = start + len(peptide)
        starts.append(start + 1)
        if start in cuts and end in cuts and sum(start < cut < end for cut in cuts) <= 2:
            starts_tryptic.append(start + 1)
        start = sequence.find(peptide, start + 1)
    eligible = 7 <= len(peptide) <= 30 and bool(starts_tryptic)
    return eligible, starts, starts_tryptic


def classify_rows(core, selected, sequences, prior_diagnostic):
    counts = defaultdict(int)
    metadata = {}
    for row in selected:
        gene, = row["genes"]
        key = gene, row["sequence"]
        counts[key] += 1
        if key not in metadata:
            metadata[key] = classify(sequences[gene], row["sequence"])
    archived = {(row["gene"], row["sequence"]): bool(row["fully_tryptic_missed_cleavages"])
                for row in core.rows(prior_diagnostic) if row["seen_in_liver01"] == "True"}
    core.require(bool(archived), "The independent archived sequence audit is empty")
    core.require(all(key in metadata and metadata[key][0] == ok for key, ok in archived.items()),
                 "A focal baseline sequence disagrees with the archived digestion classification")
    mapping = []
    for (gene, peptide), (eligible, starts, tryptic) in sorted(metadata.items()):
        mapping.append({"gene": gene, "sequence": peptide, "ion_winners": counts[gene, peptide],
                        "canonical_occurrences_1based": ",".join(map(str, starts)),
                        "rule_boundary_occurrences_1based": ",".join(map(str, tryptic)),
                        "fully_tryptic_eligible": eligible})
    return metadata, mapping, len(archived)


def gene_effects(core, chosen, bridge, label):
    effects, evidence = {}, []
    for case, pairing in sorted(bridge.items()):
        t, n = (core.CHANNELS.index(pairing[tissue]["channel"]) for tissue in ("T", "N"))
        for gene in core.GENES:
            result, common, n_t, n_n, kept_t, kept_n = core.tissue_effect(chosen, gene, t, n, "corrected", True)
            evidence.append({"branch": label, "case": case, "gene": gene, "restricted": gene in SUBSETS[label],
                             "effect_log2": result, "common_count": len(common),
                             "common_sequences": ";".join(sorted(common)), "before_clip_t": n_t, "before_clip_n": n_n,
                             "after_clip_t": len(kept_t), "after_clip_n": len(kept_n)})
            effects[case, gene] = result
    return effects, evidence


def run(project, protocol, output):
    parent = project / "continuation_outputs"
    old = Path(__file__).resolve().parent / "core"
    library = parent / "sdh_library_and_fraction_followup_20261204/basel_library"
    fasta = library / FASTA_FILE
    prior_diagnostic = library / "results/sequence_diagnostic.tsv"
    sys.path.insert(0, str(old))
    import reporter_core as core
    from liver01_sequence_control import load_control

    seal = core.checksum(protocol)
    core.require(seal == protocol.with_suffix(".sha256").read_text(encoding="ascii").strip(), "Protocol seal failed")
    source_receipt = json.loads((library / "results/receipt.json").read_text(encoding="utf-8"))
    core.require(core.checksum(fasta) == source_receipt["inputs_sha256"][FASTA_FILE], "Canonical FASTA changed")
    sequences = canonical_sequences(fasta)
    inputs, prior_seal, records, fractions, _, bridge, baseline_rows = load_control(
        project, old / "liver01_sequence_control_protocol.md",
    )
    baseline = {(row["case"], row["contrast"]): row["reconstructed"]
                for row in baseline_rows if row["branch"] == PRIMARY}
    core.require(len(fractions) == 48 and len(bridge) == 4 and len(baseline) == 24, "Incomplete baseline archive")
    selected, *_ = core.selection(records, corrected=True, purity=0, collapse=True)
    classes, peptide_rows, checked = classify_rows(core, selected, sequences, prior_diagnostic)
    contrasts, support, branch_summary = [], [], []
    for label, restricted in SUBSETS.items():
        chosen = [row for row in selected if row["genes"][0] not in restricted
                  or classes[row["genes"][0], row["sequence"]][0]]
        effects, evidence = gene_effects(core, chosen, bridge, label)
        coverage = {(row["case"], row["gene"]): row["common_count"] for row in evidence}
        support.extend(evidence)
        branch_summary.append({"branch": label, "restricted_genes": ",".join(restricted), "ions": len(chosen)})
        for case in sorted(bridge):
            quantities = {gene: effects[case, gene] for gene in core.GENES}
            for pair in core.CONTRASTS:
                name = "SDH" + pair[0], "SDH" + pair[1]
                old_value = baseline[case, pair]
                new_value = core.log_contrast(quantities, pair)
                if label == "unrestricted":
                    core.require(old_value == new_value, "Recomputed unrestricted contrast differs from the archive")
                contrasts.append({"branch": label, "case": case, "contrast": pair,
                                  "baseline_log2": old_value, "restricted_log2": new_value,
                                  "shift_log2": None if new_value is None else new_value - old_value,
                                  "baseline_sign": core.sign(old_value), "restricted_sign": core.sign(new_value),
                                  "strict_sign_reversal": None if new_value is None else core.sign(old_value) * core.sign(new_value) == -1,
                                  "left_common_count": coverage[case, name[0]], "right_common_count": coverage[case, name[1]]})
    output.mkdir(parents=True, exist_ok=False)
    core.save(output / "contrasts.tsv", contrasts)
    core.save(output / "gene_evidence.tsv", support)
    core.save(output / "peptide_classification.tsv", peptide_rows)
    core.save(output / "branch_ion_counts.tsv", branch_summary)
    receipt = {"protocol_sha256": seal, "prior_control_protocol_sha256": prior_seal, "verified_psm_files": len(fractions),
               "verified_earlier_baseline_values": len(baseline_rows), "verified_primary_baselines": len(baseline),
               "checked_archived_Basel_sequence_classifications": checked,
               "input_sha256": {name: core.checksum(path) for name, path in {
                   **inputs, "canonical_fasta": fasta, "previous_sequence_diagnostic": prior_diagnostic,
                   "reporter_core": old / "reporter_core.py", "control_loader": old / "liver01_sequence_control.py",
               }.items()}}
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "protocol", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.project, args.protocol, args.output)

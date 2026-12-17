"""Place the SDHC–SDHD RNA–protein result in a frozen mitochondrial panel."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import statistics
import zipfile


TARGET = ("SDHC", "SDHD")
SDH = {"SDHA", "SDHB", *TARGET}
TOLERANCE = 1e-12
MARGINS = (0, 0.1, 0.2)
TIERS = ("MitoCarta", "MitoCarta_same_compartment")
SOURCES = ("RNA", "TMT", "DIA_final_PG")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    open_text = gzip.open if path.suffix == ".gz" else open
    with open_text(path, "rt", encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def same_number(first, second):
    return math.isclose(first, second, rel_tol=1e-12, abs_tol=1e-10)


def eligible(row):
    return row["in_platform_44"] == "True"


def link_patients(path):
    samples = {}
    for row in read_tsv(path):
        if row["modality"] != "RNA" or not eligible(row):
            continue
        key = (row["rna_patient_id"], row["tissue"])
        name = row["source_sample_id"]
        require(samples.setdefault(key, name) == name, f"Inconsistent source sample for {key}")
    patients = sorted({patient for patient, _ in samples})
    require(len(patients) == 44 and set(samples) == {(p, tissue) for p in patients for tissue in ("T", "N")},
            "The complete 44-patient tumour/adjacent source map is required")
    require(len(set(samples.values())) == 88, "RNA sample reuse in the patient map")
    return samples, patients


def control_pairs(roster_path, configuration_path):
    roster = defaultdict(set)
    for row in read_tsv(roster_path):
        if row["selected"] == "True":
            roster[row["tier"], row["target"]].add(row["control"])
    result = []
    seen = set()
    for tier in TIERS:
        result.append((tier, "target", *TARGET))
        for row in read_tsv(configuration_path):
            if (row["tier"] != tier or row["contrast"] != "SDHC-SDHD"
                    or row["kind"] != "control" or float(row["tau"]) != 0):
                continue
            first, second = row["gene1"], row["gene2"]
            if first == second or first in SDH or second in SDH:
                continue
            require(first in roster[tier, TARGET[0]] and second in roster[tier, TARGET[1]],
                    f"Control pair {(first, second)} not in frozen {tier} roster")
            key = (tier, first, second)
            require(key not in seen, f"Duplicate control configuration: {key}")
            seen.add(key)
            result.append((tier, "control", first, second))
    require(Counter(tier for tier, kind, *_ in result if kind == "control")
            == dict(zip(TIERS, (22, 21), strict=True)), "Frozen pair counts differ")
    return result


def load_rna(path, genes, samples, patients):
    changes = {}
    entrez_ids = {}
    with zipfile.ZipFile(path) as archive:
        members = archive.namelist()
        require(len(members) == 1, "Expected one expression matrix in original HCCDB25 ZIP")
        with archive.open(members[0]) as binary, io.TextIOWrapper(binary, encoding="utf-8-sig") as stream:
            reader = csv.reader(stream, delimiter="\t")
            header = next(reader)
            require(header[:2] == ["Entrez_ID", "Symbol"], "Unexpected original RNA fields")
            require(len(header) == len(set(header)), "Duplicate RNA column names")
            columns = {key: header.index(sample) for key, sample in samples.items()}
            for cells in reader:
                entrez_id, gene = cells[:2]
                if gene not in genes:
                    continue
                require(gene not in entrez_ids, f"Ambiguous RNA symbol: {gene}")
                entrez_ids[gene] = entrez_id
                for patient in patients:
                    tokens = [cells[columns[patient, tissue]] for tissue in ("T", "N")]
                    if any(token.strip() in {"", "NA", "NaN"} for token in tokens):
                        continue
                    tumour, adjacent = map(float, tokens)
                    if math.isfinite(tumour) and math.isfinite(adjacent):
                        changes[gene, patient] = tumour - adjacent
    require(set(entrez_ids) == genes, f"Missing RNA symbols: {sorted(genes - entrez_ids.keys())}")
    require(len(set(entrez_ids.values())) == len(genes), "Selected RNA rows share an Entrez ID")
    return changes, entrez_ids


def load_protein(path, genes, patients):
    changes = {}
    for row in read_tsv(path):
        gene, patient = row["gene"], row["patient"]
        if gene not in genes or patient not in patients:
            continue
        key = (gene, patient)
        require(key not in changes, f"Duplicate protein row: {key}")
        dia, cdap = float(row["DIA"]), float(row["CDAP"])
        if math.isfinite(cdap) and math.isfinite(dia):
            changes[key] = (cdap, dia)
    return changes


def contrasts(pair, patients, rna, protein):
    first, second = pair
    result = {}
    for patient in patients:
        one, two = (first, patient), (second, patient)
        if one in rna and two in rna and one in protein and two in protein:
            cdap_a, dia_a = protein[one]
            cdap_b, dia_b = protein[two]
            result[patient] = (rna[one] - rna[two], cdap_a - cdap_b, dia_a - dia_b)
    return result


def check_focal_against_v30(path, focal):
    expected = {}
    for row in read_tsv(path):
        if not eligible(row) or (row["gene_1"], row["gene_2"]) != TARGET or row["modality"] not in SOURCES:
            continue
        key = row["rna_patient_id"], row["modality"]
        require(row["available"] == "True" and key not in expected, f"Invalid focal v30 record {key}")
        expected[key] = float(row["D"])
    require(len(focal) == 44 and len(expected) == 132, "Focal triplet count differs from v30")
    for patient, values in focal.items():
        for modality, actual in zip(SOURCES, values, strict=True):
            require(same_number(actual, expected[patient, modality]), f"Focal value differs in {modality}")
    return len(expected)


def sign(value):
    return int(value > TOLERANCE) - int(value < -TOLERANCE)


def summarize(values, margin):
    n = len(values)
    cdap_only = dia_only = both = neither = protein_opposed = passing = 0
    rna_zero = cdap_zero = dia_zero = 0
    for rna, cdap, dia in values:
        sr, sc, sd = sign(rna), sign(cdap), sign(dia)
        rna_zero += sr == 0
        cdap_zero += sc == 0
        dia_zero += sd == 0
        keep = abs(cdap) > margin + TOLERANCE and abs(dia) > margin + TOLERANCE
        # At zero margin the primary endpoint can classify one source despite a tie in the other.
        has_opposition_cdap = (margin == 0 or keep) and sr * sc == -1
        has_opposition_dia = (margin == 0 or keep) and sr * sd == -1
        cdap_only += has_opposition_cdap and not has_opposition_dia
        dia_only += has_opposition_dia and not has_opposition_cdap
        both += has_opposition_cdap and has_opposition_dia
        neither += not has_opposition_cdap and not has_opposition_dia
        protein_opposed += sc * sd == -1 and (margin == 0 or keep)
        passing += keep
    require(cdap_only + dia_only + both + neither == n, "Patient counts do not partition the full mask")
    return {
        "n_complete": n, "n_proteins_exceed_margin": passing,
        "rna_zero": rna_zero, "cdap_zero": cdap_zero, "dia_zero": dia_zero,
        "rna_cdap_opposed": cdap_only + both, "rna_dia_opposed": dia_only + both,
        "cdap_only_opposed": cdap_only, "dia_only_opposed": dia_only, "both_opposed": both,
        "neither_opposed": neither, "cdap_dia_opposed": protein_opposed,
        "net_opposition_change_n": cdap_only - dia_only,
        "net_opposition_change_pp": 100 * (cdap_only - dia_only) / n if n else None,
    }


def build(project, output):
    continuation = project / "continuation_outputs"
    v30 = continuation / "manuscript_v30_editorial_integrity_20261201" / "final" / "source_data"
    mitochondrial = continuation / "mitochondrial_context_20261029"
    rna_archive = project / "outputs/sdh-hcc-relative-v02/evidence_revision_v08/matched/access/HCCDB25_mRNA_level3_complete.zip"
    sources = {
        "rna_archive": rna_archive,
        "rna_sample_link": v30 / "Table_S13_source_gene_values.tsv",
        "focal_reconciliation": v30 / "Table_S4C_patient_contrasts.tsv",
        "protein_changes": continuation / "source_generalization_20261030/results/gene_patient_values.tsv.gz",
        "frozen_control_roster": mitochondrial / "inputs/locked_controls.tsv",
        "frozen_control_configurations": mitochondrial / "results/control_configuration_summary.tsv",
    }
    samples, patients = link_patients(sources["rna_sample_link"])
    pairs = control_pairs(sources["frozen_control_roster"], sources["frozen_control_configurations"])
    genes = {gene for _, _, first, second in pairs for gene in (first, second)}
    rna, entrez_ids = load_rna(rna_archive, genes, samples, patients)
    protein = load_protein(sources["protein_changes"], genes, patients)
    focal = contrasts(TARGET, patients, rna, protein)
    n_v30_reconciled = check_focal_against_v30(sources["focal_reconciliation"], focal)
    results = []
    for tier, kind, first, second in pairs:
        compared = contrasts((first, second), patients, rna, protein)
        focal_same_mask = [focal[patient] for patient in compared]
        for margin in MARGINS:
            observed = summarize(compared.values(), margin)
            anchor = summarize(focal_same_mask, margin)
            results.append({
                "tier": tier, "kind": kind, "gene1": first, "gene2": second, "protein_margin": margin,
                "eligible_min_36": len(compared) >= 36,
                **observed,
                "focal_rna_cdap_opposed_same_mask": anchor["rna_cdap_opposed"],
                "focal_rna_dia_opposed_same_mask": anchor["rna_dia_opposed"],
                "focal_net_opposition_change_n_same_mask": anchor["net_opposition_change_n"],
                "focal_net_opposition_change_pp_same_mask": anchor["net_opposition_change_pp"],
            })

    summary = []
    for tier in TIERS:
        for margin in MARGINS:
            target, = [row for row in results if row["tier"] == tier and row["protein_margin"] == margin
                       and row["kind"] == "target"]
            controls = [row for row in results if row["tier"] == tier and row["protein_margin"] == margin
                        and row["kind"] == "control"]
            covered = [row for row in controls if row["eligible_min_36"]]
            net = [row["net_opposition_change_pp"] for row in covered]
            summary.append({
                "tier": tier, "protein_margin": margin,
                "focal_rna_cdap_opposed": target["rna_cdap_opposed"],
                "focal_rna_dia_opposed": target["rna_dia_opposed"],
                "focal_net_change_pp": target["net_opposition_change_pp"],
                "control_positions_total": len(controls), "control_positions_eligible": len(covered),
                "control_unique_unordered_pairs": len({frozenset((row["gene1"], row["gene2"])) for row in covered}),
                "control_min_n_complete": min(row["n_complete"] for row in covered),
                "control_max_n_complete": max(row["n_complete"] for row in covered),
                "controls_net_change_min_pp": min(net), "controls_net_change_median_pp": statistics.median(net),
                "controls_net_change_max_pp": max(net),
                "controls_meet_or_exceed_focal_on_same_mask": sum(
                    row["net_opposition_change_n"] >= row["focal_net_opposition_change_n_same_mask"] for row in covered),
            })

    original = summarize(focal.values(), 0)
    require((original["rna_cdap_opposed"], original["rna_dia_opposed"], original["cdap_dia_opposed"]) == (37, 12, 35),
            "Focal agreement counts differ from v30")
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "pair_configurations.tsv", results)
    write_tsv(output / "tier_summary.tsv", summary)
    report = {
        "scope": "Post-finding same-patient Gao comparison; descriptive, no p-values",
        "fixed_patient_n": len(patients),
        "v30_focal_values_reconciled": n_v30_reconciled,
        "focal_margin_zero": original,
        "RNA_feature_IDs": dict(sorted(entrez_ids.items())),
        "unique_control_pairs_across_tiers": len({frozenset((first, second))
            for _, kind, first, second in pairs if kind == "control"}),
        "input_sha256": {key: digest(path) for key, path in sources.items()},
        "protocol_sha256": digest(Path(__file__).with_name("protocol.md")),
        "output_sha256": {name: digest(output / name) for name in ("pair_configurations.tsv", "tier_summary.tsv")},
    }
    (output / "receipt.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.project, args.output)

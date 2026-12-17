"""Independently audit the focal SDHC–SDHD extension using the frozen project."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile


TARGET = "SDHC - SDHD"
ORIENTATIONS = {"SDHC - SDHA", "SDHC - SDHB", TARGET, "SDHA - SDHB", "SDHA - SDHD", "SDHB - SDHD"}
ACCESSIONS = {"P31040": "SDHA", "P21912": "SDHB", "Q99643": "SDHC", "O14521": "SDHD"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def file_hash(path, algorithm="sha256"):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def sgn(value):
    return (value > 1e-12) - (value < -1e-12)


def opposes(a, b):
    return sgn(a) * sgn(b) == -1


def check_patients(frozen_file, candidate_file):
    archive_rows = read_tsv(frozen_file)
    patient_rows = defaultdict(list)
    for row in archive_rows:
        patient_rows[row["pdc_case_id"]].append(row)
    require(len(archive_rows) == 936 and len(patient_rows) == 156, "Unexpected frozen cohort dimensions")

    baseline = {}
    for case, rows in patient_rows.items():
        cohort_ids = {(row["rna_patient_id"], row["pdc_patient_id"], row["plex"]) for row in rows}
        require(len(cohort_ids) == 1, f"Multiple identity tuples for {case}")
        require(len(rows) == 6 and {row["contrast"] for row in rows} == ORIENTATIONS,
                f"Incorrect contrast coverage for {case}")
        for row in rows:
            rna, cdap = float(row["RNA_D"]), float(row["protein_D"])
            require(math.isfinite(rna) and math.isfinite(cdap), f"Frozen value is not finite for {case}")
            require(sgn(rna) == int(row["RNA_sign"]), f"Frozen RNA sign mismatch for {case}")
            require(sgn(cdap) == int(row["protein_sign"]), f"Frozen CDAP sign mismatch for {case}")
            if row["contrast"] == TARGET:
                baseline[case] = row

    candidates = set()
    linked = set()
    flags = {}
    for row in read_tsv(candidate_file):
        case = row["pdc_case_id"]
        require(case in baseline, f"Unknown case in frozen DIA candidate file: {case}")
        focal = baseline[case]
        require(
            all(row[key] == focal[key] for key in ("rna_patient_id", "pdc_patient_id", "plex")),
            f"DIA candidate mapping mismatch for {case}",
        )
        flag = row["in_platform_44"]
        require(flag in ("True", "False"), f"Unexpected DIA eligibility flag for {case}")
        require(flags.setdefault(case, flag) == flag, f"Inconsistent DIA eligibility flag for {case}")
        candidates.add(case)
        if flag == "True":
            linked.add(case)
    require(len(candidates) == 46 and len(linked) == 44, "Unexpected DIA candidate dimensions")
    complement = set(baseline) - linked
    require(len(complement) == 112, "Unexpected size of the non-DIA complement")
    return baseline, candidates, linked, complement


def check_bridge(bridge_file, original_linkage, baseline):
    linkage_rows = [
        row for row in read_tsv(original_linkage) if row["primary_eligible"] == "True"
    ]
    linkage = {row["pdc_case_id"]: row for row in linkage_rows}
    require(len(linkage_rows) == 156 and set(linkage) == set(baseline), "Original specimen linkage membership differs")
    lookup = {}
    seen = set()
    for row in read_tsv(bridge_file):
        case = row["pdc_case_id"]
        if row["status"] != "agrees_pdc_primary" or case not in baseline:
            continue
        old = baseline[case]
        specimen = linkage[case]
        tissue = row["pdc_tissue"]
        sample = row["hu_sample"]
        require(tissue in ("T", "N") and row["hu_tissue"] == tissue, f"Bridge tissue mismatch for {case}")
        require(row["hu_patient"] == row["pdc_patient"] == old["pdc_patient_id"] == specimen["pdc_patient_id"],
                f"Bridge patient mismatch for {case}")
        require(row["plex"] == old["plex"] == specimen["plex"], f"Bridge plex mismatch for {case}")
        linkage_key = "pdc_tumour_sample_id" if tissue == "T" else "pdc_normal_sample_id"
        require(specimen[linkage_key] == row["pdc_mapped_sample"], f"Bridge sample differs from original linkage for {case}")
        require(sample not in lookup and (case, tissue) not in seen, f"Duplicate specimen mapping for {case}")
        lookup[sample] = case, tissue
        seen.add((case, tissue))
    return lookup


def read_deposited_cells(archive_path, sample_lookup):
    require(archive_path.stat().st_size == 205126023, "Archive byte count differs")
    require(file_hash(archive_path, "sha1") == "d0df1443772afbf44e456326443d373d3a98084a",
            "Official archive SHA-1 differs")
    require(file_hash(archive_path) == "a7c8eea49dcdd20511e948302d922f7fcf630f421d13b0bec3c50fa615e3fe6c",
            "Archived source SHA-256 differs")
    with zipfile.ZipFile(archive_path) as archive:
        member, = archive.infolist()
        require(member.filename == "ALL_PRO_PROJECT_RATIO_maxquant_20220316.txt", "Unexpected abundance member")
        require(member.file_size == 479634487 and member.CRC == 0x23A9C730, "Unexpected member size or CRC")
        cells = defaultdict(dict)
        symbols = Counter()
        accessions = Counter()
        rows_read = 0
        with archive.open(member) as binary, io.TextIOWrapper(binary, encoding="utf-8-sig", newline="") as text:
            reader = csv.reader(text, delimiter="\t")
            header = next(reader)
            require(len(header) == len(set(header)), "Duplicate headers")
            require(set(sample_lookup) <= set(header), "Qualified specimen columns missing")
            sample_columns = {index: sample_lookup[name] for index, name in enumerate(header) if name in sample_lookup}
            accession_column, gene_column = map(header.index, ("proID", "gene_symbol"))
            for fields in reader:
                rows_read += 1
                accession, gene = fields[accession_column], fields[gene_column]
                if gene in ACCESSIONS.values():
                    symbols[gene] += 1
                if accession not in ACCESSIONS:
                    continue
                require(len(fields) == len(header) and ACCESSIONS[accession] == gene, "Accession or row length mismatch")
                accessions[accession] += 1
                for column, (case, tissue) in sample_columns.items():
                    token = fields[column].strip()
                    if token.lower() in {"", "na", "nan", "null"}:
                        continue
                    value = float(token)
                    require(math.isfinite(value), "Non-finite numeric abundance")
                    cells[case][gene, tissue] = value
    require(symbols == Counter(ACCESSIONS.values()) and accessions == Counter(ACCESSIONS.keys()),
            "The four SDH protein rows did not qualify")
    return cells, rows_read


def summarize(cases, baseline, maxquant, margin):
    counts = Counter()
    for case in cases:
        if case not in maxquant:
            continue
        rna, cdap = float(baseline[case]["RNA_D"]), float(baseline[case]["protein_D"])
        hu = maxquant[case]
        counts["complete"] += 1
        counts["rna_ties"] += sgn(rna) == 0
        counts["cdap_ties"] += sgn(cdap) == 0
        counts["maxquant_ties"] += sgn(hu) == 0
        if margin and min(abs(cdap), abs(hu)) <= margin:
            counts["neither"] += 1
            continue
        counts["margin_eligible"] += 1
        rna_cdap, rna_hu = opposes(rna, cdap), opposes(rna, hu)
        counts["rna_cdap"] += rna_cdap
        counts["rna_maxquant"] += rna_hu
        counts["cdap_maxquant"] += opposes(cdap, hu)
        counts["cdap_only"] += rna_cdap and not rna_hu
        counts["maxquant_only"] += rna_hu and not rna_cdap
        counts["both"] += rna_cdap and rna_hu
        counts["neither"] += not rna_cdap and not rna_hu
        counts["neither_among_margin_eligible"] += not rna_cdap and not rna_hu
    result = {key: counts[key] for key in (
        "complete", "margin_eligible", "rna_cdap", "rna_maxquant", "cdap_maxquant",
        "cdap_only", "maxquant_only", "both", "neither", "neither_among_margin_eligible",
        "rna_ties", "cdap_ties", "maxquant_ties",
    )}
    result["net_reduction_pp"] = (
        (counts["cdap_only"] - counts["maxquant_only"]) * 100 / counts["complete"]
        if counts["complete"] else None
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    continuation = args.project / "continuation_outputs"
    v30 = continuation / "manuscript_v30_editorial_integrity_20261201"
    previous = continuation / "sdh_deepening_20261201"
    frozen = v30 / "review/archive_checkout/inputs/analysis/gao156_contrasts.tsv"
    candidate = v30 / "final/source_data/Table_S13_source_gene_values.tsv"
    linkage = args.project / "outputs/sdh-hcc-relative-v02/evidence_revision_v08/gao_matched/inputs/specimen_linkage.tsv"
    bridge = previous / "hu_bridge_final/hu_bridge_one_based_with_pdc_131_label.tsv"
    archive = previous / "inputs/Hu_abundance_20220316.zip"
    baseline, candidates, linked, complement = check_patients(frozen, candidate)
    lookup = check_bridge(bridge, linkage, baseline)
    require(set(lookup.values()) == {(case, tissue) for case in baseline for tissue in ("T", "N")},
            "A frozen crosswalk specimen is absent from the Hu bridge")
    cells, rows_read = read_deposited_cells(archive, lookup)

    complete = {case: values for case, values in cells.items() if len(values) == 8}
    maxquant = {
        case: math.fsum((values["SDHC", "T"], -values["SDHC", "N"], -values["SDHD", "T"], values["SDHD", "N"]))
        for case, values in complete.items()
    }
    previous_focal = {
        row["pdc_case_id"]: row for row in read_tsv(previous / "hu_abundance_results/patient_contrasts.tsv")
        if row["contrast"] == "CD"
    }
    require(previous_focal.keys() == linked and linked <= maxquant.keys(), "The previous focal cohort is unavailable")
    for case in linked:
        comparison = zip(
            (float(baseline[case]["RNA_D"]), float(baseline[case]["protein_D"]), maxquant[case]),
            (float(previous_focal[case][column]) for column in ("RNA", "CDAP", "MaxQuant")),
            strict=True,
        )
        require(all(math.isclose(a, b, abs_tol=1e-12, rel_tol=0) for a, b in comparison),
                f"The archived focal comparison does not reproduce for {case}")

    linked_plexes = {baseline[case]["plex"] for case in linked}
    complement_plexes = {baseline[case]["plex"] for case in complement}
    missing_cells = Counter(
        f"{gene}_{tissue}" for case in complement for gene in ACCESSIONS.values() for tissue in ("T", "N")
        if (gene, tissue) not in cells[case]
    )
    receipt = {
        "scope": "Focal independent re-extraction; same recruitment lineage; no DIA outcomes in complement",
        "matrix_rows_read": rows_read,
        "source_sha256": {key: file_hash(path) for key, path in (
            ("gao156", frozen), ("v30_source", candidate), ("first_specimen_linkage", linkage), ("hu_bridge", bridge)
        )},
        "cohort_quality": {
            "frozen_size": len(baseline),
            "dia_candidates": len(candidates),
            "dia_observed": len(linked),
            "complement_size": len(complement),
            "complement_prior_dia_candidates": len(complement & candidates),
            "focal_source_values_reconciled_with_previous_comparison": len(linked) * 3,
            "hu_joined_specimens": len(lookup),
            "complement_complete": len(complement & maxquant.keys()),
            "complement_missing_cells_by_gene_and_tissue": dict(sorted(missing_cells.items())),
            "linked44_plexes": len(linked_plexes),
            "complement_plexes": len(complement_plexes),
            "shared_plexes": len(linked_plexes & complement_plexes),
        },
        "focal": {
            name: {str(margin): summarize(cases, baseline, maxquant, margin) for margin in (0.0, 0.1, 0.2)}
            for name, cases in (("linked44", linked), ("additional112", complement))
        },
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()

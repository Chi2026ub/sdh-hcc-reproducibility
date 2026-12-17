"""Compare two Gao TMT exports in the previously selected mitochondrial panels."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import median
from zipfile import ZipFile

from compare_sources import MARGINS, TARGET, TIERS, control_pairs, digest, load_rna, read_tsv, require, sign, write_tsv


SOURCES = ("RNA", "CDAP", "MaxQuant")
GROUPS = {"DIA44": (44, 36), "outside_DIA44": (108, 89)}
TISSUES = ("T", "N")
PROTOCOL_HASH = "0c27f8f7044892273aa1dc9ab93e77b6e32db1649f3a80aa593434ad2473140f"


def single_record(rows, key):
    result = {}
    for row in rows:
        index = key(row)
        require(index not in result, f"Duplicate record for {index}")
        result[index] = row
    return result


def source_maps(inputs):
    focal = single_record(
        (row for row in read_tsv(inputs["v31_focal"]) if row["contrast"] == "CD"),
        lambda row: row["pdc_case_id"],
    )
    require(Counter(row["group"] for row in focal.values()) == {group: n for group, (n, _) in GROUPS.items()},
            "Unexpected v31 complete population")
    linkage = single_record(
        (row for row in read_tsv(inputs["specimen_map"])
         if row["primary_eligible"] == "True" and row["pdc_case_id"] in focal),
        lambda row: row["pdc_case_id"],
    )
    require(linkage.keys() == focal.keys(), "Incomplete frozen specimen map")
    cdap_rows = single_record(
        (row for row in read_tsv(inputs["cdap_metadata"])
         if row["primary_pair_eligible"] == "True" and row["case_id"] in focal),
        lambda row: (row["case_id"], row["tissue"]),
    )
    hu_rows = single_record(
        (row for row in read_tsv(inputs["hu_bridge"])
         if row["status"] == "agrees_pdc_primary" and row["pdc_case_id"] in focal),
        lambda row: (row["pdc_case_id"], row["pdc_tissue"]),
    )
    expected = {(case, tissue) for case in focal for tissue in TISSUES}
    require(cdap_rows.keys() == hu_rows.keys() == expected, "Incomplete matched matrix columns")
    maps = {source: {} for source in SOURCES}
    for case, frozen in linkage.items():
        for tissue, label in (("T", "tumour"), ("N", "adjacent")):
            key = case, tissue
            cdap, hu = cdap_rows[key], hu_rows[key]
            specimen = frozen["pdc_tumour_sample_id" if tissue == "T" else "pdc_normal_sample_id"]
            require(cdap["matrix_sample_label"] == hu["pdc_mapped_sample"] == specimen
                    and cdap["patient_id"] == hu["pdc_patient"] == frozen["pdc_patient_id"]
                    and cdap["plex"] == hu["plex"] == frozen["plex"] == focal[case]["plex"]
                    and hu["hu_tissue"] == tissue,
                    f"Discordant patient, specimen, tissue or plex for {key}")
            maps["RNA"][key] = frozen[f"rna_{label}_sample_id"]
            maps["CDAP"][key] = cdap["matrix_column"]
            maps["MaxQuant"][key] = hu["hu_sample"]
    require(all(len(set(mapping.values())) == len(expected) for mapping in maps.values()), "Sample columns are reused")
    return focal, maps


def canonical_accessions(path, genes):
    mapping = defaultdict(set)
    for row in read_tsv(path):
        if row["gene"] in genes and row["mode"] == "native" and float(row["tau"]) == 0:
            mapping[row["gene"]].add(row["accession"])
    require(mapping.keys() == genes and all(len(accessions) == 1 for accessions in mapping.values()),
            "Frozen feature accession map is incomplete or ambiguous")
    return {gene: next(iter(accessions)) for gene, accessions in sorted(mapping.items())}


def value(token):
    if token.strip() in {"", "NA", "NaN", "nan", "NULL", "null"}:
        return None
    result = float(token)
    require(math.isfinite(result), f"Unexpected nonfinite value {token!r}")
    return result


def matrix_changes(source, gene_column, genes, sample_map, known_accessions=None):
    reader = csv.reader(source, delimiter="\t")
    labels = next(reader)
    require(len(set(labels)) == len(labels), "Matrix sample columns are ambiguous")
    offsets = {key: labels.index(sample) for key, sample in sample_map.items()}
    gene_index = labels.index(gene_column)
    accession_index = labels.index("proID") if known_accessions is not None else None
    cases = sorted({case for case, _ in offsets})
    matches = defaultdict(list)
    scanned = 0
    for row in reader:
        scanned += 1
        gene = row[gene_index]
        if gene in genes:
            require(len(row) == len(labels), f"Ragged matrix row for {gene}")
            accession = row[accession_index] if accession_index is not None else ""
            matches[gene].append((accession, row))
    changes = {}
    qualifications = {}
    for gene in sorted(genes):
        entries = matches[gene]
        checked_accessions = [accession for accession, _ in entries]
        if len(entries) != 1:
            reason = "missing_symbol" if not entries else "ambiguous_symbol"
        elif known_accessions is not None and checked_accessions[0] != known_accessions[gene]:
            reason = "accession_mismatch"
        else:
            reason = "qualified"
            fields = entries[0][1]
            for case in cases:
                tumour, normal = (value(fields[offsets[case, role]]) for role in TISSUES)
                if tumour is not None and normal is not None:
                    changes[gene, case] = tumour - normal
        qualifications[gene] = {
            "matched_rows": len(entries), "observed_accessions": checked_accessions, "status": reason,
        }
    return changes, qualifications, scanned


def sha1(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha1").hexdigest()


def contrasts(first, second, patients, sources):
    result = {}
    for case in patients:
        keys = (first, case), (second, case)
        if all(key in values for key in keys for values in sources.values()):
            result[case] = tuple(values[keys[0]] - values[keys[1]] for values in sources.values())
    return result


def summarize(values, margin):
    switches = Counter()
    zeros = [0, 0, 0]
    workflow_flips = passing = 0
    for rna, cdap, hu in values:
        sr, sc, sh = tuple(map(sign, (rna, cdap, hu)))
        for index, current in enumerate((sr, sc, sh)):
            zeros[index] += current == 0
        eligible = margin == 0 or (abs(cdap) > margin and abs(hu) > margin)
        passing += eligible
        workflow_flips += eligible and sc * sh == -1
        switches[eligible and sr * sc == -1, eligible and sr * sh == -1] += 1
    first = switches[True, False]
    second = switches[False, True]
    both = switches[True, True]
    return {
        "n_complete": len(values), "n_passing_margin": passing,
        "RNA_CDAP_opposed": first + both, "RNA_MaxQuant_opposed": second + both,
        "CDAP_only_opposed": first, "MaxQuant_only_opposed": second, "both_opposed": both,
        "no_qualifying_opposition": switches[False, False], "CDAP_MaxQuant_opposed": workflow_flips,
        "RNA_zero": zeros[0], "CDAP_zero": zeros[1], "MaxQuant_zero": zeros[2],
        "net_reduction_n": first - second,
        "net_reduction_pp": 100 * (first - second) / len(values) if values else None,
    }


def compare_panels(pairs, focal, sources, target):
    results = []
    for group, (_, floor) in GROUPS.items():
        patients = sorted(case for case in focal if focal[case]["group"] == group)
        for tier, kind, first, second in pairs:
            compared = contrasts(first, second, patients, sources)
            control_values = list(compared.values())
            focal_values = [target[case] for case in compared]
            for margin in MARGINS:
                row = summarize(control_values, margin)
                anchor = summarize(focal_values, margin)
                results.append({
                    "group": group, "tier": tier, "kind": kind, "gene1": first, "gene2": second,
                    "protein_margin": margin, "qualified": len(compared) >= floor,
                    **row,
                    "focal_net_reduction_n_same_mask": anchor["net_reduction_n"],
                    "focal_net_reduction_pp_same_mask": anchor["net_reduction_pp"],
                    "focal_CDAP_MaxQuant_opposed_same_mask": anchor["CDAP_MaxQuant_opposed"],
                })
    return results


def panel_summary(results):
    summary = []
    for group in GROUPS:
        for tier in TIERS:
            for margin in MARGINS:
                stratum = [r for r in results if (r["group"], r["tier"], r["protein_margin"]) == (group, tier, margin)]
                focal, = [r for r in stratum if r["kind"] == "target"]
                controls = [r for r in stratum if r["kind"] == "control"]
                qualified = [r for r in controls if r["qualified"]]
                shifts = [r["net_reduction_pp"] for r in qualified]
                summary.append({
                    "group": group, "tier": tier, "protein_margin": margin,
                    "control_positions_total": len(controls), "control_positions_qualified": len(qualified),
                    "control_unique_pairs": len({tuple(sorted((r["gene1"], r["gene2"]))) for r in qualified}),
                    "min_control_complete": min(r["n_complete"] for r in controls),
                    "max_control_complete": max(r["n_complete"] for r in controls),
                    "focal_net_reduction_pp": focal["net_reduction_pp"],
                    "focal_protein_opposition_n": focal["CDAP_MaxQuant_opposed"],
                    "control_net_min_pp": min(shifts) if shifts else None,
                    "control_net_median_pp": median(shifts) if shifts else None,
                    "control_net_max_pp": max(shifts) if shifts else None,
                    "controls_at_or_above_focal_net": sum(r["net_reduction_n"] >= r["focal_net_reduction_n_same_mask"] for r in qualified),
                    "controls_at_or_above_absolute_focal_net": sum(abs(r["net_reduction_n"]) >= abs(r["focal_net_reduction_n_same_mask"]) for r in qualified),
                    "controls_at_or_above_focal_protein_opposition": sum(r["CDAP_MaxQuant_opposed"] >= r["focal_CDAP_MaxQuant_opposed_same_mask"] for r in qualified),
                })
    return summary


def build(project, protocol, output):
    require(digest(protocol) == PROTOCOL_HASH, "Analysis specification failed its pre-analysis seal")
    continuation = project / "continuation_outputs"
    historic = project / "outputs/sdh-hcc-relative-v02"
    cdap = historic / "protein_sources/processed/Gao2019"
    mitochondrial = continuation / "mitochondrial_context_20261029"
    followup = continuation / "sdh_deepening_20261201"
    inputs = {
        "v31_focal": continuation / "manuscript_v31_same_TMT_extension_20261201/final/source_data/Table_S17_same_TMT_patient_contrasts.tsv",
        "specimen_map": historic / "evidence_revision_v08/gao_matched/inputs/specimen_linkage.tsv",
        "cdap_metadata": cdap / "sample_metadata_log2_ratio.tsv",
        "cdap_matrix": cdap / "full_protein_log2_ratio.tsv.gz",
        "rna": historic / "evidence_revision_v08/matched/access/HCCDB25_mRNA_level3_complete.zip",
        "hu_bridge": followup / "hu_bridge_final/hu_bridge_one_based_with_pdc_131_label.tsv",
        "hu_archive": followup / "inputs/Hu_abundance_20220316.zip",
        "roster": mitochondrial / "inputs/locked_controls.tsv",
        "configurations": mitochondrial / "results/control_configuration_summary.tsv",
        "accessions": continuation / "source_generalization_20261030/results/proteome_gene_summary.tsv",
    }
    focal, maps = source_maps(inputs)
    pairs = control_pairs(inputs["roster"], inputs["configurations"])
    genes = {gene for _, _, first, second in pairs for gene in (first, second)}
    canonical = canonical_accessions(inputs["accessions"], genes)
    rna_changes, entrez = load_rna(inputs["rna"], genes, maps["RNA"], sorted(focal))
    with gzip.open(inputs["cdap_matrix"], "rt", encoding="utf-8-sig", newline="") as source:
        cdap_changes, cdap_qualification, cdap_rows = matrix_changes(source, "gene_symbol", genes, maps["CDAP"])
    require(inputs["hu_archive"].stat().st_size == 205126023 and
            sha1(inputs["hu_archive"]) == "d0df1443772afbf44e456326443d373d3a98084a", "Hu archive identity mismatch")
    with ZipFile(inputs["hu_archive"]) as archive:
        require(archive.namelist() == ["ALL_PRO_PROJECT_RATIO_maxquant_20220316.txt"], "Unexpected Hu archive member")
        with archive.open(archive.infolist()[0]) as binary, io.TextIOWrapper(binary, encoding="utf-8-sig", newline="") as source:
            hu_changes, hu_qualification, hu_rows = matrix_changes(source, "gene_symbol", genes, maps["MaxQuant"], canonical)
    sources = dict(zip(SOURCES, (rna_changes, cdap_changes, hu_changes), strict=True))
    target = contrasts(*TARGET, sorted(focal), sources)
    require(target.keys() == focal.keys(), "Focal cases did not all qualify")
    for case, values in target.items():
        require(all(math.isclose(found, float(focal[case][method]), abs_tol=1e-10, rel_tol=0)
                    for method, found in zip(SOURCES, values, strict=True)), "Focal contrast differs from v31")
    results = compare_panels(pairs, focal, sources, target)
    summary = panel_summary(results)
    receipt = {
        "protocol_sha256": PROTOCOL_HASH, "inputs_sha256": {key: digest(path) for key, path in inputs.items()},
        "reconciled_focal_values": 3 * len(focal), "normalized_CDAP_rows_read": cdap_rows,
        "Hu_rows_read_and_CRC_checked": hu_rows, "frozen_accessions": canonical, "RNA_Entrez_ids": entrez,
        "CDAP_gene_audit": cdap_qualification, "Hu_gene_audit": hu_qualification,
        "scope": "Same-recruitment, selected mitochondrial panels; no population-wide specificity inference",
    }
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "matched_pair_configurations.tsv", results)
    write_tsv(output / "matched_tier_summary.tsv", summary)
    (output / "matched_controls_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "protocol", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    build(args.project, args.protocol, args.output)


if __name__ == "__main__":
    main()

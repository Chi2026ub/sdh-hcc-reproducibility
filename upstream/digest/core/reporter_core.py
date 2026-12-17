"""Shared reporter reconstruction rules transferred from the liver01 pilot."""

from collections import defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path, PureWindowsPath
import re
from statistics import fmean, pstdev

import numpy as np
from scipy.optimize import nnls


CHANNELS = ("126C", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C")
GENES = ("SDHA", "SDHB", "SDHC", "SDHD")
CONTRASTS = ("CA", "CB", "CD", "AB", "AD", "BD")
MASS = re.compile(r"[+-][0-9]+(?:\.[0-9]+)?")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checksum(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def save(path, records):
    records = list(records)
    require(bool(records), f"Empty output: {path.name}")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def resolve_psm(name):
    if os.name == "nt":
        return Path(name)
    windows = PureWindowsPath(name)
    require(bool(windows.drive), "Archived PSM path has no expected drive")
    return Path("/mnt", windows.drive[0].lower(), *windows.parts[1:])


def number(value):
    if not value.strip():
        return None
    result = float(value)
    require(math.isfinite(result), f"Nonfinite token {value!r}")
    return result


def reporter(token):
    intensity = number(token.split("/", 1)[0])
    require(intensity is None or intensity >= 0, "Negative reporter intensity")
    return intensity


def protein_map(path):
    genes = defaultdict(set)
    for row in rows(path):
        genes[row["Peptide"]].update(gene.strip() for gene in row["Gene"].split(";") if gene.strip())
    return {seq: tuple(sorted(mapped)) for seq, mapped in genes.items()
            if not set(GENES).isdisjoint(mapped)}


def load_matrix(path, receipt_path):
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    archived, = [row for row in receipt["matrices"] if row["file"] == path.name]
    require(checksum(path) == archived["sha256"], "Lot matrix differs from archived conversion")
    values = list(rows(path))
    require(tuple(next(iter(row.values())) for row in values) == CHANNELS, "Unexpected observed channel order")
    require(tuple(values[0])[1:] == CHANNELS, "Unexpected latent channel order")
    result = np.array([[float(row[channel]) for channel in CHANNELS] for row in values])
    require(result.shape == (11, 11) and np.all(result >= 0) and np.all(np.diag(result) > 0.9), "Invalid lot matrix")
    return result


def correct(raw, matrix):
    if any(value is None for value in raw):
        return None, "missing_raw_channel"
    observed = np.asarray(raw)
    total = observed.sum()
    if total <= 0:
        return None, "nonpositive_total"
    corrected, _ = nnls(matrix, observed)
    corrected[corrected < corrected.max() / 1024] = 0
    corrected[observed <= 0] = 0
    residual = matrix @ corrected - observed
    if np.any(residual / observed.max() >= 0.05) or np.linalg.norm(residual) / total >= 0.10:
        return None, "residual_gate"
    return tuple(map(float, corrected)), "retained"


def load_psm(inventory_file, gene_map, matrix, plex):
    inventory = list(rows(inventory_file))
    suffix = re.compile(rf"^[^/\\]+_{re.escape(plex)}_F(\d\d)\.psm$")
    handles = [suffix.fullmatch(item["file_name"]) for item in inventory]
    require(all(handles), "Fraction names differ from the selected plex")
    fraction_ids = [int(handle[1]) for handle in handles]
    require(set(fraction_ids) == set(range(1, 49)) and len(fraction_ids) == 48, "Incorrect fraction inventory")
    observed = []
    file_records = []
    previous_schema = None
    for item in sorted(inventory, key=lambda row: row["file_name"]):
        path = resolve_psm(item["local_source"])
        require(path.name == item["file_name"] and item["pass"] == "True", "Unqualified path in archived inventory")
        require(path.stat().st_size == int(item["official_bytes"]) and checksum(path, "md5") == item["official_md5"],
                f"Archived source checksum mismatch: {path.name}")
        scans = defaultdict(set)
        local = []
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            schema = tuple(reader.fieldnames or ())
            reporter_columns = tuple(field.removeprefix("TMT11-") for field in schema
                                     if field.startswith("TMT11-") and field.removeprefix("TMT11-") in CHANNELS)
            require(reporter_columns == CHANNELS and (previous_schema is None or schema == previous_schema),
                    f"Mixed reporter schema: {path.name}")
            previous_schema = schema
            total_rows = 0
            for row in reader:
                total_rows += 1
                require(Path(row["FileName"]).stem == path.stem, "Unexpected acquisition token")
                scan = int(row["ScanNum"])
                annotated = row["PeptideSequence"]
                scans[scan].add(annotated)
                bare = MASS.sub("", annotated)
                if bare not in gene_map:
                    continue
                require(row["AmbiguousMatch"] in {"0", "1"}, "Unknown ambiguity field")
                qvalue = number(row["Qvalue"])
                purity = tuple(number(token) for token in row["PrecursorPurity"].split(","))
                raw = tuple(reporter(row[f"TMT11-{channel}"]) for channel in CHANNELS)
                corrected, correction_status = correct(raw, matrix)
                local.append({
                    "file": path.name, "scan": scan, "sequence": bare, "annotation": annotated,
                    "genes": gene_map[bare], "charge": int(row["QueryCharge"]),
                    "mz": float(row["QueryPrecursorMz"]), "qvalue": qvalue,
                    "source_ambiguous": row["AmbiguousMatch"] == "1", "purity": purity,
                    "flags": row["TMT11-Flags"], "reported_total": row["TMT11-TotalAb"],
                    "raw_tokens": tuple(row[f"TMT11-{channel}"] for channel in CHANNELS),
                    "raw": raw, "corrected": corrected, "correction_status": correction_status,
                })
        seen = set()
        for record in local:
            key = record["scan"], record["annotation"]
            require(key not in seen, "Duplicate identical target scan annotation needs adjudication")
            seen.add(key)
            record["multi_assignment"] = len(scans[record["scan"]]) > 1
        observed.extend(local)
        file_records.append({
            "file": path.name, "bytes": path.stat().st_size, "md5": item["official_md5"], "psm_rows_read": total_rows,
            "target_mapping_rows": len(local),
        })
    return observed, file_records


def load_cases(bridge_path, design_path, v31_path, published_path, plex):
    design, = [row for row in rows(design_path) if row["AnalyticalSample"] == plex]
    require(design["126C"] == "POOL" and design["LabelReagent"], "Pooled channel or lot mismatch")
    require(set(design["Ratios"].split(",")) == {channel + "/126C" for channel in CHANNELS[1:]}, "Unexpected denominators")
    expected = defaultdict(dict)
    for row in rows(v31_path):
        if row["plex"] == plex + "_Proteome":
            require(row["contrast"] not in expected[row["pdc_case_id"]], "Duplicate frozen contrast")
            expected[row["pdc_case_id"]][row["contrast"]] = row
    require(2 <= len(expected) <= 5 and all(set(group) == set(CONTRASTS) for group in expected.values()),
            "Expected two to five cases with six contrasts")
    bridge = defaultdict(dict)
    for row in rows(bridge_path):
        case = row["pdc_case_id"]
        if case not in expected:
            continue
        tissue = row["tissue"]
        require(tissue in {"T", "N"} and tissue not in bridge[case], "Invalid paired role")
        require(row["plex"] == plex + "_Proteome" and row["exact_metadata_checks_passed"] == "True"
                and row["matrix_vs_biospecimen_tissue_agrees"] == "True"
                and row["reference_channel"] == "tmt_126" and row["reference_aliquot_submitter_id"] == "MIX",
                "Frozen specimen/channel or reference check failed")
        channel = {"131": "131N"}.get(row["reporter_channel"], row["reporter_channel"])
        require(channel in CHANNELS[1:] and design[channel] == row["pdc_sample_id"] == row["matrix_sample_label"],
                "Exact design/specimen join failed")
        bridge[case][tissue] = {
            "channel": channel, "specimen": row["pdc_sample_id"], "rna_patient": row["rna_patient_id"],
        }
    require(bridge.keys() == expected.keys() and all(set(pair) == {"T", "N"} for pair in bridge.values()),
            "Incomplete paired bridge")
    require(len({pair[tissue]["channel"] for pair in bridge.values() for tissue in ("T", "N")}) == 2 * len(expected),
            "Repeated biological reporter")
    archived = {row["Gene"]: row for row in rows(published_path) if row["Gene"] in GENES}
    require(set(archived) == set(GENES), "Archived gene rows incomplete")
    return expected, bridge, archived, design


def selection(records, corrected, purity, collapse):
    passing = []
    for row in records:
        if (len(row["genes"]) != 1 or row["source_ambiguous"] or row["multi_assignment"]
                or row["qvalue"] is None or row["qvalue"] > 0.01):
            continue
        if purity and (len(row["purity"]) != 2 or any(value is None or value < purity for value in row["purity"])):
            continue
        if corrected and row["corrected"] is None:
            continue
        if collapse and (any(value is None for value in row["raw"]) or sum(row["raw"]) <= 0):
            continue
        passing.append(row)
    if not collapse:
        return passing, len(passing), 0
    buckets = defaultdict(list)
    for row in passing:
        key = row["file"], row["sequence"], f"{row['mz']:.2f}"
        buckets[key].append(row)
    chosen = []
    ties = 0
    for candidates in buckets.values():
        ordered = sorted(candidates, key=lambda row: (-sum(row["raw"]), row["scan"], row["annotation"]))
        ties += len(ordered) > 1 and sum(ordered[0]["raw"]) == sum(ordered[1]["raw"])
        chosen.append(ordered[0])
    return chosen, len(passing), ties


def usable(value):
    return value is not None and value > 0


def channel_ratio(selected, gene, channel, name, clip):
    points = []
    for row in selected:
        if row["genes"][0] != gene:
            continue
        raw = row[name]
        if usable(raw[0]) and usable(raw[channel]):
            points.append((row, math.log2(raw[channel] / raw[0])))
    if not points:
        return None, set(), 0, []
    mean = fmean(value for _, value in points)
    deviation = pstdev(value for _, value in points)
    retained = [entry for entry in points if not clip or abs(entry[1] - mean) <= 2 * deviation]
    mean = fmean(value for _, value in retained)
    return mean, {row["sequence"] for row, _ in retained}, len(points), [row for row, _ in retained]


def tissue_effect(selected, gene, tumour, normal, name, clip):
    left = channel_ratio(selected, gene, tumour, name, clip)
    right = channel_ratio(selected, gene, normal, name, clip)
    common = left[1] & right[1]
    result = left[0] - right[0] if len(common) >= 2 else None
    return result, common, left[2], right[2], left[3], right[3]


def paired_sequence_effect(selected, gene, tumour, normal):
    by_sequence = defaultdict(list)
    retained = []
    for row in selected:
        if row["genes"][0] != gene:
            continue
        values = row["corrected"]
        if all(usable(values[index]) for index in (0, tumour, normal)):
            retained.append(row)
            by_sequence[row["sequence"]].append(math.log2(values[tumour] / values[normal]))
    effect = fmean(fmean(values) for values in by_sequence.values()) if len(by_sequence) >= 2 else None
    return effect, set(by_sequence), len(retained), len(retained), retained, retained


def sign(value):
    if value is None:
        return ""
    return (value > 1e-12) - (value < -1e-12)


def log_contrast(values, label):
    a, b = ("SDH" + letter for letter in label)
    if values[a] is None or values[b] is None:
        return None
    return values[a] - values[b]


def scan_key(row):
    return f"{row['file']}:{row['scan']}"


def summarize(records, expected, bridge, archived):
    branches = (
        ("raw_psm_mean", False, 0, False, False, False),
        ("raw_ion_mean", False, 0, True, False, False),
        ("raw_ion_clipped", False, 0, True, True, False),
        ("nnls_ion_clipped", True, 0, True, True, False),
        ("nnls_ion_purity80", True, 80, True, True, False),
        ("nnls_ion_purity90", True, 90, True, True, False),
        ("nnls_paired_equal_sequence", True, 0, True, False, True),
    )
    contrasts, coverage, selections = [], [], []
    for branch, corrected, purity, collapse, clip, equal_sequence in branches:
        chosen, before, ties = selection(records, corrected, purity, collapse)
        selections.append({
            "branch": branch, "before_selection": before, "after_selection": len(chosen),
            "redundant_observations": before - len(chosen), "exact_total_ties": ties,
            "selected_scan_keys": ";".join(sorted(scan_key(row) for row in chosen)),
        })
        for case, pairing in sorted(bridge.items()):
            t, n = (CHANNELS.index(pairing[role]["channel"]) for role in ("T", "N"))
            t_specimen, n_specimen = (pairing[role]["specimen"] for role in ("T", "N"))
            changes = {}
            published = {gene: float(archived[gene][t_specimen + " Log Ratio"]) -
                         float(archived[gene][n_specimen + " Log Ratio"]) for gene in GENES}
            for gene in GENES:
                if equal_sequence:
                    data = paired_sequence_effect(chosen, gene, t, n)
                else:
                    data = tissue_effect(chosen, gene, t, n, "corrected" if corrected else "raw", clip)
                effect, common, t_before, n_before, t_retained, n_retained = data
                changes[gene] = effect
                coverage.append({
                    "branch": branch, "case": case, "gene": gene, "tumour_channel": CHANNELS[t],
                    "adjacent_channel": CHANNELS[n], "common_sequences_n": len(common),
                    "common_sequences": ";".join(sorted(common)), "tumour_before": t_before, "adjacent_before": n_before,
                    "tumour_retained": len(t_retained), "adjacent_retained": len(n_retained),
                    "tumour_scan_keys": ";".join(sorted(scan_key(row) for row in t_retained)),
                    "adjacent_scan_keys": ";".join(sorted(scan_key(row) for row in n_retained)),
                    "gene_log2_change_uncentred": effect,
                })
            for label in CONTRASTS:
                observed = log_contrast(changes, label)
                baseline, mq, rna = (float(expected[case][label][source]) for source in ("CDAP", "MaxQuant", "RNA"))
                given = log_contrast(published, label)
                require(abs(given - baseline) <= 0.00025, "Published matrix differs from v31")
                difference = observed - baseline if observed is not None else None
                contrasts.append({
                    "branch": branch, "case": case, "group": expected[case][label]["group"], "contrast": label,
                    "reconstructed": observed, "CDAP_v31": baseline, "reconstructed_minus_CDAP": difference,
                    "within_rounding_tolerance": abs(difference) <= 0.00025 if difference is not None else "",
                    "published_tmt11_minus_CDAP": given - baseline,
                    "reconstructed_sign": sign(observed), "v31_CDAP_sign": sign(baseline),
                    "v31_MaxQuant_sign": sign(mq), "v31_RNA_sign": sign(rna),
                })
    return contrasts, coverage, selections


def ledger(records):
    for row in records:
        yield {
            "file": row["file"], "scan": row["scan"], "sequence": row["sequence"], "annotation": row["annotation"],
            "genes": ";".join(row["genes"]), "charge": row["charge"], "query_mz": row["mz"], "psm_q": row["qvalue"],
            "source_ambiguous": row["source_ambiguous"], "multi_assignment": row["multi_assignment"],
            "purity": ",".join("" if value is None else str(value) for value in row["purity"]),
            "flags": row["flags"], "reported_total": row["reported_total"], "correction_status": row["correction_status"],
            **{f"reporter_{channel}": value for channel, value in zip(CHANNELS, row["raw_tokens"], strict=True)},
        }


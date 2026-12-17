"""Reconstruct the SDH subset of the DIA-NN precursor report audit (S14)."""

from pathlib import Path
import csv, re, math, statistics, json, collections
from study_io import check_sources, setup, checksum


def read(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(x):
    try:
        q = float(x)
    except (ValueError, TypeError):
        return None
    return q if math.isfinite(q) else None


def pos(x):
    return x is not None and x > 0


def s(x):
    return (x > 1e-12) - (x < -1e-12)


acc = {"SDHA": "P31040", "SDHB": "P21912", "SDHC": "Q99643", "SDHD": "O14521"}


def audit(P):
    report_path = Path(P["sources"]["report"]["path"])
    mem = [r for r in read(P["sources"]["membership"]["path"]) if r["in_platform_44"] == "True"]
    assert len(mem) == 44
    aliases = {r[k] for r in mem for k in ["DIA_tumour_raw", "DIA_NAT_raw"]}
    pat = re.compile(r"_HCC_([^/\\]+?)(?:\.raw)?$")
    report = {}
    with report_path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = r["Genes"]
            if g not in acc or r["Protein.Group"] != acc[g] or r["Proteotypic"] != "1":
                continue
            al = pat.search(r["File.Name"])[1]
            if al not in aliases:
                continue
            key = al, r["Precursor.Id"]
            assert key not in report
            report[key] = r
    matrix = {}
    with Path(P["sources"]["final_pr"]["path"]).open(encoding="utf-8-sig", newline="") as f:
        c = csv.DictReader(f, delimiter="\t")
        columns = {
            col: pat.search(col)[1]
            for col in c.fieldnames
            if pat.search(col) and pat.search(col)[1] in aliases
        }
        for r in c:
            g = r["Genes"]
            if g not in acc or r["Protein.Group"] != acc[g] or r["Proteotypic"] != "1":
                continue
            for col, al in columns.items():
                q = num(r[col])
                key = al, r["Precursor.Id"]
                if pos(q):
                    assert key not in matrix
                    matrix[key] = q
    predicted = {
        k
        for k, r in report.items()
        if pos(num(r["Precursor.Normalised"]))
        and num(r["Global.Q.Value"]) <= 0.01
        and num(r["Global.PG.Q.Value"]) <= 0.01
    }
    assert predicted == set(matrix)
    exact = sum(float(report[k]["Precursor.Normalised"]) == v for k, v in matrix.items())
    assert exact == len(matrix) == 5729
    reasons = {
        "globalQ_above001": sum(
            float(r["Global.Q.Value"]) > 0.01 for k, r in report.items() if k not in matrix
        ),
        "globalPG_above001": sum(
            float(r["Global.PG.Q.Value"]) > 0.01 for k, r in report.items() if k not in matrix
        ),
        "nonpositive_or_nonfinite": sum(
            not pos(num(r["Precursor.Normalised"])) for k, r in report.items() if k not in matrix
        ),
    }
    index = collections.defaultdict(list)
    for (al, pr), r in report.items():
        index[al, r["Genes"]].append((pr, r))
    cd = {}
    for r in read(P["sources"]["selected"]["path"]):
        if r["modality"] == "TMT" and r["gene"] in acc:
            key = r["rna_patient_id"], r["gene"], r["tissue"]
            val = num(r["native_log_value"])
            if val is not None:
                if key in cd:
                    assert cd[key] == val
                cd[key] = val

    def gene(m, g, field, threshold=None):
        seq = collections.defaultdict(list)
        t = m["DIA_tumour_raw"]
        n = m["DIA_NAT_raw"]
        for pr, a in index[t, g]:
            b = report.get((n, pr))
            if b is None or (t, pr) not in matrix or (n, pr) not in matrix:
                continue
            if threshold is not None and any(
                float(r[k]) > threshold for r in [a, b] for k in ["Q.Value", "PG.Q.Value"]
            ):
                continue
            x, y = num(a[field]), num(b[field])
            if pos(x) and pos(y):
                seq[a["Stripped.Sequence"]].append(math.log2(x / y))
        return statistics.median(statistics.median(v) for v in seq.values()) if seq else None

    def cdvalue(pid, g):
        vals = {t: v for (p, gg, t), v in cd.items() if p == pid and gg == g}
        t = next(x for x in ["Tumor", "Tumour", "T", "tumour", "tumor"] if x in vals)
        n = next(x for x in ["Normal", "NAT", "N", "normal"] if x in vals)
        return vals[t] - vals[n]

    comp = []
    for m in mem:
        pid = m["rna_patient_id"]
        for a, b in [
            ("SDHC", "SDHA"),
            ("SDHC", "SDHB"),
            ("SDHC", "SDHD"),
            ("SDHA", "SDHB"),
            ("SDHA", "SDHD"),
            ("SDHB", "SDHD"),
        ]:
            norm = gene(m, a, "Precursor.Normalised") - gene(m, b, "Precursor.Normalised")
            raw = gene(m, a, "Precursor.Quantity") - gene(m, b, "Precursor.Quantity")
            stricta = gene(m, a, "Precursor.Normalised", 0.001)
            strictb = gene(m, b, "Precursor.Normalised", 0.001)
            strict = stricta - strictb if stricta is not None and strictb is not None else None
            c = cdvalue(pid, a) - cdvalue(pid, b)
            comp.append(
                {
                    "patient": pid,
                    "contrast": a + "-" + b,
                    "normalized": norm,
                    "unnormalized": raw,
                    "CDAP": c,
                    "sign_flip": s(norm) * s(raw) < 0,
                    "strict_local_0001": strict,
                }
            )
    focal = [r for r in comp if r["contrast"] == "SDHC-SDHD"]
    strict = [r for r in focal if r["strict_local_0001"] is not None]
    summary = {
        "fresh_check": "Read the supplied report subset and precursor matrix. CRC checks belong to the separate report selection step.",
        "source_run_precursor_records": len(report),
        "matrix_positive_cells": len(matrix),
        "matrix_membership_mismatches": len(predicted.symmetric_difference(matrix)),
        "matrix_positive_exact_value_matches": exact,
        "excluded_reasons": reasons,
        "patient_contrast_rows": len(comp),
        "normalization_sign_flips": sum(r["sign_flip"] for r in comp),
        "CD_normalized_positive": sum(s(r["normalized"]) > 0 for r in focal),
        "CD_unnormalized_positive": sum(s(r["unnormalized"]) > 0 for r in focal),
        "CD_normalized_CDAP_opposite": sum(s(r["normalized"]) * s(r["CDAP"]) < 0 for r in focal),
        "CD_unnormalized_CDAP_opposite": sum(
            s(r["unnormalized"]) * s(r["CDAP"]) < 0 for r in focal
        ),
        "strict_local_0001_patients": len(strict),
        "strict_local_0001_sign_changes": sum(
            s(r["normalized"]) * s(r["strict_local_0001"]) < 0 for r in strict
        ),
        "global_0001_SDHC_records": sum(
            float(r["Global.Q.Value"]) <= 0.001 and float(r["Global.PG.Q.Value"]) <= 0.001
            for r in report.values()
            if r["Genes"] == "SDHC"
        ),
        "report_subset_sha256": checksum(report_path),
    }
    assert summary["source_run_precursor_records"] == 6776
    assert summary["patient_contrast_rows"] == 264
    return summary


if __name__ == "__main__":
    output, params = setup(__doc__, ["membership", "final_pr", "selected", "report"])
    summary = audit(params)
    check_sources(params)
    (output / "report_quality_recheck.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

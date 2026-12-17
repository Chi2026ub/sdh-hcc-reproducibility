"""Exploratory proteome-wide export observability audit; no expression effects."""

import collections, csv, json, math, pathlib, re
import numpy as np
import openpyxl
from study_io import check_sources, setup

G = ["SDHA", "SDHB", "SDHC", "SDHD"]


def read_tsv(p):
    with pathlib.Path(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(p, x):
    p = pathlib.Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(x, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


def write(p, rows):
    rows = list(rows)
    p = pathlib.Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        p.write_text("", encoding="utf-8")
        return
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def number(v):
    if v is None or v == "NA" or v == "":
        return np.nan
    x = float(v)
    assert math.isfinite(x) and x >= 0, (v, type(v))
    return x


def extract(R, p):
    arrays = {}
    meta = {}
    numeric_audit = {}
    for key, nhead in [("sepep8", 1), ("protein10", 2), ("mapping9", 8)]:
        src = pathlib.Path(p["sources"][key]["path"])
        book = openpyxl.load_workbook(src, read_only=True, data_only=True)
        ws = book.worksheets[0]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        records = []
        vals = []
        fractional_count = 0
        first_fractional = None
        for i, row in enumerate(it, 2):
            if key == "mapping9":
                if row[0] is not None:
                    records.append({"excel_row": i, **dict(zip(header[:8], row[:8]))})
            else:
                assert row[0] is not None
                records.append(
                    {
                        "excel_row": i,
                        "id": str(row[0]),
                        **({"gene": row[1]} if key == "protein10" else {}),
                    }
                )
                vv = [number(v) for v in row[nhead:]]
                assert len(vv) == 222
                for j, v in enumerate(vv):
                    if math.isfinite(v) and v != int(v):
                        fractional_count += 1
                        if first_fractional is None:
                            first_fractional = {
                                "excel_row": i,
                                "sample": header[nhead + j],
                                "feature": str(row[0]),
                                "value": v,
                            }
                vals.append(vv)
            if i % 8000 == 0:
                print("EXTRACT", key, i, flush=True)
        book.close()
        meta[key] = {"sheet": ws.title, "header": header, "records": records}
        if vals:
            arrays[key] = np.array(vals, dtype=np.float64)
        if vals:
            numeric_audit[key] = {
                "fractional_cells": fractional_count,
                "first_fractional": first_fractional,
                "positive_cells": int((arrays[key] > 0).sum()),
                "explicit_zero_cells": int((arrays[key] == 0).sum()),
                "unobserved_cells": int(np.isnan(arrays[key]).sum()),
            }
    assert meta["sepep8"]["header"][1:] == meta["protein10"]["header"][2:]
    assert len(set(meta["sepep8"]["header"][1:])) == 222
    key_audit = {}
    for key in meta:
        counts = collections.Counter(
            r.get("id", r.get("SEPEP_label")) for r in meta[key]["records"]
        )
        key_audit[key] = {
            "records": len(meta[key]["records"]),
            "unique_ids": len(counts),
            "duplicate_ids": {k: v for k, v in counts.items() if v > 1},
            "duplicate_records": [
                r for r in meta[key]["records"] if counts[r.get("id", r.get("SEPEP_label"))] > 1
            ],
        }
    (R / "cache").mkdir(exist_ok=True)
    np.savez_compressed(R / "cache/original_count_arrays.npz", **arrays)
    save(R / "cache/original_workbook_metadata.json", meta)
    save(R / "source_numeric_value_audit.json", numeric_audit)
    save(R / "source_key_uniqueness_audit.json", key_audit)
    for key in ["sepep8", "protein10"]:
        assert not key_audit[key]["duplicate_ids"], (key, key_audit[key]["duplicate_ids"])
    save(
        R / "extraction_receipt.json",
        {
            "status": "COMPLETE_SOURCE_EXTRACTION_WITH_MAPPING_KEY_REVIEW",
            "source_shapes": {k: list(v.shape) for k, v in arrays.items()},
            "mapping_nonunique_labels": len(key_audit["mapping9"]["duplicate_ids"]),
            "note": "Nonunique mapping labels are preserved. The mapping step excludes genes with conflicting metadata.",
        },
    )
    print("EXTRACT_DONE", {k: list(v.shape) for k, v in arrays.items()}, flush=True)


def seqbin(n):
    return "1" if n == 1 else "2" if n == 2 else "3-5" if n <= 5 else ">5"


def tmcat(n):
    return (
        "unknown/ambiguous"
        if n is None
        else "0 annotated" if n == 0 else "1 annotated" if n == 1 else ">=2 annotated"
    )


def ids(protein_string):
    result = []
    for s in str(protein_string or "").split(","):
        parts = s.split("|")
        result.append(parts[1] if len(parts) >= 3 else s)
    return set(result)


def aggregate(arr, ii):
    a = arr[ii]
    seen = np.isfinite(a).any(axis=0)
    s = np.nansum(a, axis=0)
    s[~seen] = np.nan
    return s


def analyze(R, p):
    meta = json.loads((R / "cache/original_workbook_metadata.json").read_text())
    a = np.load(R / "cache/original_count_arrays.npz")
    S = a["sepep8"]
    P = a["protein10"]
    labels = meta["sepep8"]["header"][1:]
    grouped = collections.defaultdict(list)
    for r in meta["mapping9"]["records"]:
        grouped[r["SEPEP_label"]].append(r)
    m = {}
    conflicted_genes = set()
    mapping_rows = []
    ambiguous_labels = set()
    for label, rr in grouped.items():
        distinct = {tuple((k, str(v)) for k, v in r.items() if k != "excel_row") for r in rr}
        if len(distinct) > 1:
            ambiguous_labels.add(label)
            touched = set(g for r in rr for g in str(r["Sorted_gene_list"] or "").split(",") if g)
            prefix = label.split("_SEPEP.")[0]
            if prefix != "Multiple":
                touched.add(prefix)
            conflicted_genes.update(touched)
            status = "ambiguous mapping label: all affected genes excluded"
        else:
            m[label] = rr[0]
            status = "identical duplicate records collapsed" if len(rr) > 1 else "unique mapping"
        mapping_rows.append(
            {
                "SEPEP_label": label,
                "source_mapping_rows": len(rr),
                "distinct_mapping_records": len(distinct),
                "status": status,
                "gene_lists": " ; ".join(sorted({str(r["Sorted_gene_list"]) for r in rr})),
            }
        )
    write(R / "results/mapping_label_qualification.tsv", mapping_rows)
    gene_units = collections.defaultdict(list)
    units = []
    bad = []
    multi = []
    seqsets = {}
    for i, r in enumerate(meta["sepep8"]["records"]):
        unit = r["id"]
        if unit not in grouped:
            assert unit.startswith("Multiple_gene_BC.") and unit.endswith("_C5"), unit
            bad.append(
                {
                    "unit": unit,
                    "reason": "Exact Dataset9 label absent; author C5 multi-gene label excluded without guessed renaming",
                }
            )
            multi.append(
                {
                    "SEPEP": unit,
                    "mapped_genes": "UNLINKED_C5",
                    "n_genes": None,
                    "positive_cells": int((S[i] > 0).sum()),
                }
            )
            continue
        if unit not in m:
            continue
        mm = m[unit]
        genes = str(mm["Sorted_gene_list"] or "").split(",")
        seqs = str(mm["Sorted_peptide_list"] or "").split(",")
        assert len(set(genes)) == int(mm["Number_of_mapped_gene"]) and len(set(seqs)) == int(
            mm["Number_of_peptide"]
        ), unit
        if len(genes) != 1:
            multi.append(
                {
                    "SEPEP": unit,
                    "mapped_genes": ",".join(genes),
                    "n_genes": len(genes),
                    "positive_cells": int((S[i] > 0).sum()),
                }
            )
            continue
        g = genes[0]
        if not g or g == "NA":
            bad.append({"unit": unit, "reason": "missing gene"})
            continue
        gene_units[g].append(i)
        seqsets[i] = set(seqs)
        units.append(
            {
                "SEPEP": unit,
                "gene": g,
                "n_mapped_sequences": len(seqs),
                "n_mapped_proteins": int(mm["Number_of_mapped_protein"]),
                "class": unit.rsplit("_", 1)[-1],
            }
        )
    write(R / "results/single_gene_SEPEP_units.tsv", units)
    write(R / "results/multigene_SEPEP_units_excluded.tsv", multi)
    write(R / "results/unlinked_source8_labels.tsv", bad)
    prows = collections.defaultdict(list)
    protein_status = []
    for i, r in enumerate(meta["protein10"]["records"]):
        g = str(r["gene"] or "")
        single = bool(g and g != "NA" and not re.search("[,;\\s]", g))
        if single:
            prows[g].append(i)
        protein_status.append(
            {
                "protein_id": r["id"],
                "gene": g,
                "exact_single_gene_field": single,
                "protein_positive_cells": int((P[i] > 0).sum()),
            }
        )
    eligible = {
        g: ii[0]
        for g, ii in prows.items()
        if len(ii) == 1 and g in gene_units and g not in conflicted_genes
    }
    exclusions = []
    for g, ii in prows.items():
        reasons = []
        if len(ii) > 1:
            reasons.append("multiple protein rows")
        if g not in gene_units:
            reasons.append("no unambiguous single-gene SEPEP in Dataset8")
        if g in conflicted_genes:
            reasons.append("affected by ambiguous mapping label")
        if reasons:
            exclusions.append(
                {
                    "gene": g,
                    "protein_rows": len(ii),
                    "has_single_gene_SEPEP": g in gene_units,
                    "reason": "; ".join(reasons),
                }
            )
    write(R / "results/protein_row_field_qualification.tsv", protein_status)
    write(R / "results/gene_exclusions.tsv", exclusions)
    unip = collections.defaultdict(list)
    for r in read_tsv(p["sources"]["uniprot"]["path"]):
        for g in r["Gene Names (primary)"].split():
            unip[g].append(r)
    mito = {r["Symbol"]: r for r in read_tsv(p["sources"]["mitocarta"]["path"])}
    assert len(mito) == 1136
    rows = []
    genes = []
    pv = []
    sv = []
    rv = []
    rep_has = []
    overlaps = []
    for g, pi in sorted(eligible.items()):
        ii = gene_units[g]
        rep = meta["protein10"]["records"][pi]["id"]
        compatible = [
            j
            for j in ii
            if rep in ids(m[meta["sepep8"]["records"][j]["id"]]["Sorted_protein_list"])
        ]
        counts = collections.Counter(s for j in ii for s in seqsets[j])
        nseq = len(counts)
        nseq_rep = len(set(s for j in compatible for s in seqsets[j]))
        dup = [s for s, n in counts.items() if n > 1]
        if dup:
            overlaps.append(
                {"gene": g, "n_overlapping_sequences": len(dup), "sequences": ",".join(sorted(dup))}
            )
        uu = unip.get(g, [])
        tn = {len(re.findall(r"\bTRANSMEM\b", r["Transmembrane"])) for r in uu}
        ntm = next(iter(tn)) if len(tn) == 1 else None
        lengths = sorted({int(r["Length"]) for r in uu})
        mc = mito.get(g)
        row = {
            "gene": g,
            "protein_id": rep,
            "protein_excel_row": meta["protein10"]["records"][pi]["excel_row"],
            "n_single_gene_SEPEP_units": len(ii),
            "n_global_mapped_sequences": nseq,
            "sequence_bin": seqbin(nseq),
            "n_representative_compatible_units": len(compatible),
            "n_representative_compatible_mapped_sequences": nseq_rep,
            "representative_compatible": bool(compatible),
            "n_overlapping_sequences_between_units": len(dup),
            "uniprot_entries": len(uu),
            "uniprot_primary_accessions": ",".join(r["Entry"] for r in uu),
            "TM_count_consistent": ntm,
            "TM_category": tmcat(ntm),
            "length_min": min(lengths) if lengths else None,
            "length_max": max(lengths) if lengths else None,
            "MitoCarta_exact_member": bool(mc),
            "MitoPathways": mc["MitoPathways"] if mc else "",
            "Mito_subcompartment": mc["Sub_compartment"] if mc else "",
        }
        rows.append(row)
        genes.append(g)
        pv.append(P[pi])
        sv.append(aggregate(S, ii))
        rv.append(aggregate(S, compatible) if compatible else np.full(222, np.nan))
        rep_has.append(bool(compatible))
    pv = np.array(pv)
    sv = np.array(sv)
    rv = np.array(rv)
    rep_has = np.array(rep_has, dtype=bool)
    write(R / "inputs/gene_mapping_and_annotations.tsv", rows)
    write(R / "results/within_gene_mapping_sequence_overlaps.tsv", overlaps)
    np.savez_compressed(
        R / "cache/gene_export_arrays.npz",
        protein=pv,
        gene_wide=sv,
        representative_compatible=rv,
        representative_has=rep_has,
    )
    save(R / "cache/gene_export_axes.json", {"genes": genes, "labels": labels})
    f = {
        "Dataset8_units": len(meta["sepep8"]["records"]),
        "Dataset9_mapping_rows": len(meta["mapping9"]["records"]),
        "Dataset9_unique_mapping_labels": len(grouped),
        "Dataset9_nonunique_labels": sum(len(v) > 1 for v in grouped.values()),
        "Dataset9_fully_identical_duplicate_labels_collapsed": sum(
            len(v) > 1 and k in m for k, v in grouped.items()
        ),
        "Dataset9_ambiguous_labels_excluded": len(ambiguous_labels),
        "ambiguous_label_affected_gene_symbols": len(conflicted_genes),
        "Dataset10_genes_excluded_for_mapping_ambiguity": len(conflicted_genes & set(prows)),
        "Dataset8_units_missing_exact_mapping_label": len(bad),
        "Dataset9_labels_absent_Dataset8": len(
            set(grouped) - {r["id"] for r in meta["sepep8"]["records"]}
        ),
        "Dataset8_unambiguous_single_gene_units": len(units),
        "Dataset8_multigene_or_unlinked_C5_units_excluded": len(multi),
        "Dataset10_protein_rows": len(P),
        "Dataset10_single_gene_rows": sum(r["exact_single_gene_field"] for r in protein_status),
        "Dataset10_distinct_single_genes": len(prows),
        "comparable_unique_protein_row_genes": len(genes),
        "representative_compatible_genes": int(rep_has.sum()),
        "genes_with_overlapping_mapped_sequences_between_units": len(overlaps),
        "TM_unknown_or_ambiguous_genes": sum(r["TM_count_consistent"] is None for r in rows),
        "MitoCarta_exact_members": sum(r["MitoCarta_exact_member"] for r in rows),
        "all222_is_export_audit_not_clinical_validation": True,
    }
    save(R / "mapping_qualification.json", f)
    print("MAPPING", json.dumps(f), flush=True)
    summarize(R, p, rows, genes, labels, pv, sv, rv, rep_has)


def bin_index(x):
    return np.select(
        [
            (x > 0) & (x <= 1),
            (x > 1) & (x <= 2),
            (x > 2) & (x <= 5),
            (x > 5) & (x <= 10),
            (x > 10) & (x <= 20),
            x > 20,
        ],
        range(6),
        default=-1,
    )


def stats(g, p, s):
    pp = p > 0
    ss = s > 0
    co = pp & ss
    n = int(pp.sum())
    drop = pp & ~ss
    both_finite = np.isfinite(p) & np.isfinite(s)
    pos = p[pp]
    return {
        "gene": g,
        "protein_positive": n,
        "SEPEP_positive": int(ss.sum()),
        "co_positive": int(co.sum()),
        "protein_positive_SEPEP_absent": int(drop.sum()),
        "absent_rate": float(drop.sum() / n) if n else None,
        "allNA_among_protein_positive": int((pp & ~np.isfinite(s)).sum()),
        "explicit_zero_among_protein_positive": int((pp & np.isfinite(s) & (s == 0)).sum()),
        "SEPEP_positive_protein_nonpositive": int((ss & ~pp).sum()),
        "exact_count_equal_co_positive": int((co & (p == s)).sum()),
        "median_positive_protein_PSM": float(np.median(pos)) if len(pos) else None,
        "median_positive_SEPEP_PSM": float(np.median(s[ss])) if ss.any() else None,
        "co_positive_SEPEP_sum_exceeds_protein": int((co & (s > p)).sum()),
    }


def summarize(R, p, features, genes, labels, pv, sv, rv, rep_has):
    b = read_tsv(p["sources"]["prior_28_bridge"]["path"])
    prior = {r["new_FragPipe_and_SEPEP_label"] for r in b}
    assert len(prior) == 56 and prior <= set(labels)
    sets = {
        "all222": np.ones(len(labels), dtype=bool),
        "prior56": np.array([l in prior for l in labels]),
        "N111": np.array([l.endswith("_N") for l in labels]),
        "T111": np.array([l.endswith("_T") for l in labels]),
    }
    gene_rows = []
    global_rows = []
    binrows = []
    group_rows = []
    peers = []
    standards = []
    peer_members = []
    bin_names = ["(0,1]", "(1,2]", "(2,5]", "(5,10]", "(10,20]", ">20"]
    fi = {r["gene"]: r for r in features}
    di = genes.index("SDHD")
    all_sdh = np.array([g in G for g in genes])
    for branch, smat, elig in [
        ("gene_wide", sv, np.ones(len(genes), dtype=bool)),
        ("representative_compatible", rv, rep_has),
    ]:
        for pop, cols in sets.items():
            pp = pv[:, cols]
            ss = smat[:, cols]
            ncols = int(cols.sum())
            summ = {}
            for i, g in enumerate(genes):
                if not elig[i]:
                    continue
                z = stats(g, pp[i], ss[i])
                summ[g] = z
                gene_rows.append(
                    {
                        "branch": branch,
                        "population": pop,
                        "source_columns": ncols,
                        **z,
                        **{
                            k: fi[g][k]
                            for k in [
                                "sequence_bin",
                                "n_global_mapped_sequences",
                                "n_representative_compatible_mapped_sequences",
                                "TM_category",
                                "MitoCarta_exact_member",
                            ]
                        },
                    }
                )
            bg = np.array([elig[i] and g not in G for i, g in enumerate(genes)])
            ep = (pp > 0) & bg[:, None]
            es = ss > 0
            missing = ep & ~es
            valid = [
                z["absent_rate"]
                for g, z in summ.items()
                if g not in G and z["protein_positive"] > 0
            ]
            global_rows.append(
                {
                    "branch": branch,
                    "population": pop,
                    "n_columns": ncols,
                    "non_SDH_comparable_genes": int(bg.sum()),
                    "protein_positive_cells": int(ep.sum()),
                    "protein_positive_SEPEP_absent_cells": int(missing.sum()),
                    "pooled_absent_rate": float(missing.sum() / ep.sum()),
                    "equal_gene_mean_absent_rate": float(np.mean(valid)),
                    "equal_gene_median_absent_rate": float(np.median(valid)),
                    "genes_with_any_absence": sum(
                        z["protein_positive_SEPEP_absent"] > 0
                        for g, z in summ.items()
                        if g not in G
                    ),
                    "genes_with_any_protein_positive": len(valid),
                }
            )
            bi = bin_index(pp)
            for k, name in enumerate(bin_names):
                for target in ["non_SDH_background", "SDHD"]:
                    cell = (bi == k) & (
                        bg[:, None]
                        if target == "non_SDH_background"
                        else (np.arange(len(genes)) == di)[:, None]
                    )
                    den = int(cell.sum())
                    num = int((cell & ~es).sum())
                    binrows.append(
                        {
                            "branch": branch,
                            "population": pop,
                            "target": target,
                            "protein_PSM_bin": name,
                            "positive_protein_cells": den,
                            "SEPEP_absent_cells": num,
                            "absent_rate": num / den if den else None,
                        }
                    )
            for axis in ["sequence_bin", "TM_category", "MitoCarta_exact_member"]:
                for value in sorted({str(r[axis]) for r in features}):
                    gi = bg & np.array([str(r[axis]) == value for r in features])
                    cell = (pp > 0) & gi[:, None]
                    den = int(cell.sum())
                    num = int((cell & ~es).sum())
                    rates = [
                        summ[g]["absent_rate"]
                        for i, g in enumerate(genes)
                        if gi[i] and summ[g]["protein_positive"] > 0
                    ]
                    group_rows.append(
                        {
                            "branch": branch,
                            "population": pop,
                            "axis": axis,
                            "value": value,
                            "genes": int(gi.sum()),
                            "genes_with_positive_protein": len(rates),
                            "protein_positive_cells": den,
                            "SEPEP_absent_cells": num,
                            "pooled_absent_rate": num / den if den else None,
                            "equal_gene_mean_absent_rate": float(np.mean(rates)) if rates else None,
                        }
                    )
            if pop not in ["all222", "prior56"]:
                continue
            d = summ["SDHD"]
            df = fi["SDHD"]
            support = [g for g, z in summ.items() if g not in G and z["protein_positive"] >= 20]
            for level in range(5):
                controls = []
                for g in support:
                    z = summ[g]
                    ff = fi[g]
                    if level >= 1 and not (
                        0.5
                        <= z["median_positive_protein_PSM"] / d["median_positive_protein_PSM"]
                        <= 2
                        and abs(z["protein_positive"] / ncols - d["protein_positive"] / ncols)
                        <= 0.15
                    ):
                        continue
                    if level >= 2 and ff["sequence_bin"] != df["sequence_bin"]:
                        continue
                    if level >= 3 and ff["TM_category"] != df["TM_category"]:
                        continue
                    if level >= 4 and ff["MitoCarta_exact_member"] != df["MitoCarta_exact_member"]:
                        continue
                    controls.append(g)
                vv = [summ[g]["absent_rate"] for g in controls]
                dr = d["absent_rate"]
                peers.append(
                    {
                        "branch": branch,
                        "population": pop,
                        "nested_level": level,
                        "controls": len(vv),
                        "SDHD_rate": dr,
                        "control_equal_gene_mean_rate": float(np.mean(vv)) if vv else None,
                        "control_median_rate": float(np.median(vv)) if vv else None,
                        "control_q25_rate": float(np.quantile(vv, 0.25)) if vv else None,
                        "control_q75_rate": float(np.quantile(vv, 0.75)) if vv else None,
                        "controls_below_SDHD": sum(x < dr - 1e-12 for x in vv),
                        "controls_equal_SDHD": sum(abs(x - dr) <= 1e-12 for x in vv),
                        "controls_above_SDHD": sum(x > dr + 1e-12 for x in vv),
                        "difference_vs_equal_gene_mean": dr - float(np.mean(vv)) if vv else None,
                    }
                )
                for g in controls:
                    peer_members.append(
                        {
                            "branch": branch,
                            "population": pop,
                            "nested_level": level,
                            "gene": g,
                            **summ[g],
                            **{
                                k: fi[g][k]
                                for k in ["sequence_bin", "TM_category", "MitoCarta_exact_member"]
                            },
                        }
                    )
            expected = []
            obs = []
            ncontrols = []
            cellrows = []
            for j in np.flatnonzero(pp[di] > 0):
                ci = bg & (bi[:, j] == bi[di, j])
                n = int(ci.sum())
                used = n >= 20
                rate = float((~es[ci, j]).mean()) if n else None
                cellrows.append(
                    {
                        "branch": branch,
                        "population": pop,
                        "sample": np.array(labels)[cols][j],
                        "SDHD_protein_PSM": float(pp[di, j]),
                        "SDHD_SEPEP_absent": not bool(es[di, j]),
                        "n_other_genes_same_sample_and_PSM_bin": n,
                        "background_rate": rate,
                        "retained_min20": used,
                    }
                )
                if used:
                    expected.append(rate)
                    obs.append(not es[di, j])
                    ncontrols.append(n)
            standards.append(
                {
                    "branch": branch,
                    "population": pop,
                    "SDHD_positive_cells": d["protein_positive"],
                    "retained_cells": len(obs),
                    "excluded_support_cells": d["protein_positive"] - len(obs),
                    "min_controls": min(ncontrols) if ncontrols else None,
                    "SDHD_observed_absent_rate_same_retained": float(np.mean(obs)) if obs else None,
                    "background_standardized_absent_rate": (
                        float(np.mean(expected)) if expected else None
                    ),
                    "difference": float(np.mean(obs) - np.mean(expected)) if obs else None,
                }
            )
            write(R / f"results/sample_count_standardization_{branch}_{pop}.tsv", cellrows)
    write(R / "results/gene_observation_summary.tsv", gene_rows)
    write(R / "results/global_observation_summary.tsv", global_rows)
    write(R / "results/PSM_bin_summary.tsv", binrows)
    write(R / "results/feature_strata_summary.tsv", group_rows)
    write(R / "results/SDHD_nested_peer_summary.tsv", peers)
    write(R / "results/SDHD_nested_peer_members.tsv", peer_members)
    write(R / "results/SDHD_sample_count_standardization.tsv", standards)
    save(
        R / "analysis_summary.json",
        {
            "global": global_rows,
            "SDH_all222": [r for r in gene_rows if r["gene"] in G and r["population"] == "all222"],
            "nested_SDHD_peers": peers,
            "SDHD_sample_count_standardization": standards,
            "no_expression_effects": True,
            "no_independent_validation": True,
            "no_causal_bias_fraction": True,
        },
    )
    print(
        "SUMMARY",
        json.dumps(
            {
                "global_all222": [r for r in global_rows if r["population"] == "all222"],
                "SDHD_peers": [r for r in peers if r["population"] == "all222"],
                "standardization": standards,
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    keys = ["sepep8", "mapping9", "protein10", "uniprot", "mitocarta", "prior_28_bridge"]
    R, params = setup(__doc__, keys)
    extract(R, params)
    analyze(R, params)
    check_sources(params)

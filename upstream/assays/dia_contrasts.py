"""Frozen descriptive analysis of same-patient RNA/TMT/DIA source quantities.

No hypothesis tests, imputation, new cohort claims, or pooled native scales.
"""

from pathlib import Path
from itertools import product
from datetime import datetime, timezone, timedelta
import hashlib, json, os, re
import numpy as np
import pandas as pd

from study_io import setup

CANONICAL = {"SDHA": "P31040", "SDHB": "P21912", "SDHC": "Q99643", "SDHD": "O14521"}
MODALITIES = ["RNA", "TMT", "DIA_final_PG", "DIA_first_PG", "DIA_final_unique", "DIA_first_unique"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def is_yes(value):
    return str(value).lower() == "true"


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def as_finite(value):
    try:
        v = float(value)
        return v if np.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def sign(value, epsilon):
    if value is None or not np.isfinite(value):
        return None
    return 1 if value > epsilon else -1 if value < -epsilon else 0


def spearman(a, b):
    x = pd.Series(a, dtype=float).rank(method="average").to_numpy()
    y = pd.Series(b, dtype=float).rank(method="average").to_numpy()
    if len(x) < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def analyze(ROOT, params, write_outputs=True):
    source_paths = {k: Path(info["path"]) for k, info in params["sources"].items()}
    before = {k: info["sha256"] for k, info in params["sources"].items()}
    bridge = read_tsv(source_paths["qualified_bridge"])
    linkage = read_tsv(source_paths["frozen_linkage"])
    rna = read_tsv(source_paths["RNA_values"])
    tmt = read_tsv(source_paths["TMT_values"])
    frozen = read_tsv(source_paths["legacy_contrasts"])
    assert bridge["rna_patient_id"].is_unique and len(bridge) == 46
    assert rna["rna_sample_id"].is_unique
    assert tmt["sample_id"].is_unique
    assert not frozen.duplicated(["rna_patient_id", "contrast"]).any()
    assert len(frozen) == 936

    genes = list(CANONICAL)
    pairs = [
        ("SDHC", "SDHA"),
        ("SDHC", "SDHB"),
        ("SDHC", "SDHD"),
        ("SDHA", "SDHB"),
        ("SDHA", "SDHD"),
        ("SDHB", "SDHD"),
    ]
    labels = [" - ".join(pair) for pair in pairs]
    epsilon = 1e-12
    rna_idx = rna.set_index("rna_sample_id")
    tmt_idx = tmt.set_index("sample_id")
    link_idx = linkage.set_index("rna_patient_id")
    frozen_idx = frozen.set_index(["rna_patient_id", "contrast"])

    dia_tables = {}
    dia_columns = {}
    target_annotations = []
    for modality in MODALITIES[2:]:
        df = read_tsv(source_paths[modality])
        sample_cols = [c for c in df.columns if c.lower().endswith(".raw")]
        mapping = {re.search(r"HCC_(.+)\.raw$", c).group(1): c for c in sample_cols}
        assert len(mapping) == len(sample_cols) == 124
        targets = {}
        for gene in genes:
            target = df[df["Genes"] == gene]
            assert len(target) == 1, (modality, gene, "nonunique gene mapping")
            row = target.iloc[0]
            if modality.endswith("_PG"):
                assert row["Protein.Group"] == CANONICAL[gene]
                assert row["Protein.Ids"] == CANONICAL[gene]
                assert row["Genes"] == gene
            targets[gene] = row
            target_annotations.append(
                {
                    "modality": modality,
                    "gene": gene,
                    "canonical_accession": CANONICAL[gene],
                    "source_gene": row["Genes"],
                    "source_protein_group": row.get("Protein.Group", ""),
                    "source_matrix_rows": len(df),
                    "source_sample_columns": len(sample_cols),
                }
            )
        dia_tables[modality] = targets
        dia_columns[modality] = mapping

    def complete(br, modality):
        for tissue in ("DIA_tumour_raw", "DIA_NAT_raw"):
            sample = dia_columns[modality][br[tissue]]
            for gene in genes:
                value = as_finite(dia_tables[modality][gene][sample])
                if value is None or value <= 0:
                    return False
        return True

    # Preserve the order of the source bridge for paired comparisons.
    author_ids = bridge["rna_patient_id"].tolist()
    cohorts = {
        name: [row["rna_patient_id"] for _, row in bridge.iterrows() if complete(row, modality)]
        for name, modality in (
            ("platform_44", "DIA_final_PG"),
            ("processing_common_41", "DIA_first_PG"),
        )
    }
    p44 = set(cohorts["platform_44"])
    p41 = set(cohorts["processing_common_41"])
    assert p41 <= p44 and len(p44) == 44 and len(p41) == 41
    gene_rows = []
    values = {}
    meta = {}
    for _, br in bridge.iterrows():
        pid = br["rna_patient_id"]
        lr = link_idx.loc[pid]
        assert isinstance(lr, pd.Series) and is_yes(br["exact_key_pass"])
        assert lr["pdc_normal_sample_id"] == br["DIA_NAT_raw"]
        assert lr["pdc_tumour_sample_id"] == br["DIA_tumour_raw"] == lr["rna_tumour_alias"]
        assert lr["rna_adjacent_alias"] == br["paper_NAT_alias"]
        assert lr["pdc_case_id"] == br["pdc_case_id"] and lr["plex"] == br["plex"]
        meta[pid] = {
            "pdc_case_id": br["pdc_case_id"],
            "pdc_patient_id": br["pdc_patient_id"],
            "plex": br["plex"],
            "NAT_subtype": br["NAT_subtype"],
            "DIA_tumour_raw": br["DIA_tumour_raw"],
            "DIA_NAT_raw": br["DIA_NAT_raw"],
        }
        for modality in MODALITIES:
            for tissue in ["T", "N"]:
                if modality == "RNA":
                    sample = (
                        lr["rna_tumour_sample_id"]
                        if tissue == "T"
                        else lr["rna_adjacent_sample_id"]
                    )
                else:
                    sample = br["DIA_tumour_raw"] if tissue == "T" else br["DIA_NAT_raw"]
                for gene in genes:
                    if modality == "RNA":
                        raw = rna_idx.loc[sample, gene]
                    elif modality == "TMT":
                        assert tmt_idx.loc[sample, "patient_id"] == br["pdc_patient_id"]
                        assert tmt_idx.loc[sample, "tissue"] == tissue
                        assert is_yes(tmt_idx.loc[sample, "primary_pair_eligible"])
                        raw = tmt_idx.loc[sample, gene]
                    else:
                        raw = dia_tables[modality][gene][dia_columns[modality][sample]]
                    finite = as_finite(raw)
                    if modality in ["RNA", "TMT"]:
                        native = finite
                        status = (
                            "finite_source_log2" if native is not None else "invalid_source_log2"
                        )
                        transform = "retain_source_log2"
                    else:
                        native = (
                            float(np.log2(finite)) if finite is not None and finite > 0 else None
                        )
                        status = (
                            "positive_finite_source_quantity"
                            if native is not None
                            else (
                                "source_empty"
                                if str(raw) == ""
                                else "nonpositive_or_nonfinite_source_quantity"
                            )
                        )
                        transform = "log2_positive_finite_quantity"
                    values[(pid, modality, tissue, gene)] = native
                    gene_rows.append(
                        {
                            "rna_patient_id": pid,
                            **meta[pid],
                            "modality": modality,
                            "tissue": tissue,
                            "source_sample_id": sample,
                            "gene": gene,
                            "raw_source_token": raw,
                            "transform": transform,
                            "native_log_value": native,
                            "source_status": status,
                            "in_platform_44": pid in p44,
                            "in_common_processing_41": pid in p41,
                        }
                    )

    contrast_rows = []
    reconstruction = []
    frozen_rows = []
    for pid in author_ids:
        for (g1, g2), label in zip(pairs, labels):
            fr = frozen_idx.loc[(pid, label)]
            assert fr["pdc_case_id"] == meta[pid]["pdc_case_id"] and fr["plex"] == meta[pid]["plex"]
            assert fr["pdc_patient_id"] == meta[pid]["pdc_patient_id"]
            frozen_rows.append(
                {
                    "rna_patient_id": pid,
                    **meta[pid],
                    "contrast": label,
                    "RNA_D": fr["RNA_D"],
                    "protein_D": fr["protein_D"],
                }
            )
            for modality in MODALITIES:
                needed = [
                    values[(pid, modality, tissue, g)]
                    for g, tissue in [(g1, "T"), (g1, "N"), (g2, "T"), (g2, "N")]
                ]
                computed = (
                    (needed[0] - needed[1]) - (needed[2] - needed[3])
                    if all(v is not None for v in needed)
                    else None
                )
                if modality in ["RNA", "TMT"]:
                    original = float(fr["RNA_D" if modality == "RNA" else "protein_D"])
                    assert computed is not None
                    delta = abs(computed - original)
                    assert delta <= 2e-10, (pid, label, modality, delta)
                    reconstruction.append(
                        {
                            "rna_patient_id": pid,
                            "contrast": label,
                            "modality": modality,
                            "reconstructed_D": computed,
                            "frozen_D": original,
                            "absolute_difference": delta,
                        }
                    )
                    d = original
                else:
                    d = computed
                contrast_rows.append(
                    {
                        "rna_patient_id": pid,
                        **meta[pid],
                        "contrast": label,
                        "gene_1": g1,
                        "gene_2": g2,
                        "modality": modality,
                        "D": d,
                        "sign": sign(d, epsilon),
                        "available": d is not None,
                        "in_platform_44": pid in p44,
                        "in_common_processing_41": pid in p41,
                    }
                )
    contrasts = pd.DataFrame(contrast_rows)
    assert len(contrasts) == 46 * 6 * 6
    cidx = contrasts.set_index(["rna_patient_id", "contrast", "modality"])
    summarize_modalities = {
        "platform_44": ["RNA", "TMT", "DIA_final_PG", "DIA_final_unique"],
        "processing_common_41": ["RNA", "TMT", "DIA_first_PG", "DIA_final_PG", "DIA_first_unique"],
    }
    summary = []
    for cohort, modalities in summarize_modalities.items():
        ids = cohorts[cohort]
        n = len(ids)
        for label in labels:
            for modality in modalities:
                ds = np.array([cidx.loc[(pid, label, modality), "D"] for pid in ids], dtype=float)
                assert np.isfinite(ds).all(), (cohort, label, modality)
                ss = np.array([sign(v, epsilon) for v in ds])
                counts = {v: int(np.sum(ss == v)) for v in [-1, 0, 1]}
                assert sum(counts.values()) == n
                summary.append(
                    {
                        "cohort": cohort,
                        "contrast": label,
                        "modality": modality,
                        "N": n,
                        "n_positive": counts[1],
                        "n_zero": counts[0],
                        "n_negative": counts[-1],
                        "positive_share": counts[1] / n,
                        "positive_percent": 100 * counts[1] / n,
                        "negative_percent": 100 * counts[-1] / n,
                        "native_mean_D": float(np.mean(ds)),
                        "native_median_D": float(np.median(ds)),
                        "native_min_D": float(np.min(ds)),
                        "native_max_D": float(np.max(ds)),
                        "n_TMT_plexes": len({meta[pid]["plex"] for pid in ids}),
                    }
                )
    comparisons = [
        ("platform_44", "RNA", "TMT", "platform"),
        ("platform_44", "RNA", "DIA_final_PG", "platform"),
        ("platform_44", "TMT", "DIA_final_PG", "platform"),
        ("processing_common_41", "DIA_first_PG", "DIA_final_PG", "processing"),
        ("platform_44", "DIA_final_PG", "DIA_final_unique", "aggregation"),
        ("processing_common_41", "DIA_first_PG", "DIA_first_unique", "aggregation"),
    ]
    paired = []
    cells = []
    processing_rows = []
    for cohort, a, b, kind in comparisons:
        ids = cohorts[cohort]
        n = len(ids)
        for label in labels:
            xa = np.array([cidx.loc[(pid, label, a), "D"] for pid in ids], dtype=float)
            xb = np.array([cidx.loc[(pid, label, b), "D"] for pid in ids], dtype=float)
            assert np.isfinite(xa).all() and np.isfinite(xb).all()
            sa = np.array([sign(v, epsilon) for v in xa])
            sb = np.array([sign(v, epsilon) for v in xb])
            counts = {
                (u, v): int(np.sum((sa == u) & (sb == v))) for u, v in product([-1, 0, 1], repeat=2)
            }
            assert sum(counts.values()) == n
            same = int(np.sum(sa == sb))
            opposite = int(np.sum(sa * sb == -1))
            zero_mismatch = n - same - opposite
            rho = spearman(xa, xb)
            row = {
                "cohort": cohort,
                "comparison_kind": kind,
                "contrast": label,
                "modality_A": a,
                "modality_B": b,
                "N": n,
                "A_positive": int(np.sum(sa == 1)),
                "B_positive": int(np.sum(sb == 1)),
                "positive_share_gap_pp_A_minus_B": 100 * int(np.sum(sa == 1) - np.sum(sb == 1)) / n,
                "n_sign_agree": same,
                "sign_agreement_percent": 100 * same / n,
                "n_strict_opposite": opposite,
                "strict_opposite_percent": 100 * opposite / n,
                "n_zero_nonzero_disagree": zero_mismatch,
                "Spearman_rho": rho,
                "Spearman_status": (
                    "defined" if rho is not None else "undefined_constant_rank_vector"
                ),
                "n_A_positive_B_negative": counts[(1, -1)],
                "n_A_negative_B_positive": counts[(-1, 1)],
                "n_both_positive": counts[(1, 1)],
                "n_both_negative": counts[(-1, -1)],
                "n_TMT_plexes": len({meta[pid]["plex"] for pid in ids}),
            }
            if kind in ["processing", "aggregation"]:
                delta = xb - xa
                row.update(
                    mean_D_B_minus_A=float(np.mean(delta)),
                    median_D_B_minus_A=float(np.median(delta)),
                    max_abs_D_B_minus_A=float(np.max(np.abs(delta))),
                    n_abs_D_difference_gt_2e_10=int(np.sum(np.abs(delta) > 2e-10)),
                )
            paired.append(row)
            for (u, v), count in counts.items():
                cells.append(
                    {
                        "cohort": cohort,
                        "comparison_kind": kind,
                        "contrast": label,
                        "modality_A": a,
                        "modality_B": b,
                        "sign_A": u,
                        "sign_B": v,
                        "count": count,
                        "N": n,
                    }
                )
            if kind == "processing":
                for pid, da, db, ss_a, ss_b in zip(ids, xa, xb, sa, sb):
                    processing_rows.append(
                        {
                            "rna_patient_id": pid,
                            **meta[pid],
                            "contrast": label,
                            "DIA_first_PG_D": float(da),
                            "DIA_final_PG_D": float(db),
                            "D_final_minus_first": float(db - da),
                            "sign_first": int(ss_a),
                            "sign_final": int(ss_b),
                            "strict_opposite": bool(ss_a * ss_b == -1),
                            "sign_agrees": bool(ss_a == ss_b),
                        }
                    )

    coverage_rows = []
    for modality in MODALITIES:
        for label in labels:
            sub = contrasts[(contrasts["modality"] == modality) & (contrasts["contrast"] == label)]
            good = sub[sub["available"]]
            coverage_rows.append(
                {
                    "modality": modality,
                    "contrast": label,
                    "author_denominator": 46,
                    "n_available": len(good),
                    "n_unavailable": 46 - len(good),
                    "unavailable_patients": "|".join(sub.loc[~sub["available"], "rna_patient_id"]),
                }
            )
    cohort_rows = []
    for pid in author_ids:
        cohort_rows.append(
            {
                "rna_patient_id": pid,
                **meta[pid],
                "in_platform_44": pid in p44,
                "in_common_processing_41": pid in p41,
                "exclusion_or_coverage_note": (
                    "common_complete"
                    if pid in p41
                    else (
                        "final_complete_first_incomplete"
                        if pid in p44
                        else "final_SDHD_incomplete_no_imputation"
                    )
                ),
            }
        )
    frames = {
        "patient_contrasts": contrasts,
        "platform_summary": pd.DataFrame(summary),
        "pairwise_summary": pd.DataFrame(paired),
        "sign_contingencies": pd.DataFrame(cells),
        "processing_patient_changes": pd.DataFrame(processing_rows),
        "coverage_summary": pd.DataFrame(coverage_rows),
        "cohort_membership": pd.DataFrame(cohort_rows),
        "target_annotations": pd.DataFrame(target_annotations),
        "RNA_TMT_reconstruction": pd.DataFrame(reconstruction),
        "selected_source_gene_values": pd.DataFrame(gene_rows),
        "frozen_RNA_TMT_46": pd.DataFrame(frozen_rows),
    }
    assert (
        len(frames["platform_summary"]) == 54
        and len(frames["pairwise_summary"]) == 36
        and len(frames["sign_contingencies"]) == 324
    )
    assert len(frames["RNA_TMT_reconstruction"]) == 46 * 6 * 2
    for modality, nset, expected in [("DIA_final_PG", p44, 44), ("DIA_first_PG", p41, 41)]:
        complete = {
            pid
            for pid in author_ids
            if all(pd.notna(cidx.loc[(pid, label, modality), "D"]) for label in labels)
        }
        assert complete == nset and len(complete) == expected
    after = {key: sha(path) for key, path in source_paths.items()}
    assert after == before, "Source changed during computation"
    recon = frames["RNA_TMT_reconstruction"]
    validation = {
        "input_sha256_unchanged_after": True,
        "author_patients": 46,
        "platform_patients": 44,
        "common_processing_patients": 41,
        "all_contrast_rows": len(contrasts),
        "reconstructed_RNA_TMT_values": len(recon),
        "max_abs_RNA_reconstruction_error": float(
            recon.loc[recon["modality"] == "RNA", "absolute_difference"].max()
        ),
        "max_abs_TMT_reconstruction_error": float(
            recon.loc[recon["modality"] == "TMT", "absolute_difference"].max()
        ),
        "source_target_rows_unique_canonical": True,
        "no_imputation": True,
        "ties_retained_in_denominators": True,
        "new_tests_or_intervals": False,
        "TMT_plexes_platform44": len({meta[p]["plex"] for p in p44}),
        "TMT_plexes_common41": len({meta[p]["plex"] for p in p41}),
        "input_hashes": before,
    }
    if write_outputs:
        result = ROOT / "results"
        inputs = ROOT / "inputs"
        result.mkdir(exist_ok=True)
        inputs.mkdir(exist_ok=True)
        for name, df in frames.items():
            dest = (
                inputs
                if name
                in [
                    "selected_source_gene_values",
                    "frozen_RNA_TMT_46",
                    "cohort_membership",
                    "target_annotations",
                ]
                else result
            )
            df.to_csv(
                dest / (name + ".tsv"), sep="\t", index=False, na_rep="", float_format="%.17g"
            )
        (result / "calculation_validation.json").write_text(
            json.dumps(validation, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        manifest = {
            "computed_at_local": datetime.now(timezone(timedelta(hours=8))).isoformat(),
            "descriptive_only": True,
            "software": {
                "python": os.sys.version,
                "numpy": np.__version__,
                "pandas": pd.__version__,
            },
            "output_files": [
                {
                    "relative_path": str(p.relative_to(ROOT)),
                    "bytes": p.stat().st_size,
                    "sha256": sha(p),
                }
                for p in sorted(list(result.glob("*.tsv")) + list(inputs.glob("*.tsv")))
            ],
        }
        (result / "calculation_manifest.json").write_text(
            json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
        )
    return {"frames": frames, "validation": validation}


if __name__ == "__main__":
    keys = [
        "qualified_bridge",
        "frozen_linkage",
        "RNA_values",
        "TMT_values",
        "legacy_contrasts",
        *MODALITIES[2:],
    ]
    output, params = setup(__doc__, keys)
    result = analyze(output, params)
    print(json.dumps(result["validation"], indent=2))

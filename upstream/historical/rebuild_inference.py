"""Rebuild the two historical study summaries from the archived v07 inputs."""

import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


# Only the five inputs used in these two analyses are required.
INPUT_SHA256 = {
    "paired_patient_differences.tsv": "13013f14c89f6dcff66c5cdb37fd74143c883e7c4c4c354e21e581999d172818",
    "reporting_primary_effects.tsv": "62eb5a834e1f49c9be215b424ed5856582ef5b02af0530111c36113172fcd6b9",
    "main_effects_diagnosis_restricted.tsv": "12858dff01c5f4ce1cc1382d4b3e4b4eddb8b517ed1e1d3ab16267f4e4e7e403",
    "direction_intervals_revised.tsv": "a5d44574c4f6145578618f5b9c36ec8b1fe37018e2568785210dc81c9447bd18",
    "gao_cluster_sensitivity.tsv": "750a109bf0e3b3b04b7673d47d76ae74edfca4c69bd67d8c39456ae379f7ba20",
}
GAO = "Gao2019_protein"
KEY = ["dataset", "contrast"]


def load_inputs(folder):
    frames = {}
    for name, digest in INPUT_SHA256.items():
        data = (folder / name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"File differs from the archived v07 input: {name}")
        frames[name] = pd.read_csv(BytesIO(data), sep="\t")
    return frames


def adjust(frame, expected):
    """Adjust within each dataset and across the entire post hoc family."""
    groups = frame.groupby("dataset", sort=False)
    if len(frame) != expected or frame.duplicated(KEY).any() or not groups.size().eq(6).all():
        raise ValueError(f"Expected {expected} unique rows, six contrasts per dataset")
    if not frame["current_p"].between(0, 1).all():
        raise ValueError("Invalid or missing test probability")
    for method, label in (("fdr_bh", "BH"), ("fdr_by", "BY")):
        for _, part in groups:
            frame.loc[part.index, f"current_q_{label}6"] = multipletests(
                part["current_p"], method=method
            )[1]
    for method, label in (("fdr_bh", "BH"), ("fdr_by", "BY")):
        frame[f"current_q_{label}{expected}"] = multipletests(
            frame["current_p"], method=method
        )[1]


def mean_table(inputs, clusters):
    observations = inputs["paired_patient_differences.tsv"].groupby(KEY, sort=False)
    welch = inputs["main_effects_diagnosis_restricted.tsv"].set_index(KEY)
    rows = []
    for r in inputs["reporting_primary_effects.tsv"].itertuples():
        key = (r.dataset, r.contrast)
        if r.dataset == GAO:
            cluster = clusters.loc[(r.contrast, "mean_D"), :]
            mean, se, df = cluster.estimate, cluster.cluster_se, cluster.df
            low, high, p = cluster.cr1_ci_low, cluster.cr1_ci_high, cluster.p_cluster_t
            test = "CR1 cluster t(32); 33 TMT plexes"
        elif r.design == "paired":
            d = observations.get_group(key)["D"].to_numpy()
            if len(d) != r.n_pairs or not np.isfinite(d).all():
                raise ValueError(f"Check paired observations for {key}")
            mean, se, df = d.mean(), stats.sem(d), len(d) - 1
            low, high = stats.t.interval(0.95, df, loc=mean, scale=se)
            p = stats.ttest_1samp(d, 0).pvalue
            test = "paired-difference t; independent patients"
        elif r.design == "unpaired":
            mean, low, high, p = r.estimate, r.ci95_low, r.ci95_high, r.p_main
            df = welch.loc[key, "welch_df"]
            se = (high - low) / (2 * stats.t.ppf(0.975, df))
            test = "Welch t; independent patient/donor groups"
        else:
            raise ValueError(f"Unknown design for {key}")
        if not np.isclose(mean, r.estimate, atol=1e-12, rtol=0):
            raise ValueError(f"Mean differs from the archived estimate for {key}")
        rows.append({
            "dataset": r.dataset, "modality": r.modality, "design": r.design,
            "contrast": r.contrast, "n_pairs": r.n_pairs,
            "n_tumor_patients": r.n_tumor_patients, "n_normal_donors": r.n_normal_donors,
            "estimate": mean, "ci95_low": low, "ci95_high": high,
            "se": se, "df": df, "current_p": p, "current_test": test,
            "legacy_p": r.p_main, "legacy_q_BH6": r.q_BH6, "legacy_q_BY6": r.q_BY6,
            "legacy_ci95_low": r.ci95_low, "legacy_ci95_high": r.ci95_high,
        })
    means = pd.DataFrame(rows)
    adjust(means, 42)
    for _, part in means.groupby("modality"):
        means.loc[part.index, "current_q_BY_modality"] = multipletests(
            part["current_p"], method="fdr_by"
        )[1]
        means.loc[part.index, "modality_family_size"] = len(part)
    means["governing_family"] = "MEAN42_BY_post_hoc"
    means["current_supported"] = means["current_q_BY42"] < 0.05
    return means


def direction_table(inputs, clusters):
    frame = inputs["direction_intervals_revised.tsv"]
    historical = ("q_", "p_", "mean_q_", "mean_p_")
    frame = frame.rename(columns={c: "legacy_" + c for c in frame if c.startswith(historical)})
    for i, r in frame.iterrows():
        if r.dataset == GAO:
            p = clusters.loc[(r.contrast, "proportion_positive"), "p_cluster_t"]
            test = "CR1 indicator t(32); 33 TMT plexes"
        else:
            p = stats.binomtest(int(r.n_positive), int(r.n_nonzero), 0.5).pvalue
            test = "two-sided exact binomial; independent patients"
        frame.loc[i, "current_p"] = p
        frame.loc[i, "current_test"] = test
    adjust(frame, 36)
    frame["governing_family"] = "DIRECTION36_mixed_BY_post_hoc"
    frame["current_supported"] = frame["current_q_BY36"] < 0.05
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Archived TSV directory")
    parser.add_argument("--output", type=Path, required=True, help="New directory to create")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose an output directory that does not already exist")
    inputs = load_inputs(args.inputs)
    clusters = inputs["gao_cluster_sensitivity.tsv"].set_index(["contrast", "estimand"])
    means = mean_table(inputs, clusters)
    directions = direction_table(inputs, clusters)
    args.output.mkdir(parents=True, exist_ok=False)
    for name, frame in (("mean", means), ("direction", directions)):
        path = args.output / f"current_{name}_inference.tsv"
        frame.to_csv(path, mode="x", sep="\t", index=False, lineterminator="\n")
        print(f"{path.name}: {len(frame)} rows")


if __name__ == "__main__":
    main()

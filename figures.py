"""Render the manuscript figures from the locked source tables."""

import csv
import hashlib
import json
import math

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


BLUE = "#27647B"
RUST = "#B85C38"
GREY = "#8A9297"
LIGHT_GREY = "#D6DBDF"
SUBUNITS = ("SDHA", "SDHB", "SDHC", "SDHD")
MODALITIES = ("RNA", "TMT", "DIA_final_PG")
GENE_VALUES = "Table_S13_source_gene_values.tsv"
ANCHOR_VALUES = "Table_S6C_SDHD_anchor_patient_values.tsv"
SEQUENCE_RESIDUALS = "Table_S7B_all_sequence_pair_values.tsv"
SEQUENCE_SIGNS = "Table_S7C_CD_sequence_anchored_summary.tsv"
STANDARDIZATION = "Table_S8A_direct_standardization.tsv"
MATCHED_COVERAGE = "Table_S8B_matched_low_high_summary.tsv"
PSM_STRATA = "Table_S10C_PSM_bin_summary.tsv"
MAPPING_STRATA = "Table_S10D_feature_strata_summary.tsv"
GENE_OBSERVATION = "Table_S10A_gene_observation_summary.tsv"
PEER_MEMBERS = "Table_S11B_SDHD_nested_peer_members.tsv"
CONDITIONAL_RATES = "Table_S11C_SDHD_sample_count_standardization.tsv"

FIGURE_STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "sdh-manuscript-v32",
}

# Fixed metadata keeps repeat exports independent of the run time.
EXPORT_METADATA = {
    "png": {},
    "pdf": {"CreationDate": None, "ModDate": None},
    "svg": {"Date": None},
}


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as table:
        return list(csv.DictReader(table, delimiter="\t"))


def select_rows(rows, **fields):
    return [row for row in rows if all(row[key] == value for key, value in fields.items())]


def select_one(rows, **fields):
    matches = select_rows(rows, **fields)
    if len(matches) != 1:
        raise ValueError(f"Expected one row for {fields}, found {len(matches)}")
    return matches[0]


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def two_panels(left_title, right_title, height=4.3):
    figure, axes = plt.subplots(1, 2, figsize=(10.6, height), layout="constrained")
    for axis, title in zip(axes, (left_title, right_title)):
        axis.set_title(title, loc="left", fontsize=11, pad=12)
        axis.tick_params(labelsize=9)
    return figure, axes


def save_figure(figure, figure_dir, number, name, source_tables, calculation):
    stem = f"Figure_{number}_{name}"
    for extension, metadata in EXPORT_METADATA.items():
        figure.savefig(
            figure_dir / f"{stem}.{extension}", dpi=300, bbox_inches="tight", metadata=metadata
        )
    plt.close(figure)
    png = figure_dir / f"{stem}.png"
    return {
        "figure": number,
        "stem": stem,
        "sources": source_tables,
        "calculation": calculation,
        "PNG_SHA256": hashlib.sha256(png.read_bytes()).hexdigest(),
        "creation": "New matplotlib plot; no image or published artwork was loaded.",
    }


def paired_changes(data_dir):
    log_values = {}
    for row in read_table(data_dir / GENE_VALUES):
        modality = row["modality"]
        if row["in_platform_44"] != "True" or modality not in MODALITIES:
            continue
        key = (row["rna_patient_id"], modality, row["tissue"], row["gene"])
        if key in log_values:
            raise ValueError(f"Duplicate retained gene value for {key}")
        reported_value = float(row["raw_source_token"])
        log_value = math.log2(reported_value) if modality == "DIA_final_PG" else reported_value
        if not abs(float(row["native_log_value"]) - log_value) < 1e-10:
            raise ValueError(f"Unexpected log value for {key}")
        log_values[key] = log_value

    patients = sorted({key[0] for key in log_values})
    if len(patients) != 44:
        raise ValueError(f"Expected the 44 complete cases, found {len(patients)}")
    changes = {
        (patient, modality, gene): (
            log_values[patient, modality, "T", gene] - log_values[patient, modality, "N", gene]
        )
        for patient in patients
        for modality in MODALITIES
        for gene in SUBUNITS
    }
    return patients, changes


def plot_patient_sources(data_dir, figure_dir, patients, changes):
    contrasts = []
    sources = (("RNA", "RNA"), ("CDAP", "TMT"), ("DIA", "DIA_final_PG"))
    for patient in patients:
        record = {"patient": patient}
        for source, modality in sources:
            record[source] = changes[patient, modality, "SDHC"] - changes[patient, modality, "SDHD"]
        contrasts.append(record)
    write_table(data_dir / "Figure_S1_values.tsv", contrasts)

    figure, (left, right) = two_panels(
        f"a  Positive contrasts in the same {len(patients)} patients",
        "b  Paired protein contrast estimates",
    )
    positive = [sum(row[source] > 1e-12 for row in contrasts) for source, _ in sources]
    if positive != [42, 5, 34]:
        raise ValueError(f"Unexpected counts of positive contrasts: {positive}")

    bar_positions = [2, 1, 0]
    left.barh(bar_positions, positive, color=[GREY, BLUE, RUST], height=0.53)
    left.set_yticks(bar_positions, ["RNA", "CDAP", "Final DIA"])
    left.set_xlim(0, 49)
    left.set_xticks([0, 11, 22, 33, 44])
    left.set_xlabel("Patients with SDHC–SDHD contrast > 0")
    for position, count in zip(bar_positions, positive):
        left.text(count + 0.7, position, f"{count}/{len(patients)}", va="center")

    right.scatter(
        [row["CDAP"] for row in contrasts],
        [row["DIA"] for row in contrasts],
        s=26,
        c=BLUE,
        edgecolors="white",
        linewidths=0.4,
    )
    right.axhline(0, c=GREY, lw=0.8, ls="--", zorder=0)
    right.axvline(0, c=GREY, lw=0.8, ls="--", zorder=0)
    right.set_xlabel("CDAP contrast on its supplied log2 scale")
    right.set_ylabel("DIA contrast from log2 T/N changes")

    provenance = save_figure(
        figure, figure_dir, "S1", "patient_sources", [GENE_VALUES],
        "Source tokens -> source-specific log changes -> SDHC minus SDHD; "
        "fixed 44-patient complete-case selection.",
    )
    return provenance, positive


def anchored_change(changes, patient, modality):
    anchor = np.median([changes[patient, modality, gene] for gene in SUBUNITS[:3]])
    return changes[patient, modality, "SDHD"] - anchor


def plot_subunit_gaps(data_dir, figure_dir, patients, changes):
    gaps = []
    for patient in patients:
        record = {"patient": patient}
        for gene in SUBUNITS:
            record[gene] = changes[patient, "DIA_final_PG", gene] - changes[patient, "TMT", gene]
        gaps.append(record)

    archived_anchors = read_table(data_dir / ANCHOR_VALUES)
    expected_gap = {row["patient"]: float(row["anchored_source_gap"]) for row in archived_anchors}
    anchored_gaps = []
    for patient in patients:
        dia = anchored_change(changes, patient, "DIA_final_PG")
        cdap = anchored_change(changes, patient, "TMT")
        gap = float(dia - cdap)
        if not abs(gap - expected_gap[patient]) < 1e-10:
            raise ValueError(f"Anchored gap differs from the archived value for {patient}")
        anchored_gaps.append(gap)
    if sum(row["D_is_min_gap"] == "True" for row in archived_anchors) != 34:
        raise ValueError("Unexpected number of archived cases with minimum SDHD gap")

    figure, (left, right) = two_panels(
        "a  Source gaps for all four subunits", "b  DIA minus CDAP after anchoring SDHD"
    )
    for position, gene in enumerate(SUBUNITS):
        subunit_gaps = np.array([row[gene] for row in gaps])
        point_positions = position + np.linspace(-0.13, 0.13, len(subunit_gaps))
        color = RUST if gene == "SDHD" else BLUE
        left.scatter(point_positions, subunit_gaps, c=color, s=15, alpha=0.7)
        left.plot([position - 0.25, position + 0.25], [np.median(subunit_gaps)] * 2, c=color, lw=3)
    left.set_xticks(range(4), SUBUNITS)
    left.set_ylabel("DIA minus CDAP T/N change on log2 scales")
    left.axhline(0, c=GREY, lw=0.8)

    values = np.array(anchored_gaps)
    if sum(values < 0) != 39:
        raise ValueError("Unexpected number of negative anchored SDHD gaps")
    right.scatter(np.linspace(-0.12, 0.12, len(values)), values, c=RUST, s=18, alpha=0.7)
    right.plot([-0.26, 0.26], [np.median(values)] * 2, c=RUST, lw=3)
    right.axhline(0, c=GREY, lw=0.8)
    right.set_xticks([0], ["SDHD minus median of SDHA, SDHB and SDHC"])
    right.tick_params(axis="x", labelsize=8)
    right.set_ylabel("Difference between source-specific contrasts")

    write_table(data_dir / "Figure_2_gene_gaps.tsv", gaps)
    return save_figure(
        figure, figure_dir, 2, "subunit_gaps", [GENE_VALUES, ANCHOR_VALUES],
        "Gene gaps and anchored differences recomputed from source tokens and compared "
        "with archived patient rows. Lines are medians, not confidence intervals.",
    )


def plot_sequence_response(data_dir, figure_dir):
    sequence_rows = select_rows(
        read_table(data_dir / SEQUENCE_RESIDUALS),
        branch="all_paired_precursors",
        gene="SDHD",
        sequence1="AASLHWTSER",
        sequence2="AVAMLWK",
    )
    fields = ("raw_field", "normalised_field")
    residuals = {
        field: {row["patient"]: float(row["residual"]) for row in select_rows(sequence_rows, field=field)}
        for field in fields
    }
    unnormalized, normalized = (residuals[field] for field in fields)
    if unnormalized.keys() != normalized.keys() or len(unnormalized) != 40:
        raise ValueError("Expected the same 40 patients in both SDHD sequence fields")
    sign_summary = read_table(data_dir / SEQUENCE_SIGNS)
    figure, (left, right) = two_panels(
        "a  Difference between two SDHD sequence responses",
        "b  Signs of sequence-specific SDHC–SDHD contrasts",
        height=4.8,
    )

    field_labels = ["Unnormalized field", "Normalized field"]
    for patient in sorted(unnormalized):
        left.plot([0, 1], [unnormalized[patient], normalized[patient]], c=LIGHT_GREY, lw=0.6, zorder=0)
    for position, (field, color) in enumerate(zip(fields, (BLUE, RUST))):
        values = list(residuals[field].values())
        left.scatter([position] * 40, values, s=17, c=color)
        left.plot([position - 0.18, position + 0.18], [np.median(values)] * 2, c=color, lw=3)
    left.set_xticks([0, 1], field_labels)
    left.set_ylabel("AASLHWTSER minus AVAMLWK change")
    left.axhline(0, c=GREY, lw=0.8)

    bottom = np.zeros(2)
    categories = (
        ("both_positive", BLUE, "", "Both positive"),
        ("mixed", RUST, "//", "Opposite signs"),
        ("both_negative", GREY, "", "Both negative"),
    )
    for category, color, hatch, label in categories:
        counts = np.array([int(select_one(sign_summary, field=field)[category]) for field in fields])
        right.bar([0, 1], counts, bottom=bottom, width=0.58, color=color, hatch=hatch, label=label)
        for position, count in enumerate(counts):
            right.text(position, bottom[position] + count / 2, str(count), ha="center", va="center", color="white")
        bottom += counts
    right.set_xticks([0, 1], field_labels)
    right.set_ylim(0, 44)
    right.set_ylabel("Patients with both SDHD sequences")
    right.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, fontsize=8, frameon=False)

    return save_figure(
        figure, figure_dir, 3, "sequence_response", [SEQUENCE_RESIDUALS, SEQUENCE_SIGNS],
        "All 40 fixed dual-sequence patients; sequence-pair residuals and categories, no sequence selection by effect.",
    )


def plot_coverage_background(data_dir, figure_dir):
    standardized = select_rows(read_table(data_dir / STANDARDIZATION), mode="native")
    matched = select_rows(read_table(data_dir / MATCHED_COVERAGE), mode="native")
    figure, (left, right) = two_panels(
        "a  Standardized protein direction opposition", "b  Matched protein direction opposition", height=4.7
    )
    coverage_bins = ("<=2", "(2,5]", ">5")
    positions = np.arange(3)
    width = 0.34

    for offset, margin, color, hatch in ((-0.17, 0.0, BLUE, ""), (0.17, 0.2, RUST, "//")):
        rates = [
            100 * float(select_one(standardized, sequence_bin=band, tau=str(margin))["standardized_fraction"])
            for band in coverage_bins
        ]
        left.bar(positions + offset, rates, width, color=color, hatch=hatch, label=f"Magnitude margin {margin:g}")
        for position, rate in zip(positions + offset, rates):
            left.text(position, rate + 0.6, f"{rate:.1f}%", ha="center", fontsize=8)
    sizes = [
        int(select_one(standardized, sequence_bin=band, tau="0.0")["retained_genes"])
        for band in coverage_bins
    ]
    labels = [f"{band}\n{size:,} proteins" for band, size in zip(("≤2", ">2 to ≤5", ">5"), sizes)]
    left.set_xticks(positions, labels)
    left.set_xlabel("Median adjacent-tissue sequence count")
    left.set_ylim(0, 28)
    left.set_ylabel("Equal-protein mean opposition (%)")
    left.legend(frameon=False, fontsize=8)

    low_count = int(select_one(matched, tau="0.0")["matched_low"])
    comparison_groups = (
        (-0.17, "low_mean", BLUE, "", f"{low_count} matched low-coverage proteins"),
        (0.17, "control_mean", GREY, "//", "Weighted high-coverage controls"),
    )
    for offset, field, color, hatch, label in comparison_groups:
        rates = [100 * float(select_one(matched, tau=str(margin))[field]) for margin in (0.0, 0.1, 0.2)]
        right.bar(positions + offset, rates, width, color=color, hatch=hatch, label=label)
        for position, rate in zip(positions + offset, rates):
            right.text(position, rate + 0.6, f"{rate:.1f}%", ha="center", fontsize=8)
    right.set_xticks(positions, ["0", "0.1", "0.2"])
    right.set_xlabel("Magnitude margin on both source changes")
    right.set_ylim(0, 28)
    right.set_ylabel("Equal-protein mean opposition (%)")
    right.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=8, frameon=False)

    return save_figure(
        figure, figure_dir, 4, "coverage_background", [STANDARDIZATION, MATCHED_COVERAGE],
        "Original available denominators retained across magnitude margins. "
        "Descriptive comparisons, no independent-entry error bars.",
    )


def plot_export_observation(data_dir, figure_dir):
    psm_rows = select_rows(read_table(data_dir / PSM_STRATA), branch="gene_wide", population="all222")
    mapping_rows = select_rows(
        read_table(data_dir / MAPPING_STRATA), branch="gene_wide", population="all222", axis="sequence_bin"
    )
    figure, (left, right) = two_panels(
        "a  Protein-positive entries by protein count", "b  Background by global sequence support", height=4.9
    )
    psm_bins = ("(0,1]", "(1,2]", "(2,5]", "(5,10]", "(10,20]", ">20")
    positions = np.arange(6)
    groups = (
        (-0.17, "non_SDH_background", BLUE, "Non-SDH background"),
        (0.17, "SDHD", RUST, "SDHD"),
    )
    for offset, target, color, label in groups:
        percentages = []
        for position, band in enumerate(psm_bins):
            row = select_one(psm_rows, target=target, protein_PSM_bin=band)
            denominator = int(row["positive_protein_cells"])
            percentage = 100 * float(row["absent_rate"]) if denominator else np.nan
            percentages.append(percentage)
            if target == "SDHD":
                # An empty stratum has no rate, even though the label sits just above zero.
                label_y = percentage + 2 if denominator else 1
                annotation = f"n={denominator}" if denominator else "NA"
                left.text(position + offset, label_y, annotation, ha="center", fontsize=8)
        left.bar(positions + offset, percentages, 0.34, color=color, label=label)
    left.set_xticks(positions, ["≤1", "(1, 2]", "(2, 5]", "(5, 10]", "(10, 20]", ">20"])
    left.set_ylim(0, 75)
    left.set_xlabel("Reported protein PSM count")
    left.set_ylabel("No positive single-gene SEPEP (%)")
    left.legend(frameon=False, fontsize=8)

    mapping_bins = ("1", "2", "3-5", ">5")
    percentages = [100 * float(select_one(mapping_rows, value=band)["pooled_absent_rate"]) for band in mapping_bins]
    right.bar(range(4), percentages, color=BLUE)
    for position, percentage in enumerate(percentages):
        right.text(position, percentage + 1.5, f"{percentage:.1f}%", ha="center")
    right.set_xticks(range(4), ["1", "2", "3–5", ">5"])
    right.set_ylim(0, 75)
    right.set_xlabel("Cohort-global mapped sequences per gene")
    right.set_ylabel("No positive single-gene SEPEP (%)")

    return save_figure(
        figure, figure_dir, "S2", "export_observation", [PSM_STRATA, MAPPING_STRATA],
        "Rates pool gene–tissue entries. NA means no eligible SDHD entries, not zero absence. "
        "Global mapping support is not tissue-specific detection.",
    )


def plot_conditional_reference(data_dir, figure_dir):
    conditional_rows = select_rows(read_table(data_dir / CONDITIONAL_RATES), branch="gene_wide")
    observation_rows = read_table(data_dir / GENE_OBSERVATION)
    sdhd_rows = select_rows(observation_rows, branch="gene_wide", gene="SDHD")
    column_counts = {row["population"]: int(row["source_columns"]) for row in sdhd_rows}
    peers = select_rows(
        read_table(data_dir / PEER_MEMBERS), branch="gene_wide", population="all222", nested_level="4"
    )
    peer_genes = ["CHPT1", "PXMP4", "TIMM23"]
    if {row["gene"] for row in peers} != set(peer_genes):
        raise ValueError("Unexpected strict mitochondrial peer set")

    figure, (left, right) = two_panels(
        "a  Same-tissue and protein-count reference", "b  All three strict mitochondrial peers", height=4.5
    )
    populations = ("all222", "prior56")
    comparisons = (
        (-0.17, "SDHD_observed_absent_rate_same_retained", RUST, "SDHD"),
        (0.17, "background_standardized_absent_rate", BLUE, "Conditional reference"),
    )
    for offset, field, color, label in comparisons:
        percentages = [100 * float(select_one(conditional_rows, population=pop)[field]) for pop in populations]
        left.bar(np.arange(2) + offset, percentages, 0.34, color=color, label=label)
        for position, percentage in enumerate(percentages):
            left.text(position + offset, percentage + 1.6, f"{percentage:.1f}%", ha="center", fontsize=9)

    column_labels = (f"{column_counts['all222']} tissue columns", f"{column_counts['prior56']} selected columns")
    labels = [
        f"{label}\n{select_one(conditional_rows, population=pop)['retained_cells']} positive SDHD entries"
        for pop, label in zip(populations, column_labels)
    ]
    left.set_xticks([0, 1], labels)
    left.set_ylim(0, 60)
    left.set_ylabel("No positive single-gene SEPEP (%)")
    left.legend(frameon=False, fontsize=8)

    peer_rows = [select_one(peers, gene=gene) for gene in peer_genes]
    target_row = select_one(sdhd_rows, population="all222")
    plotted_rows = peer_rows + [target_row]
    percentages = [100 * float(row["absent_rate"]) for row in plotted_rows]
    right.bar(range(4), percentages, color=[BLUE] * 3 + [RUST])
    for position, (row, percentage) in enumerate(zip(plotted_rows, percentages)):
        fraction = f"{row['protein_positive_SEPEP_absent']}/{row['protein_positive']}"
        right.text(position, percentage + 2, f"{percentage:.1f}%\n{fraction}", ha="center", fontsize=8)
    right.set_xticks(range(4), peer_genes + ["SDHD"])
    right.set_ylim(0, 115)
    right.set_ylabel("No positive single-gene SEPEP (%)")

    return save_figure(
        figure, figure_dir, "S3", "conditional_reference", [CONDITIONAL_RATES, PEER_MEMBERS, GENE_OBSERVATION],
        "Reference and SDHD use the same supported entries. Strict peer genes all displayed, no outcome-based omission.",
    )


def build_figures(output):
    data_dir = output / "source_data"
    figure_dir = output / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(FIGURE_STYLE)

    patients, changes = paired_changes(data_dir)
    first_figure, positive_counts = plot_patient_sources(data_dir, figure_dir, patients, changes)
    from paired_plot import paired_figure
    figure_records = [
        paired_figure(data_dir,figure_dir), first_figure,
        plot_subunit_gaps(data_dir, figure_dir, patients, changes),
        plot_sequence_response(data_dir, figure_dir),
        plot_coverage_background(data_dir, figure_dir),
        plot_export_observation(data_dir, figure_dir),
        plot_conditional_reference(data_dir, figure_dir),
    ]
    provenance = {
        "plotting_library": "matplotlib",
        "original_artwork_loaded": False,
        "figures": figure_records,
        "no_new_inferential_tests": True,
    }
    (output / "figure_provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(json.dumps({
        "new_figures": len(figure_records),
        "focal44_positive": positive_counts,
        "all_artwork_generated_from_tables": True,
    }))

# Same-patient three-source comparison in the frozen mitochondrial control panel

Analysis specification saved 2026-12-01 before calculating the new endpoint. The focal SDHC–SDHD result and archived protein-source diagnostics were already known. This is a post-finding descriptive analysis. The data and selected patients are the Gao recruitment lineage used in the v30 manuscript.

## Inputs and selection

- Use v30 Table S13 as the frozen link from the 44 eligible patient IDs to their HCCDB25 tumour and adjacent sample IDs, and as a cross-check of the target source values.
- Use the original HCCDB25 level-3 ZIP, accepting a gene only if it occurs as one exact symbol row for one Entrez ID. Preserve finite zero values on the supplied normalized log₂ scale. Compute tumour-minus-adjacent changes without imputing missing values.
- Use DIA and CDAP changes in `source_generalization_20261030/results/gene_patient_values.tsv.gz`. For SDHC and SDHD, reconcile complete numeric triplets against v30 Table S4C before evaluating comparisons.
- Take the archived SDHC–SDHD control configurations from `mitochondrial_context_20261029/results/control_configuration_summary.tsv`, using the single zero-margin design row per pair. Verify the first gene belongs to the corresponding SDHC and the second to the SDHD frozen control roster in `inputs/locked_controls.tsv`. Exclude self-pairs and any of SDHA, SDHB, SDHC or SDHD from both control positions. Retain the two original tiers without widening selection. Controls were chosen using features from adjacent tissue rather than the new endpoint.
- Require at least 36/44 patient triplets per control configuration, consistent with the archived broader protein profiling coverage floor. Keep coverage failures in the output. For each qualified control, evaluate the focal SDHC–SDHD endpoint in the same complete patient mask. Design-level membership and coverage were audited without calculating the new endpoint. The coverage-only audit found 44 complete triplets for each of the 43 control positions across the two tiers.

## Endpoint

For each source and each two-gene pair, calculate the first gene's tumour-to-adjacent change minus the second gene's. A sign is positive or negative only past the v30 numerical tolerance of 10⁻¹². The primary statistic is the within-patient difference between the frequency of strict RNA–CDAP sign opposition and the frequency of strict RNA–DIA sign opposition. Denominators are all complete triplets. Preserve the paired counts of opposition that disappears, appears, persists, or is absent under both protein sources. Also count sign changes between CDAP and DIA and exact numerical ties. The endpoint is unchanged by reversing both genes across all three sources.

At margins 0.1 and 0.2, count opposition only when both protein contrasts exceed the margin in magnitude. Use the original denominator and report the number passing the margin. These conditions inspect small protein contrast sensitivity. They do not impose a common effect-size scale on RNA and protein nor calibrate measurement error.

## Interpretation

Show all control positions and all coverage failures, with rates and each focal result on the same patient mask. Summarize per tier how many eligible comparator positions meet or exceed the focal point estimate on the same mask. Give the number of unique unordered pairs so the overlap remains explicit. Shared patients, repeated genes and overlapping tiers preclude treating these comparisons as independent draws. Do not use an empirical P value or claim SDH specificity, accuracy, mechanism, or independent-patient validation. The criterion for usefulness is informative same-endpoint context under the existing matching support, regardless of the SDHC–SDHD rank.

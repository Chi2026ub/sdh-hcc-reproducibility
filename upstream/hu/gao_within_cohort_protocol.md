# Same-acquisition comparison in Gao patients outside the DIA analysis

2026-12-01. The Gao156 RNA/CDAP results and the 44-patient MaxQuant comparison are already known. The new question is whether CDAP and the public Hu MaxQuant export give the same relative sign in Gao patients who did not contribute to the 44-patient DIA comparison. No Hu abundance outcomes from these additional patients were used to specify this analysis.

## Selection and inputs

1. Define the full set from the 936 frozen six-contrast RNA/CDAP records in the v30 input package. Verify a single RNA ID, PDC patient ID and plex per PDC case and all six oriented rows per patient.
2. Define the group with DIA from the archived v30 Table S13 platform-44 flags. Form its exact PDC-case complement within Gao156. Do not exclude the two DIA candidates who lacked measured DIA contrast values merely because they were candidates. Report the counts of cases also in the 46-pair DIA candidate list and of plexes that overlap the 44-patient subset.
3. Use the established PDC plex/reporter/role and author label mapping from the Hu bridge. Require exactly one eligible tumour and non-tumour row, agreement of PDC patient and plex, and unique MaxQuant sample columns. Require finite numeric values for all four canonical SDH accessions in both tissues. Preserve zeros as numeric on the source log₂ scale. Retain missing rows as exclusions without replacement or imputation. Process the deposited ratio matrix as an export because a cell-level observation/imputation mask is unavailable.
4. Reuse the frozen Hu archive (official SHA-1 and recorded SHA-256). Read the whole member and validate CRC. Reconcile the 44-patient CDAP/RNA/MaxQuant results against the previous analysis before interpreting the additional patients. Do not use DIA values for the 112-patient complement.

## Quantities

- MaxQuant contrasts are the difference of the two subunits' tumour-minus-adjacent log₂ changes. Use the frozen RNA and CDAP contrasts. Preserve all six orientations (C−A, C−B, C−D, A−B, A−D, B−D) and the zero tolerance of 10⁻¹².
- For each group, report the number of RNA–CDAP, RNA–MaxQuant and CDAP–MaxQuant strict opposite signs, plus the two directional switches in RNA–protein opposition, ties and common denominators. The primary descriptive result is SDHC–SDHD in the 112 additional cases. Report the net paired shift as a percentage point difference, with no new P values, causal fractions or correction-family changes.
- Report margins 0, 0.1 and 0.2 log₂ units. At nonzero margins, require both protein magnitudes to exceed the margin for the pair to count as opposite. Retain all complete observations in the denominator and report margin eligibility. Keep both groups and every contrast visible regardless of direction.
- The additional patients do not overlap the 44-patient comparison, but both sets come from the same recruitment lineage and may share TMT plexes. The result tests within-cohort generalization of export sensitivity. It does not test biological replication or identify a particular processing step, a correct protein direction, or the origin of the TMT–DIA difference.

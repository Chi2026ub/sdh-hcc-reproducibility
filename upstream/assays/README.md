# Recomputing the assay-level supplementary tables

These Python programs reapply the study calculations to locally supplied exports and curated input tables. The programs do not fetch data, assign new patient matches, or perform a search of RAW spectra. The input labels in the commands below are filenames only. Keep study files and all output outside the repository. Some outputs contain patient, specimen or run identifiers.

Use Python 3.12 with NumPy, pandas and openpyxl from the project environment. Run each command from this directory with assertions enabled. Replace `../../../../private` below with a separate private folder **outside** the checkout. Each output folder must be new. The programs record SHA-256 hashes of the supplied inputs and recheck them after analysis. This detects changes during a run. It does not certify an input's provenance or verify historical hashes.

## Same-patient comparisons (S4 and S13)

```sh
python dia_contrasts.py --qualified-bridge ../../../../private/DIA_source_identity_bridge.tsv --frozen-linkage ../../../../private/specimen_linkage.tsv --rna-values ../../../../private/rna_sample_values.tsv --tmt-values ../../../../private/protein_sample_values.tsv --legacy-contrasts ../../../../private/legacy_gao_matched_observations.tsv --dia-final-pg ../../../../private/report.pg_matrix.tsv --dia-first-pg ../../../../private/report-first-pass.pg_matrix.tsv --dia-final-unique ../../../../private/report.unique_genes_matrix.tsv --dia-first-unique ../../../../private/report-first-pass.unique_genes_matrix.tsv --output ../../../../private/dia
```

The 46-row qualified bridge preserves the published tissue matches and the original row order. It must carry the author aliases, case, patient and plex keys, tissue subtype and exact-match flag used in the linkage checks. RNA and TMT inputs contain log-scale values for the four SDH genes. The 936-row contrast file provides six RNA and TMT contrasts for each of 156 linked patients. Their values in the 46-case subset are checked against direct reconstruction before use. All four DIA-NN matrices must contain the original 124 sample columns.

Both completeness sets are recalculated from positive finite group values in both tissues for all four genes, with the first-pass set required to be nested in the final set. The script checks the resulting 44 and 41 cases independently against contrast availability. The outputs for S4 are `results/platform_summary.tsv`, `results/pairwise_summary.tsv` and `results/patient_contrasts.tsv`. S13 uses `inputs/selected_source_gene_values.tsv`.

## Matched proteome and processing comparison (S5)

```sh
python proteome.py --membership ../../../../private/dia/inputs/cohort_membership.tsv --features ../../../../private/NAT_only_matching_features.tsv --mitomap ../../../../private/mitochondrial_identity_map.tsv --cdap-full-all ../../../../private/full_protein_log2_ratio.tsv.gz --final-pg ../../../../private/report.pg_matrix.tsv --first-pg ../../../../private/report-first-pass.pg_matrix.tsv --output ../../../../private/proteome
```

Use the original 330-column CDAP abundance matrix, both DIA-NN protein-group matrices and the same precomputed gene features used in the study. The gene universe comes from the curated NAT table, which contains single-accession gene mappings, sequence support, signal, length, membrane category and coverage. The mitochondrial map supplies gene identity status and pathway annotations. Changes to annotation snapshots or feature selection may change the eligible population. S5 uses `results/focal_stage_summary.tsv` and `results/focal_stage_patient_values.tsv`.

## Subunit, sequence and background analyses (S6–S8)

```sh
python paired_precursors.py --membership ../../../../private/dia/inputs/cohort_membership.tsv --identity-bridge ../../../../private/DIA_source_identity_bridge.tsv --final-pr ../../../../private/report.pr_matrix.tsv --output ../../../../private/precursors
python select_report.py --full-report ../../../../private/report.tsv --output ../../../../private/report
python source_gaps.py --membership ../../../../private/dia/inputs/cohort_membership.tsv --features ../../../../private/NAT_only_matching_features.tsv --mitomap ../../../../private/mitochondrial_identity_map.tsv --gene-summary ../../../../private/proteome/results/proteome_gene_summary.tsv --gene-cells ../../../../private/proteome/results/gene_patient_values.tsv.gz --paired-precursors ../../../../private/precursors/paired_final.tsv --report ../../../../private/report/sdh_report.tsv --output ../../../../private/gaps
```

The precursor ledger contains the final stage-specific subset of the 44 complete cases. The report extractor reads the original unmodified decompressed final `report.tsv`, verifies its byte count, CRC32 and record count, and keeps SDH rows only. A pre-existing selection that includes the same SDH rows and additional genes also works with `source_gaps.py`. The script checks precursor identity, stripped sequence, proteotypic status and normalized values against the ledger. The two quantity fields are processed export values. The script does not estimate absolute protein amounts.

For S8 the script requires the original 3,745 eligible genes, builds strata and matches from the features, then checks the hashes of the selection files before calculating the conditional summaries. Read S6–S8 by removing the table prefix from the study filenames and looking under `results`, except S8E, which uses `inputs/locked_low_high_matches.tsv`.

## Export observability (S10–S11)

```sh
python export_audit.py --sepep8 ../../../../private/SEPep_dataset8.xlsx --mapping9 ../../../../private/SEPep_dataset9.xlsx --protein10 ../../../../private/SEPep_dataset10.xlsx --uniprot ../../../../private/uniprot_reviewed_human_features.tsv --mitocarta ../../../../private/mitocarta_human1136.tsv --prior-28-bridge ../../../../private/declared_sample_GEO_author_RAW_bridge.tsv --output ../../../../private/exports
```

Supply the three original workbooks, the same UniProt and human MitoCarta annotation extracts, and the previously selected tissue list. The last file only needs the `new_FragPipe_and_SEPEP_label` column from S9C. It must identify the 56 columns used for the sensitivity analysis. Fractional values are retained. The code collapses identical mapping records and excludes genes affected by conflicting mappings. It distinguishes absent positive evidence from an observed zero and an unobserved count. This is a comparison of export coverage across 222 columns. It does not establish independent biological replication.

Read the table filenames without their table prefixes under `results`, except S10E, which uses `inputs/gene_mapping_and_annotations.tsv`. S10H sorts each list of overlapping peptide sequences lexically for reproducible output. Earlier exports may use another order within the same cell. Cached arrays, metadata and run receipts are private local outputs.

## Precursor report checks (S14)

```sh
python report_quality.py --membership ../../../../private/dia/inputs/cohort_membership.tsv --final-pr ../../../../private/report.pr_matrix.tsv --selected ../../../../private/dia/inputs/selected_source_gene_values.tsv --report ../../../../private/report/sdh_report.tsv --output ../../../../private/quality
```

The output `report_quality_recheck.json` contains the numerical S14 fields. The script compares report membership and normalized values with the final precursor matrix, retaining the matrix mask for both quantity fields and the strict local quality sensitivity. The recorded hash covers only the supplied report subset. A historical subset that also retained background genes has a different hash. Local path metadata is omitted.

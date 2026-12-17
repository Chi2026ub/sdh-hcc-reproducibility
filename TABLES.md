# Numbered source tables

The build parses, shape-checks and re-exports all 53 inputs. The lock file gives the byte count and SHA-256 for each. The last column identifies the source of each record. An upstream script requires the original project archive unless stated otherwise. See [the access guide](ACCESS.md) for file locations and [the build description](SOURCE_DATA.md) for checks.

|Table|Locked filename|Source and analysis stage|
|---|---|---|
|S1|tables/Table_S1_current_mean_inference.tsv|Historical seven-stratum analysis (retained estimates, BY adjustment rechecked)|
|S2|tables/Table_S2_current_direction_inference.tsv|Historical paired strata (retained estimates, BY adjustment rechecked)|
|S3|tables/Table_S3_matched_inference.tsv|HCCDB25 and PDC000198 (paired CR1, Holm)|
|S4A|tables/Table_S4A_platform_summary.tsv|HCCDB25, PDC000198 and PXD036048 (paired estimates)|
|S4B|tables/Table_S4B_pairwise_summary.tsv|HCCDB25, PDC000198 and PXD036048 (paired estimates)|
|S4C|tables/Table_S4C_patient_contrasts.tsv|HCCDB25, PDC000198 and PXD036048 (paired estimates)|
|S5A|tables/Table_S5A_focal_stage_summary.tsv|PXD036048 first and final matrices, PDC000198|
|S5B|tables/Table_S5B_focal_stage_patient_values.tsv|PXD036048 first and final matrices, PDC000198|
|S6A|tables/Table_S6A_four_gene_gap_summary.tsv|PXD036048 and PDC000198 subunit gaps|
|S6B|tables/Table_S6B_six_pair_gap_values.tsv|PXD036048 and PDC000198 subunit gaps|
|S6C|tables/Table_S6C_SDHD_anchor_patient_values.tsv|PXD036048 and PDC000198 subunit gaps|
|S7A|tables/Table_S7A_all_sequence_pair_summary.tsv|PXD036048 precursor changes and sequence checks|
|S7B|tables/Table_S7B_all_sequence_pair_values.tsv|PXD036048 precursor changes and sequence checks|
|S7C|tables/Table_S7C_CD_sequence_anchored_summary.tsv|PXD036048 precursor changes and sequence checks|
|S7D|tables/Table_S7D_paired_precursor_fields.tsv|PXD036048 precursor changes and sequence checks|
|S8A|tables/Table_S8A_direct_standardization.tsv|PDC000198 and PXD036048 protein coverage with UniProt annotations|
|S8B|tables/Table_S8B_matched_low_high_summary.tsv|PDC000198 and PXD036048 protein coverage with UniProt annotations|
|S8C|tables/Table_S8C_matched_low_gene_effects.tsv|PDC000198 and PXD036048 protein coverage with UniProt annotations|
|S8D|tables/Table_S8D_matched_feature_balance.tsv|PDC000198 and PXD036048 protein coverage with UniProt annotations|
|S8E|tables/Table_S8E_locked_low_high_matches.tsv|PDC000198 and PXD036048 protein coverage with UniProt annotations|
|S9A|tables/Table_S9A_preselected28_SDHD_sequence_coverage.tsv|GSE124535, Jiang and Dou datasets 8–10 (archived qualification and mapping)|
|S9B|tables/Table_S9B_eight_sequence_observation_candidates.tsv|GSE124535, Jiang and Dou datasets 8–10 (archived qualification and mapping)|
|S9C|tables/Table_S9C_declared_sample_GEO_author_RAW_bridge.tsv|GSE124535, Jiang and Dou datasets 8–10 (archived qualification and mapping)|
|S9D|tables/Table_S9D_RAW_prefix_exceptions_with_fraction_numbers.tsv|GSE124535, Jiang and Dou datasets 8–10 (archived qualification and mapping)|
|S9E|tables/Table_S9E_SDH_SEPEP_sequence_dictionary.tsv|GSE124535, Jiang and Dou datasets 8–10 (archived qualification and mapping)|
|S10A|tables/Table_S10A_gene_observation_summary.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10B|tables/Table_S10B_global_observation_summary.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10C|tables/Table_S10C_PSM_bin_summary.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10D|tables/Table_S10D_feature_strata_summary.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10E|tables/Table_S10E_gene_mapping_and_annotations.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10F|tables/Table_S10F_mapping_label_qualification.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10G|tables/Table_S10G_gene_exclusions.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S10H|tables/Table_S10H_within_gene_mapping_sequence_overlaps.tsv|Dou datasets 8–10, UniProt and MitoCarta3.0 (observation audit)|
|S11A|tables/Table_S11A_SDHD_nested_peer_summary.tsv|Dou datasets 8–10 and mitochondrial membership (conditional reference)|
|S11B|tables/Table_S11B_SDHD_nested_peer_members.tsv|Dou datasets 8–10 and mitochondrial membership (conditional reference)|
|S11C|tables/Table_S11C_SDHD_sample_count_standardization.tsv|Dou datasets 8–10 and mitochondrial membership (conditional reference)|
|S12A|tables/Table_S12A_SDH_fraction1_technical_summary.tsv|PXD006512 (archived two-file technical pilot)|
|S12B|tables/Table_S12B_SDH_spectral_details.tsv|PXD006512 (archived two-file technical pilot)|
|S13|tables/Table_S13_source_gene_values.tsv|HCCDB25, PDC000198 and PXD036048 (retained tissue values)|
|S14|tables/Table_S14_report_quality_recheck.json|PXD036048 (archived report and matrix audit)|
|S15|tables/Table_S15_RAW_input_hash_recheck.json|PXD006512 (archived full-file integrity receipt)|
|S16|tables/Table_S16_same_TMT_source_summaries.tsv|HCCDB25, PDC000198 and Hu PXD059207 (workflow summaries)|
|S17|tables/Table_S17_same_TMT_patient_contrasts.tsv|HCCDB25, PDC000198 and Hu PXD059207 (patient contrasts)|
|S18|tables/Table_S18_same_TMT_case_coverage.tsv|PDC000198 and Hu PXD059207 (case coverage)|
|S19A|tables/Table_S19A_mitochondrial_RNA_protein_configurations.tsv|HCCDB25, PDC000198, PXD036048 and mitochondrial panels|
|S19B|tables/Table_S19B_mitochondrial_RNA_protein_summary.tsv|HCCDB25, PDC000198, PXD036048 and mitochondrial panels|
|S20|tables/Table_S20_four_export_pairwise_summaries.tsv|HCCDB25, PDC000198, PXD036048 and Hu PXD059207|
|S21A|tables/Table_S21A_unshared_contrasts.tsv|PDC000198 all versus unshared, Hu PXD059207 and HCCDB25|
|S21B|tables/Table_S21B_unshared_summary.tsv|PDC000198 all versus unshared, Hu PXD059207 and HCCDB25|
|S22A|tables/Table_S22A_TMT_controls.tsv|PDC000198, Hu PXD059207, HCCDB25 and mitochondrial panels|
|S22B|tables/Table_S22B_TMT_tiers.tsv|PDC000198, Hu PXD059207, HCCDB25 and mitochondrial panels|
|S23|tables/Table_S23_gap_ranks.tsv|PDC000198 and Hu PXD059207 (gap ranks)|
|S24|tables/Table_S24_tryptic_restriction.tsv|PDC000198 reporter evidence, canonical sequences and retained baseline|

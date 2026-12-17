# Source data and access

This guide links study records and the particular exports used in the analyses. The same specimens appear in several exports. Count each study once when evaluating external evidence. The analysis uses published measurements and source-specific identifiers for linkage. A match between records does not establish that the assays used the same aliquot.

## What can be reproduced

The portable build starts with the separate, checksum-locked analysis inputs described in the [README](README.md). It recomputes the reported comparisons and renders the figures and tables from those inputs. The source links below support inspection of earlier processing stages. Downloading the listed files alone will not rebuild the curated mappings, exclusions, intermediate reports or frozen analysis release. Public access to a record does not imply permission to redistribute its data. Follow the terms at each source.

Access checks were performed on 17 December 2026. A **range check** means that the server returned a requested portion of the file with a compatible header. A **full check** means that the entire response was hashed. The SHA-256 values below identify the retained files or responses unless a different scope is stated. A range check cannot establish that an entire current download matches an archived file. Some historical services use HTTP. Verify hashes before using these files. A portal link identifies the study and may require further navigation.

## Gao study and related measurements

### RNA

The [Gao study](https://doi.org/10.1016/j.cell.2019.08.052) is indexed under [OEP000321](https://www.biosino.org/node/project/detail/OEP000321). We used the processed HCCDB25 data from [HCCDB v2](http://lifeome.net/database/hccdb2) ([resource paper](https://doi.org/10.1093/gpbjnl/qzae011)). We retained the supplied log scale. We did not infer an undocumented pseudocount or reprocess sequence reads.

| HCCDB25 download | SHA-256 of ZIP |
| --- | --- |
| [Level 3 mRNA](http://lifeome.net:809/download/level3/HCCDB25_mRNA_level3.zip) | `89bc3ca2b40e89ce115a58626c251eeb92a044ddc1ab5ad47e910545d6a107be` |
| [Specimen annotations](http://lifeome.net:809/download/sample/HCCDB25.sample.zip) | `2be806e344eeea47e4e05db5adb9b340bb7b64116a0f7276b5086f8f4f792b54` |
| [Participant annotations](http://lifeome.net:809/download/patient/HCCDB25.patient.zip) | `6230e37b651c48b3dc53db151439a74a7fdcb05f0086c06435e3bbc4571a2379` |

The RNA ZIP passed a range check. Its expected size is 48,519,005 bytes. A transfer that reported HTTP success stopped early during testing. Check file size and hash and resume or retry incomplete downloads before analysis. Full checks of both annotation ZIPs matched the archived digests. The matrix `HCCDB25_mRNA_level3.txt` has 316 specimen columns. There were 158 RNA pairs before cross-source eligibility checks and 156 linked pairs in the main comparison.

### TMT protein ratios

The [PDC000198 study record](https://pdc.cancer.gov/pdc/study/PDC000198) links the repository files. The following [PDC API](https://pdc.cancer.gov/pdc/publicapi-documentation) requests select the study by its version-specific UUID. Save the JSON response before parsing the `quantDataMatrix` array.

| Repository query | SHA-256 of archived JSON response |
| --- | --- |
| [log2_ratio](https://pdc.cancer.gov/graphql?query=%7B+quantDataMatrix%28study_id%3A%22f14e4c61-106f-11ea-9bfa-0a42f3c845fe%22+data_type%3A%22log2_ratio%22%29+%7D) | `7e7fd35a2613bd052641e63faa8243ff809a0744e9019171b921dbae32625330` |
| [unshared_log2_ratio](https://pdc.cancer.gov/graphql?query=%7B+quantDataMatrix%28study_id%3A%22f14e4c61-106f-11ea-9bfa-0a42f3c845fe%22+data_type%3A%22unshared_log2_ratio%22%29+%7D) | `efbdc1b1a6fbf92d9450e603ff70facf2dc6ce8b79708fd78b45d77a17bade62` |

Full checks of both JSON responses matched the archived digests. Two additional PDC queries supply the specimen and plex metadata. Both complete responses matched the SHA-256 digests used by `public_core.py`. Save them as downloaded, without reformatting.

* [biospecimens.json](https://pdc.cancer.gov/graphql?query=%7B+biospecimenPerStudy%28study_id%3A%22f14e4c61-106f-11ea-9bfa-0a42f3c845fe%22%29+%7B+aliquot_id+sample_id+case_id+aliquot_submitter_id+sample_submitter_id+case_submitter_id+aliquot_status+case_status+sample_status+project_name+sample_type+disease_type+primary_site+pool+taxon+%7D+%7D)
* [experimental_design.json](https://pdc.cancer.gov/graphql?query=%7B+studyExperimentalDesign%28study_id%3A%22f14e4c61-106f-11ea-9bfa-0a42f3c845fe%22%29+%7B+pdc_study_id+study_run_metadata_id+study_run_metadata_submitter_id+study_id+study_submitter_id+experiment_type+plex_dataset_name+experiment_number+tmt_126+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_127n+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_127c+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_128n+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_128c+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_129n+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_129c+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_130n+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_130c+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_131+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+tmt_131c+%7B+aliquot_id+aliquot_run_metadata_id+aliquot_submitter_id+%7D+%7D+%7D)

 Use case, tissue, plex and channel fields to check pairing. Of 160 matched protein pairs, one pair had conflicting tissue labels. The remaining 159 pairs define the protein-only set. The unshared-peptide matrix is a sensitivity analysis of the same records. For the single-plex check, use the study's peptide-spectrum match reports and the [CDAP processing description](https://proteomic.datacommons.cancer.gov/pdc/faq/PDC_CDAP). Recreating that check requires the selected reports and the reporter-level processing intermediates.

### Hu reprocessing

[Hu et al.](https://doi.org/10.1016/j.mcpro.2025.100919) describe the pan-cancer resource registered as [PXD059207](https://proteomecentral.proteomexchange.org/ui?pxid=PXD059207). [iProX IPX0010644001](https://www.iprox.cn/page/subproject.html?id=IPX0010644001) lists a [normalized abundance ZIP](https://download.iprox.cn/IPX0010644000/IPX0010644001/Normalized%20abundance%20table%20of%20proteome.zip) and a [sample table ZIP](https://download.iprox.cn/IPX0010644000/IPX0010644001/Sample%20table%20of%20proteome.zip). Their reported SHA-1 values match the retained archives. Both iProX files passed range checks. The corresponding files are also available from CPPA. The CPPA abundance table passed a range check and a full check of the sample ZIP matched the retained file.

| CPPA download | SHA-256 of ZIP |
| --- | --- |
| [MaxQuant protein ratios](http://www.cppa.site/static/program_tppa/download/ALL_PRO_PROJECT_RATIO_maxquant_20220316.zip) | `a7c8eea49dcdd20511e948302d922f7fcf630f421d13b0bec3c50fa615e3fe6c` |
| [Specimen and channel map](http://www.cppa.site/static/program_tppa/download/ALL_PRO_PROJECT_RATIO_maxquant_20220316.sample.zip) | `467db4db6b321d717f003ee49303640bf4f3d8fbe3a12a5e9b80c52aee1b0276` |

Select the liver cancer records and align plex and reporter channels to PDC before comparing values. The reported ratios do not establish which individual values were imputed. These measurements share the underlying TMT experiment with the repository matrices.

### Zhu DIA measurements

[Zhu et al.](https://doi.org/10.1093/nsr/nwad167) deposited [PXD036048](https://proteomecentral.proteomexchange.org/?pxid=PXD036048). The [DIA-NN results archive](https://download.iprox.cn/IPX0004849000/IPX0004849001/DIA-NN%20searching%20result.rar) in iProX subproject IPX0004849001 passed a range check at 3,080,133,519 bytes. The depositor lists SHA-1 `d51486145b600188fcb521848623864725c3cf20`. This audit did not recompute the complete RAR hash.

Use `About NAT sample match.xlsx` to establish paired tissues and the two protein-group matrices to distinguish the final and first-pass outputs.

| Archive member | SHA-256 of extracted file |
| --- | --- |
| `report.pg_matrix.tsv` | `b7f9363cdb635ba25fc66b734e23df37096158f2ea17548cdd35f04365930afa` |
| `report-first-pass.pg_matrix.tsv` | `7375ba2c20119cd385564eb90d1838ff9b482c2cd8c4c8f147bdf20b86121741` |
| `report.unique_genes_matrix.tsv` | `90b7acd40153402d691c6cee0319ea82e8e22af9783d5fc498881703538cb330` |
| `report-first-pass.unique_genes_matrix.tsv` | `926f638f058d93304977ada5d27478920e89db6fcc9b8c4d3816e8f31ba96770` |
| `About NAT sample match.xlsx` | `41cf4c95577fbf783787b63712dcba353dcb0d5911a44083c88ec705f1ec469c` |
| `report.log.txt` | `49b485ae3e3935cabc60ded9ad93f3099c4708a6f9c5ecbe13da1bf6e9841aad` |

The unique-gene matrices, precursor reports and processing logs provide additional checks on the aggregation and representation of peptides. A precursor listed in a deposited report does not independently establish its identification or uniqueness in the original search database. Report-specific eligibility determines the denominator for each analysis.

## Jiang study and SEPepQuant reanalysis

[Jiang et al.](https://doi.org/10.1038/s41586-019-0987-8) provide the [supplementary tables](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-019-0987-8/MediaObjects/41586_2019_987_MOESM4_ESM.zip). [GSE124535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124535) provides the [RNA FPKM matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124535/suppl/GSE124535_HCC.RNA-seq.35.samples.fpkm.txt.gz). A full check of the RNA download yielded SHA-256 `d89057532dc1e766b23f88d7a69575047bbe1e959e234fbe55a2e689eedf2b56`. The complete supplementary ZIP matched the archived digest. Its archived SHA-256 is `71d411dd235baa050605ae208810042f55c417a16b4e79dc0922c779ec13b3f3`. The historical RNA analysis used 33 of 35 pairs after two tissue-label conflicts. The archive used for the original protein quality check cannot substitute for the complete later search manifest.

[Dou et al.](https://doi.org/10.1038/s41467-023-41558-2) reanalysed the Jiang data. The three [supplementary files](https://pmc.ncbi.nlm.nih.gov/articles/PMC10509223/) provide linked views of one analysis.

| Download | Content | SHA-256 of workbook |
| --- | --- | --- |
| [Supplementary Dataset 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC10509223.1/41467_2023_41558_MOESM11_ESM.xlsx) | SEPEP measurements | `d9475c1abc1682ebff79b204631df7d69cadf9d606fae84f4737d470f0198902` |
| [Supplementary Dataset 9](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-023-41558-2/MediaObjects/41467_2023_41558_MOESM12_ESM.xlsx) | Mapping of peptide units to proteins | `09cfe4a5f6db3a4b701c15376bcfaef964e5cb3e777fe0717ba9127a0c6c7587` |
| [Supplementary Dataset 10](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-023-41558-2/MediaObjects/41467_2023_41558_MOESM13_ESM.xlsx) | Protein spectral counts | `27af68431f1ea076ab4e3922606035765018bcd69ae3d57b06114068528e6bff` |

All three full workbook downloads matched their archived hashes. The observation audit uses 222 labelled tissue columns. Among 20 candidate matches with protein-count information, eight had SEPEP observations for both SDHC and SDHD in both tissues. The audit establishes availability only. The processing-to-specimen map and independence of recruitment remain unresolved.

### Two-file RAW pilot

The [PRIDE study PXD006512](https://www.ebi.ac.uk/pride/archive/projects/PXD006512) and its [file directory](https://ftp.pride.ebi.ac.uk/pride/data/archive/2019/05/PXD006512/) provide the original mass spectra. File names contain specimen labels. The two fraction-1 files used for this pilot can be distinguished by size and verified by checksum. Both remote files passed range checks. The digests refer to complete local copies.

| Tissue | Bytes | SHA-256 |
| --- | ---: | --- |
| Adjacent liver | 1,536,717,738 | `7c60343a14391ab0de567985d7722240a7c1ada88b7fd0d45f40cc950a3db2ae` |
| Tumour | 1,557,474,252 | `766673abd3409ddf76ef70424fe3ef6c2a94dc9b7ea751f594089bd30c0cd9fd` |

The [SEPepQuant commit](https://github.com/bzhanglab/SEPepQuant/commit/a6f19abbbdf2ecae3e60f584b25e6709fe6745d4) provides the [target FASTA](https://raw.githubusercontent.com/bzhanglab/SEPepQuant/a6f19abbbdf2ecae3e60f584b25e6709fe6745d4/protein_database/GRCh38_latest_protein_NP_YP_XP.changeHeaderFormatUniprot.maxquant_contaminants.fa) with 114,911 entries including 246 contaminants. The full FASTA check confirmed SHA-256 `78d763feeabbe5a7db388b620c032358380f506ab9070b51fdbeb9ee342e712f`. The locally generated target-decoy database has SHA-256 `fbb20ba4bb97654aa247638d127d62758441ad6c14e1a2527b01aee2513df6ff`. These hashes identify the pilot reference, which differs from the original MaxQuant reference.

The upstream pilot required [Thermo RawFileReader](https://github.com/thermofisherlsms/RawFileReader), [MSFragger](https://msfragger.nesvilab.org/) 3.4, [Philosopher](https://github.com/Nesvilab/philosopher/releases/tag/v4.2.1) 4.2.1 and [R](https://cran.r-project.org/) 4.3.3. Software-specific access and licensing terms apply. The pilot checks how selected spectra, peptides and counts reconcile. Two fractions from one individual cannot reproduce cohort-wide intensities.

## Other historical sources and annotations

These sources document the historical comparisons, annotation sets and eligibility checks. The historical tests use archived outputs. None supplies an independent matched RNA–protein validation of the main comparison.

- [GSE14520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14520) provides the [GPL571](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL571_series_matrix.txt.gz) and [GPL3921](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL3921_series_matrix.txt.gz) series matrices. Both downloads passed range checks. The two strata contribute 19 and 214 matched RNA pairs, respectively.
- [TCGA-LIHC](https://doi.org/10.1016/j.cell.2017.05.046) used the [legacy UCSC Xena HiSeqV2 matrix](https://tcga.xenahubs.net/download/TCGA.LIHC.sampleMap/HiSeqV2.gz). The complete current compressed response had SHA-256 0428c83e1fab78b0a58d65c22ed9cac37b8e48c53d7a32c155b81eb729184242. Identity with the historical subset is unverified. The study retained four genes and used 49 eligible pairs. A current GDC matrix may use a different processing pipeline.
- [Xing et al.](https://doi.org/10.1016/j.xcrm.2023.101315) provide [Table S1, clinical data](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783603.1/mmc2.xlsx) and [Table S2, protein values](https://pmc-oa-opendata.s3.amazonaws.com/PMC10783603.1/mmc3.xlsx) with the [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10783603/). Both files passed range checks. The paired protein comparisons use 141–152 observations, depending on subunit coverage.
- [Ng et al.](https://doi.org/10.1038/s41467-022-29960-8) deposited [PXD025705](https://www.ebi.ac.uk/pride/archive/projects/PXD025705). The [Spectronaut workbook](https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/03/PXD025705/PROT_HCC_SWATH_Spectronaut_Results.xlsx) passed a range check. Its archived SHA-256 is `624692718126d3b33a2d154211a7584365abc8851a779826ae3b6c0e93589654`. The 11 non-tumour donors are independent of the 43–49 tumour cases used in each comparison.
- [MitoCarta3.0](https://doi.org/10.1093/nar/gkaa1011) provides the [human mitochondrial gene table](https://personal.broadinstitute.org/scalvo/MitoCarta3.0/human.mitocarta3.0.html) and [documentation](https://www.broadinstitute.org/mitocarta30-documentation). The table passed a range check. The analysis used 1,136 entries.
- The [UniProt API](https://www.uniprot.org/help/api_queries) supplied [reviewed human annotations](https://rest.uniprot.org/uniprotkb/stream?query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&format=tsv&fields=accession%2Cgene_primary%2Clength%2Cft_transmem). The archived response was labelled `2026_03` and has SHA-256 `a9154f30c7bca961ad7e50ca790f851855a5257e1d179b4b636d817c2dc613cc`. The live query may change. Protein length and transmembrane annotations served as matching variables. They do not establish peptide uniqueness in the original FASTA.
- [Heusler et al.](https://doi.org/10.1002/2056-4538.70121) deposited proteomics under [PXD073198](https://www.ebi.ac.uk/pride/archive/projects/PXD073198). The [archive](https://ftp.pride.ebi.ac.uk/pride-archive/2026/11/PXD073198/) includes a [run log](https://ftp.pride.ebi.ac.uk/pride-archive/2026/11/PXD073198/diann_report.log.txt) and [predicted library](https://ftp.pride.ebi.ac.uk/pride-archive/2026/11/PXD073198/report-lib.predicted.speclib). Report names differ between the archive and the [authors’ notebook](https://github.com/Trulsson/biopsy_vs_resection/blob/main/02_proteomics_biopsy_resection_clean.ipynb). The RNA data are under controlled access. We did not assume report identity or include these data in paired direction estimates.

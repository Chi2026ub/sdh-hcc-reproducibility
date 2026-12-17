# Input stages and acquisition

| Output | Entry point used by the build | Calculation or export |
|---|---|---|
| Figures S1 and 2 | Retained RNA, CDAP and DIA quantity tokens and sample selections | T/N changes, relative contrasts and source differences, with anchor values compared against the archived data |
| Figure 3 | Matched SDHD sequence-pair residuals and sign categories | Draws the retained sequence-level analysis results |
| Figure 4 | Direct-standardization and matched-protein summaries | Draws the retained weighted estimates and their denominators |
| Figures S2–S3 | Export observation strata, count-conditioned references and matched peer summaries | Draws the retained export analyses, including numeric zero and empty denominators |
| Main Table 1 and supplementary Table SA | Study selections and frozen sample-size fields | Recounts or formats the relevant record populations |
| Main Table 2 | 936 retained patient-contrast records and plex assignments | Recalculates counts, CR1 intervals and all six Holm-adjusted P values and checks against the frozen results |
| Supplementary Table SG | Qualified per-gene observation counts | Derives conditional absence from protein-positive and co-positive columns |
| Supplementary Table SH | Frozen nested-peer memberships and observation rates | Counts peers, calculates equal-gene means and counts rates above SDHD |
| Supplementary Table SI | Four retained technical reconciliation datasets | Compares the retained reported and reconstructed numerical fields row by row with explicit missingness handling |
| Supplementary Tables SB–SF | Input lock inventory | Creates the supplementary source-table indices |
| S-numbered supplementary data | Frozen records and review receipts | Parses and exports the supplied tables without changing their values, definitions or correction families |

`inputs.lock.json` lists each exact file, byte count and SHA256. It includes the paper templates, whose embedded table blocks contain placeholders expanded by Python. Every displayed plot and table is a build output. The supplement data exports start from archived tables and selected receipts. They do not imply a new fit of the historical seven-stratum analyses.

The scientific inputs were locked for this reproduction. To make a fresh study dataset, first follow the source publications and recover the precise versions and sample linkage. Substitute files with different hashes will fail the build. This package provides the following source entry points and documents the limits on obtaining the same upstream bytes.

| Resource | Published source and identifiers | Upstream precision needed |
|---|---|---|
| Gao CDAP protein data | [Gao et al.](https://doi.org/10.1016/j.cell.2019.08.052), [PDC000198](https://proteomic.datacommons.cancer.gov/pdc/study/PDC000198), [PDC API](https://proteomic.datacommons.cancer.gov/pdc/publicapi-documentation/) | The retained CDAP log2 sample/reference exports and the fixed tissue and plex map. PDC study version 1. |
| Gao RNA | [HCCDB v2.0](https://doi.org/10.1093/gpbjnl/qzae011), HCCDB25 level 3 RNA with the corresponding sample and patient archives, OEP000321 | Published normalized values. The original RNA processing recipe and pseudocount remain incomplete. |
| Zhu DIA | [Zhu et al.](https://doi.org/10.1093/nsr/nwad167), [PXD036048](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD036048), iProX IPX0004849000 | Native first and final DIA-NN exports, including the protein-group matrices, precursor matrix and the supplementary NAT sample mapping. Linkage by published identifier does not verify identical aliquots. |
| Jiang and SEPepQuant | [Jiang et al.](https://doi.org/10.1038/s41586-019-0987-8), [PXD006512](https://www.ebi.ac.uk/pride/archive/projects/PXD006512), [GSE124535](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124535), [Dou et al. and Datasets 8–10](https://pmc.ncbi.nlm.nih.gov/articles/PMC10509223/) | Original Supplementary Datasets 8, 9 and 10 for SEPEP quantities, mappings and protein counts respectively. The complete historical reprocessing manifest and strict recruited-patient non-overlap remain unresolved. |
| Annotation | [MitoCarta3.0](https://doi.org/10.1093/nar/gkaa1011), [UniProt REST API](https://www.uniprot.org/help/api_queries) | Use the archived study snapshot for an exact reanalysis. The saved UniProt response labels it 2026_03. A fresh query may return different records. |

The complete workflow from original raw spectra to all patient-level intensity estimates is outside the scope of this reproduction. The bounded RAW pilot covers only the two fraction-1 files retained under PXD006512. An upstream technical replay needs the exact RAW files, the separately obtained Thermo reader and MSFragger 3.4, Philosopher 4.2.1, the pinned target-decoy FASTA and the SEPepQuant release at commit `a6f19abbbdf2ecae3e60f584b25e6709fe6745d4` under R 4.3.3. The local pilot retains the native parameters and actual commands. Its counts cannot substitute for patient-level intensity requantification or independent clinical replication.

The optional `verify_upstream.py` reads three user-supplied original SEPepQuant workbooks and checks the four SDH aggregate observation totals against the study counts. It also checks the complete two RAW files, when supplied, for matching size and MD5, SHA1 and SHA256. Either check can run independently. The workbook check requires `openpyxl==3.1.5`.

```sh
python -m pip install openpyxl==3.1.5
python verify_upstream.py --inputs inputs --jiang dataset8.xlsx dataset9.xlsx dataset10.xlsx --output workbook_check.json
python verify_upstream.py --inputs inputs --raw PATH_TO_ORIGINAL_ADJACENT_RAW PATH_TO_ORIGINAL_TUMOUR_RAW --output raw_check.json
```

Source-specific terms apply. See the [PDC data use guidelines](https://pdc.cancer.gov/study-summary/data-use-guidelines), [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/), [UniProt license](https://www.uniprot.org/help/license), [MSFragger academic license](https://msfragger.arsci.com/upgrader/MSFragger-LICENSE.pdf) and [Thermo RawFileReader](https://github.com/thermofisherlsms/RawFileReader). The local review input bundle includes scientific records and manuscript templates. Permission to distribute it publicly remains a separate decision.


## Paired comparisons and input provenance

See [the access and download guide](ACCESS.md) and [the table index](TABLES.md).

Figure 1 and Table 3 use S17. The primary check recomputes 936 RNA and CDAP contrasts from tissue values, checks the 912 complete Hu and unshared contrasts, then reconstructs S16 and S20. S13 is used to check all available S4C tissue contrasts. S7D is used to check SDHD sequence classifications. S19B is checked against individual configurations. S21 to S24 include retained analyses of unshared peptides, controls, ordering and within-plex sensitivity. See README for additional extraction steps. The numbered files are re-exported from the locked inputs even where their statistics are verified independently.

The [Hu archive](https://proteomecentral.proteomexchange.org/ui?pxid=PXD059207) is in iProX IPX0010644001. The deposited abundance ZIP SHA-256 is a7c8eea49dcdd20511e948302d922f7fcf630f421d13b0bec3c50fa615e3fe6c. The study links samples using the author metadata, PDC plexes and reporter channels. The first 44 observations and the remaining eligible 108 individuals are from the same cohort.

The three workbook check compares four sets of aggregate counts and the order and uniqueness of the tissue columns. A mask with equal totals could still differ by column. This check does not compare each workbook cell with a locked cell-level reference.

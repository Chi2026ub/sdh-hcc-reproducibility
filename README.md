# Protein workflow sensitivity in paired HCC data

This source tree builds the SDH study from a separate SHA-256 locked input release. It contains neither patient values nor a study-data download client. Obtain the matching local inputs under the applicable data terms. See the [data catalogue](ACCESS.md) and [stage-by-stage description](SOURCE_DATA.md). Public sources alone do not supply the frozen patient links and intermediate tables.

## Reproduce the pooled analysis using only source downloads

This route needs the eight public files below and no private sample linkage or study templates. Install the main requirements, follow the [download guide](ACCESS.md), and save the files in a separate local folder. Use the original ZIPs and the unmodified PDC JSON responses. SHA-256 values in [public_core.py](public_core.py) are mandatory. If a repository changes its bytes, investigate the change and keep it separate from the reference analysis.

| Files in the source folder | Location |
|---|---|
| `HCCDB25.sample.zip`, `HCCDB25_mRNA_level3.zip` | [HCCDB25](ACCESS.md#rna) |
| `quant_log2_ratio.json`, `quant_unshared_log2_ratio.json` | [PDC](ACCESS.md#tmt-protein-ratios) query outputs for log2_ratio and unshared_log2_ratio |
| `biospecimens.json`, `experimental_design.json` | [PDC specimen and plex queries](ACCESS.md#tmt-protein-ratios) |
| `Hu_sample.zip`, `Hu_abundance.zip` | [Hu data](ACCESS.md#hu-reprocessing), specimen and channel map, then normalized abundance archive |

```sh
python public_core.py --source ../source_files --output ../private_core
```

This command rebuilds cross-source assignments by case, tissue, tumour alias, plex and reporter channel. It writes Table 2, the six paired estimates and pooled workflow transitions. Do not publish the resulting tissue-level file. The two subgroup analyses additionally require the independently qualified DIA membership. The full release workflow below also needs historical intermediates.

## Full figure, table and text build

Clone this repository and unpack the separate review archive inside the checkout so that the latter contains inputs/analysis, inputs/tables, inputs/pilot and inputs/templates. Use CPython 3.11. The full build was tested with Python 3.11.15 on Linux under WSL. Activate the virtual environment using your shell.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py --inputs inputs --output reproduced --revision "$(git rev-parse HEAD)"
```

For an archive without Git metadata, supply the full revision in the release record. Omitting the revision links the text to the main branch. To omit both text templates, run `python reproduce.py --figures-tables-only --inputs inputs --output results`. The remaining 59 inputs are required. Only aggregate or synthetic fixtures belong in public tests. The study build and input archive are for local use.

Use a new output directory for every build. The manuscript and supplement are Markdown files with relative links. The numerical verification is in checks/paired_endpoints.json and checks/gao156_inference.json. The file run_manifest.json records each output hash except its own. Figure hashes across operating systems may differ with graphics and font libraries. After the full build, the optional command python word.py reproduced paper.docx renders the reading copy. This step requires python-docx.

The unit tests use no study data. A passing test suite alone does not verify the scientific outputs. This version tests directional transitions, selection bounds, strict magnitude cutoffs, missing values, duplicate keys, tamper rejection and table generation. The study build checks all required input sizes and hashes, tissue-level contrasts, the original six clustered tests, corrected historical families and consistency across linked exports. A passing build does not validate clinical linkage, imputation or protein identification.

## Optional checks against deposited files

See [SOURCE_DATA.md](SOURCE_DATA.md) for accessions, source stages and the two RAW and three workbook checks. With the local frozen project mounted at PROJECT and the same relative paths, reconstruct the tissue-level data independently. The extraction script checks eight exact input hashes, including previously qualified sample linkages. Compare the resulting file with the corresponding record in inputs.lock.json. This is a local-source check and is not needed to run the portable build.

```sh
python extract_pairs.py --project PROJECT --output paired_values.tsv
python focal_summary.py paired_values.tsv
python upstream/hu/analyze_gao_extension.py --project PROJECT --protocol upstream/hu/gao_within_cohort_protocol.md --output hu_check
python upstream/hu/independent_extension.py --project PROJECT --output independent.json
python upstream/dia/compare_sources.py --project PROJECT --output dia_panel
python upstream/tmt/compare_tmt_controls.py --project PROJECT --protocol upstream/tmt/same_tmt_controls_protocol.md --output tmt_panel
python upstream/tmt/unshared/compare_unshared.py --project PROJECT --protocol upstream/tmt/unshared/protocol.md --output unshared
python upstream/digest/digest_sensitivity.py --project PROJECT --protocol upstream/digest/protocol.md --output digest
python upstream/digest/verify_digest_sensitivity.py --project PROJECT --output digest
python upstream/tmt/gap_order.py --project PROJECT --protocol upstream/tmt/gap_order_protocol.md --output gap_order
```

These optional commands depend on retained upstream project inputs and frozen plans. The single-plex scripts under upstream/digest need 48 archived PSM files, the reporter and sample maps, the retained reference FASTA, prior baseline and diagnostic records. The two verification paths use different evidence files. The portable build checks its signed contrasts only. The bundle does not rerun the original proprietary searches, re-estimate the original DIA intensities or resample patients.

## Earlier analysis stages

See [the table-by-table index](TABLES.md) and the individual entry points.

- [Historical inference](upstream/historical/README.md) reruns S1–S2 from five historical files with a separate environment.
- [Assay analysis](upstream/assays/README.md) covers the linked DIA cases, precursor diagnostics, abundance gaps, matching and export-audit panels.
- [Jiang qualification](upstream/jiang/README.md) reconstructs the five S9 files.
- [Two-file count audit](upstream/pilot/README.md) reconciles the retained technical evidence for the pilot.

Use `requirements-optional.txt` for additional libraries as needed. Run all analysis commands without Python optimization, since some upstream integrity checks use assertions. Upstream scripts are optional for the portable build.

## Sharing

Keep the review inputs, built paper, patient links, third-party datasets and software out of the code repository. Source-specific licences apply. A study data release and authorship declarations require separate decisions.

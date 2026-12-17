# Two-file spectral-count audit (S12)

This code reads **separately retained intermediate files** from the original technical pilot. It does not perform a RAW search, rebuild search metadata, re-estimate error rates or evaluate expression changes. Two tissue roles, N and T, each represent one fraction from the same case. This comparison tests computational traceability only.

Use the repository Python environment with NumPy, pandas and **msgpack==1.1.1**. The Go string dictionary decoder uses the fallback API of that version. Run with assertions enabled, using a private input root and a new output directory outside the checkout.

```sh
python audit_counts.py --inputs ../../../../private/pilot --output ../../../../private/pilot_check
```

## Required structure under the input root

Replace `{role}` with each of `N` and `T`. Preserve the original export filenames and column names.

- `inputs/{role}/` contains exactly one native search file ending in `.pepXML` (case insensitive).
- `results/{role}_scan_inventory.tsv` supplies scan numbers, MS order and MS2 peak counts.
- `postprocess/{role}/pp/interact.pep.xml` contains the PeptideProphet export.
- `postprocess/{role}/protein/` contains `psm.tsv`, `peptide.tsv`, `protein.tsv` and `.meta/pro.bin` from the same filter run.
- `postprocess/{role}/sepep_in/` supplies the separate peptide-only branch with `psm.tsv` and `peptide.tsv`.
- `logs/{role}_protein_filter.log` supplies the count before sequential filtering.
- `sepep_inputs/{role}/` contains `processed-protein-group.txt`, `identify-sepep-and-quantified-by-sum.txt` and `sepepe-with-class.txt`.
- `sepep_output/` contains `sepep_mapping_table.txt` and `sepep_quant_matrix.txt`.

## Checks and outputs

S12A uses `SDH_fraction1_technical_summary.tsv`. S12B uses `SDH_spectral_details.tsv`, with a role and processing stage replacing the local source path. The detailed tables retain source spectrum identifiers and must remain private.

Peptide totals count distinct spectra for non-decoy primary assignments. The direct count of protein occurrences in the final PSM export is diagnostic. Some supporting spectra are removed after protein totals are accumulated. The controlling reconciliation, `protein_complete_occurrence_reconciliation.tsv`, uses the retained support metadata and PeptideProphet primary plus alternative mappings. It checks per-spectrum multiplicity across all supporting proteins before reallocating occurrences. The pre-filter log and retained support may represent different populations. This code does not replay the intermediate filtering step.

The SEPEP checks sum processed peptide counts within exact protein sets and compare assigned labels with the final matrix, preserving missing entries. Unassigned rows are listed separately. Review `audit_summary.json` and the stage-specific tables. Agreement does not verify spectral identity, validate filtering thresholds or establish a biological effect.

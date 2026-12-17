# Reconstructing the Jiang candidate tables

Run with assertions enabled and keep the output in a new private directory.

```sh
python qualify.py --project PROJECT --bridge PROJECT/outputs/sdh-hcc-relative-v02/protein_sources/processed/Jiang2019/linked_RNA_protein_specimens.tsv --output OUTPUT
```

The program checks the archived article manifest, compares publication and repository labels with the prespecified tissue list, and generates the five tables S9A–E. It uses the original Jiang search workbook, clinical supplement, GEO SOFT, PRIDE inventory, prior eligibility list, and extracts of the three original SEPepQuant workbooks in the retained study hierarchy. Run verify_upstream.py separately to check SDH observation counts directly from the original workbooks. The program requires openpyxl and pypdf. It preserves prefix discrepancies. It cannot verify the exact later execution, establish recruitment independence, or estimate an independent RNA–protein effect.

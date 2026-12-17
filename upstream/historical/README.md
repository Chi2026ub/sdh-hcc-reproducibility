# Historical mean and direction tests (Tables S1 and S2)

This optional script repeats the post hoc statistical step of the historical v07 analysis. It requires the five archived intermediates listed below, which are outside the public code release. It does not retrieve raw data. Run from this directory in an isolated environment with Python 3.11.

```sh
python -m pip install -r requirements.txt
python rebuild_inference.py --inputs /path/to/archived_inputs --output /path/to/new_directory
```

Place the original, unmodified TSV files in the input directory. Their SHA-256 digests are checked against the historical manifest before analysis.

| Input | Role |
| --- | --- |
| `paired_patient_differences.tsv` | Individual paired differences for non-Gao paired mean tests |
| `reporting_primary_effects.tsv` | Design, sample sizes, previous estimates, tests and unpaired Welch results |
| `main_effects_diagnosis_restricted.tsv` | Welch degrees of freedom |
| `direction_intervals_revised.tsv` | Direction counts, intervals and previous tests |
| `gao_cluster_sensitivity.tsv` | Archived Gao cluster-robust mean and direction results |

The script calculates paired t tests and exact two-sided binomial tests where applicable. It carries forward the Gao cluster estimates, the unpaired Welch results and the archived direction intervals. It recomputes multiplicity adjustments for the two separate families. The new directory contains `current_mean_inference.tsv` (42 rows) and `current_direction_inference.tsv` (36 rows). No individual records are exported. Reproducing this step alone cannot validate sample linkage or earlier processing.

For verification, compare numeric fields with absolute and relative tolerances of 1e-12 and compare text, flags and missingness exactly. Floating-point serialization and small numerical differences across library versions can change file digests. Keep archived inputs to the downstream export unchanged.

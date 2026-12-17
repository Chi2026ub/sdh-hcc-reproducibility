# Relative subunit gap ordering

2026-12-02. The earlier DIA analysis showed that SDHD often had the smallest DIA-minus-CDAP gap. The exact ordering of the Hu MaxQuant-minus-CDAP gaps has not been examined for this analysis.

Use all six frozen per-patient subunit contrast values for the 44 plus 108 complete v31 patients. For each protein source X relative to CDAP, define the difference of two gene gaps as `G_a - G_b = D_ab(X) - D_ab(CDAP)`. Because an additive offset common to all four gaps does not affect their order, set `G_D = 0` and derive A, B and C relative to D from A−D, B−D and C−D. Verify that this reproduces C−A, C−B and A−B to absolute tolerance 1e−10. Use the archive's DIA-versus-CDAP pair gaps for all 44 linked patients and reconstruct on the identical cases as an across-acquisition comparison.

Report the number of patients with each subunit strictly lowest and highest, the counts of lowest and highest ties at tolerance 1e−12, and each subunit's gap minus the median gap of the other three. Display signed medians and counts. These are relative gap statistics only. An ordering cannot establish correct absolute abundance, a causal contribution fraction, or specificity. It also differs from subtracting the median of the other three subunit changes separately within each source.

# Example datasets

This directory contains the exported files for the gravimetric case study described in the accompanying Application Note submitted to *Molecular Informatics*.

## Files

### Full series (N = 15)

- case_study_full_N15_results.xlsx — exported workbook containing the Calculations and Summary sheets.
- case_study_full_N15_plots.pdf — vector PDF of the 2 × 3 diagnostic figure.

The series concerns (4-ethoxyphenyl) 4-butoxycarbonyloxybenzoate in butyl acetate. It contains 15 measurements over 7.5–42.7 °C, with mole fractions from 0.0690 to 0.3644.

Observation P-4922E2F4, measured at 42.7 °C, exceeds the Cook's distance threshold: Dᵢ = 0.6468, compared with 4/N = 4/15 = 0.2667. It is also discussed in the accompanying article.

### Revised series (N = 14)

- case_study_revised_N14_results.xlsx — exported workbook for the revised series.
- case_study_revised_N14_plots.pdf — vector PDF of the corresponding 2 × 3 diagnostic figure.

This series contains the same measurements after the unconfirmed observation P-4922E2F4 was excluded following experimental review. No observations in the revised series exceed the diagnostic thresholds. The maximum absolute externally studentized residual is 2.21, and the maximum Cook's distance is 0.2295, below the threshold 4/N = 4/14 = 0.2857.

The diagnostic procedure flags observations for review; it does not delete them automatically. The decision to exclude the measurement was made after experimental review.

## Reproducing the case study

1. In the application, create a binary system with the following solute and solvent:

   Solute: (4-ethoxyphenyl) 4-butoxycarbonyloxybenzoate

   Solute SMILES: CCCCOC(=O)OC1=CC=C(C=C1)C(=O)OC2=CC=C(C=C2)OCC

   Solvent: butyl acetate

   Solvent SMILES: CCCCOC(=O)C

2. Open case_study_full_N15_results.xlsx and select the Calculations sheet.

3. Copy the six numeric input columns in this order: M_solute, M_solvent, m_vial, m_vial_solution, m_vial_solute, T. Do not copy the header row.

4. Save the copied data as a CSV or Excel file and import it using Import Template.

5. Select Calculate & Plot to reproduce the calculations and diagnostic plots.

The application assigns new Point_ID values to imported observations. These identifiers may differ from those in the supplied workbook; they do not affect the numerical calculations. With the same input measurements and application settings, the numerical estimates and diagnostic statistics should reproduce the workbook results. The bootstrap calculation uses 1,000 resamples and random seed 42.

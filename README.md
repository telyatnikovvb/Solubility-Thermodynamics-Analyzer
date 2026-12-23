# Solubility Thermodynamics Analyzer

A desktop Python application for processing static gravimetric solid–liquid equilibrium (SLE) data in volatile non-aqueous solvents. It combines gravimetric calculations, PubChem compound lookup with user confirmation by CID, RDKit-based SMILES validation and structure depiction, linear Van 't Hoff regression [3], thermodynamic parameter estimation, confidence intervals, and regression diagnostics.

Version: 1.0.0  
License: MIT  
Authors: Victor B. Telyatnikov¹ and Alexander S. Novikov¹˒²

Experimental solubility data support solvent selection, purification, and the development of QSPR and machine-learning models [1, 2].

## Features

- Converts weighing-bottle measurements into dissolved solute mass, solvent mass, mole-fraction solubility, and absolute temperature.
- Searches PubChem [9] by English compound name or CAS Registry Number. Candidate records are shown for user confirmation by CID, IUPAC name, canonical SMILES, and molecular weight.
- Uses RDKit, when installed, to validate SMILES [8], calculate average molar masses, and display 2D molecular structures [10].
- Stores binary solute–solvent systems in a local data.csv file and assigns a persistent Point_ID to each experimental point.
- Supports manual data entry and batch import from .xlsx, .xls, and .csv files.
- Fits linear Van 't Hoff models by ordinary least squares (OLS) using statsmodels [7].
- Calculates Student-t confidence intervals and paired nonparametric bootstrap confidence intervals.
- Calculates externally studentized residuals and Cook's distance. Flagged observations remain in the dataset and are not removed automatically.
- Displays an interactive 2 × 3 Matplotlib diagnostic figure and exports numerical results and plots.

## Equations and statistical methods

For each experimental point, six numeric inputs are used:

1. Solute molar mass, Mₛ (g mol⁻¹).
2. Solvent molar mass, Mₛₒₗ (g mol⁻¹).
3. Empty weighing-bottle mass, mᵥᵢₐₗ (g).
4. Weighing bottle plus saturated solution mass, mᵥᵢₐₗ₊ₛₒₗᵤₜᵢₒₙ (g).
5. Weighing bottle plus dry solute residue mass, mᵥᵢₐₗ₊ₛₒₗᵤₜₑ (g).
6. Equilibrium temperature, t (°C).

The program calculates the dissolved solute and solvent masses:

mₛ = mᵥᵢₐₗ₊ₛₒₗᵤₜₑ − mᵥᵢₐₗ

mₛₒₗ = mᵥᵢₐₗ₊ₛₒₗᵤₜᵢₒₙ − mᵥᵢₐₗ₊ₛₒₗᵤₜₑ

The mole fraction and absolute temperature are:

X = (mₛ / Mₛ) / [(mₛ / Mₛ) + (mₛₒₗ / Mₛₒₗ)]

T = t + 273.15

For N ≥ 3 valid observations, the program fits the linear Van 't Hoff equation by ordinary least squares:

ln X = a + b/T

where a is the intercept and b is the slope. With R = 8.314 J mol⁻¹ K⁻¹ and Tₛₜd = 298.15 K, the thermodynamic functions are calculated as:

ΔdissH = −Rb

ΔdissG₂₉₈ = −R Tₛₜd [a + b/Tₛₜd]

ΔdissS₂₉₈ = (ΔdissH − ΔdissG₂₉₈) / Tₛₜd = Ra

### Confidence intervals and diagnostics

Parametric 95% confidence half-widths use the residual variance, the covariance of the fitted intercept and slope, and the two-tailed Student-t quantile with N − 2 degrees of freedom. The standard error for ln X evaluated at 1/Tₛₜd is used when estimating the uncertainty in ΔdissG₂₉₈.

The program also performs the following checks. The influence diagnostics follow the established use of Cook's distance [4], and the resampling procedure follows the nonparametric bootstrap approach [5].

| Check | Criterion | Program response |
|---|---:|---|
| Low coefficient of determination | R² < 0.85 | Displays a non-blocking warning; calculated results are retained. |
| Vertical outlier | Absolute externally studentized residual > 3.0 (N ≥ 4) | Flags the observation and identifies it by Point_ID. |
| High-influence observation | Cook's distance > 4/N | Flags the observation and identifies it by Point_ID. |
| Paired nonparametric bootstrap | B = 1000; random seed = 42 | Reports two-sided 95% percentile intervals when at least 500 valid resamples are obtained. |

Bootstrap resamples with a reciprocal-temperature range below 10⁻⁹ K⁻¹ are skipped. The bootstrap intervals are the 2.5th and 97.5th percentiles of the valid estimates.

Flagged observations are not deleted automatically. Their interpretation and any decision to exclude a measurement remain the researcher's responsibility.

## Methodological boundaries and known limitations

The current implementation has the following boundaries:

1. Linear Van 't Hoff model. The model assumes temperature-independent dissolution enthalpy (ΔCp ≈ 0) and is intended for relatively narrow temperature ranges. Systematic curvature in the residual plot may indicate non-zero ΔCp or a solid-phase transition; a nonlinear correlation may then be more appropriate [6].
2. Volatile-solvent gravimetry. The mass-balance equations are not suitable if the solute sublimes, decomposes during drying, forms a stable solvate, or is measured in a non-volatile solvent.
3. Review of flagged observations. Diagnostic flags do not establish that a measurement is erroneous. Experimental and physicochemical context must be considered before excluding a point.
4. Chemical candidate selection. The PubChem candidate dialog does not include an inline 2D structure preview and displays canonical SMILES without stereochemical descriptors. Check the CID and IUPAC name when stereochemistry or closely related structures matter. An isomeric SMILES can also be entered manually.

## Installation

### Requirements

- Python 3.10 or newer.
- Required packages: numpy, pandas, matplotlib, scipy, statsmodels, customtkinter, and openpyxl.
- tkinter, which is included with many Python distributions. On some Linux systems it must be installed separately (for example, python3-tk on Debian or Ubuntu).

Optional packages:

- pubchempy — enables online PubChem lookup.
- rdkit — enables SMILES validation, molar-mass calculation, and 2D structure depiction.
- xlrd — enables import of legacy .xls files.

### Setup

Clone the repository and enter its directory:

git clone https://github.com/telyatnikovvb/Solubility-Thermodynamics-Analyzer.git
cd Solubility-Thermodynamics-Analyzer

Create and activate a virtual environment.

Windows PowerShell

python -m venv .venv
.venv\Scripts\Activate.ps1

Windows Command Prompt

python -m venv .venv
.venv\Scripts\activate.bat

Linux or macOS

python3 -m venv .venv
source .venv/bin/activate

Install the required packages:

python -m pip install --upgrade pip
pip install -r requirements.txt

To enable the optional PubChem, RDKit, and legacy .xls features:

pip install pubchempy rdkit xlrd

If pubchempy or rdkit is not installed, the corresponding chemical lookup or structure features are unavailable; the gravimetric calculation workflow can still be used.

### Run the application

python solubility_thermodynamics_analyzer.py

The application creates data.csv in the working directory when data are first saved or a calculation is performed.

## Usage

1. Create or open a binary system. Select New System. Enter an English common or systematic name, or a CAS Registry Number, and use Search if PubChem lookup is available. Review the candidate's CID, IUPAC name, canonical SMILES, and molecular weight before confirming it. If needed, enter the compound name and SMILES manually. To open an existing system, select the solute and solvent and choose Open.
2. Enter measurements. Use Add Point for manual entry, or Import Template to load a file containing the six columns described below. Molar masses can be filled from RDKit when a valid SMILES is available; they remain editable.
3. Calculate and inspect. Select Calculate & Plot to calculate the thermodynamic parameters and open the diagnostic figure. Hover over points in the Van 't Hoff regression, solubility polytherm, and residual plots to display their Point_ID. The hover labels are disabled while the Matplotlib Zoom or Pan tool is active.
4. Export results. Use Export to save the numerical results and plots.
5. Review or delete records. Use All Data to inspect saved records. A point or binary system can be deleted through the corresponding controls after confirmation.

## Input and output file formats

### Batch import template

The importer accepts .xlsx, .xls, and .csv files. The first six columns must be numeric and must appear in this order. Do not include a header row.

| Column | Parameter | Unit | Validation |
|---:|---|---|---|
| 1 | Solute molar mass, Mₛ | g mol⁻¹ | Finite number greater than zero |
| 2 | Solvent molar mass, Mₛₒₗ | g mol⁻¹ | Finite number greater than zero |
| 3 | Empty vial mass, mᵥᵢₐₗ | g | Finite number greater than zero |
| 4 | Vial plus solution mass | g | Greater than empty vial mass |
| 5 | Vial plus dry solute residue mass | g | Greater than empty vial mass and less than vial plus solution mass |
| 6 | Equilibrium temperature, t | °C | Finite number greater than −273.15 |

Example CSV rows (without a header):

<pre>
330.4680,60.0960,10.0000,20.047261,10.047261,5.0
330.4680,60.0960,10.0000,20.057635,10.057635,10.0
</pre>

Blank separator rows are skipped. Decimal commas are normalized. Invalid rows are reported by their source row number.

### Local database

The application stores records in data.csv using UTF-8 with BOM encoding. The database contains these columns:

<pre>
Compound, SMILES, Solvent, Solvent_SMILES, M_solute, M_solvent,
m_vial, m_vial_solution, m_vial_solute, T, Point_ID
</pre>

The application initializes missing SMILES or Point_ID columns when opening legacy files and maps supported legacy Russian column names to the current column names.

### Exported files

For each binary system, the application exports:

- CSV results file, named with the solute and solvent identifiers and the suffix _results.csv.
- Excel workbook, named with the solute and solvent identifiers and the suffix _results.xlsx; contains Calculations and Summary sheets.
- PNG plot file, named with the solute and solvent identifiers and the suffix _results_plots.png; resolution 300 dpi.
- PDF plot file, named with the solute and solvent identifiers and the suffix _results_plots.pdf; vector format.

The CSV and Excel calculation data retain unrounded numerical values. The GUI and plots display rounded values for readability.

## Case study

The case study reported in the accompanying article concerns (4-ethoxyphenyl) 4-butoxycarbonyloxybenzoate in butyl acetate. The full series contains 15 measurements over 7.5–42.7 °C. The solute and solvent molar masses are 358.395 and 116.158 g mol⁻¹, respectively, and the measured mole fractions range from 0.0690 to 0.3644.

The observation P-4922E2F4 at 42.7 °C was flagged by Cook's distance (0.6468; cutoff 4/15 = 0.2667), although its externally studentized residual (2.09) did not exceed the vertical-outlier threshold of 3.0. It also differed by 8.7% from the replicate P-8D651128 at the same temperature. Following experimental review, the measurement was not confirmed and was excluded from the revised series. The revised series contains 14 measurements and no observations exceeding the stated diagnostic thresholds.

| Parameter | Full series (N = 15) | Revised series (N = 14) | Bootstrap 95% CI, revised series |
|---|---:|---:|---:|
| R² | 0.9922 | 0.9930 | — |
| ΔdissH (kJ mol⁻¹) | 35.5 ± 1.9 | 36.4 ± 1.9 | 35.1–38.8 |
| ΔdissG₂₉₈ (kJ mol⁻¹) | 4.50 ± 0.08 | 4.47 ± 0.08 | 4.40–4.53 |
| ΔdissS₂₉₈ (J mol⁻¹ K⁻¹) | 104.0 ± 6.4 | 107.0 ± 6.6 | 102.7–115.2 |

The values are rounded to match the precision of the estimated uncertainties. For the full series (N = 15), the bootstrap 95% percentile interval for ΔdissH is 34.03–37.71 kJ mol⁻¹; for the revised series (N = 14), it is 35.10–38.76 kJ mol⁻¹. The full and revised series, including exported workbooks and diagnostic plots, are provided in the examples/ directory.

## Literature benchmark reported in the article

The accompanying Application Note also reports a literature benchmark for 17α-hydroxyprogesterone in propan-2-ol (N = 10; 5.00–50.00 °C), based on the published data of Zhao et al. [11]. The article reports agreement between the calculated and published thermodynamic parameters within 0.03%. The original literature dataset and reconstructed weighing-bottle inputs are not included in this repository.

## Repository structure

- Repository root
  - solubility_thermodynamics_analyzer.py
  - README.md
  - requirements.txt
  - .gitignore
  - LICENSE
  - CITATION.cff
  - CONTRIBUTING.md
  - examples/
    - README.md
    - case_study_full_N15_results.xlsx
    - case_study_full_N15_plots.pdf
    - case_study_revised_N14_results.xlsx
    - case_study_revised_N14_plots.pdf

## Citation

If you use this software, cite the repository using the citation information in CITATION.cff. Please also cite the accompanying Application Note after publication:

Telyatnikov, V. B.; Novikov, A. S. Solubility Thermodynamics Analyzer: A Desktop Python Application for Solubility Data Processing and Regression Diagnostics. Molecular Informatics. Application Note.

## License

The source code and original documentation in this repository are distributed under the MIT License. See [LICENSE](LICENSE).

## Authors and affiliations

Victor B. Telyatnikov¹ and Alexander S. Novikov¹˒²

¹ Infochemistry Scientific Center, ITMO University, 9 Lomonosova St., 191002 Saint Petersburg, Russia.  
² Institute of Natural Sciences, Immanuel Kant Baltic Federal University, 14 Alexandra Nevskogo St., 236041 Kaliningrad, Russia.

Corresponding author: Alexander S. Novikov. ORCID: [0000-0001-9913-5324](https://orcid.org/0000-0001-9913-5324). Email: [novikov@itmo.ru](mailto:novikov@itmo.ru).  
Victor B. Telyatnikov ORCID: [0009-0005-3877-7784](https://orcid.org/0009-0005-3877-7784).

## References

1. Black, S.; Dang, L.; Liu, C.; Wei, H. On the Measurement of Solubility. Organic Process Research & Development 2013, 17 (3), 486–492. https://doi.org/10.1021/op300336n
2. Boobier, S.; Hose, D. R. J.; Blacker, A. J.; Nguyen, B. N. Machine learning with physicochemical relationships: solubility prediction in organic solvents and water. Nature Communications 2020, 11, 5753. https://doi.org/10.1038/s41467-020-19594-z
3. Krug, R. R.; Hunter, W. G.; Grieger, R. A. Enthalpy-entropy compensation. 1. Some fundamental statistical problems associated with the analysis of van't Hoff and Arrhenius data. The Journal of Physical Chemistry 1976, 80 (21), 2335–2341. https://doi.org/10.1021/j100562a006
4. Cook, R. D. Detection of Influential Observation in Linear Regression. Technometrics 1977, 19 (1), 15–18. https://doi.org/10.1080/00401706.1977.10489493
5. Efron, B. Bootstrap Methods: Another Look at the Jackknife. The Annals of Statistics 1979, 7 (1), 1–26. https://doi.org/10.1214/aos/1176344552
6. Grant, D. J. W.; Mehdizadeh, M.; Chow, A. H.-L.; Fairbrother, J. E. Non-linear van't Hoff solubility-temperature plots and their pharmaceutical interpretation. International Journal of Pharmaceutics 1984, 18 (1–2), 25–38. https://doi.org/10.1016/0378-5173(84)90104-2
7. Seabold, S.; Perktold, J. Statsmodels: Econometric and Statistical Modeling with Python. Proceedings of the 9th Python in Science Conference 2010, 92–96. https://doi.org/10.25080/Majora-92bf1922-011
8. Weininger, D. SMILES, a chemical language and information system. 1. Introduction to methodology and encoding rules. Journal of Chemical Information and Computer Sciences 1988, 28 (1), 31–36. https://doi.org/10.1021/ci00057a005
9. Kim, S.; Chen, J.; Cheng, T. et al. PubChem 2025 update. Nucleic Acids Research 2025, 53 (D1), D1516–D1525. https://doi.org/10.1093/nar/gkae1059
10. Landrum, G. RDKit: Open-Source Cheminformatics. https://www.rdkit.org. https://doi.org/10.5281/zenodo.591637
11. Zhao, Q.; Pan, Y.; Xiong, Y. et al. Solubility, Thermodynamic Parameters, and Dissolution Properties of 17-α Hydroxyprogesterone in 13 Pure Solvents. ACS Omega 2024, 9 (14), 16106–16117. https://doi.org/10.1021/acsomega.3c09922

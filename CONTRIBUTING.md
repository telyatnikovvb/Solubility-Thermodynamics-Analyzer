# Contributing

 

This repository accompanies a scientific software publication (*Molecular Informatics*, Application Note). To report a bug, numerical discrepancy, or platform-specific GUI issue, open a GitHub Issue with the following details:

 

1. Operating system and Python version (`python --version`).

2. Installed versions of core and optional packages (`python -m pip show numpy pandas matplotlib scipy statsmodels customtkinter openpyxl pubchempy rdkit`).

3. Steps to reproduce the issue and, where possible, a minimal headerless six-column input file.

4. Full traceback or screenshot of any error dialog.

 

Before submitting a pull request, verify that changes do not break headless calculation logic (`calculate_system`), backward-compatible CSV loading (`LEGACY_COLUMN_MAP`), or unrounded `.csv`/`.xlsx` exports.
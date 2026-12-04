# Software environment

Current audited environment: R4.6.1 (2026-06-24 ucrt), Bioconductor3.23, Windows64-bit. Historical Result1 session information also reports R4.6.1. Package versions are observed, not inferred from manuscript text.

`dependency_versions.csv` records48 packages referenced statically by the selected code, all installed. `renv.lock` captures188 installed direct/transitive dependencies with their available source metadata. It was generated with renv in a separate temporary library; original project libraries were not modified. The lockfile is an environment snapshot at packaging time, not proof every historical stage used precisely that state. No clean-machine restore or all-pipeline refit was performed. Several scripts request xcms4.10.1, which is installed.

Python used only for local manuscript validation, outside the R-only published code:

- Python: 3.12.14
- numpy: 2.3.5
- pandas: 3.0.1
- matplotlib: 3.11.2
- scipy: 1.18.1
- Pillow: 13.0.0

R session records may differ by stage and are not merged into a fabricated historical environment. Seeds remain in scripts and SCRIPT_VERSION_AUDIT.csv. Dynamic package checks and optional code branches may require packages beyond static discovery; missing external assets cannot be solved by restoring packages.

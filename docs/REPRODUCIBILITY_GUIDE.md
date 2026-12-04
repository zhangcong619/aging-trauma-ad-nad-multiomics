# Reproducibility guide

This release contains selected R code and supporting documentation only. It is not a certified end-to-end reproduction from public raw data. See SCRIPT_VERSION_AUDIT.md for missing source stages and exact-byte provenance limitations.

## Verification

All 340 loose R/Rmd files were inventoried. Of 338 R files, 337 parsed; one obsolete file failed. Two third-party Rmd copies passed after extraction. All 75 selected R analysis/dependency files passed parsing, and reversing path substitutions restored identical R parse trees. Original models, seeds, eligibility rules and correction families are retained. The additional shared R materializer only writes configured source copies and was tested separately.

Source code may contain historical labels or assertions superseded in the corrected manuscript; the audit identifies these. Local figure/table checks are described in VALIDATION_REPORT.md, but Python presentation sources and summary inputs are excluded from this R-only release. Full raw-MS and single-cell pipelines were not rerun.

## Setup

Use a fresh clone and a new private analysis directory. Install R 4.6.1 and Bioconductor 3.23. `renv.lock` captures observed installed dependencies at packaging time, not a complete historical environment guarantee. Review platform and package-source constraints before restoring a disposable project library.

Run `Rscript scripts/shared/materialize.R --root /path/to/new-private-root --abc-atlas-root /path/to/atlas` from the repository root. This prepares the historical relative layout without running analyses and refuses existing output files. An optional `--prior-source-root` supplies an earlier stage0 acquisition root. Unconfigured tokens remain visible and must be resolved before running the affected script. The map contains only the selected R sources. Add exact inputs and invoke only the required stages. Preprocessing and final manuscript presentation have non-R dependencies outside this release; do not assume the R-only tree is standalone. Private paths saved inside manifests/caches may also require relocation; no scientific-data rewriting is performed.

## Interpretation

PAMPer protein effects are native normalized differences; lipid-class effects are standardized-score differences, not fold changes. MS1 compatibility is not chemical confirmation. Cross-sectional transcript associations do not measure NAD pools or flux. Non-significant interactions do not establish equivalence. Five evidence branches and six transcript modules differ. Multiple ion modes/thresholds are not independent cohorts. Literature-derived evidence remains attributed.

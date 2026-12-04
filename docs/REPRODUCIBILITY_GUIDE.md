# Reproducibility guide

This release preserves available analysis code and corrected manuscript presentation. It is not a certified end-to-end reproduction from public raw data. See SCRIPT_VERSION_AUDIT.md for missing source stages and exact-byte provenance limitations.

## Levels of verification

- All340 loose R/Rmd files inventoried;337R files parse, one obsoleteR failure;2third-partyRmd files pass after extraction.
- All75 selected R files pass parsing. Restoring only substituted path strings yields identical R parse trees for all75 scripts. Python source changes are also restricted to paths/dependency-location strings.
- Original models, seeds, eligibility rules and correction families are retained. Source code may contain historical labels or assertions superseded in the corrected manuscript; the audit explicitly identifies these.
- Figure replay and frozen-output checks are reported separately in VALIDATION_REPORT.md. Full raw-MS and single-cell pipelines were not rerun.

## Safe setup

Use a fresh clone and a new private analysis directory. Install R4.6.1 and Bioconductor3.23. renv.lock captures the actual installed dependency versions at packaging time; it does not prove that every stage was run in that exact state. Use renv::restore only in a disposable project library after reviewing platform and package-source constraints. Python plotting requires versions in SOFTWARE_ENVIRONMENT.md.

Path templates preserve the historical source with reversible tokens. `python scripts/shared/materialize.py --root /path/to/new-private-root --abc-atlas-root /path/to/atlas` prepares the original relative source layout. It refuses to overwrite existing files. Add the exact frozen inputs, then invoke only the required stages. Preprocessing may additionally require the earlier source root and stage0 assets. Private paths embedded inside saved manifests/caches may need relocation; no automatic scientific-data rewriting is performed.

## Scientific interpretation

PAMPer protein effects are native normalized differences; lipid-class effects are standardized-score differences. Neither is a fold change. MS1 compatibility is not chemical confirmation. Cross-sectional transcript associations do not measure NAD pools or flux. Non-significant age interactions do not establish equivalence. Five evidence branches and six transcript modules are different constructs. Multiple ion modes/thresholds are not independent cohorts. Source-derived literature evidence remains explicitly attributed.

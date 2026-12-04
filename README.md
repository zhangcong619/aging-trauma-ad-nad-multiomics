# Context dependent immunometabolic remodeling across severe trauma and Alzheimer disease

R analysis code supporting the evidence-corrected November 30, 2026 manuscript. The release contains 75 selected R analysis/dependency sources and one R path-configuration utility, with the version audit, execution instructions, environment metadata and MIT license. Python code, datasets, derived summary inputs and manuscript figure files are excluded at the author's request.

**Reproducibility scope:** this release preserves available R sources with documented dependencies and gaps. It does not provide the complete manuscript production workflow. Final November 30 figures were produced with Python outside this release. Some upstream generators are missing and the exact saved source of the historical primary Result 1 run is uncertified. See the [version audit](docs/SCRIPT_VERSION_AUDIT.md) and [reproducibility guide](docs/REPRODUCIBILITY_GUIDE.md).

## Analytical scope

| Result | Scope |
|---|---|
| 1 | COMBAT/PAMPer trauma immunometabolic remodeling and pathway context |
| 2 | AD peripheral/brain lipid and unresolved-metabolomic evidence; TgF344-AD raw-MS context |
| 3 | Descriptive cross-disease evidence integration; five evidence branches |
| 4 | SEA-AD donor-level, method-matched HIP–LEC gene/module associations |
| 5 | Evidence-annotated NAD-related graph, assay coverage and exploratory cross-cell/cohort comparisons |
| 6 | Mouse aging MS1 candidates and human age/age-interaction analyses |

## Repository and environment

`scripts/Result1_Trauma` through `scripts/Result6_Aging` contain the selected R sources; `scripts/shared/materialize.R` configures paths without executing analyses. Required upstream scripts are retained even where their version number is lower than a downstream script; they are identified as dependencies, not competing final analyses. `docs` records version decisions, SHA-256 checksums, dataset accessions, execution order and limitations. `data/README.md` explains source-data access; no data files are included.

R 4.6.1 and Bioconductor 3.23 were verified. [Package versions](docs/dependency_versions.csv), [software details](docs/SOFTWARE_ENVIRONMENT.md) and `renv.lock` record the actual packaging environment, including 188 installed direct/transitive dependencies. Preserve the seeds, module definitions, filtering rules and BH families in the scripts.

## Setup and execution

From the repository root, create a new private source tree (this command does not run analyses):

```text
Rscript scripts/shared/materialize.R --root /path/to/new-private-analysis --abc-atlas-root /path/to/abc-atlas
```

Follow the [execution order](docs/EXECUTION_ORDER.md) and exact I/O declarations in the audit. Obtain required inputs through [DATASET_MANIFEST.csv](docs/DATASET_MANIFEST.csv) and [access instructions](docs/DATA_ACCESS_INSTRUCTIONS.md). Sources include Dryad COMBAT, Mendeley PAMPer, CORA DATA614, MassIVE MSV000096802/MSV000097345/MSV000087933, Workbench PR002628, GEO GSE11375/GSE162806/GSE125050/GSE157827/GSE138852/GSE64711 and Allen SEA-AD. Several branches require author-frozen files that are not reconstructed by the available sources.

Expected R outputs include model/contrast tables, sensitivity and coverage audits, evidence registries and historical analysis plots. [Figure/table documentation](docs/FIGURE_TABLE_GENERATION.md) distinguishes those outputs from the final manuscript presentation, which is outside this R-only archive. [Validation results](docs/VALIDATION_REPORT.md) distinguish syntax/path checks and local frozen-output checks from unperformed full analyses.

## Evidence boundaries

GSE125050/GSE157827 are exploratory resources. GSE138852 did not support donor-level validation because donor allocation was unresolved. GSE64711 supports metadata/linkage feasibility only. COMBAT/PAMPer age-to-subject linkage was not certified. Literature-derived observations are not new participant-level analyses. Native protein effects, standardized lipid-class differences and MS1 candidate signals retain their distinct interpretations; the study does not establish a shared NAD deficit or a causal trauma-to-Alzheimer pathway.

## License and citation

Code is licensed under [MIT](LICENSE), copyright 2026 zhangcong. Source datasets and upstream third-party code retain their original terms. See [CITATION.cff](CITATION.cff).

## Release and archive

Repository: https://github.com/zhangcong619/aging-trauma-ad-nad-multiomics

Version: [v1.0.0](https://github.com/zhangcong619/aging-trauma-ad-nad-multiomics/releases/tag/v1.0.0).

- Version DOI (cite this release): https://doi.org/10.5281/zenodo.24811579
- Concept DOI (all versions): https://doi.org/10.5281/zenodo.24811578
- Archived commit: `1573d102184b6e4828e2b918fdd9b70dec9580dc`

Both DOIs and the archive were verified through unauthenticated public access on December 4, 2026. All 101 archive files match the exact GitHub release commit byte-for-byte. See [archive verification](docs/ARCHIVE_VERIFICATION.md). This DOI bookkeeping update on main does not modify the archived tag; `docs/RELEASE_FILE_SHA256.csv` describes the release snapshot, not later main documentation.

The R-only restriction applies to this release snapshot and current main. Earlier pre-release Git commits contained Python sources and aggregate summaries; those commits remain in history under the no-history-rewrite policy. They are not part of the v1.0.0 release archive.

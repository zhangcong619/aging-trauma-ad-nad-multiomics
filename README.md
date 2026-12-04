# Context dependent immunometabolic remodeling across severe trauma and Alzheimer disease

Analysis code supporting the evidence-corrected November30,2026 manuscript. The repository preserves available final analyses, necessary historical dependencies and the Python sources used for the corrected figures. It examines trauma and Alzheimer-associated molecular changes across assays, compartments, cell populations and age contexts without assuming a shared NAD deficit or a causal trauma-to-Alzheimer pathway.

**Reproducibility scope:** all12 final figures were locally replayed byte-for-byte from frozen inputs. Several upstream source stages are missing, and participant-level inputs are not redistributed. This is a documented code release, not a certified end-to-end reproduction from public raw data. Read [the version audit](docs/SCRIPT_VERSION_AUDIT.md) and [reproducibility guide](docs/REPRODUCIBILITY_GUIDE.md) before running analyses.

## Analytical scope

| Result | Scope |
|---|---|
|1|COMBAT/PAMPer trauma immunometabolic remodeling and pathway context|
|2|AD peripheral/brain lipid and unresolved-metabolomic evidence; TgF344-AD raw-MS context|
|3|Descriptive cross-disease evidence integration; five evidence branches|
|4|SEA-AD donor-level, method-matched HIP–LEC gene/module associations|
|5|Evidence-annotated NAD-related graph, assay coverage and exploratory cross-cell/cohort comparisons|
|6|Mouse aging MS1 candidates and human age/age-interaction analyses|

## Repository

`scripts/Result1_Trauma` through `scripts/Result6_Aging` contain75 selected R scripts and8 original Python sources. `scripts/shared` provides path materialization, aggregate figure replay and supplement-table export. `docs` holds version decisions, source checksums, the dataset manifest, execution order, package versions and limitations. `data/frozen_summary` contains17 curated aggregate inputs; no raw or processed participant matrices are included.

## Environment and execution

R4.6.1 and Bioconductor3.23 were verified. [Package versions](docs/dependency_versions.csv), [software details](docs/SOFTWARE_ENVIRONMENT.md) and `renv.lock` record the actual packaging environment. Preserve all seeds in the scripts. Do not replace frozen module definitions, filtering rules or BH families with contemporary defaults.

Follow [execution order](docs/EXECUTION_ORDER.md). First materialize historical path templates into a new private directory; the command does not run analyses:

```text
python scripts/shared/materialize.py --root /path/to/new-private-analysis --abc-atlas-root /path/to/abc-atlas
```

Download datasets through [DATASET_MANIFEST.csv](docs/DATASET_MANIFEST.csv) and [access instructions](docs/DATA_ACCESS_INSTRUCTIONS.md). Sources include Dryad COMBAT, Mendeley PAMPer, CORA DATA614, MassIVE MSV000096802/MSV000097345/MSV000087933, Workbench PR002628, GEO GSE11375/GSE162806/GSE125050/GSE157827/GSE138852/GSE64711 and Allen SEA-AD.

Expected outputs include model/contrast tables, sensitivity and coverage audits, evidence registries and manuscript figures. To replay Figures1–3/S1–S3 using public summaries or export the35 final supplementary tables, follow [figure/table instructions](docs/FIGURE_TABLE_GENERATION.md). Figures5C and6B need donor data obtained privately from the original sources. [Validation results](docs/VALIDATION_REPORT.md) distinguish syntax/path checks, figure replay and unperformed full analyses.

## Evidence boundaries

GSE125050/GSE157827 are exploratory resources. GSE138852 did not support donor-level validation because donor allocation was unresolved. GSE64711 supports metadata/linkage feasibility only. COMBAT/PAMPer age-to-subject linkage was not certified. Literature-derived observations are not new participant-level analyses. Native protein effects, standardized lipid-class differences and MS1 candidate signals retain their distinct interpretations.

## License and citation

Code is licensed under [MIT](LICENSE), copyright2026 zhangcong. Source datasets and upstream third-party code retain their original terms. See [CITATION.cff](CITATION.cff).

## Release and archive

Repository: https://github.com/zhangcong619/aging-trauma-ad-nad-multiomics

Version: [v1.0.0](https://github.com/zhangcong619/aging-trauma-ad-nad-multiomics/releases/tag/v1.0.0). Zenodo will archive the immutable tagged release through the authorized integration. The actual version and concept DOIs will be added to this section after public verification; no DOI is preassigned here. Subsequent DOI bookkeeping on main does not move the release tag.

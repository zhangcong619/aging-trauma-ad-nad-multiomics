# Execution order

Do not execute all files alphabetically. First materialize path templates into an isolated private root using scripts/shared/materialize.R. The script writes source files but never starts analyses. Obtain the required input files before explicitly running a selected stage. Use the CSV audit and I/O manifest for individual commands.

1. Stage0 source acquisition/manifests (not fully recovered) → stage1 `01_freeze_and_parse.py` → `02_qc_preprocess.R` with stage1 directory argument → `03_annotation.py` → `05_validate_matrices.R`. These two Python preprocessing dependencies are outside the R-only release. This historical preprocessing also requires source assets not redistributed here.
2. Result1 complete v1.0.1 → pathway v1.0.2.1 → pathway v1.0.2.2.3. Resume Section12 is an optional same-session export recovery only.
3. DATA614 Stage1.1 frozen outputs (source missing) → clinical retry → S121 → S122 → S1221 → global network v1.0.2 → module correction → stability → influential-sample robustness → landscape → chemical QC → NAD reconstruction.
4. TgF344 v1.2.3 raw processing → v1.2.6 detection QC. HILIC scan mapping → XCMS full v1.0.2 → grouping/targeted/duplicate-mass audits and FT01632 repair as required by their exact input paths → gapfill/QC normalization v1.0.1 → differential v1.0.1 → targeted EIC v1.0.1. Peripheral and brain lipid stages2.3/2.4 are separate branches.
5. Result3 harmonization → frozen Stage3.5 workbook (generator missing). Its summary worksheets are inputs to presentation, not a participant-level pooled analysis.
6. SEA-AD stages4.2.1 →4.2.1.1 →4.2.2 →4.2.3 → independent validation/technical audit → exact library contribution → method-aware paired interaction → robustness → categorical models → robust decomposition v1.0.5.2.
7. Result5 stage5.3 →5.3.1 → saved revised workbook +5.3.2 verification →5.3.3 verification; stage5.4 uses frozen Result4 donor deltas and protein exports. GSE125050/GSE157827 exploratory branches run separately with their sensitivity steps.
8. Mouse branch (stored under historical Result2 paths): S13221 → S132212 → S132213 +postrun correction → S132214 →Stage1322141 →S132215 →Stage1.5.1 frozen targeted EIC outputs (source missing) →S1322152 v1.0.3 andv1.0.4 →S1322153 →Stage6.4.1.
9. Human aging: DATA614/SEA-AD age models consume their corresponding frozen inputs. GSE11375/GSE162806 metadata correction → .2 v1.0.3 prerequisite caches (old inference invalid) → .2.1 v1.0.1 corrected results → .2.2 → .2.3 → .2.4 → .2.5. Stage6.6.4 ledger aggregation is conditional: its narrative is superseded. Stage6.7 performs linkage feasibility only.
10. Final manuscript presentation used November 30 Python figure/table sources. Those sources and their inputs are excluded from this R-only archive; see FIGURE_TABLE_GENERATION.md. The selected historical R plots must not be substituted for the corrected submitted figures.

Several branches require author-frozen files unavailable in the public repository. This is a dependency order with explicit gaps, not a certified one-command workflow.

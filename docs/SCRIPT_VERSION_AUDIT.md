# Script version audit

Target: the evidence-corrected November 30, 2026 manuscript, “Context dependent immunometabolic remodeling across severe trauma and Alzheimer disease”.

The inventory contains 340 loose R/R Markdown files, representing 272 distinct byte hashes. Of338 R files,337 parsed and one obsolete DATA614 v1.0 file failed. Both copies of the third-party COMBAT R Markdown passed after knitr extraction. ZIP member inventories were also inspected; a filename match alone was not accepted as proof of final status.

The CSV records every loose script plus selected Python dependencies. Selection follows frozen manuscript source paths, completed logs and downstream dependencies. Version suffixes are supporting evidence only. The exact I/O code lines are retained in SCRIPT_IO_MANIFEST.json. These are static declarations, not proof every optional branch executed.

## Selection decisions

- Result1 pathway v1.0.2.1 remains because v1.0.2.2.3 reads its workbook. The resume script is an export-only fallback requiring live model objects, not a second model version.
- DATA614 clinical retry repairs the missingness table for fully observed MMSE without altering the interaction model. The final native protein and standardized lipid-class scales are preserved in November30 figures.
- TgF344 v1.2.3 raw output remains upstream of HILIC. v1.2.6 is a distinct detection-aware postprocessing step. HILIC output directory suffixes do not equal all generating script suffixes.
- SEA-AD robust inference v1.0.5.2 has an explicit completed execution log. It writes the v1.0 directory and validates prior caches. The v1.0 directory name is not a reason to select the original v1.0 script.
- The two mouse redox-index versions are separate inputs to frozen synthesis: the full cohort and a quality-restricted sensitivity analysis.
- GSE11375 pre-correction code remains only for its cache/module/metadata dependencies. Its inferential outputs are superseded by .2.1 v1.0.1. Corrected primary results contain13 age-associated pathways. Never use the old15-pathway summary.
- Stage6.6.4 imports valid longitudinal ledgers but its narrative incorrectly misses DATA614 v1.0.1 and carries old GSE11375 counts. Corrected November30 presentation reads the actual interaction outputs directly. This limitation is preserved and not silently repaired in statistical code.

## Evidence limits

Result1's completed log stores the SHA256 of an unsaved editor buffer; it does not equal a saved source file. v1.0.1 is the closest documented source and contains the import/index fixes needed for the completed analysis, but exact historical byte provenance is not certified. No exact-byte provenance is inferred from matching results alone.

The complete DATA614 Stage1.1 source was not recovered: the console record contains truncated commands. The Stage3.5 synthesis-workbook generator and mouse Stage1.5.1 targeted NADPH EIC generator were likewise not recovered from the searched loose scripts/ZIP members. Frozen outputs remain available locally, and presentation can be replayed from them. Reconstructing missing scientific code would be a new implementation and is outside this release.

The network workbook creation steps preceding Result5 verification are only partially represented by saved scripts. The retained verification scripts do not by themselves reconstruct every registry entry. External source matrices, stage0 manifests, frozen gene-set caches and participant mappings are deliberately not redistributed. See REPRODUCIBILITY_GUIDE.md for the resulting limits.

No raw-MS peak detection, all-feature mixed-model fitting or single-cell reprocessing was rerun during packaging. Path substitution is reversible and independently compared as an R parse tree; it is not a claim of full numerical pipeline reproduction.

## Selected scripts

| Result | Stage | Source | Role |
|---|---|---|---|
| 1 | 1 primary | `Result1_Complete_R_Analysis_v1.0.1.R` | primary_available_source |
| 1 | 1 export | `Result1_Resume_Section12_v102.R` | resume_dependency |
| 1 | 1 pathway | `Result1_Global_Pathway_NAD_v1.0.2.1.R` | dependency |
| 1 | 1 pathway harmonization | `Result1_Global_Pathway_NAD_v1.0.2.2.3.R` | final |
| 1 | preprocessing | `stage1/02_scripts/02_qc_preprocess.R` | dependency |
| 1 | preprocessing validation | `stage1/02_scripts/05_validate_matrices.R` | dependency |
| 2 | 1.2 | `DATA614_Stage1_2_DOWNLOAD_RETRY.R` | final_or_required_upstream |
| 2 | 1.2.1 | `S121.R` | final_or_required_upstream |
| 2 | 1.2.2 | `S122.R` | final_or_required_upstream |
| 2 | 1.2.2.1 | `S1221_v101.R` | final_or_required_upstream |
| 2 | 1.3.1 | `Stage1_3_1_DATA614_Global_Feature_Network_FIXED_v1.0.2.R` | final_or_required_upstream |
| 2 | 1.3.1 correction | `Stage1_3_1_ModuleScore_Correction_DATA614.R` | final_or_required_upstream |
| 2 | 1.3.1.2 | `Stage1_3_1_2_DATA614_Network_Module_Stability.R` | final_or_required_upstream |
| 2 | 1.3.1.3 | `Stage1_3_1_3_DATA614_Influential_Sample_Robust_Network_Validation_FIXED.R` | final_or_required_upstream |
| 2 | 1.3.2 | `Stage1_3_2_DATA614_Global_Metabolic_Landscape_NAD_Network_v1.1.2.R` | final_or_required_upstream |
| 2 | 1.3.2.1 | `DATA614_Stage1_3_2_1_Chemical_Identity_QC_v105.R` | final_or_required_upstream |
| 2 | 1.3.2.2 | `Stage1_3_2_2_NAD_Reconstruction.R` | final_or_required_upstream |
| 2 | TgF raw | `TgF344_AD_v123.R` | final_or_required_upstream |
| 2 | TgF detection QC | `TgF344_AD_v126_DETECTION_AWARE_QC.R` | final_or_required_upstream |
| 2 | HILIC XCMS | `HILIC_HIP_POS_XCMS_FULL_v1.0.2.R` | final_or_required_upstream |
| 2 | HILIC grouping QC | `HILIC_HIP_POS_GROUPING_QC_AUDIT_v1.1.2.R` | final_or_required_upstream |
| 2 | HILIC membership | `HILIC_HIP_POS_FT01632_FEATURE_MEMBERSHIP_AUDIT_v1.0.2.R` | final_or_required_upstream |
| 2 | HILIC RT repair | `HILIC_HIP_POS_FT01632_LOCAL_RT_REPAIR_v1.0.R` | final_or_required_upstream |
| 2 | HILIC normalization | `HILIC_HIP_POS_GAP_FILL_QC_NORMALIZATION_v1.0.1.R` | final_or_required_upstream |
| 2 | HILIC differential | `HILIC_HIP_POS_DIFFERENTIAL_ANALYSIS_v1.0.1.R` | final_or_required_upstream |
| 2 | HILIC targeted | `HILIC_HIP_POS_STAGE_C3_TARGETED_RAW_EIC_VALIDATION_v1.0.1.R` | final_or_required_upstream |
| 2 | 2.3 | `Stage2_3_MSV000096802_External_Peripheral_Validation_v1_1.R` | final_or_required_upstream |
| 2 | 2.4 | `Stage2_4_PR002628_Human_AD_Brain_Lipidomics_v1_1_1.R` | final_or_required_upstream |
| 3 | 3.1 | `Stage3_1_CrossDisease_Input_Audit_and_Harmonization.R` | dependency |
| 4 | 4.2.1 | `Stage4_2_1_ABC_Atlas_Metadata_and_NAD_Gene_Axis_Audit.R` | final_or_required_upstream |
| 4 | 4.2.1.1 | `Stage4_2_1_1_SEAAD_CellToCluster_Annotation_Mapping_v1_1.R` | final_or_required_upstream |
| 4 | 4.2.2 | `Stage4_2_2_DonorLevel_Pseudobulk_NAD_Network_v1_0_3.R` | final_or_required_upstream |
| 4 | 4.2.3 | `Stage4_2_3_CellTypeSpecific_NAD_Network_AD_Pathology_v1_0_4.R` | final_or_required_upstream |
| 4 | 4.2.4 | `Stage4_2_4_Independent_Statistical_Validation_v1_0.R` | final_or_required_upstream |
| 4 | 4.2.4.1 | `Stage4_2_4_1_Final_Statistical_QC_and_Technical_Confounding_Audit_v1_0_1.R` | final_or_required_upstream |
| 4 | 4.2.4.2 | `Stage4_2_4_2_Exact_Library_Contribution_and_Method_Confounding_v1_0_2.R` | final_or_required_upstream |
| 4 | 4.2.4.3 | `Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1.R` | final_or_required_upstream |
| 4 | 4.2.4.4 | `Stage4_2_4_4_Candidate_Signal_Robustness_Functional_Network_v1_0.R` | final_or_required_upstream |
| 4 | 4.2.4.5 | `Stage4_2_4_5_Comprehensive_Categorical_Pathology_ConfounderAdjusted_Network_v1_0_1.R` | final_or_required_upstream |
| 4 | 4.2.4.5.1 | `Stage4_2_4_5_1_Leverage_Robust_Inference_Pathology_Decomposition_v1_0_5_2.R` | final_or_required_upstream |
| 5 | 5.3 | `Stage5_3_R_Analysis_v1_0_2.R` | final_or_required_upstream |
| 5 | 5.3.1 | `Stage5_3_1_Comprehensive_Scientific_Audit_v1_0_3.R` | final_or_required_upstream |
| 5 | 5.3.2 | `Stage5_3_2_Final_Evidence_Revision_v1_1_0_Verify.R` | final_or_required_upstream |
| 5 | 5.3.3 | `Stage5_3_3_Final_Review_and_Figure5_Package_v1_0/Stage5_3_3_Final_Review_and_Figure5_v1_0/04_reproducibility/Stage5_3_3_Final_Source_and_SampleMap_Verification.R` | final_or_required_upstream |
| 5 | 5.4 | `Stage5_4_CellType_CrossDisease_Convergence_v1_0.R` | final_or_required_upstream |
| 5 | 5.4.2 | `Stage5_4_2_Independent_AD_Celltype_Validation_v1_0_5.R` | final_or_required_upstream |
| 5 | 5.4.2.1 | `Stage5_4_2_1_Robustness_Covariate_Sensitivity_v1_0.R` | final_or_required_upstream |
| 5 | 5.4.2.2 | `Stage5_4_2_2_DonorOutlier_FilterHarmonization_BST1_v1_0.R` | final_or_required_upstream |
| 5 | 5.4.3 | `Stage5_4_3_Independent_AD_Cohort_Replication_v1_0_3.R` | final_or_required_upstream |
| 6 | 6.3.1 | `Stage6_3_1_DATA614_AgeByDiagnosis_HC3_v1_0_1.R` | final_or_required_upstream |
| 6 | 6.3.1.1 | `Stage6_3_1_1_DATA614_Frozen_Module_AgeInteraction_v1_0.R` | final_or_required_upstream |
| 6 | 6.3.2 | `Stage6_3_2_SEAAD_AgeByPathology_Targeted_HC3_v1_0.R` | final_or_required_upstream |
| 6 | 6.4.1 | `Stage6_4_1_MSV000087933_Frozen_Aging_NAD_Evidence_v1_0.R` | final_or_required_upstream |
| 6 | 6.6.3.1.2 | `Stage6_6_3_1_2_AgeField_Correction_and_DonorMapping_Audit_v1_0.R` | final_or_required_upstream |
| 6 | 6.6.3.2 prerequisite | `Stage6_6_3_2_Age_Associated_Celltype_and_Immunometabolic_Module_Analysis_v1_0_3.R` | final_or_required_upstream |
| 6 | 6.6.3.2.1 | `Stage6_6_3_2_1_Robustness_Validation_and_Celltype_NAD_Remodeling_v1_0_1.R` | final_or_required_upstream |
| 6 | 6.6.3.2.2 | `Stage6_6_3_2_2_Age_by_Injury_Interaction_and_Targeted_NAD_Recovery_v1_0.R` | final_or_required_upstream |
| 6 | 6.6.3.2.3 | `Stage6_6_3_2_3_Original_Barcode_and_Targeted_NAD_Pseudobulk_v1_0.R` | final_or_required_upstream |
| 6 | 6.6.3.2.4 | `Stage6_6_3_2_4_DonorAware_Longitudinal_DE_AgeModified_NAD_Trajectories_v1_0.R` | final_or_required_upstream |
| 6 | 6.6.3.2.5 | `Stage6_6_3_2_5_Integrated_AgeDependent_NAD_Redox_Trajectory_Prioritization_and_CrossCohort_Validation_v1_0_2.R` | final_or_required_upstream |
| 6 | 6.6.4 ledger | `Stage6_6_4_CrossDisease_Aging_NAD_Redox_Evidence_Integration_and_Final_Audit_v1_0_2.R` | final_or_required_upstream |
| 6 | 6.7 | `Stage6_7_COMBAT_PAMPer_Age_Metadata_Recovery_and_Feasibility_Audit_v1_0.R` | final_or_required_upstream |
| 6 | mouse raw | `S13221_v11.R` | dependency |
| 6 | mouse feature | `S132212_v102.R` | dependency |
| 6 | mouse corrected | `S132213_v100.R` | dependency |
| 6 | mouse postrun | `S132213_v101_postrun_correction.R` | dependency |
| 6 | mouse targeted | `S132214_v100.R` | dependency |
| 6 | mouse blanks | `Stage1322141_v101.R` | dependency |
| 6 | mouse1.5 | `S132215_v100.R` | dependency |
| 6 | mouse1.5.2 original | `S1322152_v103_PATCH1_COMPLETE.R` | dependency |
| 6 | mouse1.5.2 sensitivity | `S1322152_v104_COMPLETE.R` | dependency |
| 6 | mouse1.5.3 | `S1322153_v101_ASCII.R` | dependency |
| 2 | HILIC scan mapping | `HILIC_HIP_POS_SCAN_HEADER_AUDIT_v1.0.1.R` | dependency |
| 2 | HILIC corrected QC | `HILIC_HIP_POS_DUPLICATE_MZ_HETEROGENEITY_AUDIT_v1.2.1.1.R` | dependency |
| 2 | HILIC targeted membership | `HILIC_HIP_POS_TARGETED_MULTIPEAK_UNASSIGNED_AUDIT_v1.2.R` | dependency |
| 3 | November30 presentation | `Submission_Rebuild_20261130/audit/plot_figures123.py` | final_presentation |
| 5 | November30 presentation | `Submission_Rebuild_20261130/audit/build_figures45.py` | final_presentation |
| 6 | November30 presentation | `Submission_Rebuild_20261130/audit/draw_result6_figures.py` | final_presentation |
| 6 | November30 presentation | `Submission_Rebuild_20261130/audit/build_result6_audit.py` | final_presentation |
| 3 | November30 presentation | `Submission_Rebuild_20261130/audit/build_tables123.py` | final_presentation |
| 5 | November30 presentation | `Submission_Rebuild_20261130/audit/finalize45.py` | final_presentation |
| 1 | Stage1 preprocessing | `stage1/02_scripts/01_freeze_and_parse.py` | dependency |
| 1 | Stage1 preprocessing | `stage1/02_scripts/03_annotation.py` | dependency |

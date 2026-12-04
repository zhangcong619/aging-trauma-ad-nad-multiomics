# Data access

Download from the official URLs in DATASET_MANIFEST.csv and comply with each source's license and access terms. This repository does not mirror source data. Clinical/donor metadata remain in the user's private analysis workspace.

Acquire the exact release files and identifiers referenced in SCRIPT_IO_MANIFEST.json. Preserve the frozen layout in a new private analysis root. Never point reproduction at the original frozen project: many historical scripts write to fixed stage subdirectories and can reuse caches.

The complete raw-to-processed preparation is not recoverable from this release alone. Stage0 input manifests and processed-matrix construction, DATA614 Stage1.1, mouse Stage1.5.1 and Stage3.5 workbook generation require missing author source assets or previously frozen outputs. Dataset access alone does not fill these gaps. Do not substitute a newly inferred subject crosswalk or gene-set version.

SEA-AD code expects the original ABC Atlas hierarchy in a separate configured root. Download the donor, cell, cluster and library metadata from the same release as the expression matrices. GSE162806 expected sample titles are public GEO identifiers; these code validation constants are not a redistribution of clinical donor tables.

Published PLOS human-brain and2019 blood/CSF observations in the evidence workbook are literature-derived observations. They are not new participant-level analyses by this code release. The paper and supplements cited in the manuscript remain the sources for those results.

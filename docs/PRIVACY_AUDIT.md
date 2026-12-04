# Publication privacy audit

Only the selected R source code, one R packaging helper, environment metadata and supporting provenance documentation are staged. No Python sources, raw data, derived summary inputs, donor clinical tables, participant matrices, figure files, histories, workspaces, caches or credentials are included in the release snapshot.

The scan checks credential signatures, personal machine paths, prohibited data formats and unexpected binary/large files. Public GEO sample-validation constants remain in scientific code without private clinical tables. Upstream package-author emails in the lockfile are public package attribution.

Original machine paths are replaced by reversible path tokens; original local files remain untouched. A fresh scan is required before each push. Earlier pre-release Git commits retain Python sources and aggregate summaries under the no-history-rewrite instruction; their removal from current main does not erase them from history. No raw patient/animal data were part of those commits.

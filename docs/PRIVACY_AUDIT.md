# Publication privacy audit

Only selected text source code, environment metadata, provenance documentation and17 aggregate supplement inputs are staged. No source raw data, donor clinical tables, participant expression matrices, R histories/workspaces, caches or credentials are included.

The scan checks known credential signatures, embedded credentials, personal machine paths, prohibited data formats and unexpected binary/large files. Curated table headers were checked for individual identifiers. Public GEO sample validation constants remain in scientific code; they do not include private age/sex tables. Upstream package-author emails in the generated lockfile are public package attribution and were reviewed separately.

Original machine paths are replaced by explicit path tokens. Original source files remain untouched locally. A fresh scan is required before each push; the local report retains the exact scanned-file manifest.

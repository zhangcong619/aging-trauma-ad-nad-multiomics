# Validation report — December4,2026

- All340 loose R/Rmd files inventoried, including duplicate/superseded files. ZIP source members inspected separately.
-337 of338 original R files parsed; obsolete DATA614 v1.0 failed. Both third-party Rmd copies passed after purl extraction.
-75 selected R sources parsed. All75 restored path-template parse trees exactly match the originals. Python sources checked locally are excluded from this R-only release.
- All12 final PNGs reproduced byte-for-byte in an isolated local output tree: Figures1–6 andS1–S6. See figure_replay_validation.json for SHA256 pairs. Private donor inputs were used locally and are excluded from publication.
-35 final supplementary tables exported without fitting models. Their displayed values are preserved; local absolute provenance paths are made relative.
- Frozen model outputs were not overwritten. Raw-MS extraction, all-feature model refitting and complete single-cell processing were not repeated for this release.
- Missing source steps and Result1 editor-buffer hash mismatch are documented in SCRIPT_VERSION_AUDIT.md. There is no claim of full raw-to-manuscript reproducibility.

Public archive verification is recorded after release in ARCHIVE_VERIFICATION.md; it cannot be asserted before the archive exists.

The public-summary replay also reproduced all6 supported PNGs byte-for-byte, after removal of unused invalid historical fold-change columns. All35 exported table value grids matched the final supplement JSON after path-only provenance normalization. Eleven official dataset links returned HTTP200; the three MassIVE links could not be verified in this client because its TLS certificate chain was untrusted. No certificate-verification bypass was used.

## Final R-only publication scope

The above figure/table checks describe local work performed before scope narrowing. Python scripts, all 17 aggregate inputs and the public-summary replay helpers were removed from the release tree at the author's request. They cannot be replayed from this archive alone. The 75 selected R sources are unchanged; a shared R-only path materializer replaces the earlier Python packaging utility. No statistical models were refit.

# Figure and supplementary-table generation

The November30 manuscript's final figures were created with Python. Historical R plotting commands remain part of retained analysis code, but their old layouts are not the submitted figures.

## Public summary replay

Install the Python versions in SOFTWARE_ENVIRONMENT.md, then run:

```text
python scripts/shared/render_summary_figures.py --out /path/to/new-output
python scripts/shared/export_supplementary_tables.py --out /path/to/new-table-output
```

The first command generates Figures1–3 andS1–S3 from curated aggregate worksheets. The second exports all35 final displayed supplementary tables and a title/legend/source manifest; it does not reconstruct missing upstream models. Historical unused protein/class fold-change fields have been removed from the public summaries. Displayed native-scale estimates are unchanged.

## Full figure replay with private frozen inputs

Materialize all sources into a fresh private root. Copy the curated summary files into `Submission_Rebuild_20261130/audit/`. Provide the exact additional input files mapped in the three provenance JSON files. Then run, in order:

```text
python Submission_Rebuild_20261130/audit/plot_figures123.py
python Submission_Rebuild_20261130/audit/build_figures45.py
python Submission_Rebuild_20261130/audit/draw_result6_figures.py
```

The final script invokes `build_result6_audit.py`. It consumes corrected stage-specific outputs plus checked ledger columns. The full12-figure local replay passed byte-for-byte PNG comparisons with the November30 figures. Figure5C and Figure6B require donor-level inputs excluded from the public repository. Do not fabricate these panels from aggregate summaries. Full-figure numerical equivalence therefore depends on privately obtained/reconstructed inputs; it is not available from the public archive alone.

`build_tables123.py`, `finalize45.py` and `build_result6_audit.py` preserve available intermediate table-compilation code. Some depend on earlier author-prepared tables; the final displayed table JSON and exporter provide a stable supplement-level reference without pretending those dependencies are absent.

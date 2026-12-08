# panGenomeBreedr 0.1.0

* Initial CRAN submission.

* Added pangenome-scale variant discovery and annotation querying backed by 'DuckDB' and 'Parquet' databases.
* Added PCIL scripts to query PCIL database to identify positive and negative near-isogenic lines for putative causal variant hypothesis testing.
* Added functional KASP marker design (`kasp_marker_design()`) and Intertek-formatted marker table generation (`make_intertek_table()`).
* Added KASP marker validation, quality control, and plotting workflows.
* Added breeding decision-support tools for foreground selection, marker-assisted backcrossing, and trait introgression hypothesis testing.
* Added an interactive 'Shiny' application (`run_app()`) wrapping the end-to-end workflow.

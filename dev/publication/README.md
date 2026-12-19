# B73/Y12 publication reproduction

Open **Project → Publication reproduction** in the modified app. Choose three files or set PROTVIS_STUDY_DIR to their absolute directory before starting ProtVis. Click **Run reproduction**. The module keeps a separate result and exports a ProtVis_dataset snapshot. It does not replace the active dataset or change the general DEP defaults.

The profile runs entirely in R. The fixed seed PCG64 stream and tie ordering are implemented in R for platform-independent replay.

The standalone entry point runs the same module from the repository root. It needs R with shiny, zip, readxl, tibble, digest, jsonlite, statmod, limma and impute. The full application requires the dependencies in DESCRIPTION.

    Rscript --vanilla dev/publication/app.R
    Rscript --vanilla dev/publication/run.R ../inputs ../analysis.rds

Open http://127.0.0.1:3857 for the first command. The second runs without a browser. The installed R API is protvis_reproduce(maxquant, background, membership). Set permutations to zero to skip null estimation.

## Test from the source root

Keep inputs and reference beside the ProtVis directory (reference/Supplemental_Tables_final.xlsx), or set PROTVIS_STUDY_DIR and PROTVIS_REFERENCE (workbook path). Set PROTVIS_OUTPUT to a new ZIP path for repeated tests. Install testthat to exercise the Shiny module.

    Rscript --vanilla dev/publication/e2e.R
    Rscript --vanilla dev/publication/check.R

The end-to-end script uses shiny::testServer to run the module, exercises missing-input handling, runs the study, checks plots and tables, downloads results and compares the ZIP with the reference. The workbook is read only by the checker. All runs check ranks exactly, nominal P within 1e-12 and NES within the four-decimal reporting precision. Use check.R alone to check an existing ZIP. This test covers the module, not unrelated app features. Unit tests use testthat in tests/testthat/test-publication.R.

## Scope and limitations

* Maxquant_Export.xlsx contains corrected intensities from six batches, five channels each. Enrichmentdb2.xlsx supplies KEGG mappings. gsea_genesets_used.gmt supplies the complete map00940 set plus the two matched module lists for M00039 and M00137. These module hits originate from the study's earlier S13. They cannot independently validate the original annotation or the full background sizes.
* The archived procedure retains one residual decoy through KNN before removing it. S7 uses unrounded imputed values. S6 centers four-decimal S5 per sample, shifts each protein by 5 plus the absolute minimum and restores S4 missing positions to 1. Single-group contrasts depend on this baseline. Genotype and labeling chemistry are confounded.
* B_fixed_prior uses the final study script's variance 4 and prior probability 0.01. B preserves native limma estimates. Calls use adjusted P and logFC.
* The R implementation recomputes logFC from S6 plus one in ID order, recreates the study’s descending quicksort tie order and resets the PCG64 stream (seed 42) for each test. NES uses the absolute mean of same-sign null scores. Nominal P uses the same-sign tail with a plus-one correction. P_legacy retains the all-draw calculation. Use legacy_p=TRUE for the historical table.

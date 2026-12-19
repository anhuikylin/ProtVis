# B73/Y12 publication reproduction

Open **Project → Publication reproduction** in the modified app. Choose three files or set PROTVIS_STUDY_DIR to their absolute directory before starting ProtVis. Click **Run reproduction**. The module keeps a separate result and exports a ProtVis_dataset snapshot. It does not replace the active dataset or change the general DEP defaults.

This profile also requires Python with NumPy and pandas. Use the tested versions below for reproducible sorting and random draws. Set PROTVIS_PYTHON to the absolute path to that Python interpreter if needed.

    python -m pip install numpy==2.3.5 pandas==2.2.3

The standalone entry point runs the same module from the repository root. It needs R with shiny, zip, readxl, tibble, digest, jsonlite, statmod, limma and impute. The full application requires the dependencies in DESCRIPTION.

    Rscript --vanilla dev/publication/app.R
    Rscript --vanilla dev/publication/run.R ../inputs ../analysis.rds

Open http://127.0.0.1:3857 for the first command. The second runs without a browser. The installed R API is protvis_reproduce(maxquant, background, membership). Set permutations to zero to skip null estimation.

## Test from the source root

Keep inputs and reference beside the ProtVis directory, or set PROTVIS_STUDY_DIR and PROTVIS_REFERENCE (workbook path). Set PROTVIS_OUTPUT to a new ZIP path for repeated tests. RSCRIPT and CHROME_BIN can point to custom executables.

    python -m pip install playwright openpyxl
    python -m playwright install chromium
    python dev/publication/e2e.py
    python dev/publication/check.py publication_results.zip ../reference/Supplemental_Tables_final.xlsx --strict

The test starts the module, exercises missing-input handling, runs the study, checks plots and tables, downloads results and compares the ZIP with the reference. The workbook is read only by the checker. All runs check ranks exactly, nominal P within 1e-12 and NES within the four-decimal reporting precision. The --strict flag remains accepted for compatibility. This test covers the module, not unrelated app features. Unit tests use testthat in tests/testthat/test-publication.R.

## Scope and limitations

* Maxquant_Export.xlsx contains corrected intensities from six batches, five channels each. Enrichmentdb2.xlsx supplies KEGG mappings. gsea_genesets_used.gmt supplies the complete map00940 set plus the two matched module lists for M00039 and M00137. These module hits originate from the study's earlier S13. They cannot independently validate the original annotation or the full background sizes.
* The archived procedure retains one residual decoy through KNN before removing it. S7 uses unrounded imputed values. S6 centers four-decimal S5 per sample, shifts each protein by 5 plus the absolute minimum and restores S4 missing positions to 1. Single-group contrasts depend on this baseline. Genotype and labeling chemistry are confounded.
* B_fixed_prior uses the final study script's variance 4 and prior probability 0.01. B preserves native limma estimates. Calls use adjusted P and logFC.
* The Python worker recomputes logFC from S6 plus one in ID order, applies pandas descending quicksort and resets NumPy default_rng(42) for each test. NES uses the absolute mean of same-sign null scores. Nominal P uses the one-sided tail over all 50,000 draws with a plus-one correction.

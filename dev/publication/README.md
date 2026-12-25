# B73/Y12 publication reproduction

Open **Project init → B73/Y12 workflow** and click **Run workflow**. The default uses the three [ProtVisDatabase 0.1.6 inputs](https://github.com/anhuikylin/ProtVisDatabase/tree/a58ab605f9d3bd08a2f7db21202b6e129e12446c/inst/extdata/studies/B73_Y12) and checks their identities before starting. No file upload or network access is needed after installation. The study run exports a ProtVis_dataset snapshot and preserves your active project. Choose **New project** for independent experiments with their own settings. To use copies of the study files, select upload or set PROTVIS_STUDY_DIR before starting and select Study folder.

The profile runs entirely in R. The fixed seed PCG64 stream and tie ordering are implemented in R for platform-independent replay.

The standalone entry point runs the same module from the repository root. Install ProtVisDatabase 0.1.6 or later for bundled data and umap for panel 4I. The runner needs R with shiny, zip, readxl, tibble, digest, jsonlite, statmod, limma and impute. The full application requires the dependencies in DESCRIPTION.

    Rscript --vanilla dev/publication/app.R
    Rscript --vanilla dev/publication/run.R ../inputs ../analysis.rds

Open http://127.0.0.1:3857 for the first command. The second runs without a browser. The installed R API is protvis_reproduce(maxquant, background, membership). Set permutations to zero to skip null estimation.

## Test from the source root

Set PROTVIS_REFERENCE to the path of the matching manuscript workbook (Supplemental_Tables(5).xlsx). The earlier same-sign denominator workbook has different nominal P values in S12. Without a reference workbook the test checks the bundled run and reports that workbook comparisons were skipped. Set PROTVIS_OUTPUT to a new ZIP path for repeated tests. Install testthat to exercise the Shiny module.

    Rscript --vanilla dev/publication/e2e.R
    Rscript --vanilla dev/publication/check.R

The end-to-end script uses shiny::testServer to run the module, exercises missing-input handling, runs the study, checks plots and tables, downloads results and compares the ZIP with the reference. Only the checker reads PROTVIS_REFERENCE. The optional plotting workbook is separate. All runs check ranks exactly, nominal P within 1e-12 and NES within the four-decimal reporting precision. Use check.R alone to check an existing ZIP. This test covers the module, not unrelated app features. Unit tests use testthat in tests/testthat/test-publication.R.

## Scope and limitations

* Maxquant_Export.xlsx contains corrected intensities from six batches, five channels each. Enrichmentdb2.xlsx supplies KEGG mappings. gsea_genesets_used.gmt supplies the complete map00940 set plus the two matched module lists for M00039 and M00137. These module hits originate from the study's earlier S13. They cannot independently validate the original annotation or the full background sizes.
* The archived procedure retains one residual decoy through KNN before removing it. S7 uses unrounded imputed values. S6 centers four-decimal S5 per sample, shifts each protein by 5 plus the absolute minimum and restores S4 missing positions to 1. Single-group contrasts depend on this baseline. Genotype and labeling chemistry are confounded.
* B_fixed_prior uses the final study script's variance 4 and prior probability 0.01. B preserves native limma estimates. Calls use adjusted P and logFC.
* The R implementation recomputes logFC from S6 plus one in ID order, recreates the study’s descending quicksort tie order and resets the PCG64 stream (seed 42) for each test. NES uses the absolute mean of same-sign null scores. Nominal P uses the one-sided tail over all 50,000 draws with a plus-one correction.

## Export analytical figures

In **Project init → B73/Y12 workflow**, run the three study inputs. In **Figure export**, optionally select Supplemental_Tables.xlsx and choose **Download figures + data**. The workbook can also be used alone. **Download results** retains the fitted tables, analysis object and dataset snapshot. Figure export writes a separate ZIP with PDFs, plotting tables and Panels.txt. Supply new output paths.

```r
library(ProtVis)
x <- protvis_reproduce("Maxquant_Export.xlsx", "Enrichmentdb2.xlsx",
                       "gsea_genesets_used.gmt")
protvis_export_figures(x, "protein.zip")
protvis_export_figures(x, "combined.zip", "Supplemental_Tables.xlsx")
protvis_export_figures(file = "traits.zip", workbook = "traits.xlsx")
```

| Panels | Input and calculation |
| --- | --- |
| 4C–J | Counts and cumulative abundance from S4, missingness, boxplots, UMAP and S7 correlations. 4I uses complete log2 rows with positive sums, sorted sample IDs, seed 10086 and R package umap. Coordinates may depend on its version. |
| 5A–C, S2A–C | PCA, DEP counts and all significant KEGG terms by tissue. |
| 5D–F, S3 | Study GSEA summary, rank metric, hit positions and running score. Rank CSVs contain unbinned values. Background counts 369, 148 and 58 are fixed study annotations. |
| S4, S5 | TableS14 and TableS16. Each protein is standardized across six log2 intensities per stage. Average within genotype, then across proteins of each family. Zero and blank cells are missing. S5 respects the Plotted in S5 flag. |
| S6 | TableS17. Log2 positive measurements and standardize across 48 samples. Use Euclidean distance and Ward.D2 within each family, replacing missing z by zero for distance only. Compare raw observations including zeros by two-sided Welch tests. |
| 6A/B, S7A/B | TableS15, G and S lignin in shoots and roots. |
| 6D/E/H | TableS18, TableS19 and TableS20, vessel diameter, conductivity and anthocyanin index. |

Keep the study title in row 1 and headers in row 2 (TableS15 also has replicate headers in row 3). Missing sheets omit their panels. The workbook measurements are independent inputs. Match them to the proteome run before combining. The exporter does not use precomputed significance values from TableS12. Historical GSEA P selects the tail from the observed sign and divides by all permutations. This can inflate false positives without a prespecified direction. Use it only for historical comparison. Skipping permutations leaves NES and P unavailable.

For a custom reaction map add **Reactions** with headers in row 1 and one row per reaction. A supplied panel replaces its default routes. Enzyme names match the Enzyme Family field exactly. Grey marks missing family values. The diagrams show reaction steps and abundance, without chemical structure drawings or estimates of flux.

| panel | substrate | enzyme | product |
| --- | --- | --- | --- |
| S4 | Phenylalanine | PAL | Cinnamic acid |
| S4 | Cinnamic acid | C4H | p-Coumaric acid |

For other measurements use **Phenotypes** with the following row 1 headers. Use a unique panel per trait and unit, two groups per panel and at least two distinct observations per group and stage.

| panel | trait | unit | stage | group | replicate | value |
| --- | --- | --- | --- | --- | --- | --- |
| Height | Plant height | cm | VE | A | 1 | 4 |
| Height | Plant height | cm | VE | A | 2 | 5 |
| Height | Plant height | cm | VE | B | 1 | 6 |
| Height | Plant height | cm | VE | B | 2 | 8 |

Trait pages show observations, mean, SD and two-sided unpaired Student tests assuming equal variance. Technical measurements may be nested within plants. Verify the independent sampling unit before inference. Trait and metabolite P values are unadjusted. The PDFs are analytical panels. Photographs, sampling illustrations and final page assembly remain separate.

To exercise both Shiny downloads, set PROTVIS_FIGURE_WORKBOOK to the full supplemental workbook path and PROTVIS_FIGURE_OUTPUT to a new ZIP path before running e2e.R. Leave the workbook unset to test protein-only export. Use the all-draw reference for PROTVIS_REFERENCE. The synthetic figure tests are in tests/testthat/test-publication-figures.R.

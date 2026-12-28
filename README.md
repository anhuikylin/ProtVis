# ProtVis v0.9.16

<img src="app/www/ProtVis_logo_final.png" alt="ProtVis logo" align="right" width="150" />

ProtVis is an R/Shiny app for analyzing and visualizing proteomics data. Its end-to-end workflow helps researchers answer biological questions by linking raw mass spectra to changes in protein abundance and enriched pathways.

**[ProtVis Cookbook](https://anhuikylin.github.io/ProtVis-cookbook/)** · Tutorials, example datasets, and analysis workflows

## Install and run

```r
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak(c("anhuikylin/ProtVisDatabase", "anhuikylin/ProtVis@dev"))
```

Or install with `devtools`

```r
devtools::install_github("anhuikylin/ProtVis@dev")
```

Run ProtVis

```r
library(ProtVis)
run_ProtVis()
```

Bundled study examples require ProtVisDatabase 0.1.7 or later.

Fei Liang, Henan University · [MIT License](LICENSE) · [Report an issue](https://github.com/anhuikylin/ProtVis/issues)

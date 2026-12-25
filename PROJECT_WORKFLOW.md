# ProtVis project workflow

## Analysis pages

In **Project init → New project**, choose **Maxquant_Export.xlsx** and click **Load selected built-in example**. For your own measurements, use **Project init → Data input**. Run the four pages under **Pre-processing** in order, starting with **Within-group Processing**. Continue to **Data summary → Overview**, then **Downstream analysis → DEP analysis**, **Enrichment analysis** and **GSEA analysis**. Each page reads the active dataset and offers its own settings, results and downloads. Use **Toolkits → Release data** for a combined download.

| Menu | Page | Action |
| --- | --- | --- |
| Pre-processing | Within-group Processing | Filter replicates and inspect corrected intensities. |
| Pre-processing | Data Transformation | Set the transformation and run it. |
| Pre-processing | Data Imputation | Fill missing values and inspect the matrix. |
| Pre-processing | Data Normalization | Normalize the imputed matrix. |
| Data summary | Protein counts & cumulative abundance | Choose Before imputation and the appropriate intensity scale. |
| Data summary | Overview | Choose PCA subsets and whether to include UMAP. Inspect Pearson correlations here. |
| Downstream analysis | DEP analysis | Choose a test, groups, optional contrasts CSV and thresholds. |
| Downstream analysis | Enrichment analysis | Use a KEGG background and run overrepresentation analysis. |
| Downstream analysis | GSEA analysis | Select gene sets and the permutation count. |
| Downstream analysis | Correlation network | Choose an edge threshold and maximum node count. |
| Project init | Save and restore | Save or reopen checkpoints. |
| Toolkits | Release data | Download tables, figures, report, RDS or a project archive. |

For the bundled reporters, leave the displayed preprocessing defaults in place, keep PCA subsets on Auto, enable UMAP and use Dataset default for differential analysis. Leave optional uploads empty and use 50,000 permutations. KEGG and GSEA can run in either order after DEP analysis. Rerunning one preserves the other. Rerunning a preprocessing step reloads its input checkpoint and invalidates dependent results. Choose **Before imputation** for protein counts and cumulative abundance.

For uploaded matrices, assign sample_id and group in the sample sheet. Choose a metadata field to split PCA. Select two groups for Welch or limma, or supply a CSV with columns `contrast,numerator,reference` to run multiple limma comparisons. Supply a KEGG workbook with t2g.kegg (TERM, GENE) and t2n.kegg (TERM, NAME) or upload a tab-separated GMT containing term, description and feature IDs. IDs must match the matrix. The GSEA permutation count can be set from 0 (score only) to 50,000 per set. Custom sets use a two-sided absolute-score test. Uninformative sets are skipped.

The bundled reporter example preserves the study's KNN, median shift, missing baseline 1, matched limma comparisons, and exploratory observed-tail nominal P values over all 50,000 draws. These P values may overstate significance. The two module lists are derived from study hits. The reference workbook is used only for validation. Other data retain their own preprocessing settings.

## Offline examples

ProtVisDatabase 0.1.4 provides the original protein tables. Install 0.1.6 or later for the additional mapped examples. In **Project init → Data input**, select **Data source**, **Built-in examples**, **Data level** and a file. **Load demo data** previews a validated protein matrix. **Start new project with preview** activates it. **Download example** returns the original input file. **Data provenance** shows the citation and source link. The import report also retains these details.

The seven MSstatsConvert inputs supply ten mapped examples. The eight existing protein tables include two OpenMS formats. Only available combinations appear. For other levels choose **Upload**. Run `Rscript dev/verify_source_levels.R` to check the installed examples offline.

## Import and validation

Start from **Project init → Data input**. For the bundled data use **Project init → New project → Maxquant_Export.xlsx**. For a new Sage search use **Project init → New project → Raw → Search** with mzML and FASTA. Convert vendor raw files externally.

Native mode uses the existing MaxQuant, Proteome Discoverer, DIA-NN, Spectronaut, FragPipe, Skyline, OpenMS and custom matrix parsers. Review inferred columns before committing. For wide tables each row should already represent a distinct protein group. In long mode select PSM, precursor, peptide or protein group and map the following columns.

| Field | Requirement |
|---|---|
| Protein | A stable protein or resolved group ID |
| Feature | Unique evidence key within sample, e.g. spectrum ID or modified peptide plus charge |
| Sample | Must match sample_id in an optional sample sheet |
| Intensity | Numeric, non-negative, linear values. Encode missing values as NA |
| q-value | Optional, on a 0–1 scale. Non-finite q-values are discarded when filtering |

Resolve shared peptides, decoys and contaminants before long-format aggregation. Sum combines distinct contributions, while mean averages observed records. Neither performs protein inference. The original evidence table and retention mask remain available. Upload a sample sheet with group, genotype, tissue, stage, replicate and batch where available. Validation previews the matrix and a downloadable import report before opening a new project.

## Inspect, resume and revise

**Data summary → Dataset explorer** displays samples, features, abundance, annotations, results, history and stage status. Select a saved checkpoint and press **Inspect**. The active matrix remains unchanged. **Compare with active** reports gains, losses and changed cells for matching identifiers. Use **View active** to exit.

- **Resume** continues the canonical pipeline from the selected state in a new directory. A failed stage can be retried on its analysis page.
- **Revise completed steps** uses the saved parent of a preprocessing node. Edit the JSON settings, for example `{"method":"median"}` for imputation. Inspect the affected nodes first. Completed dependent pipeline nodes run in a new revision directory. The original state remains available as a before_revision checkpoint. Changing PCA does not rerun differential analysis. Standalone Shiny analyses and external searches require a new run when their inputs change.
- **Project with stage history** downloads a portable RDS with the current branch's import and pipeline snapshots. Open trusted files through **Project init → Save and restore**. A plain dataset RDS contains the current state only. Revisions requiring missing parents fail explicitly. External software, large external input files and remote services remain separate dependencies.

## Results and candidates

Select the active matrix, a DEP comparison or a saved run in **Toolkits → Results & candidates**. Choose an ID column and rows. Empty selection includes the entire table. Save the list or open its first ID in Protein Workbench.

For multi-omics, choose numeric columns and upload a processed transcriptomic, metabolomic, genomic or epigenomic feature table with IDs in the first column. Exact ID matching is the default. A two-column **protein_id, omics_id** file supports one-to-one translations. Resolve ambiguous identifiers upstream. Paired sample mode verifies column names and reorders the secondary table. For contrasts, align the direction and scales before joining. The run stores matched, mapping and unmatched tables. Use **Use project selection** in Expression Profile, Nine Quadrant or WGCNA. Co-enrichment accepts two enrichment tables via its dedicated transfer button. Verify the adjusted P-value fields before running.

Under **Candidate pathway**, load a curated reaction table with columns **pathway, protein_id, enzyme, reaction_id, substrate, product**. Use one row per protein–reaction–product relation. Include optional EC, KO, annotation release or reference fields. A measurement table with one row per product flags products already listed. A candidate product is a hypothesis for follow-up, not evidence of increased flux.

## Figure 4C and 4D

Open **Data summary → Protein counts & cumulative abundance**. Use the pre-imputation active matrix or an inspected checkpoint. Active calculations enter the run registry, while an inspected stage produces a read-only preview.

1. For the maize demo, select **genotype, tissue, stage** for counts and **genotype** for curves. The demo accession field contains a data-source label.
2. Choose the count rule. At least N means N distinct replicates with a finite measurement per protein. Maximum, mean and median summarize the sample counts in each group. These definitions may yield different answers. Reserve the identified label for an identification-derived matrix.
3. Specify whether zeros encode missing values. Choose linear intensities or unshifted log2 intensities. Centered, shifted or z-scored matrices cannot establish abundance shares. For log2(x + 1) reverse the pseudocount upstream.
4. Select observed mean or sum. The curve ranks positive aggregate abundances in descending order and accumulates each protein's share of the group total. Download the vector PDF and the group, sample and rank CSVs.

The built-in fixture is useful for software verification. It does not establish the original manuscript's count rule or ranking input. No manuscript counts are hard-coded.

## Figure 2 evidence checks

Run `Rscript dev/verify_source_levels.R /path/to/MSstatsConvert` with [MSstatsConvert test inputs](https://github.com/bioc/MSstatsConvert/tree/5bcdba1e6ea63cedc5ec8c4001abcb48ed44637d/inst/tinytest/raw_data) and [ProtVisDatabase](https://github.com/anhuikylin/ProtVisDatabase/tree/1b253c5df6061bee46842ebbc9ddc7fabaa77f1c). The script uses explicit column mappings, checks raw assay retention for lower levels and compares all protein-by-sample values with a separate grouped calculation.

| Source | Input or measure | Rows counted / input | Protein rows × samples |
|---|---|---:|---:|
| MaxQuant | Evidence ID and intensity, precursor evidence | 1575 / 1575 | 5 × 15 |
| Proteome Discoverer | PSM scan and intensity | 247 / 247 | 5 × 15 |
| DIA-NN | Modified sequence + charge | 64 / 64 | 20 × 3 |
| DIA-NN | PG.Quantity | 47 / 64 | 20 × 3 |
| Spectronaut | EG.PrecursorId with FG.Quantity | 108 / 648 | 1 × 6 |
| Spectronaut | PEP.GroupingKey with PEP.Quantity | 102 / 648 | 1 × 6 |
| Spectronaut | PG.Quantity | 6 / 648 | 1 × 6 |
| Skyline | Precursor isotope components including fragment identity | 2115 / 2115 | 5 × 15 |
| FragPipe | MSstats peptide sequence + charge | 192 / 192 | 10 × 6 |
| OpenMS | MSstats peptide sequence + charge | 343 / 343 | 5 × 12 |

For repeated higher-level quantities in transition reports, enable **Count identical repeated quantities once** after selecting the appropriate feature key. Conflicting values remain errors. The Skyline count includes isotope components. MaxQuant evidence IDs can distinguish multiple observations of a precursor. The PSM intensity check validates transport and summation only. A summed PSM intensity requires scientific justification before use as a protein abundance estimate.

Seven additional protein adapter examples check dataset construction. The 28 source/level combinations in test-project-workflow.R use a controlled mapped table. They check the common interface and do not establish native support for every export format or version.

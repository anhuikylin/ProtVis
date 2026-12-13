# ProtVis project workflow

## Import and validation

Start from **Project → Data input**. For the bundled data use **Project → Pipeline and export → MaxQuant_output.xlsx**. For a new Sage search use **Project init → Raw → Search** with mzML and FASTA. Convert vendor raw files externally.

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

**Project → Dataset explorer** displays samples, features, abundance, annotations, results, history and stage status. Select a saved checkpoint and press **Inspect**. The active matrix remains unchanged. **Compare with active** reports gains, losses and changed cells for matching identifiers. Use **View active** to exit.

- **Resume** continues the canonical pipeline from the selected state in a new directory. A failed stage can be retried from the pipeline panel.
- **Revise completed steps** uses the saved parent of a preprocessing node. Edit the JSON settings, for example `{"method":"median"}` for imputation. Inspect the affected nodes first. Completed dependent pipeline nodes run in a new revision directory. The original state remains available as a before_revision checkpoint. Changing PCA does not rerun differential analysis. Standalone Shiny analyses and external searches require a new run when their inputs change.
- **Project with stage history** downloads a portable RDS with the current branch's import and pipeline snapshots. Open trusted files through **Pipeline and export → Restore uploaded checkpoint**. A plain dataset RDS contains the current state only. Revisions requiring missing parents fail explicitly. External software, large external input files and remote services remain separate dependencies.

## Results and candidates

Select the active matrix, a DEP comparison or a saved run in **Project → Results & candidates**. Choose an ID column and rows. Empty selection includes the entire table. Save the list or open its first ID in Protein Workbench.

For multi-omics, choose numeric columns and upload a processed transcriptomic, metabolomic, genomic or epigenomic feature table with IDs in the first column. Exact ID matching is the default. A two-column **protein_id, omics_id** file supports one-to-one translations. Resolve ambiguous identifiers upstream. Paired sample mode verifies column names and reorders the secondary table. For contrasts, align the direction and scales before joining. The run stores matched, mapping and unmatched tables. Use **Use project selection** in Expression Profile, Nine Quadrant or WGCNA. Co-enrichment accepts two enrichment tables via its dedicated transfer button. Verify the adjusted P-value fields before running.

Under **Candidate pathway**, load a curated reaction table with columns **pathway, protein_id, enzyme, reaction_id, substrate, product**. Use one row per protein–reaction–product relation. Include optional EC, KO, annotation release or reference fields. A measurement table with one row per product flags products already listed. A candidate product is a hypothesis for follow-up, not evidence of increased flux.

## Figure 4C and 4D

Open **Data summary → Protein counts & cumulative abundance**. Use the pre-imputation active matrix or an inspected checkpoint. Active calculations enter the run registry, while an inspected stage produces a read-only preview.

1. For the maize demo, select **genotype, tissue, stage** for counts and **genotype** for curves. The demo accession field contains a data-source label.
2. Choose the count rule. At least N means N distinct replicates with a finite measurement per protein. Maximum, mean and median summarize the sample counts in each group. These definitions may yield different answers. Reserve the identified label for an identification-derived matrix.
3. Specify whether zeros encode missing values. Choose linear intensities or unshifted log2 intensities. Centered, shifted or z-scored matrices cannot establish abundance shares. For log2(x + 1) reverse the pseudocount upstream.
4. Select observed mean or sum. The curve ranks positive aggregate abundances in descending order and accumulates each protein's share of the group total. Download the vector PDF and the group, sample and rank CSVs.

The built-in fixture is useful for software verification. It does not establish the original manuscript's count rule or ranking input. No manuscript counts are hard-coded.

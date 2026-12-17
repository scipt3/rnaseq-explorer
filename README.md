# rnaseq-explorer

A Shiny app for bulk RNA-seq: go from a table of raw counts to differentially expressed genes,
pathways and figures, without writing code.

![Venn diagram tab with the demo data](docs/venn_tab.png)

## What it does

Work through the tabs from left to right.

| Tab | What you get |
|---|---|
| 1. Data | Load raw counts (a count table or featureCounts files) and assign samples to groups |
| 2. Design & run | Choose comparisons and cut-offs, then run DESeq2 and, optionally, edgeR |
| 3. QC | Library sizes, PCA, sample correlation |
| 4. DE results | Volcano, MA plot, heatmap, DESeq2 vs edgeR, result table, Venn diagram of 2 or 3 comparisons |
| 5. Enrichr | Pathways enriched among the up- and down-regulated genes |
| 6. GSEA | Gene set enrichment analysis with mouse MSigDB gene sets |
| 7. Explore | Box and violin plots, PCA, line charts, correlations and heatmaps for any genes |

Plots can be saved as PDF or TIFF, and tables as CSV.

## Run it on your computer

1. Install [R](https://cran.r-project.org).
2. Install the packages (needed once):

   ```r
   install.packages(c("BiocManager", "shiny", "DT", "ggplot2", "pheatmap", "dplyr", "ashr", "enrichR",
                      "msigdbr", "ggrepel", "qpdf", "shinyFiles", "zip"))
   BiocManager::install(c("DESeq2", "edgeR", "apeglm", "AnnotationDbi", "org.Mm.eg.db",
                          "clusterProfiler", "fgsea", "enrichplot"))
   ```

3. Start the app:

   ```r
   shiny::runGitHub("rnaseq-explorer", "scipt3")
   ```

   Or download this repository and run `shiny::runApp("path/to/rnaseq-explorer")`.

## Try the demo

1. In **1. Data**, choose **Demo data**, then click **Load counts** and **Apply groups**.
2. In **2. Design & run**, click **Run differential expression**.
3. Look through the other tabs.

## Use your own data

- **Counts:** a CSV or TSV file. The first column is the gene (symbol or mouse Ensembl ID); every other
  column is one sample. Use raw counts, not TPM, FPKM or normalized values.
- **Groups:** type them in the app, or upload a table with the columns `Sample` and `Condition`.

**Species:** Ensembl ID conversion and the GSEA gene sets are for mouse. For another species, upload gene
symbols and untick the two gene-ID options in tab 1. Differential expression and the plots then work as usual.

**Confidential data:** run the app on your own computer. On a hosted copy, your file is uploaded to that
server. The Enrichr tab always sends the gene names it tests to the [Enrichr](https://maayanlab.cloud/Enrichr/)
website.

## Demo data

Mouse mammary gland: basal and luminal cells from virgin, pregnant and lactating mice, two samples per group.

- Source: [GEO GSE60450](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450)
- Study: Fu NY et al. (2015), *Nature Cell Biology* 17:365-375
  ([PubMed 25730472](https://pubmed.ncbi.nlm.nih.gov/25730472/))

`make_demo_data.R` rebuilds `demo_data.RData` from the public files. The data belong to the study's authors
and are not covered by this repository's license.

## Files

| File | Contents |
|---|---|
| `app.R` | The app: user interface and server |
| `functions.R` | Importing data, differential expression, pathways, saving |
| `viz_functions.R` | Plots of the Explore tab |
| `venn_tab.R` | The Venn diagram tab |
| `demo_data.RData`, `make_demo_data.R` | Demo data and the script that builds it |
| `deploy_manifest.R` | Prepares the app for Posit Connect Cloud or shinyapps.io |

Changes are listed in [CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE)

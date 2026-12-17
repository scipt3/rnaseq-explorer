# =============================================================================
# functions.R — shared functions for the DE + pathway analysis
#
# Used by:  deg_analysis.Rmd  (step-by-step notebook, visualization, debugging)
#           app.R             (Shiny app)
#
# Every function receives what it needs as arguments (no global settings),
# so the notebook and the app produce identical results.
#
# Sections
#   0. Packages (declarations for deployment + checks)
#   A. Import counts and metadata
#   B. Design and comparisons
#   C. Differential expression (DESeq2, edgeR)
#   D. Summaries and saving
#   E. Plots: QC and DE
#   F. Pathway analysis (Enrichr, GSEA)
#   G. Saving figures
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
})


# =============================================================================
# 0. Packages
# =============================================================================

# Deployment tools (rsconnect::writeManifest, Posit Connect Cloud, shinyapps.io)
# install only the packages they FIND in the code. Several are used only by name
# (lfcShrink(type = "apeglm"), requireNamespace("ggrepel"), ...) and would be missed.
# This block is never run; it only lists them so they get installed on the server.
if (FALSE) {
  library(apeglm)          # Bioconductor: log2FC shrinkage, group vs reference
  library(ashr)            # CRAN: log2FC shrinkage, other comparisons
  library(AnnotationDbi)   # Bioconductor: Ensembl ID -> symbol
  library(org.Mm.eg.db)    # Bioconductor: mouse annotation
  library(enrichR)         # CRAN: Enrichr over-representation (needs internet)
  library(msigdbr)         # CRAN: MSigDB gene sets for GSEA
  library(clusterProfiler) # Bioconductor: GSEA
  library(fgsea)           # Bioconductor: GSEA engine used by clusterProfiler
  library(enrichplot)      # Bioconductor: GSEA running-score plot
  library(ggrepel)         # CRAN: non-overlapping labels (PCA plots)
  library(qpdf)            # CRAN: combine PDFs (notebook only)
  library(shinyFiles)      # CRAN: "Browse folder" button (app, tab 2)
  library(zip)             # CRAN: download all result tables as .zip (app, tab 2)
  library(shiny); library(DT)
}

# Packages that are optional: what each one is needed for (shown in the app's
# "Server check" table and in error messages)
optional_packages <- c(
  apeglm          = "log2FC shrinkage, group vs reference (falls back to 'normal')",
  ashr            = "log2FC shrinkage, other comparisons (falls back to 'normal')",
  AnnotationDbi   = "Ensembl ID -> gene symbol",
  org.Mm.eg.db    = "Ensembl ID -> gene symbol (mouse)",
  enrichR         = "Enrichr tab",
  msigdbr         = "GSEA tab, gene-set annotation on heatmaps",
  clusterProfiler = "GSEA tab",
  fgsea           = "GSEA tab",
  enrichplot      = "GSEA running-score plot",
  ggrepel         = "tidy sample labels on PCA (falls back to plain labels)",
  qpdf            = "combined multi-page PDFs (notebook)",
  shinyFiles      = "Browse folder button for saving results (falls back to typing a path)",
  zip             = "Download all tables as .zip (falls back to the system zip program)")

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

# Stop with a clear message if packages needed for a feature are missing
need_pkg <- function(pkgs, feature) {
  missing <- pkgs[!vapply(pkgs, has_pkg, logical(1))]
  if (length(missing))
    stop(feature, " needs the package(s) ", paste(missing, collapse = ", "),
         ", which are not installed here. Install them (Bioconductor packages with ",
         "BiocManager::install()) and, for a deployed app, regenerate manifest.json and redeploy.",
         call. = FALSE)
  invisible(TRUE)
}

# Table of optional packages: installed or not, version
package_status <- function(pkgs = optional_packages) {
  inst <- vapply(names(pkgs), has_pkg, logical(1))
  data.frame(package = names(pkgs), needed_for = unname(pkgs),
             installed = ifelse(inst, "yes", "NO"),
             version = vapply(names(pkgs), function(p)
               if (has_pkg(p)) as.character(packageVersion(p)) else "", character(1)),
             row.names = NULL)
}


# =============================================================================
# 0b. Text size of plots (one setting for every plot)
# =============================================================================

# Base font size in points. Change every plot at once with options(rnaseq.font_size = 14).
plot_font_size <- function() getOption("rnaseq.font_size", 13)

# Readable text for ggplot figures: title, axis titles, axis labels, legend, facet strips.
# Added on top of each plot's own theme, so angles and other settings are kept.
theme_readable <- function(base = plot_font_size()) {
  theme(plot.title    = element_text(size = base + 2, face = "bold"),
        plot.subtitle = element_text(size = base - 1),
        axis.title    = element_text(size = base),
        axis.text     = element_text(size = base - 2),
        axis.text.x   = element_text(size = base - 2),
        axis.text.y   = element_text(size = base - 2),
        legend.title  = element_text(size = base - 1),
        legend.text   = element_text(size = base - 2),
        strip.text    = element_text(size = base - 1))
}

# Apply theme_readable() to a ggplot; anything else (pheatmap, drawing function) is returned unchanged
readable <- function(p) if (inherits(p, "ggplot")) p + theme_readable() else p

# Font size (points) for pheatmap legends, column labels and titles
heatmap_font_size <- function() plot_font_size() - 2


# =============================================================================
# A. Import counts and metadata
# =============================================================================

# Read a folder of featureCounts files (one file per sample, Galaxy format:
# gene ID, count, gene length). Returns a genes x samples count matrix.
# Sample name = file name before the first "_" (e.g. "G1_featureCounts.tabular" -> "G1").
read_featurecounts_dir <- function(path, pattern = "\\.tabular$") {
  if (!nzchar(path) || !dir.exists(path))
    stop("Folder not found: '", path, "'. On a deployed app, folders on your own computer ",
         "are not visible; upload a count table instead.", call. = FALSE)
  files <- list.files(path = path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) stop("No files matching '", pattern, "' in ", path)

  count_list <- lapply(files, function(f) {
    x <- read.delim(f, header = TRUE)
    x <- x[, 1:2]                              # keep gene ID and count; drop gene length
    colnames(x) <- c("Geneid", "Count")
    x
  })
  sample_names <- sub(pattern, "", sub("_.*", "", basename(files)))
  names(count_list) <- sample_names

  # All files should list the same genes in the same order
  same <- sapply(count_list, function(x) identical(x$Geneid, count_list[[1]]$Geneid))
  if (!all(same)) stop("Gene lists differ between files: ", paste(names(which(!same)), collapse = ", "))

  counts <- sapply(count_list, function(x) x$Count)
  rownames(counts) <- count_list[[1]]$Geneid
  counts
}

# Read a count table file (CSV or TSV). First column = gene ID/symbol,
# remaining columns = samples. Extra featureCounts columns are dropped.
read_count_table <- function(file) {
  sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
  x <- read.table(file, header = TRUE, sep = sep, check.names = FALSE,
                  stringsAsFactors = FALSE, comment.char = "#", quote = "\"")
  genes <- as.character(x[[1]])
  x <- x[, setdiff(names(x)[-1], c("Chr", "Start", "End", "Strand", "Length")), drop = FALSE]
  counts <- as.matrix(x)
  rownames(counts) <- genes
  counts
}

# Convert Ensembl IDs to gene symbols, optionally keep protein-coding genes,
# and combine IDs that share a symbol ("sum" or "mean"). Returns an integer matrix.
# orgdb: an OrgDb object, e.g. org.Mm.eg.db
annotate_counts <- function(counts, orgdb, keep_protein_coding = TRUE, dup_method = "sum") {
  need_pkg("AnnotationDbi", "Ensembl ID -> gene symbol conversion")
  ensembl_ids <- sub("\\..*", "", rownames(counts))           # drop version suffix
  symbol   <- AnnotationDbi::mapIds(orgdb, keys = ensembl_ids, keytype = "ENSEMBL",
                                    column = "SYMBOL",   multiVals = "first")
  genetype <- AnnotationDbi::mapIds(orgdb, keys = ensembl_ids, keytype = "ENSEMBL",
                                    column = "GENETYPE", multiVals = "first")

  if (keep_protein_coding) {
    keep <- !is.na(symbol) & genetype %in% "protein-coding"
  } else {
    keep <- rep(TRUE, length(symbol))
    symbol[is.na(symbol)] <- ensembl_ids[is.na(symbol)]     # no symbol -> keep Ensembl ID
  }
  collapse_duplicates(counts[keep, , drop = FALSE], symbol[keep], dup_method)
}

# Combine rows that share a gene name ("sum" or "mean"); return an integer matrix
collapse_duplicates <- function(counts, genes, dup_method = "sum") {
  cts <- rowsum(counts, group = genes)
  if (dup_method == "mean") cts <- cts / as.vector(table(genes)[rownames(cts)])
  to_integer_matrix(cts)
}

# Make sure counts are a whole-number numeric matrix (what DESeq2/edgeR need)
to_integer_matrix <- function(cts) {
  cts <- as.matrix(cts)
  if (!is.numeric(cts)) {
    rn <- rownames(cts)
    cts <- apply(cts, 2, function(v) as.numeric(gsub(",", "", v)))
    rownames(cts) <- rn
  }
  if (anyNA(cts))     stop("NA values in counts (a text column in the count table?)")
  if (any(cts < 0))   stop("Negative values: looks log-transformed. Use raw counts.")
  if (all(abs(colSums(cts) - 1e6) / 1e6 < 0.05)) stop("Columns sum to ~1e6: looks like CPM/TPM. Use raw counts.")
  if (anyDuplicated(rownames(cts))) cts <- rowsum(cts, group = rownames(cts))
  cts <- round(cts)
  storage.mode(cts) <- "integer"
  cts
}

# Build metadata from a named list of sample IDs per group
# e.g. groups = list(Control = c("C1","C2"), Drug_6h = c("D1","D2"))
make_metadata_from_groups <- function(sample_ids, groups, condition_col = "Condition") {
  meta <- data.frame(sample_id = sample_ids)
  meta[[condition_col]] <- NA
  for (g in names(groups)) meta[[condition_col]][meta$sample_id %in% groups[[g]]] <- g
  meta
}

# Read metadata from a file (tab/space/comma separated) or from text
# with a header line, e.g. "Sample Condition\nC1 Control\n..."
read_metadata <- function(file = NULL, text = NULL, sample_col = "Sample") {
  if (!is.null(file)) {
    sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else ""
    meta <- read.table(file, header = TRUE, sep = sep, stringsAsFactors = FALSE,
                       check.names = FALSE, strip.white = TRUE, fileEncoding = "UTF-8-BOM")
  } else {
    meta <- read.table(text = text, header = TRUE, stringsAsFactors = FALSE,
                       check.names = FALSE, strip.white = TRUE)
  }
  names(meta) <- trimws(names(meta))
  if (!sample_col %in% names(meta)) stop("No column '", sample_col, "' in metadata. Found: ",
                                         paste(names(meta), collapse = ", "))
  names(meta)[names(meta) == sample_col] <- "sample_id"
  meta$sample_id <- trimws(as.character(meta$sample_id))
  meta
}

# Check counts and metadata agree; reorder counts to match metadata;
# make ref_level the reference level. Returns list(cts, meta).
align_counts_meta <- function(cts, meta, condition_col, ref_level, covariates = c()) {
  need <- c(condition_col, covariates)
  if (length(setdiff(need, names(meta))))
    stop("Not columns in metadata: ", paste(setdiff(need, names(meta)), collapse = ", "))
  if (anyDuplicated(meta$sample_id)) stop("Duplicated sample names in metadata")
  if (anyNA(meta[[condition_col]]) || any(meta[[condition_col]] == ""))
    stop("Samples without a group: ",
         paste(meta$sample_id[is.na(meta[[condition_col]]) | meta[[condition_col]] == ""], collapse = ", "))
  missing <- setdiff(meta$sample_id, colnames(cts))
  if (length(missing)) stop("Samples in metadata but not in counts: ", paste(missing, collapse = ", "))
  if (!ref_level %in% meta[[condition_col]]) stop("Reference group '", ref_level, "' has no samples")

  rownames(meta) <- meta$sample_id
  cts <- cts[, meta$sample_id, drop = FALSE]                  # SAME ORDER as metadata
  meta[[condition_col]] <- relevel(factor(meta[[condition_col]]), ref = ref_level)
  for (cv in covariates) meta[[cv]] <- factor(meta[[cv]])
  list(cts = cts, meta = meta)
}


# =============================================================================
# B. Design and comparisons
# =============================================================================

# Design formula from column NAMES (e.g. ~ Condition); matrix from metadata DATA
make_design <- function(meta, condition_col, covariates = c()) {
  design_formula <- reformulate(c(covariates, condition_col))
  design_mat     <- model.matrix(design_formula, data = meta)
  if (qr(design_mat)$rank < ncol(design_mat))
    stop("Design is not full rank: a covariate is confounded with ", condition_col, " or another covariate.")
  list(formula = design_formula, matrix = design_mat)
}

# Comparisons table from a list of c(numerator, denominator) pairs.
# Numerator = right side of volcano (log2FC > 0 = higher in numerator).
make_comparisons <- function(pairs) {
  comp <- data.frame(num = sapply(pairs, `[`, 1), den = sapply(pairs, `[`, 2))
  comp$label <- paste0(comp$num, "_vs_", comp$den)
  if (any(comp$num == comp$den)) stop("A pair compares a group with itself")
  comp[!duplicated(comp$label), ]
}

# Every ordered pair of groups (for choosing comparisons in the app)
all_pairs <- function(groups) {
  g <- expand.grid(num = groups, den = groups, stringsAsFactors = FALSE)
  g <- g[g$num != g$den, ]
  g$label <- paste0(g$num, "_vs_", g$den)
  g
}


# =============================================================================
# C. Differential expression
# =============================================================================

# Keep genes with enough reads to test (same genes for DESeq2 and edgeR)
filter_genes <- function(cts, design_mat) {
  filterByExpr(DGEList(counts = cts), design = design_mat)
}

# Variance-stabilized values; falls back when < 1000 genes
make_vst <- function(dds, blind = TRUE) {
  if (nrow(dds) >= 1000) vst(dds, blind = blind) else varianceStabilizingTransformation(dds, blind = blind)
}

# log2FC shrinkage method: the preferred one if its package is installed, else
# DESeq2's built-in "normal" (no extra package). Only log2FC_shrunk is affected;
# log2FC, p-values and FDR are the same with every method.
shrink_type <- function(preferred) {
  if (has_pkg(preferred)) return(preferred)
  message("Package '", preferred, "' not installed: using lfcShrink(type = \"normal\") instead.")
  "normal"
}

# Shrink one comparison; if shrinkage fails for any reason, keep the unshrunken log2FC
shrink_lfc <- function(dds, res, preferred, coef = NULL, contrast = NULL) {
  type <- shrink_type(preferred)
  out <- tryCatch({
    s <- if (!is.null(coef)) lfcShrink(dds, coef = coef, res = res, type = type, quiet = TRUE)
         else lfcShrink(dds, contrast = contrast, res = res, type = type, quiet = TRUE)
    list(lfc = s$log2FoldChange, type = type)
  }, error = function(e) {
    message("log2FC shrinkage (", type, ") failed: ", conditionMessage(e), ". Using unshrunken log2FC.")
    list(lfc = res$log2FoldChange, type = "none")
  })
  out
}

# Fit DESeq2 once, extract one table per comparison.
# Returns list(dds, results = named list of data frames, shrinkage = method used per comparison)
run_deseq2 <- function(cts_f, meta, design_formula, comparisons, condition_col, ref_level,
                       fdr_cutoff = 0.05) {
  dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = meta, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  results_list <- list(); shrinkage <- c()
  for (i in seq_len(nrow(comparisons))) {
    a <- comparisons$num[i]; b <- comparisons$den[i]; lab <- comparisons$label[i]
    if (b == ref_level) {
      # Group vs reference: a model coefficient -> apeglm shrinkage
      cf  <- paste0(condition_col, "_", make.names(a), "_vs_", make.names(b))
      res <- results(dds, name = cf, alpha = fdr_cutoff)
      shr <- shrink_lfc(dds, res, "apeglm", coef = cf)
    } else {
      # Any other pair: contrast c(column, numerator, denominator) -> ashr shrinkage
      ctr <- c(condition_col, a, b)
      res <- results(dds, contrast = ctr, alpha = fdr_cutoff)
      shr <- shrink_lfc(dds, res, "ashr", contrast = ctr)
    }
    shrinkage[lab] <- shr$type
    results_list[[lab]] <- sort_res(data.frame(
      gene_id       = rownames(res),
      baseMean      = res$baseMean,          # mean normalized count
      log2FC        = res$log2FoldChange,    # numerator vs denominator
      log2FC_shrunk = shr$lfc,               # more stable for ranking / plots
      lfcSE         = res$lfcSE,
      stat          = res$stat,              # Wald statistic (used to rank genes for GSEA)
      pvalue        = res$pvalue,
      padj          = res$padj))             # FDR (Benjamini-Hochberg)
  }
  list(dds = dds, results = results_list, shrinkage = shrinkage)
}

# edgeR quasi-likelihood, one test per comparison.
# Returns list(y, fit, results = named list of data frames)
run_edger_ql <- function(cts_f, design_mat, comparisons, condition_col, ref_level) {
  y   <- DGEList(counts = cts_f)
  y   <- calcNormFactors(y)                       # TMM normalization
  y   <- estimateDisp(y, design_mat)
  fit <- glmQLFit(y, design_mat, robust = TRUE)

  results_list <- list()
  for (i in seq_len(nrow(comparisons))) {
    a <- comparisons$num[i]; b <- comparisons$den[i]; lab <- comparisons$label[i]
    # Contrast: +1 numerator, -1 denominator (reference level = baseline = 0)
    con <- setNames(numeric(ncol(design_mat)), colnames(design_mat))
    if (a != ref_level) con[paste0(condition_col, a)] <-  1
    if (b != ref_level) con[paste0(condition_col, b)] <- -1
    qlf <- glmQLFTest(fit, contrast = con)
    tt  <- topTags(qlf, n = Inf, sort.by = "none")$table
    results_list[[lab]] <- sort_res(data.frame(
      gene_id = rownames(tt), logCPM = tt$logCPM, log2FC = tt$logFC,
      F = tt$F, pvalue = tt$PValue, padj = tt$FDR))
  }
  list(y = y, fit = fit, results = results_list)
}

# Most significant genes first
sort_res <- function(df) {
  df <- df[order(df$padj, df$pvalue, na.last = TRUE), ]
  rownames(df) <- NULL
  df
}

# A gene is "DE" if FDR < cut-off AND |log2FC| >= cut-off
is_de <- function(fc, p, fdr_cutoff = 0.05, lfc_cutoff = 1) {
  !is.na(p) & p < fdr_cutoff & abs(fc) >= lfc_cutoff
}


# =============================================================================
# D. Summaries and saving
# =============================================================================

# Count DE genes per comparison; if edgeR results are given, compare methods.
# Returns list(summary = data frame, compare = named list of per-gene tables)
summarize_de <- function(deseq_list, comparisons, edger_list = NULL,
                         fdr_cutoff = 0.05, lfc_cutoff = 1) {
  sig <- function(fc, p) is_de(fc, p, fdr_cutoff, lfc_cutoff)
  compare_list <- list(); rows <- list()

  for (i in seq_len(nrow(comparisons))) {
    lab <- comparisons$label[i]; d <- deseq_list[[lab]]
    # "up" = higher in numerator (right of volcano); "down" = higher in denominator
    row <- data.frame(comparison = lab, numerator = comparisons$num[i], denominator = comparisons$den[i],
                      DESeq2_up   = sum(sig(d$log2FC, d$padj) & d$log2FC > 0),
                      DESeq2_down = sum(sig(d$log2FC, d$padj) & d$log2FC < 0))
    if (!is.null(edger_list)) {
      e <- edger_list[[lab]]
      m <- merge(d[, c("gene_id", "log2FC", "padj")], e[, c("gene_id", "log2FC", "padj")],
                 by = "gene_id", suffixes = c("_DESeq2", "_edgeR"))
      m$sig_DESeq2 <- sig(m$log2FC_DESeq2, m$padj_DESeq2)
      m$sig_edgeR  <- sig(m$log2FC_edgeR,  m$padj_edgeR)
      m$call <- ifelse(m$sig_DESeq2 & m$sig_edgeR, "both",
                ifelse(m$sig_DESeq2, "DESeq2 only",
                ifelse(m$sig_edgeR,  "edgeR only", "neither")))
      m <- m[order(m$padj_DESeq2, na.last = TRUE), ]
      compare_list[[lab]] <- m
      row$edgeR_up    <- sum(sig(e$log2FC, e$padj) & e$log2FC > 0)
      row$edgeR_down  <- sum(sig(e$log2FC, e$padj) & e$log2FC < 0)
      row$both        <- sum(m$call == "both")
      row$pct_overlap <- round(100 * row$both / max(1, sum(m$sig_DESeq2 | m$sig_edgeR)), 1)
    }
    rows[[lab]] <- row
  }
  summary <- do.call(rbind, rows); rownames(summary) <- NULL
  list(summary = summary, compare = compare_list)
}

# Write all DE tables and normalized expression to a folder
write_de_results <- function(outdir, deseq_list, dds, vsd, edger_list = NULL, y = NULL,
                             de_summary = NULL, compare_list = NULL, raw_counts = NULL) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  if (!is.null(raw_counts))
    write.csv(data.frame(Gene = rownames(raw_counts), raw_counts, check.names = FALSE),
              file.path(outdir, "Table_rawcounts.csv"), row.names = FALSE)
  for (lab in names(deseq_list))
    write.csv(deseq_list[[lab]], file.path(outdir, paste0("DESeq2_", lab, ".csv")), row.names = FALSE)
  for (lab in names(edger_list))
    write.csv(edger_list[[lab]], file.path(outdir, paste0("edgeR_", lab, ".csv")), row.names = FALSE)
  for (lab in names(compare_list))
    write.csv(compare_list[[lab]], file.path(outdir, paste0("DESeq2_vs_edgeR_", lab, ".csv")), row.names = FALSE)
  if (!is.null(de_summary)) write.csv(de_summary, file.path(outdir, "DE_summary.csv"), row.names = FALSE)

  # Normalized values: for plots and per-gene comparisons, NOT for DE testing
  write.csv(counts(dds, normalized = TRUE), file.path(outdir, "DESeq2_normalized_counts.csv"))
  write.csv(assay(vsd), file.path(outdir, "DESeq2_vst.csv"))
  if (!is.null(y)) write.csv(cpm(y, log = TRUE, prior.count = 2), file.path(outdir, "edgeR_logCPM_TMM.csv"))
  invisible(outdir)
}


# =============================================================================
# E. Plots: QC and DE
# =============================================================================

plot_library_sizes <- function(cts, meta, condition_col) {
  lib <- data.frame(sample = colnames(cts), reads_M = colSums(cts) / 1e6,
                    group = meta[colnames(cts), condition_col])
  ggplot(lib, aes(reorder(sample, reads_M), reads_M, fill = group)) +
    geom_col() + coord_flip() + theme_bw() +
    labs(x = NULL, y = "Assigned reads (millions)", fill = condition_col, title = "Library sizes")
}

# PCA on the 500 most variable genes (VST values)
plot_pca <- function(vsd, condition_col) {
  pca <- plotPCA(vsd, intgroup = condition_col, returnData = TRUE)
  ve  <- round(100 * attr(pca, "percentVar"))       # % variance explained by PC1, PC2
  ggplot(pca, aes(PC1, PC2, colour = .data[[condition_col]])) +
    geom_point(size = 3) + theme_bw() +
    labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), title = "PCA (VST)")
}

# Sample-sample correlation heatmap (returns a pheatmap object; print() to draw)
plot_sample_cor <- function(vsd, meta, condition_col) {
  pheatmap(cor(assay(vsd)), annotation_col = meta[, condition_col, drop = FALSE],
           fontsize = heatmap_font_size(),
           main = "Sample-sample correlation (VST)", silent = TRUE)
}

# MA plot: fold change vs expression level
plot_ma <- function(df, num, den, fdr_cutoff = 0.05) {
  d <- df[!is.na(df$padj), ]
  ggplot(d, aes(log10(baseMean + 1), log2FC_shrunk, colour = padj < fdr_cutoff)) +
    geom_point(size = 0.6, alpha = 0.6) + geom_hline(yintercept = 0) +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#c0392b"), name = paste("FDR <", fdr_cutoff)) +
    theme_bw() +
    labs(title = paste("MA plot:", num, "vs", den), x = "log10 mean normalized count",
         y = paste0("log2FC shrunken (", num, " / ", den, ")"))
}

# Volcano: num = numerator (RIGHT side), den = denominator (LEFT side)
plot_volcano <- function(df, num, den, title = NULL, fdr_cutoff = 0.05, lfc_cutoff = 1, n_label = 15) {
  df <- df[!is.na(df$padj), ]
  df$neglog10 <- -log10(pmax(df$padj, 1e-300))
  higher_num <- paste("Higher in", num)
  higher_den <- paste("Higher in", den)
  de <- is_de(df$log2FC, df$padj, fdr_cutoff, lfc_cutoff)
  df$class <- factor(ifelse(!de, "NS", ifelse(df$log2FC > 0, higher_num, higher_den)),
                     levels = c(higher_num, higher_den, "NS"))
  top   <- head(df[df$class != "NS", ], n_label)
  x_max <- max(abs(df$log2FC), na.rm = TRUE)
  y_top <- max(df$neglog10, na.rm = TRUE)
  if (is.null(title)) title <- paste(num, "vs", den)

  ggplot(df, aes(log2FC, neglog10, colour = class)) +
    geom_point(size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = setNames(c("#c0392b", "#2e6fb5", "grey70"),
                                          c(higher_num, higher_den, "NS")), drop = FALSE) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2) +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = 2) +
    geom_text(data = top, aes(label = gene_id), size = 3.4, vjust = -0.6, show.legend = FALSE) +
    annotate("text", x =  x_max, y = y_top * 1.08, label = paste(higher_num, "-->"),
             hjust = 1, colour = "#c0392b", fontface = "bold", size = 4.2) +
    annotate("text", x = -x_max, y = y_top * 1.08, label = paste("<--", higher_den),
             hjust = 0, colour = "#2e6fb5", fontface = "bold", size = 4.2) +
    coord_cartesian(xlim = c(-x_max, x_max)) +
    theme_bw() + theme(legend.position = "bottom") +
    labs(title = title, colour = NULL,
         x = paste0("log2 fold change (", num, " / ", den, ")"), y = "-log10 FDR",
         subtitle = sprintf("%s: %d | %s: %d", higher_num, sum(df$class == higher_num),
                            higher_den, sum(df$class == higher_den)))
}

# Heatmap of top DE genes, samples from the two compared groups only
# (returns a pheatmap object, or NULL if fewer than 2 significant genes)
# Rows are labelled with gene names; fontsize_row = NULL picks a size that stays
# readable for the number of genes (10 pt up to 30 genes, smaller for more).
plot_de_heatmap <- function(vsd, df, meta, condition_col, num, den, n = 50, fdr_cutoff = 0.05,
                            fontsize_row = NULL) {
  top_genes <- head(df$gene_id[!is.na(df$padj) & df$padj < fdr_cutoff], n)
  if (length(top_genes) < 2) return(NULL)
  smp <- rownames(meta)[meta[[condition_col]] %in% c(num, den)]
  if (is.null(fontsize_row))
    fontsize_row <- if (length(top_genes) <= 30) 10 else if (length(top_genes) <= 60) 8
                    else if (length(top_genes) <= 120) 6 else 4
  pheatmap(assay(vsd)[top_genes, smp], scale = "row", fontsize_row = fontsize_row,
           fontsize = heatmap_font_size(),
           show_rownames = TRUE,
           annotation_col = meta[smp, condition_col, drop = FALSE],
           main = paste0("Top ", length(top_genes), " genes (row z-score): ", num, " vs ", den),
           silent = TRUE)
}

# DESeq2 vs edgeR log2FC agreement for one comparison
plot_method_agreement <- function(m, title = "") {
  m$call <- factor(m$call, levels = c("both", "DESeq2 only", "edgeR only", "neither"))
  ggplot(m, aes(log2FC_DESeq2, log2FC_edgeR, colour = call)) +
    geom_point(size = 0.6, alpha = 0.6) + geom_abline(linetype = 2) +
    scale_colour_manual(values = c(both = "#7b3294", `DESeq2 only` = "#e66101",
                                   `edgeR only` = "#5e9ed6", neither = "grey80"), drop = FALSE) +
    theme_bw() + labs(title = paste("DESeq2 vs edgeR:", title))
}


# =============================================================================
# F. Pathway analysis
# =============================================================================

# Up / down DE gene lists per comparison, named "<comparison>_up" / "_down"
#   _up   = higher in numerator (right of volcano); _down = higher in denominator
make_gene_lists <- function(deseq_list, fdr_cutoff = 0.05, lfc_cutoff = 1) {
  gene_lists <- list()
  for (lab in names(deseq_list)) {
    d  <- deseq_list[[lab]]
    de <- is_de(d$log2FC, d$padj, fdr_cutoff, lfc_cutoff)
    gene_lists[[paste0(lab, "_up")]]   <- d$gene_id[de & d$log2FC > 0]
    gene_lists[[paste0(lab, "_down")]] <- d$gene_id[de & d$log2FC < 0]
  }
  gene_lists
}

# Comparison label that an Enrichr list name belongs to, e.g.
#   "Drug_6h_vs_Control_up", "Drug_6h_vs_Control_down_top20", "Volcano_selection_Drug_6h_vs_Control" -> "Drug_6h_vs_Control"
list_comparison <- function(list_name, labels) {
  name <- sub("^Volcano_selection_", "", list_name)
  hit  <- labels[startsWith(name, labels)]
  if (!length(hit)) return(NA_character_)
  hit[which.max(nchar(hit))]
}

# DE results for a set of genes in one comparison (for the gene tables under the
# Enrichr / GSEA dot plots). Genes are matched ignoring case (Enrichr returns
# upper-case symbols). Columns: gene, baseMean (mean normalized count, all samples),
# mean_<group> for the two compared groups, log2FC, log2FC_shrunk, pvalue, FDR,
# DE call (Up / Down / NS) and the group the gene is higher in. Most significant first.
de_genes_table <- function(genes, deseq_df, num, den, dds = NULL, meta = NULL,
                           condition_col = "Condition", fdr_cutoff = 0.05, lfc_cutoff = 1) {
  idx <- match(toupper(genes), toupper(deseq_df$gene_id))
  d   <- deseq_df[unique(idx[!is.na(idx)]), , drop = FALSE]
  out <- data.frame(gene = d$gene_id, baseMean = round(d$baseMean, 1), stringsAsFactors = FALSE)
  if (!is.null(dds) && !is.null(meta) && nrow(d)) {
    nc <- counts(dds, normalized = TRUE)[d$gene_id, , drop = FALSE]
    for (g in c(num, den)) {
      smp <- intersect(rownames(meta)[meta[[condition_col]] == g], colnames(nc))
      out[[paste0("mean_", g)]] <- round(rowMeans(nc[, smp, drop = FALSE]), 1)
    }
  }
  sig <- function(x, n) as.numeric(sprintf(paste0("%.", n, "g"), x))   # like signif(), without float noise in tables
  out$log2FC        <- sig(d$log2FC, 4)
  out$log2FC_shrunk <- sig(d$log2FC_shrunk, 4)
  out$pvalue        <- sig(d$pvalue, 3)
  out$FDR           <- sig(d$padj, 3)
  de <- is_de(d$log2FC, d$padj, fdr_cutoff, lfc_cutoff)
  out$DE        <- ifelse(!de, "NS", ifelse(d$log2FC > 0, "Up", "Down"))
  out$higher_in <- ifelse(d$log2FC > 0, num, den)
  out <- out[order(out$FDR, out$pvalue, na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "n_not_tested") <- length(unique(toupper(genes))) - nrow(out)   # filtered out before DE
  out
}

# Mouse MSigDB gene sets as a 2-column table (term, gene symbol) for GSEA
# category: "H", "C2", ...; subcategory: e.g. "CP:BIOCARTA", or NA for the whole collection
#
# msigdbr versions get their data differently, and both can fail on a server:
#   10.x  needs the data package 'msigdbdf' (not on CRAN; from https://igordot.r-universe.dev)
#   26.x+ downloads the gene sets from the internet the first time
#
# Which database (msigdbr 10+):
#   - the mouse-native MSigDB (MH, M1-M8) for everything it has (H -> MH, C2 -> M2, C5 -> M5)
#   - KEGG only: the human MSigDB mapped to mouse orthologs. The mouse database has no KEGG
#     (KEGG licensing), and human KEGG is split into "CP:KEGG_LEGACY" (the original, larger
#     collection) and "CP:KEGG_MEDICUS". The old name "CP:KEGG" means CP:KEGG_LEGACY.
# msigdbr < 10: one human database mapped to mouse, with a single "CP:KEGG".
get_msigdb <- function(category, subcategory = NA) {
  need_pkg("msigdbr", "MSigDB gene sets")
  subcat <- if (is.na(subcategory)) NULL else subcategory
  ver  <- packageVersion("msigdbr")
  kegg <- !is.null(subcat) && grepl("^CP:KEGG", subcat)
  if (kegg && ver >= "10.0.0" && subcat == "CP:KEGG") subcat <- "CP:KEGG_LEGACY"
  if (kegg && ver <  "10.0.0" && subcat != "CP:KEGG") {
    message("msigdbr ", ver, " has a single KEGG collection: using 'CP:KEGG' instead of '", subcat, "'.")
    subcat <- "CP:KEGG"
  }
  db <- if (ver >= "10.0.0" && !kegg) "MM" else "HS"         # database actually queried
  gs <- tryCatch({
    if (ver >= "10.0.0" && kegg) {
      # human KEGG gene sets, genes converted to mouse orthologs (babelgene, installed with msigdbr)
      suppressMessages(msigdbr::msigdbr(db_species = "HS", species = "Mus musculus",
                                        collection = category, subcollection = subcat))
    } else if (ver >= "10.0.0") {
      # msigdbr 10+: native mouse collections are MH (hallmark) and M1-M8 (H -> MH, C2 -> M2)
      mouse_coll <- if (category == "H") "MH" else sub("^C", "M", category)
      msigdbr::msigdbr(db_species = "MM", species = "Mus musculus",
                       collection = mouse_coll, subcollection = subcat)
    } else {
      msigdbr::msigdbr(species = "Mus musculus", category = category, subcategory = subcat)
    }
  }, error = function(e) {
    msg <- conditionMessage(e)
    hint <- if (grepl("subcollection|subcategory", msg, ignore.case = TRUE))
      paste0(" '", subcat, "' is not in this MSigDB database",
             if (ver >= "10.0.0") paste0("; list the available ones with msigdbr::msigdbr_collections(db_species = \"",
                                         db, "\")"), ".")
    else if (ver >= "10.0.0" && ver < "26.0.0")
      " msigdbr 10.x needs the 'msigdbdf' package: install.packages('msigdbdf', repos = 'https://igordot.r-universe.dev')."
    else if (ver >= "26.0.0") " This msigdbr version downloads gene sets on first use: the server needs internet access."
    else ""
    stop("Could not load MSigDB gene sets (msigdbr ", ver, "): ", msg, hint, call. = FALSE)
  })
  unique(data.frame(term = gs$gs_name, gene = gs$gene_symbol))
}

# Shorten gene-set names so they fit on a plot axis:
#   "HALLMARK_TNFA_SIGNALING_VIA_NFKB"  -> "TNFA SIGNALING VIA NFKB"
#   "Apoptotic Process (GO:0006915)"    -> "Apoptotic Process"
# 1. drop the collection prefix (HALLMARK_, BIOCARTA_, GOBP_, ...; the plot title names it)
# 2. drop trailing IDs in brackets, replace "_" with spaces
# 3. wrap onto max_lines lines of `width` characters; cut with "..." only if still too long
shorten_term <- function(x, width = 40, max_lines = 2) {
  x <- sub("^(HALLMARK|BIOCARTA|REACTOME|KEGG_MEDICUS|KEGG|WP|PID|GOBP|GOMF|GOCC|HP)_", "", x)
  x <- sub("\\s*\\((GO|R-[A-Z]+|WP|HSA|MMU)?[:-]?[0-9A-Za-z:-]*\\)\\s*$", "", x)   # (GO:0006915), (R-HSA-123)
  x <- sub("\\s+(R-[A-Z]{3}-[0-9]+|WP[0-9]+)$", "", x)                              # trailing Reactome/WikiPathways IDs
  x <- trimws(gsub("_", " ", x))
  out <- vapply(x, function(term) {
    lines <- strwrap(term, width = width)
    if (length(lines) > max_lines) {
      lines <- lines[seq_len(max_lines)]
      lines[max_lines] <- paste0(substr(lines[max_lines], 1, width - 3), "...")
    }
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  # if two different names became identical after cutting, number them
  dup <- duplicated(out) & !duplicated(x)
  out[dup] <- paste0(out[dup], " (", seq_len(sum(dup)) + 1, ")")
  out
}

# enrichR sets its web addresses in .onAttach, i.e. only after library(enrichR).
# Called as enrichR::enrichr() (as here), they are never set and every query fails
# with "Must specify at least one of url or handle". Set them here instead of
# library(enrichR), whose attach step also pings the site and can time out.
# Options already set (e.g. after library(enrichR)) are left unchanged.
enrichr_set_options <- function() {
  defaults <- list(
    enrichR.base.address       = "https://maayanlab.cloud/Enrichr/",
    enrichR.sites.base.address = "https://maayanlab.cloud/",
    speedrichr.base.address    = "https://maayanlab.cloud/speedrichr/",
    enrichR.sites  = c("Enrichr", "FlyEnrichr", "WormEnrichr", "YeastEnrichr", "FishEnrichr", "OxEnrichr"),
    enrichR.live   = TRUE,
    enrichR.quiet  = TRUE,
    modEnrichR.use = TRUE)
  missing <- defaults[vapply(names(defaults), function(o) is.null(getOption(o)), logical(1))]
  if (length(missing)) options(missing)
  invisible(TRUE)
}

# Enrichr over-representation for several gene lists against one database.
# Returns a dot plot (ggplot; table in p$data) or NULL if nothing is enriched.
plot_enrichr_dotplot <- function(gene_lists, selected_groups = NULL, selected_dbs,
                                 top_n = 20, min_genes = 5, label_width = 40, label_lines = 2) {
  need_pkg("enrichR", "Enrichr analysis")
  enrichr_set_options()                       # web addresses (see enrichr_set_options)

  # 1. Filter for user-selected groups
  if (!is.null(selected_groups)) {
    gene_lists <- gene_lists[names(gene_lists) %in% selected_groups]
  }
  # Skip lists too short to test (Enrichr fails on empty lists)
  gene_lists <- gene_lists[sapply(gene_lists, length) >= min_genes]

  dbs <- selected_dbs # e.g. "GO_Biological_Process_2023", "KEGG_2019_Mouse", "MSigDB_Hallmark_2020"
  all_results <- data.frame()

  # 2. Run Enrichr for each group and combine results
  for (group_name in names(gene_lists)) {
    enriched <- tryCatch(enrichR::enrichr(gene_lists[[group_name]], dbs)[[1]],
      error = function(e) stop("Enrichr query failed for ", group_name, ": ", conditionMessage(e),
                               ". Enrichr is a web service: check the internet connection and the database name.",
                               call. = FALSE))
    if (is.null(enriched) || !is.data.frame(enriched))
      stop("Enrichr returned no table for ", group_name, " (database '", dbs,
           "' not found, or the Enrichr server is unreachable).", call. = FALSE)

    if (nrow(enriched) > 0) {
      # Use dplyr::select to keep only necessary columns
      temp_df <- enriched %>%
        dplyr::select(Term, Overlap, P.value, Adjusted.P.value, Combined.Score, Genes) %>%
        # Extract Gene Count from the "Overlap" string (e.g., "10/50" -> 10)
        mutate(Count = as.numeric(gsub("/.*", "", Overlap))) %>%
        mutate(Comparison = group_name) %>%
        # Keep the top_n terms for this group
        slice_min(order_by = P.value, n = top_n, with_ties = FALSE)

      all_results <- rbind(all_results, temp_df)
    }
  }

  if (nrow(all_results) == 0) return(NULL)        # NULL = nothing to plot

  # 3. Clean Term names: drop prefixes/IDs, wrap long names (see shorten_term)
  all_results$Term_full <- all_results$Term                    # keep the original name in the table
  all_results$Term <- shorten_term(all_results$Term, label_width, label_lines)

  # Keep comparisons in the order given
  all_results$Comparison <- factor(all_results$Comparison, levels = names(gene_lists))

  # 4. Create the Dotplot
  # X-axis: Comparison Group
  # Y-axis: Gene Sets
  # Size: Number of genes (Count)
  # Color: P-value
  ggplot(all_results, aes(x = Comparison, y = reorder(Term, -P.value))) +
    geom_point(aes(size = Count, color = P.value)) +
    scale_color_gradient(low = "red", high = "blue") + # Significant is red/low p-value
    theme_bw() +
    labs(title = selected_dbs,
         x = "Comparison Group",
         y = "Gene Set",
         size = "Gene Count",
         color = "P-value") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 8, lineheight = 0.85),
          panel.grid.major = element_line(linetype = "dotted", color = "gray80"))
}

# GSEA for one comparison (one table from deseq_list) and one gene-set table.
# Returns list(Table = data frame, gsea = gseaResult object for gseaplot2)
runGSEA <- function(datin, gene_set_table, rank_by = "stat", min_size = 15, max_size = 500) {
  need_pkg(c("clusterProfiler", "fgsea"), "GSEA")
  # Ranked vector: one value per gene, named by gene symbol, high to low
  my.dat <- datin[is.finite(datin[[rank_by]]), c("gene_id", rank_by)]
  v <- my.dat[[rank_by]]
  names(v) <- my.dat$gene_id
  vin <- sort(v, decreasing = TRUE)

  # Gene sets use gene symbols: stop with a clear message if nothing matches
  if (!any(names(vin) %in% gene_set_table$gene))
    stop("No genes match the gene sets. Gene IDs must be gene symbols ",
         "(convert Ensembl IDs when loading counts).")

  # GSEA settings. Argument names differ between clusterProfiler versions
  # (e.g. newer versions removed `by`), so only the ones this version accepts are passed.
  gsea_args <- list(geneList      = vin,
                    TERM2GENE     = gene_set_table,
                    exponent      = 1,
                    minGSSize     = min_size,
                    maxGSSize     = max_size,
                    pvalueCutoff  = 1,          # keep all; filter later
                    pAdjustMethod = "BH",
                    eps           = 0,          # compute very small p-values exactly
                    verbose       = FALSE,
                    seed          = FALSE,
                    by            = "fgsea")    # older versions: choose the fgsea method
  accepted <- names(formals(clusterProfiler::GSEA))
  dropped  <- setdiff(names(gsea_args), accepted)
  if (length(dropped)) message("clusterProfiler ", packageVersion("clusterProfiler"),
                               ": not using argument(s) ", paste(dropped, collapse = ", "))
  gsea_args <- gsea_args[names(gsea_args) %in% accepted]

  set.seed(123)                                  # reproducible permutation p-values
  gsea.sig <- do.call(clusterProfiler::GSEA, gsea_args)

  # Gene IDs are already symbols, so no ENTREZID conversion is needed
  list(Table = data.frame(gsea.sig), gsea = gsea.sig)
}

# Run GSEA for several comparisons; returns list(tables = stacked table, gsea = list per comparison)
run_gsea_all <- function(deseq_list, gene_set_table, rank_by = "stat", min_size = 15, max_size = 500) {
  res <- lapply(deseq_list, runGSEA, gene_set_table = gene_set_table,
                rank_by = rank_by, min_size = min_size, max_size = max_size)
  tab <- do.call(rbind, lapply(names(res), function(lab) cbind(Comparison = lab, res[[lab]]$Table)))
  rownames(tab) <- NULL
  list(table = tab, gsea = lapply(res, `[[`, "gsea"))
}

# Dot plot of top pathways across comparisons (NES > 0 = higher in numerator)
plot_gsea_dotplot <- function(gsea_table, comparison_order = NULL, top_n = 10, title = "",
                              label_width = 40, label_lines = 2) {
  if (is.null(gsea_table) || !nrow(gsea_table)) stop("No gene sets were tested (check the size limits).")
  top_terms <- gsea_table %>%
    group_by(Comparison) %>%
    slice_min(order_by = p.adjust, n = top_n, with_ties = FALSE) %>%
    pull(Description) %>% unique()
  d <- gsea_table[gsea_table$Description %in% top_terms, ]
  if (is.null(comparison_order)) comparison_order <- unique(d$Comparison)
  d$Comparison <- factor(d$Comparison, levels = comparison_order)
  d$Label <- shorten_term(d$Description, label_width, label_lines)   # short, wrapped names
  ggplot(d, aes(x = Comparison, y = reorder(Label, NES))) +
    geom_point(aes(size = -log10(p.adjust), color = NES)) +
    scale_color_gradient2(low = "#2e6fb5", mid = "white", high = "#c0392b", midpoint = 0) +
    theme_bw() +
    labs(title = title, x = "Comparison (NES > 0 = higher in numerator)", y = "Gene Set",
         size = "-log10 FDR", color = "NES") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 8, lineheight = 0.85),
          panel.grid.major = element_line(linetype = "dotted", color = "gray80"))
}

# Running-score (waterfall) plot for one gene set in one comparison; NULL if set not tested
plot_gsea_running <- function(gsea_obj, set_name, comparison_label = "") {
  need_pkg("enrichplot", "The GSEA running-score plot")
  ind <- which(gsea_obj@result$ID == set_name)
  if (length(ind) == 0) return(NULL)
  title <- sprintf("%s\n%s  (NES = %.2f, FDR = %.3g)", set_name, comparison_label,
                   gsea_obj@result$NES[ind], gsea_obj@result$p.adjust[ind])
  enrichplot::gseaplot2(gsea_obj, geneSetID = ind, title = title, base_size = plot_font_size())
}


# =============================================================================
# G. Saving figures
# =============================================================================

# Save ONE plot as PDF or TIFF. Opens a device, draws, closes it.
#   p: a plot object (ggplot, pheatmap, gseaplot2), or a function that draws a
#      base-graphics plot, e.g. function() plotDispEsts(dds)
# One plot per device: drawing several plots into one open pdf() device can
# lose pages when a notebook chunk is run interactively in RStudio.
save_plot <- function(p, file, width = 8, height = 6, format = "pdf") {
  f <- paste0(file, ".", format)
  if (format == "tiff") {
    tiff(f, width = width, height = height, units = "in", res = 300, compression = "lzw")
  } else {
    pdf(f, width = width, height = height)
  }
  on.exit(dev.off())                       # always close the device, even if drawing fails
  if (is.function(p)) p() else print(p)
  invisible(f)
}

# Save a named list of plots, one file each: <folder>/<prefix><name>.<format>
# If combine_file is given (PDF only, needs the qpdf package), the pages are
# also merged into one multi-page PDF. Returns the file paths.
save_plots <- function(plots, folder, prefix = "", width = 8, height = 6, format = "pdf",
                       combine_file = NULL) {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  plots <- Filter(Negate(is.null), plots)
  files <- vapply(names(plots), function(nm)
    save_plot(plots[[nm]], file.path(folder, paste0(prefix, nm)), width, height, format),
    character(1))
  if (!is.null(combine_file) && format == "pdf") {
    if (requireNamespace("qpdf", quietly = TRUE)) {
      qpdf::pdf_combine(files, output = combine_file)
    } else {
      message("Install the 'qpdf' package to also get the combined file ", basename(combine_file))
    }
  }
  invisible(files)
}

# Height (inches) for a dot plot: n_terms on the y-axis, each up to n_lines lines
dotplot_height <- function(n_terms, n_lines = 1) max(5, 2 + n_terms * (0.12 + 0.11 * n_lines))

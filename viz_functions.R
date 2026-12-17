# =============================================================================
# viz_functions.R — exploratory plots for expression, fold change or custom data
#
# Used by:  deg_analysis.Rmd  (steps 14-20)
#           app.R             (tab "7. Explore")
# Source functions.R first (it loads DESeq2, edgeR, ggplot2, pheatmap, dplyr
# and defines need_pkg(); optional packages are declared there for deployment).
#
# Every plotting function takes a plain numeric MATRIX (rows = genes,
# columns = samples, comparisons or anything else), so the same function works
# for counts, TPM, VST, log2 fold changes or an uploaded custom table.
#
# Sections
#   H. Data matrices (expression types, TPM/FPKM, log2FC, custom tables)
#   I. Genes: parse, match, select, label, classify
#   J. Box / violin plot
#   K. PCA
#   L. Line chart
#   M. Correlation (samples and genes)
#   N. Heatmap
# =============================================================================


# =============================================================================
# H. Data matrices
# =============================================================================

# Gene lengths (bp) from a featureCounts file: 3rd column ("Length").
# All files in a run share the same annotation, so the first file is enough.
# Returns a named numeric vector (names = gene IDs as in the file).
read_featurecounts_lengths <- function(path, pattern = "\\.tabular$") {
  f <- list.files(path = path, pattern = pattern, full.names = TRUE)[1]
  if (is.na(f)) stop("No files matching '", pattern, "' in ", path)
  x <- read.delim(f, header = TRUE)
  if (ncol(x) < 3) stop("No gene length column (3rd column) in ", basename(f),
                        ". Re-run featureCounts with the gene length output, or give a length table.")
  setNames(as.numeric(x[[3]]), as.character(x[[1]]))
}

# Gene lengths from a table: column 1 = gene, column "Length" (or column 2) = length.
# Also works on a full featureCounts table (Geneid Chr Start End Strand Length ...).
read_gene_lengths <- function(file) {
  sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
  x <- read.table(file, header = TRUE, sep = sep, check.names = FALSE,
                  stringsAsFactors = FALSE, comment.char = "#", quote = "\"")
  len_col <- if ("Length" %in% names(x)) "Length" else names(x)[2]
  setNames(as.numeric(x[[len_col]]), as.character(x[[1]]))
}

# Several IDs mapped to one gene name: keep the LONGEST length.
# (annotate_counts() sums their counts; the longest length is a simple,
#  conservative approximation for TPM/FPKM of the combined gene.)
collapse_lengths <- function(lengths, genes) {
  ok <- !is.na(genes) & !is.na(lengths)
  out <- tapply(lengths[ok], genes[ok], max)
  setNames(as.numeric(out), names(out))
}

# Ensembl-ID lengths -> gene-symbol lengths, same filtering as annotate_counts()
annotate_lengths <- function(lengths, orgdb, keep_protein_coding = TRUE) {
  need_pkg("AnnotationDbi", "Ensembl ID -> gene symbol conversion of gene lengths")
  ensembl_ids <- sub("\\..*", "", names(lengths))
  symbol   <- AnnotationDbi::mapIds(orgdb, keys = ensembl_ids, keytype = "ENSEMBL",
                                    column = "SYMBOL",   multiVals = "first")
  genetype <- AnnotationDbi::mapIds(orgdb, keys = ensembl_ids, keytype = "ENSEMBL",
                                    column = "GENETYPE", multiVals = "first")
  if (keep_protein_coding) {
    keep <- !is.na(symbol) & genetype %in% "protein-coding"
  } else {
    keep <- rep(TRUE, length(symbol))
    symbol[is.na(symbol)] <- ensembl_ids[is.na(symbol)]
  }
  collapse_lengths(lengths[keep], symbol[keep])
}

# Lengths for the genes of a count matrix; genes without a length are dropped (with a message)
match_lengths <- function(cts, lengths) {
  if (is.null(lengths)) stop("Gene lengths are needed for TPM/FPKM (none loaded).")
  len <- lengths[rownames(cts)]
  ok  <- !is.na(len) & len > 0
  if (!any(ok)) stop("No gene names in the count table match the gene-length table.")
  if (any(!ok)) message(sum(!ok), " genes without a gene length were dropped for TPM/FPKM.")
  list(cts = cts[ok, , drop = FALSE], len = len[ok])
}

# FPKM = reads per kilobase of gene per million reads in the library
calc_fpkm <- function(cts, lengths) {
  lib <- colSums(cts)                          # library size = all genes in the table
  m   <- match_lengths(cts, lengths)
  sweep(m$cts / (m$len / 1e3), 2, lib / 1e6, "/")
}

# TPM = length-normalized reads, rescaled so each sample sums to 1e6
calc_tpm <- function(cts, lengths) {
  m   <- match_lengths(cts, lengths)
  rpk <- m$cts / (m$len / 1e3)
  sweep(rpk, 2, colSums(rpk) / 1e6, "/")
}

# Expression types offered for plotting (name = label shown to the user)
expression_types <- c("Read count (raw)"                = "counts",
                      "Normalized count (DESeq2)"       = "normalized",
                      "VST (DESeq2, log2 scale)"        = "vst",
                      "log2 CPM (edgeR TMM)"            = "log2cpm",
                      "TPM"                             = "tpm",
                      "FPKM"                            = "fpkm")

# One expression matrix for plotting (genes x samples).
#   type:   one of expression_types
#   dds/vsd: from run_deseq2()/make_vst(); computed here (blind) when NULL
#   lengths: named gene lengths (for TPM/FPKM)
#   log2:   add log2(x + 1) for linear types (counts, normalized, TPM, FPKM)
# The y-axis label is stored in attr(, "label").
get_expression_matrix <- function(cts, type = "vst", dds = NULL, vsd = NULL,
                                  lengths = NULL, log2 = FALSE) {
  cts <- as.matrix(cts)
  m <- switch(type,
    counts     = cts,
    normalized = {
      if (!is.null(dds)) counts(dds, normalized = TRUE)
      else sweep(cts, 2, DESeq2::estimateSizeFactorsForMatrix(cts), "/")
    },
    vst = {
      if (!is.null(vsd)) assay(vsd)
      else {
        x <- cts[rowSums(cts) > 0, , drop = FALSE]
        storage.mode(x) <- "integer"
        if (nrow(x) >= 1000) DESeq2::vst(x, blind = TRUE)
        else DESeq2::varianceStabilizingTransformation(x, blind = TRUE)
      }
    },
    log2cpm = cpm(calcNormFactors(DGEList(counts = cts)), log = TRUE, prior.count = 2),
    tpm     = calc_tpm(cts, lengths),
    fpkm    = calc_fpkm(cts, lengths),
    stop("Unknown expression type: ", type))

  label <- c(counts = "Read count", normalized = "Normalized count", vst = "VST (log2 scale)",
             log2cpm = "log2 CPM", tpm = "TPM", fpkm = "FPKM")[[type]]
  if (log2 && type %in% c("counts", "normalized", "tpm", "fpkm")) {
    m <- log2(m + 1)
    label <- paste0("log2(", label, " + 1)")
  }
  m <- as.matrix(m)
  attr(m, "label") <- label
  m
}

# All expression types at once (types that cannot be made, e.g. TPM without
# lengths, are skipped with a message). Returns a named list of matrices.
make_expression_list <- function(cts, dds = NULL, vsd = NULL, lengths = NULL,
                                 types = expression_types) {
  out <- list()
  for (tp in types) {
    m <- tryCatch(get_expression_matrix(cts, tp, dds, vsd, lengths),
                  error = function(e) { message("Skipping ", tp, ": ", conditionMessage(e)); NULL })
    if (!is.null(m)) out[[tp]] <- m
  }
  out
}

# log2 fold changes (or another column) of all comparisons: genes x comparisons.
#   value: "log2FC_shrunk" (stable, recommended), "log2FC" or "stat"
make_fc_matrix <- function(deseq_list, value = "log2FC_shrunk", comparisons = names(deseq_list)) {
  genes <- unique(unlist(lapply(deseq_list[comparisons], `[[`, "gene_id")))
  m <- sapply(deseq_list[comparisons], function(d) d[[value]][match(genes, d$gene_id)])
  m <- matrix(m, nrow = length(genes), dimnames = list(genes, comparisons))
  attr(m, "label") <- c(log2FC_shrunk = "log2FC (shrunken)", log2FC = "log2FC",
                        stat = "Wald statistic")[[value]]
  m
}

# Matching FDR matrix (genes x comparisons), e.g. to mark significant cells on a heatmap
make_padj_matrix <- function(deseq_list, comparisons = names(deseq_list), genes = NULL) {
  if (is.null(genes)) genes <- unique(unlist(lapply(deseq_list[comparisons], `[[`, "gene_id")))
  m <- sapply(deseq_list[comparisons], function(d) d$padj[match(genes, d$gene_id)])
  matrix(m, nrow = length(genes), dimnames = list(genes, comparisons))
}

# Custom table: column 1 = gene (or any row ID), other columns = numeric values
# (samples, time points, proteins, ...). Repeated IDs are averaged.
read_custom_table <- function(file) {
  sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
  x <- read.table(file, header = TRUE, sep = sep, check.names = FALSE,
                  stringsAsFactors = FALSE, comment.char = "", quote = "\"")
  ids <- as.character(x[[1]])
  num <- vapply(x[-1], function(v) is.numeric(v) || all(is.na(v) | grepl("^[-+0-9.eE,]+$", v)), logical(1))
  if (!any(num)) stop("No numeric columns in ", basename(file))
  if (any(!num)) message("Non-numeric columns ignored: ", paste(names(x)[-1][!num], collapse = ", "))
  m <- sapply(x[-1][num], function(v) as.numeric(gsub(",", "", v)))
  m <- matrix(m, nrow = length(ids), dimnames = list(ids, names(x)[-1][num]))
  if (anyDuplicated(ids)) {
    r <- rowsum(m, ids, na.rm = TRUE)
    m <- r / as.vector(table(ids)[rownames(r)])
  }
  attr(m, "label") <- "Value"
  m
}

# Long table (gene, column, value, group) from a matrix and optional metadata.
# group = metadata column group_col if the matrix columns are samples, else the column name.
matrix_to_long <- function(mat, genes = rownames(mat), meta = NULL, group_col = NULL) {
  x <- mat[genes, , drop = FALSE]
  d <- data.frame(gene   = rep(rownames(x), times = ncol(x)),
                  column = rep(colnames(x), each = nrow(x)),
                  value  = as.vector(x), stringsAsFactors = FALSE)
  has_groups <- !is.null(meta) && !is.null(group_col) && group_col %in% names(meta) &&
                all(colnames(x) %in% rownames(meta))
  d$group <- if (has_groups) as.character(meta[d$column, group_col]) else d$column
  attr(d, "has_groups") <- has_groups
  d
}

# Order of groups on an x-axis: `order` first (if given), then the rest as factor levels
group_levels <- function(groups, order = NULL, meta = NULL, group_col = NULL) {
  present <- unique(as.character(groups))
  if (!is.null(order) && length(order)) return(c(intersect(order, present), setdiff(present, order)))
  if (!is.null(meta) && !is.null(group_col) && is.factor(meta[[group_col]]))
    return(intersect(levels(meta[[group_col]]), present))
  present
}

# Sample (column) order: grouped by group_levels, then by name within a group
column_order <- function(mat, meta = NULL, group_col = NULL, group_order = NULL) {
  cols <- colnames(mat)
  if (is.null(meta) || is.null(group_col) || !all(cols %in% rownames(meta))) return(cols)
  g   <- as.character(meta[cols, group_col])
  lev <- group_levels(g, group_order, meta, group_col)
  num <- suppressWarnings(as.numeric(gsub("\\D", "", cols)))    # natural order: G2 before G10
  cols[order(match(g, lev), num, cols)]
}


# =============================================================================
# I. Genes
# =============================================================================

# Split pasted text into gene names (commas, semicolons, spaces, tabs, new lines)
parse_genes <- function(text) {
  if (is.null(text) || !nzchar(trimws(text))) return(character(0))
  g <- trimws(unlist(strsplit(text, "[,;[:space:]]+")))
  unique(g[nzchar(g)])
}

# Match gene names to the rows of a matrix, ignoring case (gapdh -> Gapdh).
# Returns the matched row names (in the order given); unmatched names give a message.
match_genes <- function(genes, available, quiet = FALSE) {
  idx   <- match(toupper(genes), toupper(available))
  found <- available[idx[!is.na(idx)]]
  if (!quiet && anyNA(idx))
    message("Not found (", sum(is.na(idx)), "): ", paste(head(genes[is.na(idx)], 20), collapse = ", "),
            if (sum(is.na(idx)) > 20) " ...")
  unique(found)
}

# Most variable genes (by row variance; give a log-scale matrix, e.g. VST)
top_variable_genes <- function(mat, n = 500) {
  v <- apply(mat, 1, var, na.rm = TRUE)
  v <- v[is.finite(v) & v > 0]
  names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
}

# Top DE genes of one DESeq2 table (already sorted by padj), optionally up/down only
top_de_genes <- function(df, n = 50, fdr_cutoff = 0.05, lfc_cutoff = 0, direction = "both") {
  de <- is_de(df$log2FC, df$padj, fdr_cutoff, lfc_cutoff)
  if (direction == "up")   de <- de & df$log2FC > 0
  if (direction == "down") de <- de & df$log2FC < 0
  head(df$gene_id[de], n)
}

# Genes to plot: the given genes (matched to the matrix), or else the n_top most variable
pick_genes <- function(mat, genes = NULL, n_top = 500) {
  if (length(genes)) {
    g <- match_genes(genes, rownames(mat))
    if (!length(g)) stop("None of the selected genes are in this data.")
    return(g)
  }
  top_variable_genes(mat, n_top)
}

# Row labels "Gene symbol/ID": "symbol", "ensembl" or "both" (needs an OrgDb, e.g. org.Mm.eg.db)
gene_labels <- function(genes, style = "symbol", orgdb = NULL) {
  if (style == "symbol" || is.null(orgdb)) return(setNames(genes, genes))
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    message("AnnotationDbi not installed: showing gene symbols.")
    return(setNames(genes, genes))
  }
  ens <- suppressMessages(AnnotationDbi::mapIds(orgdb, keys = genes, keytype = "SYMBOL",
                                                column = "ENSEMBL", multiVals = "first"))
  ens[is.na(ens)] <- genes[is.na(ens)]
  lab <- if (style == "ensembl") ens else paste0(genes, " (", ens, ")")
  setNames(as.character(lab), genes)
}

# Row annotation: DE status of each gene in one or more comparisons (Up / Down / NS)
#   Up = higher in the numerator of that comparison
de_status_annotation <- function(genes, deseq_list, comparisons = names(deseq_list),
                                 fdr_cutoff = 0.05, lfc_cutoff = 1) {
  out <- data.frame(row.names = genes)
  for (lab in comparisons) {
    d  <- deseq_list[[lab]][match(genes, deseq_list[[lab]]$gene_id), ]
    de <- is_de(d$log2FC, d$padj, fdr_cutoff, lfc_cutoff)
    out[[lab]] <- factor(ifelse(!de, "NS", ifelse(d$log2FC > 0, "Up", "Down")), levels = c("Up", "Down", "NS"))
  }
  out
}

# Row annotation: membership in gene sets (a term/gene table from get_msigdb()).
# One column per set ("yes"/"no"), short names via shorten_term().
gene_set_annotation <- function(genes, gene_set_table, terms) {
  out <- data.frame(row.names = genes)
  for (tm in terms) {
    members <- toupper(gene_set_table$gene[gene_set_table$term == tm])
    out[[shorten_term(tm, 30, 1)]] <- factor(ifelse(toupper(genes) %in% members, "yes", "no"),
                                             levels = c("yes", "no"))
  }
  out
}

# Row annotation from a user table: column 1 = gene, other columns = classes
# (e.g. pathway, cell type, cluster). Genes not in the table get NA.
read_gene_annotation <- function(file) {
  sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
  x <- read.table(file, header = TRUE, sep = sep, check.names = FALSE,
                  stringsAsFactors = FALSE, quote = "\"", comment.char = "")
  x <- x[!duplicated(x[[1]]), , drop = FALSE]
  rownames(x) <- x[[1]]
  x[-1]
}

# Column annotation for a log2FC matrix: numerator and denominator of each comparison
comparison_annotation <- function(comparisons) {
  data.frame(numerator = comparisons$num, denominator = comparisons$den,
             row.names = comparisons$label)
}

# Keep annotation rows for these IDs (case-insensitive), in this order
align_annotation <- function(annot, ids) {
  if (is.null(annot) || !ncol(annot)) return(NULL)
  idx <- match(toupper(ids), toupper(rownames(annot)))
  out <- annot[idx, , drop = FALSE]
  rownames(out) <- ids
  out[] <- lapply(out, function(v) if (is.character(v)) factor(v) else v)
  empty <- vapply(out, function(v) all(is.na(v)), logical(1))     # pheatmap fails on all-NA columns
  if (any(empty)) message("Annotation left out (no values for these genes/samples): ",
                          paste(names(out)[empty], collapse = ", "))
  out <- out[, !empty, drop = FALSE]
  if (ncol(out)) out else NULL
}

# Fixed colours for the standard row annotations, so every column reads the same:
# DE status Up/Down/NS and gene-set membership yes/no. Other columns: pheatmap defaults.
annotation_colors_for <- function(...) {
  fixed <- list(c(Up = "#c0392b", Down = "#2e6fb5", NS = "grey85"), c(yes = "#3d3d3d", no = "grey92"))
  out <- list()
  for (a in list(...)) for (nm in names(a)) {
    lev <- if (is.factor(a[[nm]])) levels(a[[nm]]) else unique(na.omit(a[[nm]]))
    for (f in fixed) if (length(lev) && all(lev %in% names(f))) out[[nm]] <- f[lev]
  }
  if (length(out)) out else NA
}


# =============================================================================
# J. Box / violin plot
# =============================================================================

# y axis that starts at 0 (box/violin and line charts).
#   Values never negative (expression): the axis starts exactly at 0.
#   Values with negatives (log2FC, z-scores): 0 is always on the axis, but negative
#   values are kept, because cutting at 0 would hide down-regulated genes.
y_axis_from_zero <- function(values, log_y = FALSE) {
  trans <- if (log_y) "log1p" else "identity"
  if (min(values, na.rm = TRUE) >= 0) {
    scale_y_continuous(trans = trans, limits = c(0, NA), expand = expansion(mult = c(0, 0.05)),
                       oob = scales::oob_keep)        # keep error bars below 0 (drawn, clipped at 0)
  } else {
    list(scale_y_continuous(trans = trans), expand_limits(y = 0))
  }
}

# Box or violin plot.
#   mode = "gene":   one panel per gene, x = sample group, one point per sample
#                    (needs metadata; for expression or custom sample-level data)
#   mode = "column": x = each column (sample / comparison), y = values of the
#                    selected genes (e.g. a pathway's log2FC in every comparison)
#   mode = "auto":   "gene" when sample groups are known and <= 30 genes, else "column"
plot_box <- function(mat, genes = NULL, meta = NULL, group_col = NULL, type = "box",
                     mode = "auto", group_order = NULL, points = TRUE, log_y = FALSE,
                     ylab = attr(mat, "label"), title = NULL, ncol = NULL, n_top = 500) {
  genes <- pick_genes(mat, genes, n_top)
  d <- matrix_to_long(mat, genes, meta, group_col)
  has_groups <- attr(d, "has_groups")
  if (mode == "auto") mode <- if (has_groups && length(genes) <= 30) "gene" else "column"
  if (mode == "gene" && !has_groups) mode <- "column"
  d <- d[is.finite(d$value), ]
  if (is.null(ylab)) ylab <- "Value"

  geom <- if (type == "violin") {
    list(geom_violin(scale = "width", trim = TRUE, alpha = 0.5, colour = "grey30"),
         geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, colour = "grey30"))
  } else {
    list(geom_boxplot(alpha = 0.6, outlier.shape = if (points) NA else 19, colour = "grey30"))
  }

  if (mode == "gene") {
    d$group <- factor(d$group, levels = group_levels(d$group, group_order, meta, group_col))
    d$gene  <- factor(d$gene, levels = genes)
    p <- ggplot(d, aes(group, value, fill = group)) + geom +
      facet_wrap(~ gene, scales = "free_y", ncol = ncol) +
      labs(x = NULL, y = ylab, fill = group_col)
    if (points) p <- p + geom_jitter(width = 0.15, height = 0, size = 1.3, alpha = 0.8, show.legend = FALSE)
  } else {
    d$column <- factor(d$column, levels = column_order(mat, meta, group_col, group_order))
    if (has_groups) d$group <- factor(d$group, levels = group_levels(d$group, group_order, meta, group_col))
    p <- ggplot(d, aes(column, value, fill = group)) + geom +
      labs(x = NULL, y = ylab, fill = if (has_groups) group_col else NULL,
           subtitle = paste(length(genes), "genes"))
    if (!has_groups) p <- p + guides(fill = "none")
    if (points && length(genes) <= 200)
      p <- p + geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.5, show.legend = FALSE)
    if (!has_groups) p <- p + geom_hline(yintercept = 0, linetype = 2, colour = "grey50")
  }
  p <- p + y_axis_from_zero(d$value, log_y)
  p + theme_bw() + labs(title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "italic"))
}


# =============================================================================
# K. PCA
# =============================================================================

# PCA of samples (columns) using the selected genes or the n_top most variable.
#   scale = TRUE gives every gene equal weight (use for data on different scales).
# Returns list(pca = prcomp, scores, var_explained (%), loadings, contrib (%), genes)
#   contrib[g, k] = % of PC k's variance coming from gene g (sums to 100 per PC)
run_pca <- function(mat, genes = NULL, n_top = 500, center = TRUE, scale = FALSE) {
  genes <- pick_genes(mat, genes, n_top)
  x <- mat[genes, , drop = FALSE]
  x <- x[apply(x, 1, function(v) all(is.finite(v)) && var(v) > 0), , drop = FALSE]
  if (nrow(x) < 2) stop("Need at least 2 genes with variable, non-missing values for PCA.")
  if (ncol(x) < 3) stop("Need at least 3 samples/columns for PCA.")
  p  <- prcomp(t(x), center = center, scale. = scale)
  ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  names(ve) <- colnames(p$x)
  list(pca = p, scores = data.frame(sample = rownames(p$x), p$x, check.names = FALSE),
       var_explained = ve, loadings = p$rotation, contrib = 100 * p$rotation^2,
       genes = rownames(x))
}

# Score plot: samples on two PCs, coloured by group
plot_pca_scores <- function(pc, meta = NULL, group_col = NULL, pcs = c(1, 2), label = FALSE,
                            ellipse = FALSE, shape_col = NULL, title = "PCA") {
  d  <- pc$scores
  xs <- paste0("PC", pcs[1]); ys <- paste0("PC", pcs[2])
  has_groups <- !is.null(meta) && !is.null(group_col) && all(d$sample %in% rownames(meta))
  d$group <- if (has_groups) meta[d$sample, group_col] else "all"
  d$shape <- if (!is.null(shape_col) && has_groups) factor(meta[d$sample, shape_col]) else NA
  p <- ggplot(d, aes(.data[[xs]], .data[[ys]], colour = group)) +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85")
  if (ellipse && has_groups)
    p <- p + stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.1, level = 0.95,
                          show.legend = FALSE)
  p <- p + (if (!is.null(shape_col) && has_groups) geom_point(aes(shape = shape), size = 3)
            else geom_point(size = 3))
  if (label) {
    p <- p + if (requireNamespace("ggrepel", quietly = TRUE))
      ggrepel::geom_text_repel(aes(label = sample), size = 3, show.legend = FALSE)
    else geom_text(aes(label = sample), size = 3, vjust = -0.8, show.legend = FALSE)
  }
  p + theme_bw() +
    labs(title = title, subtitle = paste(length(pc$genes), "genes"),
         x = sprintf("%s (%.1f%%)", xs, pc$var_explained[xs]),
         y = sprintf("%s (%.1f%%)", ys, pc$var_explained[ys]),
         colour = if (has_groups) group_col else NULL, shape = shape_col)
}

# Scree plot: % variance per PC (bars) and cumulative % (line)
plot_pca_scree <- function(pc, n = 10) {
  n <- min(n, length(pc$var_explained))
  d <- data.frame(PC = factor(names(pc$var_explained)[1:n], levels = names(pc$var_explained)[1:n]),
                  pct = pc$var_explained[1:n])
  d$cum <- cumsum(d$pct)
  ggplot(d, aes(PC, pct)) + geom_col(fill = "#2e6fb5") +
    geom_line(aes(y = cum, group = 1), colour = "#c0392b") + geom_point(aes(y = cum), colour = "#c0392b") +
    geom_text(aes(label = sprintf("%.1f", pct)), vjust = -0.4, size = 3) +
    theme_bw() + labs(title = "Variance explained", x = NULL,
                      y = "% variance (bars); cumulative % (red)")
}

# Genes contributing most to one PC (bar = % contribution, colour = loading sign)
plot_pca_contrib <- function(pc, pc_n = 1, n = 20) {
  k   <- paste0("PC", pc_n)
  top <- head(order(pc$contrib[, k], decreasing = TRUE), n)
  d <- data.frame(gene = rownames(pc$contrib)[top], contrib = pc$contrib[top, k],
                  direction = ifelse(pc$loadings[top, k] > 0, paste("positive", k), paste("negative", k)))
  ggplot(d, aes(reorder(gene, contrib), contrib, fill = direction)) + geom_col() + coord_flip() +
    geom_hline(yintercept = 100 / nrow(pc$contrib), linetype = 2, colour = "grey40") +  # expected if all equal
    scale_fill_manual(values = setNames(c("#c0392b", "#2e6fb5"), paste(c("positive", "negative"), k))) +
    theme_bw() + theme(axis.text.y = element_text(face = "italic")) +
    labs(title = paste("Top", n, "genes contributing to", k), x = NULL,
         y = paste0("% contribution to ", k, " (dashed = average)"), fill = "Loading")
}

# Loadings plot (genes on two PCs); the top contributing genes are labelled
plot_pca_loadings <- function(pc, pcs = c(1, 2), n_label = 15) {
  xs <- paste0("PC", pcs[1]); ys <- paste0("PC", pcs[2])
  d  <- data.frame(gene = rownames(pc$loadings), x = pc$loadings[, xs], y = pc$loadings[, ys])
  d$contrib <- pc$contrib[, xs] * pc$var_explained[xs] + pc$contrib[, ys] * pc$var_explained[ys]
  top <- head(d[order(d$contrib, decreasing = TRUE), ], n_label)
  p <- ggplot(d, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(colour = "grey60", size = 0.8, alpha = 0.6) +
    geom_point(data = top, colour = "#c0392b", size = 1.5)
  p <- p + if (requireNamespace("ggrepel", quietly = TRUE))
    ggrepel::geom_text_repel(data = top, aes(label = gene), size = 3, fontface = "italic")
  else geom_text(data = top, aes(label = gene), size = 3, vjust = -0.6, fontface = "italic")
  p + theme_bw() + labs(title = "Gene loadings", x = paste(xs, "loading"), y = paste(ys, "loading"))
}

# Table: top genes per PC with loading and % contribution
pca_top_features <- function(pc, pcs = 1:3, n = 20) {
  pcs <- pcs[pcs <= ncol(pc$loadings)]
  do.call(rbind, lapply(pcs, function(k) {
    nm  <- paste0("PC", k)
    top <- head(order(pc$contrib[, nm], decreasing = TRUE), n)
    data.frame(PC = nm, rank = seq_along(top), gene = rownames(pc$contrib)[top],
               loading = signif(pc$loadings[top, nm], 4),
               contribution_pct = signif(pc$contrib[top, nm], 4),
               PC_variance_pct = round(pc$var_explained[[nm]], 2), row.names = NULL)
  }))
}


# =============================================================================
# L. Line chart
# =============================================================================

# Line chart, one line per gene.
#   summarise = "mean"/"median": x = sample group (needs metadata), error bars = SE or SD
#   summarise = "none":          x = each column (sample / comparison / time point)
#   scale_rows = TRUE: z-score each gene, so genes with different levels can share an axis
#   facet = TRUE: one panel per gene
plot_lines <- function(mat, genes, meta = NULL, group_col = NULL, summarise = "mean",
                       error = "se", group_order = NULL, scale_rows = FALSE, facet = FALSE,
                       log_y = FALSE, ylab = attr(mat, "label"), title = NULL, ncol = NULL) {
  genes <- match_genes(genes, rownames(mat))
  if (!length(genes)) stop("Select at least one gene for the line chart.")
  x <- mat[genes, , drop = FALSE]
  if (scale_rows) {
    x <- t(scale(t(x)))
    ylab <- paste0("z-score (", if (is.null(ylab)) "value" else ylab, ")")
  }
  if (is.null(ylab)) ylab <- "Value"
  d <- matrix_to_long(x, genes, meta, group_col)
  d <- d[is.finite(d$value), ]
  if (summarise != "none" && !attr(d, "has_groups")) summarise <- "none"   # nothing to group by

  if (summarise == "none") {
    d$x <- factor(d$column, levels = column_order(x, meta, group_col, group_order))
    d$lo <- d$hi <- NA
    xlab <- NULL
  } else {
    fun <- if (summarise == "median") median else mean
    d <- d %>% group_by(gene, group) %>%
      summarise(n = n(), sd = sd(value), value = fun(value), .groups = "drop")
    spread <- if (error == "sd") d$sd else if (error == "se") d$sd / sqrt(d$n) else NA
    d$lo <- d$value - spread; d$hi <- d$value + spread
    d$x <- factor(d$group, levels = group_levels(d$group, group_order, meta, group_col))
    xlab <- group_col
    ylab <- paste0(ylab, " (", summarise, if (error != "none") paste0(" ± ", toupper(error)), ")")
  }
  d$gene <- factor(d$gene, levels = genes)

  dodge <- position_dodge(width = if (summarise != "none" && !facet) 0.25 else 0)
  p <- ggplot(d, aes(x, value, colour = gene, group = gene)) +
    geom_line(linewidth = 0.8, position = dodge) + geom_point(size = 2, position = dodge)
  if (summarise != "none" && error != "none")
    p <- p + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, na.rm = TRUE, position = dodge)
  if (facet) p <- p + facet_wrap(~ gene, scales = if (scale_rows) "fixed" else "free_y", ncol = ncol) +
    guides(colour = "none")
  p <- p + y_axis_from_zero(d$value, log_y)
  p + theme_bw() + labs(title = title, x = xlab, y = ylab, colour = "Gene") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.text = element_text(face = "italic"), strip.text = element_text(face = "italic"))
}


# =============================================================================
# M. Correlation
# =============================================================================

# Correlation matrix between samples (by = "sample") or between genes (by = "gene")
#   method: "pearson" or "spearman"
#   log2:   use log2(x + 1) first (recommended for read counts / TPM with Pearson,
#           otherwise a few very highly expressed genes dominate)
cor_matrix <- function(mat, genes = NULL, by = "sample", method = "pearson",
                       log2 = FALSE, n_top = 1000) {
  genes <- pick_genes(mat, genes, n_top)
  x <- mat[genes, , drop = FALSE]
  if (log2) x <- log2(pmax(x, 0) + 1)
  if (by == "gene") {
    keep <- apply(x, 1, function(v) sum(is.finite(v)) > 2 && sd(v, na.rm = TRUE) > 0)
    if (any(!keep)) message("Constant genes left out of the correlation: ",
                            paste(rownames(x)[!keep], collapse = ", "))
    x <- x[keep, , drop = FALSE]
    if (nrow(x) < 2) stop("Need at least 2 genes that vary across samples.")
    cm <- cor(t(x), method = method, use = "pairwise.complete.obs")
  } else {
    x <- x[apply(x, 1, function(v) all(is.finite(v))), , drop = FALSE]
    cm <- cor(x, method = method)
  }
  attr(cm, "n") <- if (by == "gene") ncol(x) else nrow(x)    # observations behind each r
  attr(cm, "method") <- method
  cm
}

# Pairwise table for a correlation matrix: r, p-value (t-test on r) and BH FDR.
# For Spearman the p-value uses the same t approximation (fine for n > ~10).
cor_pairs_table <- function(cm) {
  n  <- attr(cm, "n")
  ut <- which(upper.tri(cm), arr.ind = TRUE)
  r  <- cm[ut]
  t  <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12))
  p  <- 2 * pt(-abs(t), df = n - 2)
  d  <- data.frame(item1 = rownames(cm)[ut[, 1]], item2 = colnames(cm)[ut[, 2]],
                   r = round(r, 4), pvalue = signif(p, 4), padj = signif(p.adjust(p, "BH"), 4))
  d[order(-abs(d$r)), ]
}

# Correlation heatmap (pheatmap object; print() to draw)
#   limits: colour range; NULL = c(-1, 1) if any r < 0, else c(min r, 1)
plot_cor_heatmap <- function(cm, annotation = NULL, title = "", display_numbers = FALSE,
                             cluster = TRUE, limits = NULL, fontsize = 8, labels = NULL) {
  if (is.null(limits)) limits <- if (min(cm, na.rm = TRUE) < 0) c(-1, 1) else c(floor(min(cm, na.rm = TRUE) * 100) / 100, 1)
  breaks <- seq(limits[1], limits[2], length.out = 101)
  cols <- if (limits[1] < 0) colorRampPalette(c("#2e6fb5", "white", "#c0392b"))(100)
          else colorRampPalette(c("white", "#fdd49e", "#ef6548", "#990000"))(100)
  cm_plot <- cm
  cm_plot[is.na(cm_plot)] <- 0                       # clustering cannot handle NA
  annotation <- align_annotation(annotation, rownames(cm))
  pheatmap(cm_plot, color = cols, breaks = breaks, annotation_colors = annotation_colors_for(annotation),
           cluster_rows = cluster && nrow(cm) > 2, cluster_cols = cluster && nrow(cm) > 2,
           clustering_distance_rows = "correlation", clustering_distance_cols = "correlation",
           annotation_col = annotation, annotation_row = annotation,
           display_numbers = display_numbers, number_format = "%.2f", fontsize_number = fontsize * 0.8,
           fontsize = fontsize,
           labels_row = if (!is.null(labels)) labels[rownames(cm)] else NULL,
           labels_col = if (!is.null(labels)) labels[colnames(cm)] else NULL,
           main = title, silent = TRUE)
}

# Sample correlation heatmap from read counts (or any matrix) of selected genes
plot_sample_correlation <- function(mat, meta = NULL, annot_cols = NULL, genes = NULL, n_top = 1000,
                                    method = "pearson", log2 = TRUE, display_numbers = FALSE,
                                    cluster = TRUE, title = NULL) {
  cm <- cor_matrix(mat, genes, by = "sample", method = method, log2 = log2, n_top = n_top)
  annot <- if (!is.null(meta) && length(annot_cols)) meta[, annot_cols, drop = FALSE] else NULL
  if (is.null(title)) title <- sprintf("Sample correlation (%s, %d genes%s)", method, attr(cm, "n"),
                                       if (log2) ", log2(x+1)" else "")
  list(plot = plot_cor_heatmap(cm, annot, title, display_numbers, cluster), cor = cm)
}

# Gene correlation heatmap from TPM/FPKM/read counts of selected genes
plot_gene_correlation <- function(mat, genes, method = "spearman", log2 = FALSE,
                                  gene_annotation = NULL, display_numbers = FALSE,
                                  cluster = TRUE, labels = NULL, title = NULL) {
  if (length(genes) < 2) stop("Select at least 2 genes for gene correlation.")
  cm <- cor_matrix(mat, genes, by = "gene", method = method, log2 = log2)
  if (is.null(title)) title <- sprintf("Gene correlation (%s, %d samples)", method, attr(cm, "n"))
  list(plot = plot_cor_heatmap(cm, gene_annotation, title, display_numbers, cluster,
                               limits = c(-1, 1), fontsize = if (nrow(cm) > 60) 6 else 8,
                               labels = labels),
       cor = cm, pairs = cor_pairs_table(cm))
}


# =============================================================================
# N. Heatmap
# =============================================================================

# Heatmap of expression, log2FC or custom data (pheatmap object; print() to draw).
#   genes:           genes to show (default: n_top most variable)
#   scale:           "row" (z-score per gene; for expression), "none" (for log2FC), "column"
#   zlim:            cap of the colour range (values beyond get the end colour);
#                    NULL = +/-3 for z-scores, the data's full range otherwise
#   annotation_col:  data frame, rownames = matrix columns (e.g. meta[, "Condition", drop = FALSE])
#   annotation_row:  data frame, rownames = genes (classes from de_status_annotation(),
#                    gene_set_annotation() or read_gene_annotation(); several can be cbind-ed)
#   sig:             optional FDR matrix (same dims); cells with FDR < sig_cutoff get "*"
#   row_labels:      named vector gene -> label (see gene_labels())
#   column_order:    keep columns in this order (used when cluster_cols = FALSE)
#   center:          TRUE = blue-white-red scale centred at 0 (use for log2FC);
#                    NULL = automatic (centred for z-scores or when any value < 0)
plot_heatmap <- function(mat, genes = NULL, n_top = 50, scale = "row", zlim = NULL,
                         annotation_col = NULL, annotation_row = NULL,
                         cluster_rows = TRUE, cluster_cols = TRUE,
                         distance = "euclidean", method = "complete",
                         cutree_rows = NA, cutree_cols = NA, row_labels = NULL,
                         show_rownames = NULL, show_colnames = TRUE, sig = NULL, sig_cutoff = 0.05,
                         column_order = NULL, title = NULL, fontsize_row = NULL,
                         center = NULL, palette = c("#2e6fb5", "white", "#c0392b")) {
  genes <- pick_genes(mat, genes, n_top)
  x <- mat[genes, , drop = FALSE]
  if (!is.null(column_order)) x <- x[, intersect(column_order, colnames(x)), drop = FALSE]

  # Rows that cannot be clustered or scaled are left out
  bad <- apply(x, 1, function(v) any(!is.finite(v)) || (scale == "row" && sd(v) == 0))
  if (any(bad)) message(sum(bad), " genes with missing or constant values left out: ",
                        paste(head(rownames(x)[bad], 10), collapse = ", "))
  x <- x[!bad, , drop = FALSE]
  if (nrow(x) < 2) stop("Need at least 2 genes with complete values for a heatmap.")

  legend_name <- attr(mat, "label")
  if (scale == "row")    { x <- t(scale(t(x))); legend_name <- "row z-score" }
  if (scale == "column") { x <- scale(x);       legend_name <- "column z-score" }

  # Colour scale: symmetric around 0 when values can be negative (z-scores, log2FC),
  # else sequential. zlim caps the colour range; NULL = 3 for z-scores, full range otherwise.
  if (is.null(center)) center <- scale != "none" || min(x) < 0
  if (center) {
    lim <- if (!is.null(zlim)) zlim else if (scale != "none") 3 else max(abs(x))
    breaks <- seq(-lim, lim, length.out = 101)
    cols   <- colorRampPalette(palette)(100)
  } else {
    hi <- if (!is.null(zlim)) zlim else max(x)
    breaks <- seq(min(x), max(hi, min(x) + 1e-9), length.out = 101)
    cols   <- colorRampPalette(c("white", "#fdd49e", "#ef6548", "#990000"))(100)
  }
  x_plot <- pmin(pmax(x, min(breaks)), max(breaks))             # cap extreme values

  n_genes <- nrow(x)
  if (is.null(show_rownames)) show_rownames <- n_genes <= 100
  if (is.null(fontsize_row))  fontsize_row <- if (n_genes <= 40) 8 else if (n_genes <= 80) 6 else 4
  can_cluster_rows <- cluster_rows && n_genes > 2
  can_cluster_cols <- cluster_cols && ncol(x) > 2

  stars <- FALSE
  if (!is.null(sig)) {
    s <- sig[rownames(x), colnames(x), drop = FALSE]
    stars <- matrix(ifelse(!is.na(s) & s < sig_cutoff, "*", ""), nrow(s), dimnames = dimnames(s))
  }
  if (is.null(title)) title <- sprintf("%d genes (%s)", n_genes,
                                       if (scale == "none") legend_name else paste(scale, "z-score"))

  annotation_col <- align_annotation(annotation_col, colnames(x))
  annotation_row <- align_annotation(annotation_row, rownames(x))
  pheatmap(x_plot, color = cols, breaks = breaks, scale = "none",
           annotation_colors = annotation_colors_for(annotation_col, annotation_row),
           cluster_rows = can_cluster_rows, cluster_cols = can_cluster_cols,
           clustering_distance_rows = distance, clustering_distance_cols = distance,
           clustering_method = method,
           cutree_rows = if (can_cluster_rows) cutree_rows else NA,
           cutree_cols = if (can_cluster_cols) cutree_cols else NA,
           annotation_col = annotation_col, annotation_row = annotation_row,
           labels_row = if (!is.null(row_labels)) unname(row_labels[rownames(x)]) else NULL,
           show_rownames = show_rownames, show_colnames = show_colnames,
           fontsize_row = fontsize_row, display_numbers = stars, number_color = "black",
           fontsize_number = 9, main = title, silent = TRUE)
}

# Gene order of a drawn heatmap and the cluster of each gene (when cutree_rows was used)
heatmap_gene_clusters <- function(ph, k = NA) {
  if (is.null(ph$tree_row)) return(NULL)
  ord <- ph$tree_row$labels[ph$tree_row$order]
  out <- data.frame(gene = ord, position = seq_along(ord))
  if (!is.na(k)) out$cluster <- cutree(ph$tree_row, k = k)[ord]
  out
}

# Height (inches) for a heatmap file with n rows
heatmap_height <- function(n_rows, show_rownames = TRUE) {
  if (!show_rownames) return(7)
  min(40, max(6, 2.5 + n_rows * 0.13))
}

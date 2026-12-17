# =============================================================================
# app.R — Shiny app for differential expression + pathway analysis
#
# Uses the same functions as deg_analysis.Rmd (functions.R, viz_functions.R),
# so results match.
# Run locally:  shiny::runApp("path/to/this/folder")
#
# Tabs (work left to right)
#   1. Data           load counts (featureCounts folder, a table, or the built-in demo data)
#                     + sample groups (upload, type, or the built-in demo groups)
#   2. Design & run   reference group, comparisons, thresholds -> run DESeq2 (+ edgeR)
#   3. QC             library sizes, PCA, sample correlation
#   4. DE results     volcano, MA, heatmap, DESeq2 vs edgeR, result table, downloads,
#                     Venn diagram of 2-3 comparisons (venn_tab.R)
#   5. Enrichr        over-representation of up/down DE genes
#   6. GSEA           ranked-gene GSEA, dot plot, running-score plot
#   7. Explore        box/violin, PCA, line chart, sample & gene correlation, heatmap
#                     for expression (counts/normalized/VST/CPM/TPM/FPKM) or log2FC
# =============================================================================

library(shiny)
library(DT)
source("functions.R")
source("viz_functions.R")
source("venn_tab.R", local = TRUE)               # VENN: tab "Venn diagram"; local = TRUE lets it use the helpers of this file

options(shiny.maxRequestSize = 500 * 1024^2)     # allow uploads up to 500 MB

# Choices used in the UI
enrichr_db_choices <- c("MSigDB_Hallmark_2020", "GO_Biological_Process_2023",
                        "GO_Molecular_Function_2023", "KEGG_2019_Mouse",
                        "WikiPathways_2019_Mouse", "Reactome_2022")
gsea_collections <- c("Hallmark"          = "H|NA",
                      "BioCarta"          = "C2|CP:BIOCARTA",
                      "Reactome"          = "C2|CP:REACTOME",
                      "KEGG legacy"       = "C2|CP:KEGG_LEGACY",    # KEGG: human sets mapped to mouse
                      "KEGG MEDICUS"      = "C2|CP:KEGG_MEDICUS",   #   (not in mouse MSigDB; see get_msigdb)
                      "Curated (all C2)"  = "C2|NA",
                      "GO Biological Process" = "C5|GO:BP")

# Small helper: one download button for a plot in PDF or TIFF
plot_download_ui <- function(id) {
  tagList(selectInput(paste0(id, "_fmt"), NULL, c("pdf", "tiff"), width = "90px"),
          downloadButton(id, "Download plot"))
}

# Does a count table file have a featureCounts "Length" column?
table_has_length <- function(file) {
  sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
  hdr <- tryCatch(names(read.table(file, header = TRUE, sep = sep, nrows = 1, check.names = FALSE,
                                   comment.char = "#", quote = "\"")), error = function(e) character(0))
  "Length" %in% hdr
}

# Built-in demo data (public: mouse mammary gland, GEO GSE60450; made by make_demo_data.R):
# demo_data.RData next to app.R, with
#   cts  = data frame, column "Gene" + one column of raw counts per sample
#   meta = data frame with columns Sample, Condition
#   len  = gene lengths in bp, named by gene (optional; for TPM / FPKM)
# Loaded into its own environment (the file also holds a .Random.seed, which must
# not replace the app's). NULL if the file is missing or unreadable.
load_sample_data <- function(file = "demo_data.RData") {
  if (!file.exists(file)) return(NULL)
  e <- new.env()
  ok <- tryCatch({ load(file, envir = e); TRUE }, error = function(err) FALSE)
  if (!ok || !all(c("cts", "meta") %in% ls(e))) return(NULL)
  list(cts = e$cts, meta = e$meta, len = e$len)
}
sample_data <- load_sample_data()

# Sample-data count table as a genes x samples matrix (first column = gene names)
sample_counts_matrix <- function(sd) {
  x <- sd$cts
  if (is.matrix(x)) return(x)
  gene_col <- if ("Gene" %in% names(x)) "Gene" else names(x)[1]
  m <- as.matrix(x[, setdiff(names(x), gene_col), drop = FALSE])
  rownames(m) <- as.character(x[[gene_col]])
  m
}

# Sample metadata as editor text ("Sample Condition" + one line per sample)
sample_meta_text <- function(sd) {
  m <- sd$meta
  paste(c("Sample Condition", paste(m[[1]], m[[2]])), collapse = "\n")
}

# Draw a pheatmap with some empty space on the right: pheatmap sizes its legends
# from estimated text widths, and long group names (e.g. "Treatment_6h") can be cut off.
draw_pheatmap_padded <- function(ph, right = 0.07) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(x = (1 - right) / 2, width = 1 - right))
  grid::grid.draw(ph$gtable)
  grid::popViewport()
}

# Bubble clicked on a dot plot (Enrichr / GSEA). Both axes are discrete
# (x = comparison, y = gene set ordered by `yorder`). Recent Shiny versions send the
# category labels with the click, so nearPoints() works on the label columns directly;
# older versions need each row's numeric position on the axes.
dotplot_click <- function(d, click, xcol, ycol, yorder) {
  if (!is.null(click$domain$discrete_limits))
    return(nearPoints(d, click, xvar = xcol, yvar = ycol, threshold = 20, maxpoints = 1))
  xl <- levels(droplevels(factor(d[[xcol]])))           # comparisons shown, in plot order
  yl <- levels(reorder(factor(d[[ycol]]), yorder))      # same ordering as the plot's reorder()
  d$.x <- match(as.character(d[[xcol]]), xl)
  d$.y <- match(as.character(d[[ycol]]), yl)
  nearPoints(d, click, xvar = ".x", yvar = ".y", threshold = 20, maxpoints = 1)
}

# Zip a folder into `zipfile` (the folder itself is the top level inside the zip).
# Uses the 'zip' package if installed, else R's zip() (needs a system zip program).
zip_dir <- function(dir, zipfile) {
  if (requireNamespace("zip", quietly = TRUE)) {
    zip::zipr(zipfile, dir)
  } else {
    old <- setwd(dirname(dir)); on.exit(setwd(old))
    utils::zip(zipfile, basename(dir), flags = "-r9Xq")
  }
  invisible(zipfile)
}

# Statistics for the Explore box / violin plot: a reference group vs one or more
# comparison groups, for each gene (columns of `mat` = samples, groups in meta[[group_col]]).
#   1 comparison group:   two-sample test on that pair. test = "welch" (Welch t-test),
#                         "student" (t-test, equal variances) or "wilcox" (Wilcoxon rank-sum)
#   2+ comparison groups: one-way ANOVA over the reference + comparison groups, then the
#                         Tukey HSD p-value of each comparison group vs the reference
# Means and difference are on the plotted scale (e.g. VST, log2). FDR = Benjamini-Hochberg
# over the genes of the main p-value (pairwise test p, or ANOVA p).
# Returns one row per gene x comparison group.
box_group_stats <- function(mat, genes, meta, group_col, ref, comparisons, test = "welch") {
  comparisons <- setdiff(comparisons, ref)
  if (!length(ref) || !nzchar(ref)) stop("Choose a reference group.")
  if (!length(comparisons)) stop("Choose at least one comparison group (other than the reference).")
  d <- matrix_to_long(mat, match_genes(genes, rownames(mat), quiet = TRUE), meta, group_col)
  if (!attr(d, "has_groups")) stop("Statistics need sample groups: plot expression data (one column per sample).")
  grp <- c(ref, comparisons)
  d <- d[d$group %in% grp & is.finite(d$value), ]
  if (!nrow(d)) stop("No values for the chosen groups.")
  d$group <- factor(d$group, levels = grp)
  multi  <- length(comparisons) > 1
  method <- if (multi) "ANOVA + Tukey HSD" else
    c(welch = "Welch t-test", student = "Student t-test", wilcox = "Wilcoxon rank-sum")[[test]]
  safe_p <- function(expr) {
    p <- tryCatch(suppressWarnings(expr), error = function(e) NA_real_)
    p[is.nan(p)] <- NA_real_
    p
  }

  out <- do.call(rbind, lapply(split(d, factor(d$gene, levels = unique(d$gene))), function(x) {
    n  <- table(x$group)
    mu <- tapply(x$value, x$group, mean)
    ok <- all(n >= 2) && var(x$value) > 0              # >= 2 samples per group; not constant
    anova_p <- NA_real_
    p <- rep(NA_real_, length(comparisons))
    if (ok && !multi) {
      a <- x$value[x$group == comparisons]; b <- x$value[x$group == ref]
      p <- safe_p(switch(test,
                         wilcox  = wilcox.test(a, b, exact = FALSE)$p.value,
                         student = t.test(a, b, var.equal = TRUE)$p.value,
                         t.test(a, b)$p.value))
    } else if (ok && multi) {
      # same results as aov() + TukeyHSD(), computed directly (much faster for many genes)
      k   <- length(grp); df <- sum(n) - k
      mse <- sum((x$value - mu[as.integer(x$group)])^2) / df              # within-group mean square
      fst <- (sum(n * (mu - mean(x$value))^2) / (k - 1)) / mse
      anova_p <- safe_p(pf(fst, k - 1, df, lower.tail = FALSE))
      q <- abs(mu[comparisons] - mu[ref]) / sqrt(mse / 2 * (1 / n[comparisons] + 1 / n[ref]))
      p <- safe_p(as.vector(ptukey(q, k, df, lower.tail = FALSE)))
    }
    data.frame(gene = x$gene[1], reference = ref, comparison = comparisons,
               n_ref = as.integer(n[ref]), n_comparison = as.integer(n[comparisons]),
               mean_ref = unname(mu[ref]), mean_comparison = unname(mu[comparisons]),
               difference = unname(mu[comparisons]) - unname(mu[ref]),
               p_value = p, ANOVA_p = anova_p, test = method,
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  main  <- if (multi) out$ANOVA_p else out$p_value
  first <- !duplicated(out$gene)
  fdr   <- p.adjust(main[first], "BH")
  out$FDR_genes <- fdr[match(out$gene, out$gene[first])]
  out$signif <- as.character(cut(out$p_value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                 labels = c("***", "**", "*", "ns")))
  out$signif[is.na(out$signif)] <- ""
  rownames(out) <- NULL
  attr(out, "multi") <- multi
  out
}

# Significant pathways that contain each gene, from the app's Enrichr and GSEA results.
#   enrichr: Enrichr table (data of the tab 5 dot plot: Term_full, Comparison = gene list,
#            Genes separated by ";", Adjusted.P.value). Holds the top terms of each list.
#   gsea:    GSEA table (run_gsea_all()$table: Comparison, ID, NES, p.adjust, core_enrichment
#            separated by "/"). A gene counts when it is in the set's leading edge.
#   fdr:     keep pathways with adjusted p-value (FDR) below this
# Genes are matched ignoring case (Enrichr returns upper-case symbols).
# Returns one row per gene x pathway: gene, source, pathway, comparison, FDR, NES.
pathway_hits <- function(genes, enrichr = NULL, gsea = NULL, fdr = 0.05,
                         enrichr_db = "Enrichr", gsea_name = NULL) {
  empty <- data.frame(gene = character(0), source = character(0), pathway = character(0),
                      comparison = character(0), FDR = numeric(0), NES = numeric(0))
  long <- function(set_genes, info) {               # one row per (set, gene) for the genes asked
    i <- rep(seq_along(set_genes), lengths(set_genes))
    d <- data.frame(key = toupper(trimws(unlist(set_genes))), info[i, , drop = FALSE],
                    row.names = NULL, stringsAsFactors = FALSE)
    d[d$key %in% toupper(genes), , drop = FALSE]
  }
  rows <- list()
  if (!is.null(enrichr) && nrow(enrichr)) {
    e <- enrichr[!is.na(enrichr$Adjusted.P.value) & enrichr$Adjusted.P.value < fdr, , drop = FALSE]
    if (nrow(e)) rows$enrichr <- long(strsplit(as.character(e$Genes), ";"),
      data.frame(source = paste("Enrichr", enrichr_db), pathway = as.character(e$Term_full),
                 comparison = as.character(e$Comparison), FDR = e$Adjusted.P.value, NES = NA_real_,
                 stringsAsFactors = FALSE))
  }
  if (!is.null(gsea) && nrow(gsea)) {
    g <- gsea[!is.na(gsea$p.adjust) & gsea$p.adjust < fdr, , drop = FALSE]
    if (nrow(g)) rows$gsea <- long(strsplit(as.character(g$core_enrichment), "/"),
      data.frame(source = paste("GSEA", if (is.null(gsea_name)) "" else gsea_name, "(leading edge)"),
                 pathway = as.character(g$ID), comparison = as.character(g$Comparison),
                 FDR = g$p.adjust, NES = g$NES, stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, unname(rows))
  if (is.null(out) || !nrow(out)) return(empty)
  out$gene <- genes[match(out$key, toupper(genes))]
  out <- out[order(match(out$gene, genes), out$source, out$FDR), names(empty)]
  out$source <- gsub("\\s+", " ", out$source)
  rownames(out) <- NULL
  out
}

# DE status and pathway membership per gene (one row per gene), for the Explore tables.
#   deseq:     named list of DESeq2 tables (tab 2), or NULL if DE was not run.
#              DE_<comparison> = Up / Down (higher in numerator / denominator, FDR and |log2FC|
#              cut-offs of tab 2), NS, or "not tested" (filtered out before DE); n_DE = DE calls
#   paths:     pathway_hits() table; enrichr_run / gsea_run = whether tabs 5 / 6 were run
# Returns NULL when none of DE, Enrichr and GSEA has been run.
gene_context <- function(genes, deseq = NULL, fdr = 0.05, lfc = 1, paths = NULL,
                         enrichr_run = FALSE, gsea_run = FALSE) {
  if (is.null(deseq) && !enrichr_run && !gsea_run) return(NULL)
  out <- data.frame(gene = genes, stringsAsFactors = FALSE)
  if (!is.null(deseq)) {
    for (lab in names(deseq)) {
      d  <- deseq[[lab]]
      i  <- match(toupper(genes), toupper(d$gene_id))
      de <- is_de(d$log2FC[i], d$padj[i], fdr, lfc)
      out[[paste0("DE_", lab)]] <- ifelse(is.na(i), "not tested",
                                          ifelse(!de, "NS", ifelse(d$log2FC[i] > 0, "Up", "Down")))
    }
    out$n_DE <- Reduce(`+`, lapply(out[paste0("DE_", names(deseq))], function(v) v %in% c("Up", "Down")))
  }
  summarise_paths <- function(src, fmt) {
    p <- if (is.null(paths)) NULL else paths[startsWith(paths$source, src), , drop = FALSE]
    txt <- vapply(genes, function(g) {
      x <- p[p$gene == g, , drop = FALSE]
      if (is.null(x) || !nrow(x)) "" else paste(fmt(x), collapse = "; ")
    }, character(1), USE.NAMES = FALSE)
    n <- vapply(genes, function(g) if (is.null(p)) 0L else sum(p$gene == g), integer(1), USE.NAMES = FALSE)
    list(txt = txt, n = n)
  }
  if (enrichr_run) {
    s <- summarise_paths("Enrichr", function(x) sprintf("%s (%s)", x$pathway, x$comparison))
    out$n_Enrichr <- s$n; out$Enrichr_pathways <- s$txt
  }
  if (gsea_run) {
    s <- summarise_paths("GSEA", function(x) sprintf("%s (%s, NES %+.2f)", x$pathway, x$comparison, x$NES))
    out$n_GSEA <- s$n; out$GSEA_pathways <- s$txt
  }
  out
}


# =============================================================================
# UI
# =============================================================================
ui <- navbarPage(
  "RNA-seq DE + pathways", id = "main_nav",          # id: lets buttons switch tabs (volcano -> Explore)

  # ---------------------------------------------------------------- 1. Data
  tabPanel("1. Data",
    sidebarLayout(
      sidebarPanel(
        h4("Count data"),
        radioButtons("count_source", NULL,
                     c("Folder of featureCounts files" = "folder",
                       "Upload a count table (CSV/TSV)" = "upload",
                       if (!is.null(sample_data)) c("Demo data: mouse mammary gland (built-in)" = "sample"))),
        conditionalPanel("input.count_source == 'sample'",
          if (!is.null(sample_data))
            helpText(sprintf("Public data: basal and luminal cells of virgin, pregnant and lactating mice, %d genes x %d samples.",
                             nrow(sample_data$cts), ncol(sample_data$cts) - ("Gene" %in% names(sample_data$cts))),
                     "Source:", tags$a("GEO GSE60450", target = "_blank",
                                       href = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450"),
                     "(Fu et al., Nature Cell Biology 2015).")),
        conditionalPanel("input.count_source == 'folder'",
          textInput("folder", "Folder path (on this computer)"),
          textInput("pattern", "File pattern", value = "\\.tabular$")),
        conditionalPanel("input.count_source == 'upload'",
          fileInput("count_file", "Count table: first column = gene, other columns = samples",
                    accept = c(".csv", ".tsv", ".txt"))),
        checkboxInput("convert_ids", "Convert Ensembl IDs to gene symbols (org.Mm.eg.db)", TRUE),
        checkboxInput("protein_coding", "Keep protein-coding genes only", TRUE),
        radioButtons("dup_method", "Several IDs with the same symbol", c("sum", "mean"), inline = TRUE),
        fileInput("len_file", "Gene lengths for TPM/FPKM (optional: gene + Length columns)",
                  accept = c(".csv", ".tsv", ".txt")),
        helpText("Not needed for featureCounts files with a Length column; they are read automatically."),
        actionButton("load_counts", "Load counts", class = "btn-primary"),
        hr(),
        h4("Sample groups"),
        if (!is.null(sample_data))
          selectInput("meta_source", "Metadata",
                      c("Upload or type my own" = "manual", "Demo data groups (built-in)" = "sample")),
        fileInput("meta_file", "Upload metadata (columns: Sample, Condition)",
                  accept = c(".csv", ".tsv", ".txt")),
        textAreaInput("meta_text", "...or type / edit here (one sample per line)",
                      rows = 12, placeholder = "Sample Condition\nS1 Control\nS4 Treated"),
        actionButton("apply_meta", "Apply groups", class = "btn-primary")
      ),
      mainPanel(
        verbatimTextOutput("data_status"),
        h4("Samples per group"), tableOutput("group_table"),
        h4("Count table preview"), tableOutput("count_preview"),
        hr(),
        tags$details(
          tags$summary("Server check: optional packages (click to open)"),
          helpText("Features whose package shows NO are unavailable on this server. ",
                   "Install the package locally, regenerate manifest.json (deploy_manifest.R) and redeploy."),
          tableOutput("pkg_status"))
      )
    )
  ),

  # ---------------------------------------------------------------- 2. Design & run
  tabPanel("2. Design & run",
    sidebarLayout(
      sidebarPanel(
        selectInput("ref_level", "Reference group (model baseline)", choices = NULL),
        selectizeInput("pairs", "Comparisons: numerator_vs_denominator (numerator = right side of volcano)",
                       choices = NULL, multiple = TRUE),
        numericInput("fdr", "FDR cut-off", 0.05, min = 0.001, max = 0.5, step = 0.01),
        numericInput("lfc", "|log2 fold change| cut-off", 1, min = 0, max = 5, step = 0.25),
        checkboxInput("run_edger", "Also run edgeR (cross-check)", TRUE),
        actionButton("run_de", "Run differential expression", class = "btn-primary"),
        hr(),
        h5("Save all result tables"),
        if (has_pkg("shinyFiles")) {
          tagList(shinyFiles::shinyDirButton("outdir_browse", "Browse folder...", "Choose the output folder",
                                             icon = icon("folder-open")),
                  verbatimTextOutput("outdir_show"))
        } else textInput("outdir", "Folder path"),
        actionButton("save_all", "Save to folder"),
        helpText("Browse/Save writes to the computer running the app (your computer when run locally).",
                 "On a deployed app, use the download instead:"),
        downloadButton("dl_all", "Download all tables (.zip)")
      ),
      mainPanel(
        verbatimTextOutput("de_status"),
        h4("DE genes per comparison (up = higher in numerator)"),
        tableOutput("de_summary")
      )
    )
  ),

  # ---------------------------------------------------------------- 3. QC
  tabPanel("3. QC",
    fluidRow(column(6, plotOutput("qc_lib", height = 450), plot_download_ui("dl_qc_lib")),
             column(6, plotOutput("qc_pca", height = 450), plot_download_ui("dl_qc_pca"))),
    fluidRow(column(12, plotOutput("qc_cor", height = 600), plot_download_ui("dl_qc_cor")))
  ),

  # ---------------------------------------------------------------- 4. DE results
  tabPanel("4. DE results",
    sidebarLayout(
      sidebarPanel(width = 3,
        # VENN: the sidebar follows the open tab. input.de_tabs = title of the open tab of tab 4
        conditionalPanel("input.de_tabs != 'Venn diagram'",
        selectInput("cmp", "Comparison", choices = NULL)
        ),
        radioButtons("method", "Method", c("DESeq2", "edgeR"), inline = TRUE),
        conditionalPanel("input.de_tabs == 'Venn diagram'", venn_sidebar_ui()),       # VENN
        conditionalPanel("input.de_tabs != 'Venn diagram'",                           # VENN
        numericInput("n_label", "Genes labelled on volcano", 15, min = 0, max = 100),
        numericInput("n_heatmap", "Genes in heatmap", 50, min = 2, max = 500),
        downloadButton("dl_table", "Download result table")
        )
      ),
      mainPanel(width = 9,
        tabsetPanel(id = "de_tabs",              # VENN: id added, so the sidebar knows which tab is open
          tabPanel("Volcano",
            # hover = tooltip for one gene; brush (drag a rectangle) = table of the genes inside it
            div(style = "position: relative;",
                plotOutput("volcano", height = 550,
                           hover = hoverOpts("volcano_hover", delay = 80, delayType = "debounce"),
                           brush = brushOpts("volcano_brush", resetOnNew = TRUE)),
                uiOutput("volcano_tip")),
            plot_download_ui("dl_volcano"),
            helpText("Point at a dot to see its gene. Drag a rectangle around dots to list those genes below",
                     "(click outside the rectangle to clear it)."),
            h4("Genes in the selected area"),
            textOutput("volcano_sel_n"),
            uiOutput("volcano_sel_list"),               # full gene list (copy / paste)
            actionButton("volcano_to_explore", "Show these genes in 7. Explore", icon = icon("arrow-right"),
                         class = "btn-primary"),
            actionButton("volcano_add_explore", "Add them to the 7. Explore selection"),
            br(), br(),
            downloadButton("dl_volcano_sel", "Download selected genes"),
            DTOutput("volcano_sel")),
          tabPanel("MA",        plotOutput("ma", height = 550),      plot_download_ui("dl_ma")),
          tabPanel("Heatmap",   plotOutput("heatmap", height = "auto"), plot_download_ui("dl_heatmap")),
          tabPanel("DESeq2 vs edgeR", plotOutput("agreement", height = 550), plot_download_ui("dl_agreement")),
          tabPanel("Table",     DTOutput("de_table")),
          venn_tab_ui()                          # VENN
        )
      )
    )
  ),

  # ---------------------------------------------------------------- 5. Enrichr
  tabPanel("5. Enrichr",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectizeInput("enr_db", "Enrichr database", enrichr_db_choices,
                       selected = "MSigDB_Hallmark_2020", options = list(create = TRUE)),
        radioButtons("enr_source", "Genes to test",
                     c("All DE genes (up / down lists)" = "all",
                       "Top N DE genes of each list" = "top",
                       "Genes selected on the volcano (tab 4)" = "volcano")),
        conditionalPanel("input.enr_source == 'top'",
          selectInput("enr_top_genes", "Top N (ranked by FDR)",
                      c("10", "20", "50", "100", "Custom" = "custom"), selected = "20"),
          conditionalPanel("input.enr_top_genes == 'custom'",
            numericInput("enr_top_custom", "Custom N", 30, min = 1, step = 1))),
        conditionalPanel("input.enr_source != 'volcano'",
          selectizeInput("enr_lists", "Gene lists (_up = higher in numerator)", choices = NULL, multiple = TRUE)),
        conditionalPanel("input.enr_source == 'volcano'",
          helpText("Uses the genes in the 'Genes in the selected area' table of 4. DE results > Volcano",
                   "(drag a rectangle there first).")),
        numericInput("enr_top", "Terms per list", 20, min = 1, max = 100),
        numericInput("enr_min", "Skip lists with fewer genes than", 5, min = 1),
        actionButton("run_enrichr", "Run Enrichr (needs internet)", class = "btn-primary"),
        br(), br(),
        verbatimTextOutput("enr_preview")
      ),
      mainPanel(width = 9,
        plotOutput("enr_plot", height = "auto", click = "enr_click"), plot_download_ui("dl_enr"),
        helpText("Click a bubble to list that term's genes (from that gene list) below."),
        h4(textOutput("enr_genes_title")),
        downloadButton("dl_enr_genes", "Download genes"),
        DTOutput("enr_genes"),
        hr(), h4("Enrichr results"),
        downloadButton("dl_enr_table", "Download table"),
        DTOutput("enr_table")
      )
    )
  ),

  # ---------------------------------------------------------------- 6. GSEA
  tabPanel("6. GSEA",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("gsea_coll", "Gene-set collection (mouse MSigDB)", gsea_collections),
        selectizeInput("gsea_cmps", "Comparisons", choices = NULL, multiple = TRUE),
        selectInput("gsea_rank", "Rank genes by",
                    c("DESeq2 Wald statistic" = "stat", "Shrunken log2FC" = "log2FC_shrunk",
                      "log2FC" = "log2FC")),
        numericInput("gsea_min", "Smallest gene set", 15, min = 3),
        numericInput("gsea_max", "Largest gene set", 500, min = 50),
        numericInput("gsea_top", "Pathways per comparison in dot plot", 10, min = 1, max = 50),
        actionButton("run_gsea", "Run GSEA", class = "btn-primary"),
        hr(),
        h4("Running-score plot"),
        selectInput("gsea_set", "Gene set", choices = NULL),
        selectInput("gsea_set_cmp", "Comparison", choices = NULL)
      ),
      mainPanel(width = 9,
        tabsetPanel(
          tabPanel("Dot plot", plotOutput("gsea_dot", height = "auto", click = "gsea_click"),
                   plot_download_ui("dl_gsea_dot"),
                   helpText("Click a bubble to list the genes of that gene set in that comparison below."),
                   radioButtons("gsea_genes_show", "Genes to list",
                                c("Leading edge (core enrichment)" = "lead", "DE genes of the set" = "de",
                                  "All genes of the set" = "all"), inline = TRUE),
                   h4(textOutput("gsea_genes_title")),
                   downloadButton("dl_gsea_genes", "Download genes"),
                   DTOutput("gsea_genes")),
          tabPanel("Running score", plotOutput("gsea_run", height = 500), plot_download_ui("dl_gsea_run")),
          tabPanel("Table", downloadButton("dl_gsea_table", "Download table"), DTOutput("gsea_table"))
        )
      )
    )
  ),

  # ---------------------------------------------------------------- 7. Explore
  tabPanel("7. Explore",
    sidebarLayout(
      sidebarPanel(width = 3,
        h4("Data"),
        radioButtons("ex_source", NULL, c("Expression" = "expr", "log2 fold change" = "fc")),
        conditionalPanel("input.ex_source == 'expr'",
          selectInput("ex_type", "Expression value", expression_types, selected = "vst"),
          checkboxInput("ex_log2", "log2(x + 1) for counts / TPM / FPKM", TRUE)),
        conditionalPanel("input.ex_source == 'fc'",
          selectInput("ex_fc_value", "Value", c("Shrunken log2FC" = "log2FC_shrunk",
                                                "log2FC" = "log2FC", "Wald statistic" = "stat")),
          selectizeInput("ex_fc_cmps", "Comparisons (order = x-axis order)", NULL, multiple = TRUE)),
        selectizeInput("ex_groups", "Sample groups to show (order = x-axis order)", NULL, multiple = TRUE),
        hr(),
        h4("Genes"),
        selectizeInput("ex_genes", "Selected genes", NULL, multiple = TRUE,
                       options = list(placeholder = "Type to search")),
        textAreaInput("ex_paste", NULL, rows = 3,
                      placeholder = "...or paste genes (comma, space or new line)"),
        actionButton("ex_add_paste", "Add pasted"), actionButton("ex_clear", "Clear"),
        br(), br(),
        fluidRow(column(5, numericInput("ex_n", "Top N", 20, min = 2, max = 500)),
                 column(7, selectInput("ex_fill_from", "from", c("Most variable" = "var", "DE genes" = "de")))),
        conditionalPanel("input.ex_fill_from == 'de'",
          selectInput("ex_de_cmp", "Comparison", NULL),
          radioButtons("ex_de_dir", NULL, c("both", "up", "down"), inline = TRUE)),
        actionButton("ex_fill", "Replace selection with top N"),
        hr(),
        verbatimTextOutput("ex_status")
      ),
      mainPanel(width = 9,
        tabsetPanel(
          # ---- Box / violin
          tabPanel("Box / violin",
            fluidRow(
              column(3, radioButtons("ex_box_type", "Plot", c("violin", "box"), inline = TRUE)),
              column(3, selectInput("ex_box_mode", "Layout",
                                    c("Auto" = "auto", "One panel per gene" = "gene",
                                      "One box per sample / column" = "column"),
                                    selected = "gene")),
              column(2, numericInput("ex_box_n", "No genes selected: top variable", 500, min = 2)),
              column(2, checkboxInput("ex_box_points", "Show points", TRUE),
                        checkboxInput("ex_box_logy", "log y axis", FALSE)),
              column(2, numericInput("ex_box_ncol", "Columns (panels per row; blank = auto)", 4, min = 1, max = 30))),
            # Panel layout (layout 'One panel per gene'): fixed panel size, scroll window around the plot
            fluidRow(
              column(2, numericInput("ex_box_nrow", "Rows (blank = as needed)", NA, min = 1, max = 100)),
              column(2, numericInput("ex_box_pw", "Panel width (px)", 220, min = 100, max = 1000, step = 20)),
              column(2, numericInput("ex_box_ph", "Panel height (px)", 220, min = 100, max = 1000, step = 20)),
              column(2, numericInput("ex_box_win", "Window height (px)", 750, min = 300, max = 3000, step = 50)),
              column(4, br(), textOutput("ex_box_layout_txt"))),
            # Statistics: reference group vs comparison group(s), per gene
            wellPanel(
              h5("Statistics: reference group vs comparison group(s), per gene"),
              fluidRow(
                column(3, selectInput("ex_box_ref", "Reference group", choices = NULL)),
                column(3, selectizeInput("ex_box_cmp", "Comparison group(s)", choices = NULL, multiple = TRUE)),
                column(3, radioButtons("ex_box_test", "Test for 1 comparison group",
                                       c("Welch t-test" = "welch", "Student t-test" = "student",
                                         "Wilcoxon rank-sum" = "wilcox"))),
                column(3, checkboxInput("ex_box_pshow", "Show p-values on the plot (panel titles)", FALSE),
                          numericInput("ex_box_pfdr", "Pathways: FDR cut-off (Enrichr / GSEA)", 0.05,
                                       min = 0.001, max = 1, step = 0.01),
                          helpText("2 or more comparison groups: one-way ANOVA over the reference and",
                                   "comparison groups, then the Tukey HSD p-value of each group vs the reference.")))),
            # Scroll window (vertical + horizontal); its height and the plot width are set by ex_box_css
            uiOutput("ex_box_css"),
            div(id = "ex_box_scroll", style = "overflow: auto; border: 1px solid #ddd;",   # max-height: ex_box_css
                div(id = "ex_box_inner", style = "position: relative;",
                    plotOutput("ex_box", height = "auto",
                               hover = hoverOpts("ex_box_hover", delay = 80, delayType = "debounce"),
                               click = "ex_box_click"),
                    uiOutput("ex_box_tip"))),
            plot_download_ui("dl_ex_box"),
            helpText("Point at a gene panel to see its p-values, DE status (tab 2) and pathway counts (tabs 5-6).",
                     "Click a panel to list its comparisons and pathways below",
                     "(layout 'One panel per gene'; the table at the bottom lists every gene)."),
            h4(textOutput("ex_box_sel_title")),
            DTOutput("ex_box_sel"),
            h5(textOutput("ex_box_sel_paths_title")),
            DTOutput("ex_box_sel_paths"),
            hr(),
            h4(textOutput("ex_box_stats_title")),
            downloadButton("dl_ex_box_stats", "Download table"),
            DTOutput("ex_box_stats")),

          # ---- PCA
          tabPanel("PCA",
            fluidRow(
              column(3, radioButtons("ex_pca_genes", "Genes", c("Top variable" = "var", "Selected genes" = "sel"),
                                     inline = TRUE),
                        numericInput("ex_pca_n", "Top variable genes", 500, min = 10)),
              column(2, numericInput("ex_pca_x", "x: PC", 1, min = 1), numericInput("ex_pca_y", "y: PC", 2, min = 1)),
              column(3, checkboxInput("ex_pca_scale", "Scale genes (equal weight)", FALSE),
                        checkboxInput("ex_pca_label", "Label samples", TRUE),
                        checkboxInput("ex_pca_ellipse", "95% ellipses", FALSE)),
              column(2, numericInput("ex_pca_cpc", "Contribution: PC", 1, min = 1),
                        numericInput("ex_pca_cn", "Genes shown", 20, min = 5, max = 100))),
            tabsetPanel(
              tabPanel("Samples", plotOutput("ex_pca_scores", height = 550), plot_download_ui("dl_ex_pca_scores")),
              tabPanel("Variance explained", plotOutput("ex_pca_scree", height = 450), plot_download_ui("dl_ex_pca_scree")),
              tabPanel("Gene contribution", plotOutput("ex_pca_contrib", height = 550), plot_download_ui("dl_ex_pca_contrib")),
              tabPanel("Gene loadings", plotOutput("ex_pca_load", height = 550), plot_download_ui("dl_ex_pca_load")),
              tabPanel("Table", downloadButton("dl_ex_pca_table", "Download top genes"),
                       downloadButton("dl_ex_pca_scores_tab", "Download sample scores"),
                       DTOutput("ex_pca_table")))),

          # ---- Line chart
          tabPanel("Line chart",
            fluidRow(
              column(3, selectInput("ex_line_sum", "x axis",
                                    c("Group mean" = "mean", "Group median" = "median", "Each sample / column" = "none"))),
              column(2, selectInput("ex_line_err", "Error bars", c("SE" = "se", "SD" = "sd", "None" = "none"))),
              column(3, checkboxInput("ex_line_z", "z-score each gene", FALSE),
                        checkboxInput("ex_line_facet", "One panel per gene", FALSE)),
              column(2, checkboxInput("ex_line_logy", "log y axis", FALSE))),
            plotOutput("ex_line", height = 600), plot_download_ui("dl_ex_line")),

          # ---- Sample correlation
          tabPanel("Sample correlation",
            fluidRow(
              column(3, selectInput("ex_sc_data", "Data", c("Read count" = "counts", "Normalized count" = "normalized",
                                                            "Current data (sidebar)" = "current")),
                        checkboxInput("ex_sc_log2", "log2(x + 1) first", TRUE)),
              column(2, radioButtons("ex_sc_method", "Method", c("pearson", "spearman"))),
              column(3, radioButtons("ex_sc_genes", "Genes", c("Top variable" = "var", "Selected genes" = "sel"),
                                     inline = TRUE),
                        numericInput("ex_sc_n", "Top variable genes", 1000, min = 10)),
              column(3, selectizeInput("ex_sc_annot", "Annotate samples by", NULL, multiple = TRUE),
                        checkboxInput("ex_sc_numbers", "Show r values", FALSE),
                        checkboxInput("ex_sc_cluster", "Cluster", TRUE))),
            plotOutput("ex_sc", height = 700), plot_download_ui("dl_ex_sc"),
            downloadButton("dl_ex_sc_table", "Download correlation matrix")),

          # ---- Gene correlation
          tabPanel("Gene correlation",
            fluidRow(
              column(3, selectInput("ex_gc_data", "Data", c("TPM" = "tpm", "FPKM" = "fpkm", "Read count" = "counts",
                                                            "Normalized count" = "normalized",
                                                            "Current data (sidebar)" = "current")),
                        checkboxInput("ex_gc_log2", "log2(x + 1) first", FALSE)),
              column(2, radioButtons("ex_gc_method", "Method", c("pearson", "spearman"), selected = "spearman")),
              column(3, radioButtons("ex_gc_genes", "Genes", c("Selected genes" = "sel", "Top variable" = "var"),
                                     inline = TRUE),
                        numericInput("ex_gc_n", "Top variable genes", 50, min = 2, max = 300)),
              column(3, selectizeInput("ex_gc_de", "Annotate genes: DE status in", NULL, multiple = TRUE),
                        checkboxInput("ex_gc_numbers", "Show r values", TRUE),
                        checkboxInput("ex_gc_cluster", "Cluster", TRUE))),
            plotOutput("ex_gc", height = 700), plot_download_ui("dl_ex_gc"),
            h4("Gene pairs (p-value from a t-test on r; FDR = Benjamini-Hochberg)"),
            downloadButton("dl_ex_gc_table", "Download pairs"), DTOutput("ex_gc_table")),

          # ---- Heatmap
          tabPanel("Heatmap",
            fluidRow(
              column(3, radioButtons("ex_hm_genes", "Genes",
                                     c("Selected genes" = "sel", "Top variable" = "var",
                                       "Top DE genes of each comparison" = "de")),
                        numericInput("ex_hm_n", "Top N (per comparison for DE)", 50, min = 2, max = 2000)),
              column(3, selectInput("ex_hm_scale", "Scale", c("Row z-score (expression)" = "row",
                                                              "None (log2FC)" = "none",
                                                              "Column z-score" = "column")),
                        numericInput("ex_hm_zlim", "Colour cap (blank = auto)", NA, min = 0.1, step = 0.5),
                        checkboxInput("ex_hm_sig", "log2FC: mark FDR < cut-off with *", TRUE)),
              column(3, checkboxInput("ex_hm_crow", "Cluster genes", TRUE),
                        checkboxInput("ex_hm_ccol", "Cluster samples / columns", TRUE),
                        selectInput("ex_hm_dist", "Distance", c("euclidean", "correlation", "manhattan")),
                        selectInput("ex_hm_method", "Linkage", c("complete", "average", "ward.D2", "single"))),
              column(3, numericInput("ex_hm_k", "Gene clusters (cut tree; blank = none)", NA, min = 2, max = 20),
                        selectInput("ex_hm_labels", "Row labels", c("Gene symbol" = "symbol", "Ensembl ID" = "ensembl",
                                                                    "Symbol (Ensembl ID)" = "both")),
                        checkboxInput("ex_hm_rownames", "Show row labels", TRUE))),
            wellPanel(
              h5("Classification annotations"),
              fluidRow(
                column(3, selectizeInput("ex_hm_col_annot", "Columns (samples): annotate by", NULL, multiple = TRUE)),
                column(3, selectizeInput("ex_hm_de", "Rows: DE status in", NULL, multiple = TRUE)),
                column(3, selectInput("ex_hm_coll", "Rows: gene-set membership",
                                      c("None" = "", gsea_collections)),
                          selectizeInput("ex_hm_sets", NULL, NULL, multiple = TRUE,
                                         options = list(placeholder = "Choose gene sets"))),
                column(3, fileInput("ex_hm_annot_file", "Rows: your table (col 1 = gene, others = classes)",
                                    accept = c(".csv", ".tsv", ".txt")),
                          actionButton("ex_hm_annot_clear", "Remove table")))),
            plotOutput("ex_hm", height = "auto"), plot_download_ui("dl_ex_hm"),
            downloadButton("dl_ex_hm_clusters", "Download gene order / clusters"))
        )
      )
    )
  )
)


# =============================================================================
# Server
# =============================================================================
server <- function(input, output, session) {

  rv <- reactiveValues(cts = NULL, meta = NULL, de = NULL, enrichr = NULL, gsea = NULL,
                       len = NULL, row_annot = NULL)

  # Show errors as notifications instead of crashing the app
  safely <- function(expr) {
    tryCatch(expr, error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 15); NULL
    })
  }

  # ---------------------------------------------------------------- Server check
  # Optional packages: list them, and warn once at start-up if any are missing
  pkg_tab <- package_status()
  output$pkg_status <- renderTable(pkg_tab)
  if (any(pkg_tab$installed == "NO"))
    showNotification(paste0("Not installed on this server: ",
                            paste(pkg_tab$package[pkg_tab$installed == "NO"], collapse = ", "),
                            ". Related features are limited (see '1. Data' > Server check)."),
                     type = "warning", duration = 20)

  # ---------------------------------------------------------------- 1. Data
  observeEvent(input$load_counts, {
    counts <- safely(withProgress(message = "Loading counts", {
      raw <- if (input$count_source == "folder") {
        read_featurecounts_dir(input$folder, input$pattern)
      } else if (input$count_source == "sample") {
        sample_counts_matrix(sample_data)
      } else {
        req(input$count_file)
        read_count_table(input$count_file$datapath)
      }
      if (input$convert_ids && any(grepl("^ENS", rownames(raw)))) {
        need_pkg(c("AnnotationDbi", "org.Mm.eg.db"),
                 "Converting Ensembl IDs (or upload a table that already uses gene symbols and untick the box)")
        annotate_counts(raw, org.Mm.eg.db::org.Mm.eg.db, input$protein_coding, input$dup_method)
      } else {
        collapse_duplicates(to_integer_matrix(raw), rownames(raw), input$dup_method)
      }
    }))
    req(counts)
    rv$cts <- counts; rv$meta <- NULL; rv$de <- NULL; rv$enrichr <- NULL; rv$gsea <- NULL
    rv$len <- load_lengths()
    # Pre-fill the group editor: sample metadata if chosen, else the sample names
    use_sample_meta <- !is.null(sample_data) && identical(input$meta_source, "sample")
    updateTextAreaInput(session, "meta_text",
                        value = if (use_sample_meta) sample_meta_text(sample_data) else
                          paste(c("Sample Condition", paste(colnames(counts), "unassigned")), collapse = "\n"))
  })

  # Built-in sample data: choosing it for counts also selects its metadata
  observeEvent(input$count_source, {
    if (input$count_source == "sample" && !is.null(sample_data))
      updateSelectInput(session, "meta_source", selected = "sample")
  }, ignoreInit = TRUE)
  # Sample metadata chosen: fill the editor (then press "Apply groups")
  observeEvent(input$meta_source, {
    if (input$meta_source == "sample") {
      updateTextAreaInput(session, "meta_text", value = sample_meta_text(sample_data))
    } else if (!is.null(rv$cts)) {
      updateTextAreaInput(session, "meta_text",
                          value = paste(c("Sample Condition", paste(colnames(rv$cts), "unassigned")), collapse = "\n"))
    }
  }, ignoreInit = TRUE)

  # Gene lengths for TPM/FPKM: a length file if given, else the Length column of the
  # featureCounts files / uploaded table. Named by the same gene names as the counts.
  load_lengths <- function() {
    len <- tryCatch({
      if (!is.null(input$len_file)) read_gene_lengths(input$len_file$datapath)
      else if (input$count_source == "sample") sample_data$len
      else if (input$count_source == "folder") read_featurecounts_lengths(input$folder, input$pattern)
      else if (!is.null(input$count_file) && table_has_length(input$count_file$datapath))
        read_gene_lengths(input$count_file$datapath)
      else NULL
    }, error = function(e) NULL)
    if (is.null(len)) return(NULL)
    if (input$convert_ids && any(grepl("^ENS", names(len))) && requireNamespace("org.Mm.eg.db", quietly = TRUE))
      annotate_lengths(len, org.Mm.eg.db::org.Mm.eg.db, input$protein_coding)
    else collapse_lengths(len, names(len))
  }
  observeEvent(input$len_file, {                 # length file added after the counts
    req(rv$cts)
    rv$len <- safely(load_lengths())
    n <- sum(rownames(rv$cts) %in% names(rv$len))
    showNotification(paste("Gene lengths for", n, "of", nrow(rv$cts), "genes"),
                     type = if (n > 0) "message" else "warning")
  })

  # An uploaded metadata file fills the editor (then press "Apply groups")
  observeEvent(input$meta_file, {
    m <- safely(read_metadata(file = input$meta_file$datapath))
    req(m)
    cond <- setdiff(names(m), "sample_id")[1]
    updateTextAreaInput(session, "meta_text",
                        value = paste(c("Sample Condition", paste(m$sample_id, m[[cond]])), collapse = "\n"))
  })

  observeEvent(input$apply_meta, {
    req(rv$cts)
    meta <- safely({
      m <- read_metadata(text = input$meta_text)
      names(m)[2] <- "Condition"
      if (any(m$Condition == "unassigned")) stop("Some samples are still 'unassigned'")
      m$Condition <- make.names(m$Condition)          # group names must be valid R names
      missing <- setdiff(m$sample_id, colnames(rv$cts))
      if (length(missing)) stop("Not in count table: ", paste(missing, collapse = ", "))
      m
    })
    req(meta)
    rv$meta <- meta; rv$de <- NULL
    grp <- unique(meta$Condition)
    ref <- if ("PBS" %in% grp) "PBS" else grp[1]
    updateSelectInput(session, "ref_level", choices = grp, selected = ref)
  })

  # Comparison choices: every ordered pair; default = each group vs the reference
  observeEvent(list(rv$meta, input$ref_level), {
    req(rv$meta, input$ref_level)
    pairs <- all_pairs(unique(rv$meta$Condition))
    updateSelectizeInput(session, "pairs", choices = pairs$label,
                         selected = pairs$label[pairs$den == input$ref_level])
  })

  output$data_status <- renderText({
    if (is.null(rv$cts)) return("Load counts to start.")
    paste0(nrow(rv$cts), " genes x ", ncol(rv$cts), " samples loaded.",
           if (is.null(rv$len)) " No gene lengths (TPM/FPKM unavailable)."
           else paste0(" Gene lengths for ", sum(rownames(rv$cts) %in% names(rv$len)), " genes."),
           if (is.null(rv$meta)) "  Next: assign sample groups and press 'Apply groups'."
           else "  Groups applied. Next: tab '2. Design & run' (or '7. Explore').")
  })
  output$group_table <- renderTable({ req(rv$meta); as.data.frame(table(Group = rv$meta$Condition)) })
  output$count_preview <- renderTable({ req(rv$cts); head(rv$cts[, 1:min(8, ncol(rv$cts))], 6) }, rownames = TRUE)

  # ---------------------------------------------------------------- 2. Run DE
  observeEvent(input$run_de, {
    req(rv$cts, rv$meta, length(input$pairs) > 0)
    res <- safely(withProgress(message = "Running differential expression", value = 0, {
      pairs <- all_pairs(unique(rv$meta$Condition))
      comparisons <- pairs[match(input$pairs, pairs$label), c("num", "den", "label")]
      aligned <- align_counts_meta(rv$cts[, rv$meta$sample_id], rv$meta, "Condition", input$ref_level)
      design  <- make_design(aligned$meta, "Condition")
      keep    <- filter_genes(aligned$cts, design$matrix)
      cts_f   <- aligned$cts[keep, ]

      incProgress(0.1, detail = "QC")
      vsd_qc <- make_vst(DESeqDataSetFromMatrix(cts_f, aligned$meta, design$formula), blind = TRUE)

      incProgress(0.2, detail = "DESeq2")
      d <- run_deseq2(cts_f, aligned$meta, design$formula, comparisons, "Condition",
                      input$ref_level, input$fdr)
      e <- NULL
      if (input$run_edger) { incProgress(0.4, detail = "edgeR")
        e <- run_edger_ql(cts_f, design$matrix, comparisons, "Condition", input$ref_level) }

      incProgress(0.2, detail = "Summary")
      s <- summarize_de(d$results, comparisons, e$results, input$fdr, input$lfc)
      list(cts = aligned$cts, meta = aligned$meta, comparisons = comparisons, n_kept = sum(keep),
           vsd_qc = vsd_qc, dds = d$dds, vsd = make_vst(d$dds, blind = FALSE),
           deseq = d$results, edger = e$results, y = e$y,
           summary = s$summary, compare = s$compare, fdr = input$fdr, lfc = input$lfc,
           shrinkage = d$shrinkage)
    }))
    req(res)
    fallback <- names(res$shrinkage)[!res$shrinkage %in% c("apeglm", "ashr")]
    if (length(fallback))
      showNotification(paste0("apeglm/ashr not available: log2FC_shrunk uses '",
                              paste(unique(res$shrinkage[fallback]), collapse = "/"), "' for ",
                              length(fallback), " comparison(s). log2FC, p-values and FDR are unaffected."),
                       type = "warning", duration = 20)
    rv$de <- res; rv$enrichr <- NULL; rv$gsea <- NULL
    updateSelectInput(session, "cmp", choices = res$comparisons$label)
    updateSelectizeInput(session, "gsea_cmps", choices = res$comparisons$label,
                         selected = res$comparisons$label)
    gl <- names(make_gene_lists(res$deseq, res$fdr, res$lfc))
    updateSelectizeInput(session, "enr_lists", choices = gl, selected = gl)
    updateRadioButtons(session, "method", selected = "DESeq2")
  })

  output$de_status <- renderText({
    if (is.null(rv$de)) return("Choose comparisons and press 'Run differential expression'.")
    paste0("Done: ", nrow(rv$de$comparisons), " comparisons, ", rv$de$n_kept,
           " genes tested (FDR < ", rv$de$fdr, ", |log2FC| >= ", rv$de$lfc, ").",
           "\nlog2FC shrinkage: ", paste(unique(rv$de$shrinkage), collapse = ", "))
  })
  output$de_summary <- renderTable({ req(rv$de); rv$de$summary })

  # Output folder: chosen with the Browse button (shinyFiles), else typed
  if (has_pkg("shinyFiles")) {
    out_roots <- c(Home = normalizePath("~"), shinyFiles::getVolumes()())
    shinyFiles::shinyDirChoose(input, "outdir_browse", roots = out_roots, session = session)
  }
  out_dir <- reactive({
    d <- if (has_pkg("shinyFiles")) {
      if (is.list(input$outdir_browse)) shinyFiles::parseDirPath(out_roots, input$outdir_browse) else ""
    } else input$outdir
    if (length(d) == 1 && !is.na(d)) as.character(d) else ""
  })
  output$outdir_show <- renderText(if (nzchar(out_dir())) out_dir() else "No folder chosen")

  observeEvent(input$save_all, {
    if (!nzchar(out_dir())) { showNotification("Choose a folder first.", type = "warning"); return() }
    if (is.null(rv$de))     { showNotification("Run differential expression first.", type = "warning"); return() }
    safely({
      write_de_results(out_dir(), rv$de$deseq, rv$de$dds, rv$de$vsd, rv$de$edger, rv$de$y,
                       rv$de$summary, rv$de$compare, raw_counts = rv$de$cts)
      showNotification(paste("Saved to", out_dir()), type = "message")
    })
  })

  # All result tables as one .zip, saved by the browser (works on a deployed app too)
  output$dl_all <- downloadHandler(
    filename = function() paste0("deg_results_", format(Sys.Date(), "%Y%m%d"), ".zip"),
    content  = function(file) {
      validate(need(rv$de, "Run differential expression first."))
      tmp <- file.path(tempfile("deg_"), "deg_results")
      write_de_results(tmp, rv$de$deseq, rv$de$dds, rv$de$vsd, rv$de$edger, rv$de$y,
                       rv$de$summary, rv$de$compare, raw_counts = rv$de$cts)
      zip_dir(tmp, file)
    })

  # ---------------------------------------------------------------- 3. QC
  qc_lib <- reactive({ req(rv$de); plot_library_sizes(rv$de$cts, rv$de$meta, "Condition") })
  qc_pca <- reactive({ req(rv$de); plot_pca(rv$de$vsd_qc, "Condition") })
  qc_cor <- reactive({ req(rv$de); plot_sample_cor(rv$de$vsd_qc, rv$de$meta, "Condition") })
  output$qc_lib <- renderPlot(readable(qc_lib()), res = 96)
  output$qc_pca <- renderPlot(readable(qc_pca()), res = 96)
  output$qc_cor <- renderPlot(print(qc_cor()), res = 96)

  # ---------------------------------------------------------------- 4. DE results
  cur <- reactive({                         # current comparison: table + group names
    req(rv$de, input$cmp %in% rv$de$comparisons$label)
    i <- match(input$cmp, rv$de$comparisons$label)
    use_edger <- input$method == "edgeR" && !is.null(rv$de$edger)
    list(lab = input$cmp, num = rv$de$comparisons$num[i], den = rv$de$comparisons$den[i],
         method = if (use_edger) "edgeR" else "DESeq2",
         table = if (use_edger) rv$de$edger[[input$cmp]] else rv$de$deseq[[input$cmp]])
  })
  p_volcano <- reactive({ x <- cur(); plot_volcano(x$table, x$num, x$den, paste0(x$method, ": ", x$num, " vs ", x$den),
                                                   rv$de$fdr, rv$de$lfc, input$n_label) })
  p_ma      <- reactive({ x <- cur(); plot_ma(rv$de$deseq[[x$lab]], x$num, x$den, rv$de$fdr) })
  p_heatmap <- reactive({ x <- cur(); plot_de_heatmap(rv$de$vsd, rv$de$deseq[[x$lab]], rv$de$meta, "Condition",
                                                      x$num, x$den, input$n_heatmap, rv$de$fdr) })
  p_agree   <- reactive({ x <- cur(); validate(need(!is.null(rv$de$edger), "edgeR was not run."))
                          plot_method_agreement(rv$de$compare[[x$lab]], x$lab) })

  output$volcano   <- renderPlot(readable(p_volcano()), res = 96)
  output$ma        <- renderPlot(readable(p_ma()), res = 96)
  # Heatmap height grows with the number of genes so every gene name is readable
  de_heatmap_n <- function() tryCatch(length(p_heatmap()$tree_row$labels), error = function(e) 50)
  output$heatmap   <- renderPlot({ p <- p_heatmap(); validate(need(!is.null(p), "Fewer than 2 significant genes.")); draw_pheatmap_padded(p) },
                                 res = 96, height = function() max(450, 180 + 16 * min(de_heatmap_n(), 200)))

  # Volcano: the plotted points (gene, log2FC, -log10 FDR) for hover and selection
  volcano_points <- reactive(p_volcano()$data)

  # Hover: small box next to the pointer with the nearest gene
  output$volcano_tip <- renderUI({
    h <- input$volcano_hover
    req(h, h$coords_css)
    pt <- nearPoints(volcano_points(), h, xvar = "log2FC", yvar = "neglog10", threshold = 6, maxpoints = 1)
    req(nrow(pt) == 1)
    x <- h$coords_css$x; y <- h$coords_css$y
    left <- if (x > 550) x - 190 else x + 14                    # stay inside the plot near the right edge
    div(style = sprintf(paste("position:absolute; left:%dpx; top:%dpx; z-index:100; pointer-events:none;",
                              "background:rgba(255,255,255,0.95); border:1px solid #999; border-radius:4px;",
                              "padding:5px 9px; font-size:12px; box-shadow:0 1px 4px rgba(0,0,0,0.2);"),
                        round(left), round(y + 14)),
        HTML(sprintf("<b><i>%s</i></b><br>log2FC: %.3f<br>-log10 FDR: %.2f<br>FDR: %.3g",
                     htmltools::htmlEscape(pt$gene_id), pt$log2FC, pt$neglog10, pt$padj)))
  })

  # Brush: every gene inside the rectangle, most significant first
  volcano_sel <- reactive({
    validate(need(input$volcano_brush, "Drag a rectangle on the volcano plot to list genes here."))
    d <- brushedPoints(volcano_points(), input$volcano_brush, xvar = "log2FC", yvar = "neglog10")
    d <- d[order(-d$neglog10), ]
    data.frame(gene = d$gene_id, log2FC = signif(d$log2FC, 4), neg_log10_FDR = round(d$neglog10, 3),
               FDR = signif(d$padj, 3), group = as.character(d$class), row.names = NULL)
  })
  output$volcano_sel_n <- renderText({
    d <- volcano_sel()
    paste0(nrow(d), " genes selected", if (nrow(d)) paste0(": ", paste(head(d$gene, 30), collapse = ", "),
                                                             if (nrow(d) > 30) ", ..." else ""))
  })
  output$volcano_sel <- renderDT(datatable(volcano_sel(), rownames = FALSE,
                                           options = list(pageLength = 15, scrollX = TRUE)))
  # Full list of the selected genes, ready to copy (comma separated)
  output$volcano_sel_list <- renderUI({
    d <- tryCatch(volcano_sel(), error = function(e) NULL)
    req(d, nrow(d) > 0)
    copy_js <- paste(
      "var t = document.getElementById('volcano_sel_text'), b = this, old = b.innerHTML;",
      "t.select();",
      "if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(t.value);",
      "else document.execCommand('copy');",
      "b.innerHTML = 'Copied'; setTimeout(function() { b.innerHTML = old; }, 1500);")
    tagList(
      tags$textarea(id = "volcano_sel_text", readonly = NA, rows = 4,
                    style = "width: 100%; font-family: monospace; font-size: 12px; margin-top: 6px;",
                    paste(d$gene, collapse = ", ")),
      tags$button(type = "button", class = "btn btn-default btn-sm", onclick = copy_js,
                  icon("copy"), "Copy gene list"),
      helpText("Paste into 7. Explore > Genes ('...or paste genes' box, then 'Add pasted'),",
               "or use the buttons below to send the genes there directly."),
      br())
  })

  # Send the selected genes to 7. Explore (replace or add to its gene selection), then open that tab
  send_volcano_genes <- function(add = FALSE) {
    d <- tryCatch(volcano_sel(), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) {
      showNotification("No genes selected: drag a rectangle around dots on the volcano plot first.", type = "warning")
      return()
    }
    m <- tryCatch(ex_mat(), error = function(e) NULL)
    if (is.null(m)) {
      showNotification("7. Explore has no data yet (check its sidebar 'Data' settings).", type = "warning")
      return()
    }
    found <- match_genes(d$gene, rownames(m), quiet = TRUE)
    sel   <- if (add) unique(c(input$ex_genes, found)) else found
    updateSelectizeInput(session, "ex_genes", choices = rownames(m), server = TRUE, selected = sel)
    updateNavbarPage(session, "main_nav", selected = "7. Explore")
    miss <- nrow(d) - length(found)
    showNotification(paste0(length(found), " genes ", if (add) "added to" else "sent to", " 7. Explore",
                            if (miss > 0) paste0(" (", miss, " not in the Explore data)") else "",
                            ". Many genes: in Box / violin choose layout 'One panel per gene'."),
                     type = "message", duration = 8)
  }
  observeEvent(input$volcano_to_explore,  send_volcano_genes(add = FALSE))
  observeEvent(input$volcano_add_explore, send_volcano_genes(add = TRUE))

  output$dl_volcano_sel <- downloadHandler(
    filename = function() paste0("Volcano_selected_", cur()$method, "_", cur()$lab, ".csv"),
    content  = function(file) write.csv(volcano_sel(), file, row.names = FALSE))
  output$agreement <- renderPlot(readable(p_agree()), res = 96)
  output$de_table  <- renderDT({
    t <- cur()$table; num <- sapply(t, is.numeric)
    t[num] <- lapply(t[num], signif, 4)
    datatable(t, filter = "top", options = list(pageLength = 20, scrollX = TRUE))
  })
  output$dl_table <- downloadHandler(
    filename = function() paste0(cur()$method, "_", cur()$lab, ".csv"),
    content  = function(file) write.csv(cur()$table, file, row.names = FALSE))

  # ---------------------------------------------------------------- 5. Enrichr
  # Gene lists sent to Enrichr, from the "Genes to test" choice:
  #   all     = every DE gene of the chosen up/down lists
  #   top     = the first N genes of each chosen list (lists are ordered by FDR, smallest first)
  #   volcano = the genes selected with a rectangle on the tab 4 volcano plot
  enr_gene_lists <- function() {
    if (is.null(rv$de)) stop("Run differential expression (tab 2) first.")
    if (identical(input$enr_source, "volcano")) {
      sel <- tryCatch(volcano_sel(), error = function(e) NULL)
      if (is.null(sel) || !nrow(sel))
        stop("No genes selected: in 4. DE results > Volcano, drag a rectangle around dots first.")
      return(setNames(list(sel$gene), paste0("Volcano_selection_", cur()$lab)))
    }
    if (!length(input$enr_lists)) stop("Choose at least one gene list.")
    gl <- make_gene_lists(rv$de$deseq, rv$de$fdr, rv$de$lfc)[input$enr_lists]
    if (identical(input$enr_source, "top")) {
      n <- if (input$enr_top_genes == "custom") input$enr_top_custom else as.integer(input$enr_top_genes)
      if (is.na(n) || n < 1) stop("Top N must be a whole number of at least 1.")
      gl <- setNames(lapply(gl, head, n), paste0(names(gl), "_top", n))
    }
    gl
  }
  output$enr_preview <- renderText({
    gl <- tryCatch(enr_gene_lists(), error = function(e) conditionMessage(e))
    if (is.character(gl) && !is.list(gl)) return(gl)
    paste0("Lists to test (genes):\n", paste0(" ", names(gl), ": ", lengths(gl), collapse = "\n"),
           if (any(lengths(gl) < input$enr_min)) paste0("\n(lists under ", input$enr_min, " genes are skipped)") else "")
  })

  observeEvent(input$run_enrichr, {
    req(rv$de)
    rv$enrichr <- safely(withProgress(message = "Querying Enrichr", {
      gl <- enr_gene_lists()
      p  <- plot_enrichr_dotplot(gl, selected_groups = names(gl), selected_dbs = input$enr_db,
                                 top_n = input$enr_top, min_genes = input$enr_min)
      if (is.null(p)) stop("No enrichment found (or all lists shorter than the minimum).")
      p
    }))
  })
  # Dot plot height grows with the number of gene sets so the (2-line) names stay readable
  dot_terms <- function(p, col) tryCatch(length(unique(p$data[[col]])), error = function(e) 20)
  dot_height_px <- function(n) max(500, 180 + 34 * min(n, 150))
  output$enr_plot  <- renderPlot({ req(rv$enrichr); readable(rv$enrichr) }, res = 96,
                                 height = function() dot_height_px(dot_terms(rv$enrichr, "Term")))
  # Click a bubble: the overlap genes of that term, with their DE results in that comparison
  enr_genes <- reactive({
    validate(need(rv$enrichr, ""), need(input$enr_click, "Click a bubble in the plot to list its genes here."))
    h <- dotplot_click(rv$enrichr$data, input$enr_click, "Comparison", "Term", -rv$enrichr$data$P.value)
    validate(need(nrow(h) == 1, "No bubble there: click on a bubble."))
    lab <- list_comparison(as.character(h$Comparison), rv$de$comparisons$label)
    validate(need(!is.na(lab), "Could not match this gene list to a comparison."))
    i <- match(lab, rv$de$comparisons$label)
    tab <- de_genes_table(strsplit(h$Genes, ";")[[1]], rv$de$deseq[[lab]],
                          rv$de$comparisons$num[i], rv$de$comparisons$den[i], rv$de$dds, rv$de$meta,
                          "Condition", rv$de$fdr, rv$de$lfc)
    list(title = sprintf("%s | %s: %d genes (%s)", h$Term_full, h$Comparison, nrow(tab), lab),
         file = paste0("Enrichr_genes_", make.names(h$Term_full), "_", h$Comparison), table = tab)
  })
  output$enr_genes_title <- renderText(tryCatch(enr_genes()$title, error = function(e) ""))
  output$enr_genes <- renderDT(datatable(enr_genes()$table, rownames = FALSE,
                                         options = list(pageLength = 15, scrollX = TRUE)))
  output$dl_enr_genes <- downloadHandler(
    filename = function() paste0(enr_genes()$file, ".csv"),
    content  = function(file) write.csv(enr_genes()$table, file, row.names = FALSE))

  output$enr_table <- renderDT({ req(rv$enrichr)
    datatable(rv$enrichr$data, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$dl_enr_table <- downloadHandler(
    filename = function() paste0("Enrichr_", input$enr_db, ".csv"),
    content  = function(file) write.csv(rv$enrichr$data, file, row.names = FALSE))

  # ---------------------------------------------------------------- 6. GSEA
  gene_set_cache <- reactiveValues()          # download each collection once
  get_sets <- function(key) {
    if (is.null(gene_set_cache[[key]])) {
      parts <- strsplit(key, "\\|")[[1]]
      gene_set_cache[[key]] <- get_msigdb(parts[1], if (parts[2] == "NA") NA else parts[2])
    }
    gene_set_cache[[key]]
  }

  observeEvent(input$run_gsea, {
    req(rv$de, length(input$gsea_cmps) > 0)
    rv$gsea <- safely(withProgress(message = "Running GSEA", {
      sets <- get_sets(input$gsea_coll)
      incProgress(0.2, detail = paste(length(unique(sets$term)), "gene sets"))
      res <- run_gsea_all(rv$de$deseq[input$gsea_cmps], sets, input$gsea_rank,
                          input$gsea_min, input$gsea_max)
      res$name <- names(gsea_collections)[gsea_collections == input$gsea_coll]
      res$key  <- input$gsea_coll                    # to look up the gene sets' members later
      res
    }))
    req(rv$gsea)
    top <- rv$gsea$table[order(rv$gsea$table$p.adjust), "ID"]
    updateSelectInput(session, "gsea_set", choices = unique(top))
    updateSelectInput(session, "gsea_set_cmp", choices = input$gsea_cmps)
  })

  p_gsea_dot <- reactive({ req(rv$gsea)
    plot_gsea_dotplot(rv$gsea$table, names(rv$gsea$gsea), input$gsea_top, paste("GSEA:", rv$gsea$name)) })
  p_gsea_run <- reactive({ req(rv$gsea, input$gsea_set, input$gsea_set_cmp %in% names(rv$gsea$gsea))
    p <- plot_gsea_running(rv$gsea$gsea[[input$gsea_set_cmp]], input$gsea_set, input$gsea_set_cmp)
    validate(need(!is.null(p), "This gene set was not tested in this comparison (size limits).")); p })

  output$gsea_dot   <- renderPlot(readable(p_gsea_dot()), res = 96,
                                  height = function() dot_height_px(dot_terms(p_gsea_dot(), "Label")))
  output$gsea_run   <- renderPlot(print(p_gsea_run()), res = 96)
  # Click a bubble: genes of that gene set in that comparison, with their DE results
  gsea_genes <- reactive({
    validate(need(rv$gsea, ""), need(input$gsea_click, "Click a bubble in the plot to list its genes here."))
    d <- p_gsea_dot()$data
    h <- dotplot_click(d, input$gsea_click, "Comparison", "Label", d$NES)
    validate(need(nrow(h) == 1, "No bubble there: click on a bubble."))
    lab  <- as.character(h$Comparison); i <- match(lab, rv$de$comparisons$label)
    lead <- strsplit(h$core_enrichment, "/")[[1]]
    genes <- if (input$gsea_genes_show == "lead") lead else {
      sets <- tryCatch(get_sets(rv$gsea$key), error = function(e) NULL)
      validate(need(!is.null(sets), "Gene-set members could not be loaded; showing them needs msigdbr."))
      sets$gene[sets$term == h$ID]
    }
    tab <- de_genes_table(genes, rv$de$deseq[[lab]], rv$de$comparisons$num[i], rv$de$comparisons$den[i],
                          rv$de$dds, rv$de$meta, "Condition", rv$de$fdr, rv$de$lfc)
    tab$leading_edge <- ifelse(toupper(tab$gene) %in% toupper(lead), "yes", "no")
    if (input$gsea_genes_show == "de") tab <- tab[tab$DE != "NS", , drop = FALSE]
    what <- c(lead = "leading-edge genes", de = "DE genes", all = "genes")[[input$gsea_genes_show]]
    list(title = sprintf("%s | %s (NES = %.2f, FDR = %.3g): %d %s", h$ID, lab, h$NES, h$p.adjust, nrow(tab), what),
         file = paste0("GSEA_genes_", h$ID, "_", lab, "_", input$gsea_genes_show), table = tab)
  })
  output$gsea_genes_title <- renderText(tryCatch(gsea_genes()$title, error = function(e) ""))
  output$gsea_genes <- renderDT(datatable(gsea_genes()$table, rownames = FALSE,
                                          options = list(pageLength = 15, scrollX = TRUE)))
  output$dl_gsea_genes <- downloadHandler(
    filename = function() paste0(gsea_genes()$file, ".csv"),
    content  = function(file) write.csv(gsea_genes()$table, file, row.names = FALSE))

  output$gsea_table <- renderDT({ req(rv$gsea)
    t <- rv$gsea$table[, c("Comparison", "ID", "setSize", "NES", "pvalue", "p.adjust", "core_enrichment")]
    t[c("NES", "pvalue", "p.adjust")] <- lapply(t[c("NES", "pvalue", "p.adjust")], signif, 4)
    datatable(t, filter = "top", options = list(pageLength = 15, scrollX = TRUE)) })
  output$dl_gsea_table <- downloadHandler(
    filename = function() paste0("GSEA_", rv$gsea$name, ".csv"),
    content  = function(file) write.csv(rv$gsea$table, file, row.names = FALSE))

  # ---------------------------------------------------------------- 7. Explore
  # Works as soon as counts and groups are loaded (tab 1). Normalized/VST values
  # come from the DESeq2 fit once differential expression has been run (tab 2);
  # before that they are computed here (blind). Fold changes need tab 2.

  # Everything the Explore tab needs; a fresh cache for expression matrices each time
  ex_base <- reactive({
    if (!is.null(rv$de)) {
      return(list(cts = rv$de$cts, meta = rv$de$meta, dds = rv$de$dds, vsd = rv$de$vsd,
                  deseq = rv$de$deseq, comparisons = rv$de$comparisons,
                  fdr = rv$de$fdr, lfc = rv$de$lfc, cache = new.env()))
    }
    validate(need(rv$cts, "Load counts in tab '1. Data'."),
             need(rv$meta, "Assign sample groups in tab '1. Data' (Apply groups)."))
    m <- rv$meta
    rownames(m) <- m$sample_id
    grp <- unique(m$Condition)
    first <- intersect(input$ref_level, grp)                 # reference group (e.g. PBS) first
    m$Condition <- factor(m$Condition, levels = c(first, setdiff(grp, first)))
    list(cts = rv$cts[, m$sample_id, drop = FALSE], meta = m, dds = NULL, vsd = NULL,
         deseq = NULL, comparisons = NULL, fdr = 0.05, lfc = 1, cache = new.env())
  })

  # One expression matrix, computed once per data set
  expr_of <- function(type, log2 = FALSE) {
    b <- ex_base(); key <- paste(type, log2)
    if (is.null(b$cache[[key]])) {
      b$cache[[key]] <- withProgress(message = paste("Computing", type, "values"), {
        tryCatch(get_expression_matrix(b$cts, type, b$dds, b$vsd, rv$len, log2),
                 error = function(e) validate(need(FALSE, conditionMessage(e))))
      })
    }
    b$cache[[key]]
  }

  # Keep only the chosen sample groups (when the columns are samples); keep the axis label
  subset_groups <- function(m) {
    meta <- ex_base()$meta
    if (!length(input$ex_groups) || !all(colnames(m) %in% rownames(meta))) return(m)
    keep <- colnames(m)[as.character(meta[colnames(m), "Condition"]) %in% input$ex_groups]
    validate(need(length(keep) >= 2, "Fewer than 2 samples in the chosen groups."))
    out <- m[, keep, drop = FALSE]
    attr(out, "label") <- attr(m, "label")
    out
  }

  # The data chosen in the sidebar (genes x samples, or genes x comparisons)
  ex_mat <- reactive({
    req(input$ex_source)
    b <- ex_base()
    m <- switch(input$ex_source,
      expr = expr_of(input$ex_type, input$ex_log2),
      fc = {
        validate(need(b$deseq, "Run differential expression (tab 2) to plot fold changes."),
                 need(length(input$ex_fc_cmps) > 0, "Choose at least one comparison."))
        make_fc_matrix(b$deseq, input$ex_fc_value, intersect(input$ex_fc_cmps, names(b$deseq)))
      })
    subset_groups(m)
  })
  ex_meta  <- reactive(ex_base()$meta)
  ex_order <- reactive(if (length(input$ex_groups)) input$ex_groups else levels(ex_meta()$Condition))

  # Keep sidebar choices in step with the data
  observeEvent(ex_base(), {
    b <- ex_base()
    grp <- levels(b$meta$Condition)
    updateSelectizeInput(session, "ex_groups", choices = grp, selected = grp)
    ann <- setdiff(names(b$meta), "sample_id")
    updateSelectizeInput(session, "ex_sc_annot", choices = ann, selected = "Condition")
    updateSelectizeInput(session, "ex_hm_col_annot", choices = ann, selected = "Condition")
    cmps <- if (is.null(b$comparisons)) character(0) else b$comparisons$label
    updateSelectizeInput(session, "ex_fc_cmps", choices = cmps, selected = cmps)
    updateSelectInput(session, "ex_de_cmp", choices = cmps)
    updateSelectizeInput(session, "ex_gc_de", choices = cmps, selected = head(cmps, 2))
    updateSelectizeInput(session, "ex_hm_de", choices = cmps, selected = head(cmps, 2))
  })
  observeEvent(ex_mat(), {
    g <- rownames(ex_mat())
    updateSelectizeInput(session, "ex_genes", choices = g, server = TRUE,
                         selected = match_genes(isolate(input$ex_genes), g, quiet = TRUE))
  })

  # Gene selection: paste, clear, fill with top N
  observeEvent(input$ex_add_paste, {
    req(ex_mat())
    pasted <- parse_genes(input$ex_paste)
    found  <- match_genes(pasted, rownames(ex_mat()), quiet = TRUE)
    miss   <- pasted[!toupper(pasted) %in% toupper(found)]
    if (length(miss)) showNotification(paste("Not in this data:", paste(head(miss, 20), collapse = ", ")),
                                       type = "warning", duration = 10)
    updateSelectizeInput(session, "ex_genes", choices = rownames(ex_mat()), server = TRUE,
                         selected = unique(c(input$ex_genes, found)))
    updateTextAreaInput(session, "ex_paste", value = "")
  })
  observeEvent(input$ex_clear, updateSelectizeInput(session, "ex_genes", choices = rownames(ex_mat()),
                                                    server = TRUE, selected = character(0)))
  observeEvent(input$ex_fill, {
    b <- ex_base(); m <- ex_mat()
    g <- if (input$ex_fill_from == "de") {
      if (is.null(b$deseq) || !nzchar(input$ex_de_cmp)) {
        showNotification("Run differential expression (tab 2) first.", type = "warning"); return()
      }
      intersect(top_de_genes(b$deseq[[input$ex_de_cmp]], input$ex_n, b$fdr, b$lfc, input$ex_de_dir), rownames(m))
    } else top_variable_genes(m, input$ex_n)
    if (!length(g)) showNotification("No genes found.", type = "warning")
    updateSelectizeInput(session, "ex_genes", choices = rownames(m), server = TRUE, selected = g)
  })

  output$ex_status <- renderText({
    m <- ex_mat()
    paste0(nrow(m), " genes x ", ncol(m), " columns\nValue: ", attr(m, "label"),
           "\nSelected genes: ", length(input$ex_genes),
           "\nGene lengths (TPM/FPKM): ", if (is.null(rv$len)) "not loaded" else paste(length(rv$len), "genes"),
           if (is.null(rv$de)) "\nDE not run yet (tab 2):\n VST/normalized computed blind,\n no fold changes." else "")
  })

  sel_genes <- function(min_n = 1) {
    validate(need(length(input$ex_genes) >= min_n,
                  paste0("Select at least ", min_n, " gene", if (min_n > 1) "s", " (sidebar).")))
    input$ex_genes
  }
  # Return a value or show the error message in the plot area
  try_plot <- function(expr) tryCatch(expr, error = function(e) validate(need(FALSE, conditionMessage(e))))

  # ---- Box / violin
  p_ex_box <- reactive({
    genes <- if (length(input$ex_genes)) input$ex_genes else NULL
    validate(need(!is.null(genes) || input$ex_box_mode != "gene", "Select genes (sidebar)."))
    try_plot(plot_box(ex_mat(), genes, ex_meta(), "Condition", type = input$ex_box_type,
                      mode = input$ex_box_mode, group_order = ex_order(), points = input$ex_box_points,
                      log_y = input$ex_box_logy, ncol = box_layout(ex_box_n_genes())$ncol,
                      n_top = input$ex_box_n))
  })

  # Panel layout for n genes: columns x rows. Blank columns and rows = about square;
  # rows only = as many columns as needed; columns given = as many rows as needed.
  box_layout <- function(n) {
    ok <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 1
    nc <- if (ok(input$ex_box_ncol)) as.integer(input$ex_box_ncol) else NA
    nr <- if (ok(input$ex_box_nrow)) as.integer(input$ex_box_nrow) else NA
    n  <- max(1, n)
    if (is.na(nc)) nc <- if (is.na(nr)) ceiling(sqrt(n)) else ceiling(n / nr)
    nc <- min(nc, n)
    list(ncol = nc, nrow = ceiling(n / nc))
  }
  ex_box_n_genes <- reactive(tryCatch(length(ex_box_genes()), error = function(e) 1))
  px <- function(x, default) if (is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 50) x else default

  # Plot size in pixels: one panel per gene = columns x panel width, rows x panel height
  # (+ room for the legend, title and axis labels); other layouts: window width x 650 px.
  ex_box_size <- reactive({
    p <- p_ex_box()
    if (!inherits(p$facet, "FacetWrap")) return(list(w = "auto", h = 650, panels = FALSE))
    n <- length(levels(p$data$gene)); l <- box_layout(n)
    list(w = l$ncol * px(input$ex_box_pw, 220) + 180, h = l$nrow * px(input$ex_box_ph, 220) + 120,
         panels = TRUE, n = n, l = l)
  })
  output$ex_box_css <- renderUI({
    sz <- tryCatch(ex_box_size(), error = function(e) list(w = "auto"))
    tags$style(sprintf("#ex_box_scroll { max-height: %dpx; } #ex_box_inner { width: %s; }",
                       as.integer(px(input$ex_box_win, 750)),
                       if (is.numeric(sz$w)) paste0(sz$w, "px") else "100%"))
  })
  output$ex_box_layout_txt <- renderText({
    sz <- tryCatch(ex_box_size(), error = function(e) NULL)
    if (is.null(sz)) return("")
    if (!sz$panels) return("Panel settings apply to layout 'One panel per gene' (Auto uses it for up to 30 genes).")
    sprintf("%d genes: %d columns x %d rows; plot %d x %d px (scroll inside the window).",
            sz$n, sz$l$ncol, sz$l$nrow, as.integer(sz$w), as.integer(sz$h))
  })

  # ---- Box / violin: statistics (reference group vs comparison group(s))
  # Sample groups in the plotted data, in x-axis order (none for fold-change data)
  ex_box_groups <- reactive({
    m <- tryCatch(ex_mat(), error = function(e) NULL)
    meta <- tryCatch(ex_meta(), error = function(e) NULL)
    if (is.null(m) || is.null(meta) || !all(colnames(m) %in% rownames(meta))) return(character(0))
    group_levels(as.character(meta[colnames(m), "Condition"]), ex_order(), meta, "Condition")
  })
  # Comparison choices = every shown group except the reference (keep the current choice if possible)
  update_box_cmp <- function(g, ref) {
    ch   <- setdiff(g, ref)
    keep <- intersect(isolate(input$ex_box_cmp), ch)
    updateSelectizeInput(session, "ex_box_cmp", choices = ch, selected = if (length(keep)) keep else head(ch, 1))
  }
  observeEvent(ex_box_groups(), {
    g   <- ex_box_groups()
    old <- isolate(input$ex_box_ref)
    ref <- if (length(old) && old %in% g) old else head(g, 1)
    updateSelectInput(session, "ex_box_ref", choices = g, selected = ref)
    update_box_cmp(g, ref)
  }, ignoreNULL = FALSE)
  observeEvent(input$ex_box_ref, update_box_cmp(ex_box_groups(), input$ex_box_ref))

  # Genes in the plot (same choice as plot_box: the selected genes, else the most variable)
  ex_box_genes <- reactive(try_plot(pick_genes(ex_mat(), if (length(input$ex_genes)) input$ex_genes else NULL,
                                               input$ex_box_n)))

  # One row per gene x comparison group, for the genes in the plot
  ex_box_stats <- reactive({
    validate(need(length(ex_box_groups()) >= 2,
                  "Statistics need at least 2 sample groups: plot expression data (sidebar 'Data')."),
             need(input$ex_box_ref %in% ex_box_groups(), "Choose a reference group (Statistics)."),
             need(length(setdiff(intersect(input$ex_box_cmp, ex_box_groups()), input$ex_box_ref)) > 0,
                  "Choose at least one comparison group (Statistics)."))
    m <- ex_mat()
    genes <- ex_box_genes()
    withProgress(message = "Group statistics",
      try_plot(box_group_stats(m, genes, ex_meta(), "Condition", input$ex_box_ref,
                               intersect(input$ex_box_cmp, ex_box_groups()), input$ex_box_test)))
  })
  # DE status (tab 2) and significant Enrichr / GSEA pathways (tabs 5, 6) of the genes in the plot
  ex_box_pfdr <- reactive(if (is.numeric(input$ex_box_pfdr) && !is.na(input$ex_box_pfdr)) input$ex_box_pfdr else 0.05)
  ex_box_paths <- reactive({
    db <- tryCatch(rv$enrichr$labels$title, error = function(e) NULL)
    pathway_hits(ex_box_genes(), if (!is.null(rv$enrichr)) rv$enrichr$data, rv$gsea$table, ex_box_pfdr(),
                 enrichr_db = if (is.character(db)) db else "", gsea_name = rv$gsea$name)
  })
  ex_box_annot <- reactive({
    b <- ex_base()
    gene_context(ex_box_genes(), b$deseq, b$fdr, b$lfc, ex_box_paths(), !is.null(rv$enrichr), !is.null(rv$gsea))
  })

  # Table shown and downloaded: statistics + DE status + pathways (one row per gene x comparison
  # group). Without statistics (e.g. fold-change data, no comparison group): DE status + pathways.
  ex_box_table <- reactive({
    ann <- ex_box_annot()
    s <- tryCatch(ex_box_stats(), error = function(e) e)
    if (inherits(s, "error")) {
      validate(need(!is.null(ann), conditionMessage(s)))
      attr(ann, "note") <- conditionMessage(s)
      return(ann)
    }
    if (is.null(ann)) return(s)
    out <- cbind(s, ann[match(s$gene, ann$gene), -1, drop = FALSE])
    rownames(out) <- NULL
    attr(out, "multi") <- attr(s, "multi")
    out
  })

  # Rounded copy for display
  box_stats_show <- function(s) {
    num <- intersect(c("mean_ref", "mean_comparison", "difference"), names(s))
    s[num] <- lapply(s[num], signif, 4)
    pc <- intersect(c("p_value", "ANOVA_p", "FDR_genes"), names(s))
    s[pc] <- lapply(s[pc], signif, 3)
    if ("ANOVA_p" %in% names(s) && !isTRUE(attr(s, "multi"))) s$ANOVA_p <- NULL
    s
  }
  fmt_p <- function(p) ifelse(is.na(p), "NA", formatC(p, digits = 2, format = "g"))

  # Plot as shown: optionally the p-value in each gene's panel title (one panel per gene)
  p_ex_box_shown <- reactive({
    p <- p_ex_box()
    if (!isTRUE(input$ex_box_pshow) || !inherits(p$facet, "FacetWrap")) return(p)
    s <- tryCatch(ex_box_stats(), error = function(e) NULL)
    if (is.null(s)) return(p)
    multi <- isTRUE(attr(s, "multi"))
    genes <- levels(p$data$gene)
    lab <- vapply(genes, function(g) {
      x <- s[s$gene == g, ]
      if (!nrow(x)) return(g)
      if (multi) paste0(g, "\nANOVA p = ", fmt_p(x$ANOVA_p[1]))
      else paste0(g, "\np = ", fmt_p(x$p_value[1]), " ", x$signif[1])
    }, character(1))
    p + facet_wrap(~ gene, scales = "free_y", ncol = box_layout(length(genes))$ncol, labeller = as_labeller(lab))
  })
  output$ex_box <- renderPlot(readable(p_ex_box_shown()), res = 96,
                              width  = function() tryCatch(ex_box_size()$w, error = function(e) "auto"),
                              height = function() tryCatch(ex_box_size()$h, error = function(e) 650))

  # Hover: box next to the pointer with the p-values, DE status and pathway counts of the gene panel
  output$ex_box_tip <- renderUI({
    h <- input$ex_box_hover
    req(h, h$coords_css, h$panelvar1)
    s <- tryCatch(ex_box_table(), error = function(e) NULL)
    req(s)
    x <- s[s$gene == h$panelvar1, , drop = FALSE]
    req(nrow(x) > 0)
    lines <- character(0)
    if ("p_value" %in% names(x)) {
      lines <- c(if (isTRUE(attr(s, "multi")))
                   sprintf("ANOVA p = %s (FDR %s)<br>Tukey HSD vs reference:", fmt_p(x$ANOVA_p[1]), fmt_p(x$FDR_genes[1]))
                 else sprintf("%s (FDR %s)", x$test[1], fmt_p(x$FDR_genes[1])),
                 sprintf("%s vs %s: p = %s %s", htmltools::htmlEscape(x$comparison),
                         htmltools::htmlEscape(x$reference), fmt_p(x$p_value), x$signif))
    }
    de_cols <- grep("^DE_", names(x), value = TRUE)
    if (length(de_cols)) {
      calls <- unlist(x[1, de_cols]); is_up_down <- calls %in% c("Up", "Down")
      lines <- c(lines, paste0("<b>DE:</b> ", if (any(is_up_down))
        paste(htmltools::htmlEscape(sub("^DE_", "", de_cols[is_up_down])), calls[is_up_down], collapse = ", ")
        else "not DE in any comparison"))
    }
    if ("n_Enrichr" %in% names(x)) lines <- c(lines, sprintf("<b>Enrichr:</b> %d significant term(s)", x$n_Enrichr[1]))
    if ("n_GSEA" %in% names(x))    lines <- c(lines, sprintf("<b>GSEA:</b> leading edge of %d significant set(s)", x$n_GSEA[1]))
    req(length(lines) > 0)
    head_line <- lines[1]; lines <- lines[-1]
    cx <- h$coords_css$x; cy <- h$coords_css$y
    left <- if (cx > 500) cx - 280 else cx + 14
    div(style = sprintf(paste("position:absolute; left:%dpx; top:%dpx; z-index:100; pointer-events:none;",
                              "background:rgba(255,255,255,0.95); border:1px solid #999; border-radius:4px;",
                              "padding:5px 9px; font-size:12px; box-shadow:0 1px 4px rgba(0,0,0,0.2);"),
                        round(left), round(cy + 14)),
        HTML(paste0("<b><i>", htmltools::htmlEscape(x$gene[1]), "</i></b><br>", head_line, "<br>",
                    paste(lines, collapse = "<br>"))))
  })

  # Click a gene panel: its comparisons in a table
  ex_box_sel <- reactive({
    validate(need(input$ex_box_click, "Click a gene panel of the plot to list its comparisons here."),
             need(input$ex_box_click$panelvar1, "Click inside a gene panel (layout 'One panel per gene')."))
    s <- ex_box_table()
    g <- input$ex_box_click$panelvar1
    x <- s[s$gene == g, , drop = FALSE]
    validate(need(nrow(x) > 0, "No statistics for this gene."))
    attr(x, "multi") <- attr(s, "multi")
    x
  })
  output$ex_box_sel_title <- renderText(tryCatch({
    x <- ex_box_sel()
    if (!"p_value" %in% names(x)) x$gene[1]
    else if (isTRUE(attr(x, "multi")))
      sprintf("%s | ANOVA over %s (p = %s); Tukey HSD vs %s", x$gene[1],
              paste(c(x$reference[1], x$comparison), collapse = ", "), fmt_p(x$ANOVA_p[1]), x$reference[1])
    else sprintf("%s | %s vs %s (%s): p = %s", x$gene[1], x$comparison[1], x$reference[1],
                 x$test[1], fmt_p(x$p_value[1]))
  }, error = function(e) ""))
  output$ex_box_sel <- renderDT({                  # pathway names are listed in the table below
    x <- box_stats_show(ex_box_sel())
    datatable(x[, setdiff(names(x), c("Enrichr_pathways", "GSEA_pathways")), drop = FALSE], rownames = FALSE,
              options = list(dom = "t", scrollX = TRUE))
  })
  # Significant pathways that contain the clicked gene
  ex_box_sel_paths <- reactive({
    g <- ex_box_sel()$gene[1]
    validate(need(!is.null(rv$enrichr) || !is.null(rv$gsea),
                  "Run Enrichr (tab 5) or GSEA (tab 6) to list the pathways of this gene."))
    p <- ex_box_paths()
    p <- p[p$gene == g, setdiff(names(p), "gene"), drop = FALSE]
    p$FDR <- signif(p$FDR, 3); p$NES <- round(p$NES, 2)
    p
  })
  output$ex_box_sel_paths_title <- renderText(tryCatch(
    sprintf("%s: %d significant pathway(s) (FDR < %s; GSEA = leading-edge genes)",
            ex_box_sel()$gene[1], nrow(ex_box_sel_paths()), ex_box_pfdr()),
    error = function(e) ""))
  output$ex_box_sel_paths <- renderDT(datatable(ex_box_sel_paths(), rownames = FALSE,
                                                options = list(pageLength = 10, scrollX = TRUE)))

  # Every gene in the plot
  output$ex_box_stats_title <- renderText(tryCatch({
    s <- ex_box_table(); b <- ex_base()
    what <- c(if ("p_value" %in% names(s))
                sprintf("%s on %s (FDR_genes = Benjamini-Hochberg over genes)", s$test[1], attr(ex_mat(), "label")),
              if (!is.null(b$deseq)) sprintf("DE status: FDR < %s and |log2FC| >= %s (tab 2)", b$fdr, b$lfc),
              if (!is.null(rv$enrichr) || !is.null(rv$gsea))
                sprintf("pathways: FDR < %s (Enrichr terms of tab 5; GSEA leading edge of tab 6)", ex_box_pfdr()))
    paste0(length(unique(s$gene)), " genes. ", paste(what, collapse = "; "),
           if (!is.null(attr(s, "note"))) paste0(". No statistics: ", attr(s, "note")) else "")
  }, error = function(e) "Statistics, DE status and pathways"))
  output$ex_box_stats <- renderDT(datatable(box_stats_show(ex_box_table()), rownames = FALSE, filter = "top",
                                            options = list(pageLength = 15, scrollX = TRUE)))
  output$dl_ex_box_stats <- downloadHandler(
    filename = function() paste0("box_stats_", input$ex_box_ref, "_vs_",
                                 paste(input$ex_box_cmp, collapse = "_"), ".csv"),
    content  = function(file) write.csv(ex_box_table(), file, row.names = FALSE))

  # ---- PCA
  ex_pca <- reactive({
    genes <- if (input$ex_pca_genes == "sel") sel_genes(3) else NULL
    try_plot(run_pca(ex_mat(), genes, input$ex_pca_n, scale = input$ex_pca_scale))
  })
  pcs_ok <- function(k) { validate(need(all(k <= ncol(ex_pca()$loadings)),
                                        paste("Only", ncol(ex_pca()$loadings), "PCs available."))); k }
  p_ex_pca_scores  <- reactive(plot_pca_scores(ex_pca(), ex_meta(), "Condition",
                                               pcs_ok(c(input$ex_pca_x, input$ex_pca_y)),
                                               input$ex_pca_label, input$ex_pca_ellipse,
                                               title = paste("PCA:", attr(ex_mat(), "label"))))
  p_ex_pca_scree   <- reactive(plot_pca_scree(ex_pca()))
  p_ex_pca_contrib <- reactive(plot_pca_contrib(ex_pca(), pcs_ok(input$ex_pca_cpc), input$ex_pca_cn))
  p_ex_pca_load    <- reactive(plot_pca_loadings(ex_pca(), pcs_ok(c(input$ex_pca_x, input$ex_pca_y))))
  ex_pca_tab       <- reactive(pca_top_features(ex_pca(), 1:min(5, ncol(ex_pca()$loadings)), input$ex_pca_cn))
  output$ex_pca_scores  <- renderPlot(readable(p_ex_pca_scores()), res = 96)
  output$ex_pca_scree   <- renderPlot(readable(p_ex_pca_scree()), res = 96)
  output$ex_pca_contrib <- renderPlot(readable(p_ex_pca_contrib()), res = 96)
  output$ex_pca_load    <- renderPlot(readable(p_ex_pca_load()), res = 96)
  output$ex_pca_table   <- renderDT(datatable(ex_pca_tab(), filter = "top", options = list(pageLength = 20)))
  output$dl_ex_pca_table <- downloadHandler(function() "PCA_top_genes.csv",
                                            function(file) write.csv(ex_pca_tab(), file, row.names = FALSE))
  output$dl_ex_pca_scores_tab <- downloadHandler(function() "PCA_sample_scores.csv",
                                                 function(file) write.csv(ex_pca()$scores, file, row.names = FALSE))

  # ---- Line chart
  p_ex_line <- reactive({
    try_plot(plot_lines(ex_mat(), sel_genes(1), ex_meta(), "Condition", summarise = input$ex_line_sum,
                        error = input$ex_line_err, group_order = ex_order(), scale_rows = input$ex_line_z,
                        facet = input$ex_line_facet, log_y = input$ex_line_logy))
  })
  output$ex_line <- renderPlot(readable(p_ex_line()), res = 96)

  # ---- Sample correlation (read counts of the selected / most variable genes)
  ex_sc <- reactive({
    m <- if (input$ex_sc_data == "current") ex_mat() else subset_groups(expr_of(input$ex_sc_data))
    genes <- if (input$ex_sc_genes == "sel") sel_genes(3) else NULL
    meta <- ex_meta()
    try_plot(plot_sample_correlation(m, meta[intersect(rownames(meta), colnames(m)), , drop = FALSE],
                                     input$ex_sc_annot, genes, input$ex_sc_n, input$ex_sc_method,
                                     input$ex_sc_log2, input$ex_sc_numbers, input$ex_sc_cluster))
  })
  p_ex_sc <- reactive(ex_sc()$plot)
  output$ex_sc <- renderPlot(print(p_ex_sc()), res = 96)
  output$dl_ex_sc_table <- downloadHandler(
    function() paste0("sample_correlation_", input$ex_sc_method, ".csv"),
    function(file) write.csv(round(ex_sc()$cor, 4), file))

  # ---- Gene correlation (TPM / FPKM / read counts of the selected genes)
  ex_gc <- reactive({
    m <- if (input$ex_gc_data == "current") ex_mat() else subset_groups(expr_of(input$ex_gc_data))
    genes <- if (input$ex_gc_genes == "sel") sel_genes(2) else top_variable_genes(log2(pmax(m, 0) + 1), input$ex_gc_n)
    b <- ex_base()
    annot <- if (length(input$ex_gc_de) && !is.null(b$deseq))
      de_status_annotation(genes, b$deseq, input$ex_gc_de, b$fdr, b$lfc) else NULL
    try_plot(plot_gene_correlation(m, genes, input$ex_gc_method, input$ex_gc_log2, annot,
                                   input$ex_gc_numbers && length(genes) <= 30, input$ex_gc_cluster,
                                   title = sprintf("Gene correlation (%s, %s)", input$ex_gc_method,
                                                   attr(m, "label"))))
  })
  p_ex_gc <- reactive(ex_gc()$plot)
  output$ex_gc <- renderPlot(print(p_ex_gc()), res = 96)
  output$ex_gc_table <- renderDT(datatable(ex_gc()$pairs, filter = "top", options = list(pageLength = 15)))
  output$dl_ex_gc_table <- downloadHandler(
    function() paste0("gene_correlation_pairs_", input$ex_gc_method, ".csv"),
    function(file) write.csv(ex_gc()$pairs, file, row.names = FALSE))

  # ---- Heatmap
  observeEvent(input$ex_hm_coll, {                      # gene sets of the chosen collection
    if (!nzchar(input$ex_hm_coll)) { updateSelectizeInput(session, "ex_hm_sets", choices = character(0)); return() }
    sets <- safely(withProgress(message = "Loading gene sets", get_sets(input$ex_hm_coll)))
    req(sets)
    updateSelectizeInput(session, "ex_hm_sets", choices = sort(unique(sets$term)), server = TRUE)
  })
  observeEvent(input$ex_hm_annot_file, {
    rv$row_annot <- safely(read_gene_annotation(input$ex_hm_annot_file$datapath))
  })
  observeEvent(input$ex_hm_annot_clear, rv$row_annot <- NULL)

  ex_hm_genes <- reactive({
    m <- ex_mat(); b <- ex_base()
    switch(input$ex_hm_genes,
      sel = sel_genes(2),
      var = top_variable_genes(m, input$ex_hm_n),
      de  = {
        validate(need(b$deseq, "Run differential expression (tab 2) for DE genes."))
        cmps <- if (input$ex_source == "fc") intersect(input$ex_fc_cmps, names(b$deseq)) else names(b$deseq)
        intersect(unique(unlist(lapply(b$deseq[cmps], top_de_genes, n = input$ex_hm_n,
                                       fdr_cutoff = b$fdr, lfc_cutoff = b$lfc))), rownames(m))
      })
  })

  ex_hm <- reactive({
    m <- ex_mat(); b <- ex_base(); genes <- ex_hm_genes()
    validate(need(length(genes) >= 2, "Fewer than 2 genes to plot."))
    meta <- ex_meta()

    # Column annotation: sample metadata, or numerator/denominator for fold changes
    col_annot <- if (all(colnames(m) %in% rownames(meta)) && length(input$ex_hm_col_annot)) {
      meta[, input$ex_hm_col_annot, drop = FALSE]
    } else if (input$ex_source == "fc") comparison_annotation(b$comparisons) else NULL

    # Row annotation: DE status + gene-set membership + uploaded classes
    parts <- list()
    if (length(input$ex_hm_de) && !is.null(b$deseq))
      parts$de <- de_status_annotation(genes, b$deseq, input$ex_hm_de, b$fdr, b$lfc)
    if (nzchar(input$ex_hm_coll) && length(input$ex_hm_sets))
      parts$sets <- tryCatch(gene_set_annotation(genes, get_sets(input$ex_hm_coll), input$ex_hm_sets),
                             error = function(e) { showNotification(conditionMessage(e), type = "warning"); NULL })
    if (!is.null(rv$row_annot)) parts$user <- align_annotation(rv$row_annot, genes)
    row_annot <- if (length(parts)) do.call(cbind, unname(parts)) else NULL

    orgdb <- if (input$ex_hm_labels != "symbol" && requireNamespace("org.Mm.eg.db", quietly = TRUE))
      org.Mm.eg.db::org.Mm.eg.db else NULL
    sig <- if (input$ex_source == "fc" && input$ex_hm_sig && input$ex_fc_value != "stat")
      make_padj_matrix(b$deseq, colnames(m), rownames(m)) else NULL
    k <- if (is.na(input$ex_hm_k)) NA else input$ex_hm_k
    zl <- if (is.na(input$ex_hm_zlim)) NULL else input$ex_hm_zlim

    ph <- try_plot(plot_heatmap(
      m, genes, scale = input$ex_hm_scale, zlim = zl,
      annotation_col = col_annot, annotation_row = row_annot,
      cluster_rows = input$ex_hm_crow, cluster_cols = input$ex_hm_ccol,
      distance = input$ex_hm_dist, method = input$ex_hm_method, cutree_rows = k,
      row_labels = gene_labels(genes, input$ex_hm_labels, orgdb), show_rownames = input$ex_hm_rownames,
      sig = sig, sig_cutoff = b$fdr,
      center = if (input$ex_source == "fc") TRUE else NULL,
      column_order = column_order(m, meta, "Condition", ex_order())))
    list(plot = ph, k = k, n = length(genes))
  })
  p_ex_hm <- reactive(ex_hm()$plot)
  output$ex_hm <- renderPlot(print(p_ex_hm()), res = 96,
                             height = function() 140 + 16 * min(150, max(25, tryCatch(ex_hm()$n, error = function(e) 25))))
  output$dl_ex_hm_clusters <- downloadHandler(
    function() "heatmap_gene_clusters.csv",
    function(file) write.csv(heatmap_gene_clusters(ex_hm()$plot, ex_hm()$k), file, row.names = FALSE))

  # ---------------------------------------------------------------- Plot downloads
  # Each plot: a download button + a pdf/tiff selector (see plot_download_ui)
  add_plot_download <- function(id, plot_fun, name_fun, width = 8, height = 6) {
    output[[id]] <- downloadHandler(
      filename = function() paste0(name_fun(), ".", input[[paste0(id, "_fmt")]]),
      content  = function(file) {
        w <- if (is.function(width)) width() else width
        h <- if (is.function(height)) height() else height
        f <- save_plot(readable(plot_fun()), tempfile(), w, h, format = input[[paste0(id, "_fmt")]])
        file.copy(f, file)
      })
  }
  add_plot_download("dl_qc_lib",    qc_lib,     function() "QC_library_sizes")
  add_plot_download("dl_qc_pca",    qc_pca,     function() "QC_PCA")
  add_plot_download("dl_qc_cor",    qc_cor,     function() "QC_sample_correlation", 9, 8)
  add_plot_download("dl_volcano",   p_volcano,  function() paste0("Volcano_", cur()$method, "_", cur()$lab))
  add_plot_download("dl_ma",        p_ma,       function() paste0("MA_", cur()$lab))
  add_plot_download("dl_heatmap",   reactive({ p <- p_heatmap(); function() draw_pheatmap_padded(p) }),
                    function() paste0("Heatmap_", cur()$lab), 8,
                    function() heatmap_height(de_heatmap_n()))
  add_plot_download("dl_agreement", p_agree,    function() paste0("DESeq2_vs_edgeR_", cur()$lab))
  add_plot_download("dl_enr",       reactive(rv$enrichr), function() paste0("Enrichr_", input$enr_db), 12,
                    function() dotplot_height(dot_terms(rv$enrichr, "Term"), 2) * 1.3)
  add_plot_download("dl_gsea_dot",  p_gsea_dot, function() paste0("GSEA_dotplot_", rv$gsea$name), 12,
                    function() dotplot_height(dot_terms(p_gsea_dot(), "Label"), 2) * 1.3)
  add_plot_download("dl_gsea_run",  p_gsea_run, function() paste0("GSEA_", input$gsea_set, "_", input$gsea_set_cmp), 7, 5)

  ex_name <- function(x) paste0(x, "_", if (input$ex_source == "expr") input$ex_type else input$ex_source)
  add_plot_download("dl_ex_box",         p_ex_box_shown,   function() ex_name("box"),
                    function() { w <- tryCatch(ex_box_size()$w, error = function(e) "auto"); if (is.numeric(w)) w / 96 else 10 },
                    function() { sz <- tryCatch(ex_box_size(), error = function(e) NULL); if (isTRUE(sz$panels)) sz$h / 96 else 7 })
  add_plot_download("dl_ex_pca_scores",  p_ex_pca_scores,  function() ex_name("PCA"), 8, 6)
  add_plot_download("dl_ex_pca_scree",   p_ex_pca_scree,   function() ex_name("PCA_scree"), 7, 5)
  add_plot_download("dl_ex_pca_contrib", p_ex_pca_contrib, function() ex_name(paste0("PCA_contrib_PC", input$ex_pca_cpc)), 7, 7)
  add_plot_download("dl_ex_pca_load",    p_ex_pca_load,    function() ex_name("PCA_loadings"), 8, 6)
  add_plot_download("dl_ex_line",        p_ex_line,        function() ex_name("line"), 9, 6)
  add_plot_download("dl_ex_sc",          p_ex_sc,          function() paste0("sample_correlation_", input$ex_sc_method), 9, 8)
  add_plot_download("dl_ex_gc",          p_ex_gc,          function() paste0("gene_correlation_", input$ex_gc_method), 9, 8)
  add_plot_download("dl_ex_hm",          p_ex_hm,          function() ex_name("heatmap"), 9,
                    function() heatmap_height(ex_hm()$n, input$ex_hm_rownames))

  # ---------------------------------------------------------------- 4. DE results > Venn diagram
  venn_server(input, output, session, rv, ex_mat, add_plot_download)                  # VENN
}

shinyApp(ui, server)

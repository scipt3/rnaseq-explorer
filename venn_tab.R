# =============================================================================
# venn_tab.R — "Venn diagram" tab inside "4. DE results" of app.R
#
# Questions it answers (2 or 3 comparisons at a time)
#   1. Which DE genes are shared between treatments?           -> Venn diagram
#   2. Do they change in the same direction in each treatment? -> log2FC heatmap of the
#                                                                 clicked Venn region
#   3. Which genes show a different trend?                     -> drag a box on that heatmap
#                                                                 (or choose a trend): second heatmap
#
# How the user works through the tab
#   sidebar     choose 2-3 comparisons and the method (DESeq2 / edgeR)
#   volcanoes   optional: drag a rectangle on a volcano to use only the genes inside it
#               (no rectangle = all DE genes at the cut-offs of tab 2)
#   A. Venn     click a region              -> its genes go to heatmap B
#   B. heatmap  drag a box over some rows   -> these genes go to heatmap C
#   C. heatmap  the chosen genes, with gene names
#   table       genes of B or C: copy, download, or send to "7. Explore"
#
# How it is connected to app.R (every edit there is marked "VENN")
#   source("venn_tab.R", local = TRUE)   after functions.R and viz_functions.R
#   venn_sidebar_ui()         in the sidebar of tab 4
#   venn_tab_ui()             in the tabsetPanel of tab 4 (which has id = "de_tabs")
#   venn_server(...)          at the end of server()
#
# Functions used from functions.R:     is_de, plot_volcano, plot_font_size
#                from viz_functions.R: match_genes, heatmap_height
#                from app.R:           plot_download_ui
# No packages other than those app.R already uses (ggplot2, shiny, DT).
#
# Sections
#   V1. Gene sets and Venn regions
#   V2. Direction of change (trend)
#   V3. Plots: small volcano, Venn diagram, log2FC heatmap
#   V4. User interface
#   V5. Server
#
# A Venn REGION is written as a text key with one digit per comparison:
#   "111" = in all three sets, "110" = in sets 1 and 2 but not 3, "001" = only in set 3
# =============================================================================

VENN_MAX     <- 3                                  # most comparisons in one diagram
VENN_COLOURS <- c("#F7E81E", "#3F7FC1", "#EE5A5A")  # circle colours of sets 1, 2, 3
VENN_TAB     <- "Venn diagram"                     # tab title; also its value in input$de_tabs
VENN_MAX_EXPLORE <- 100                            # most genes sent to "7. Explore" (it draws one panel per gene)
VENN_MAX_CLUSTER <- 4000                           # more genes than this: no row dendrogram (memory)


# =============================================================================
# V1. Gene sets and Venn regions
# =============================================================================

# Genes of ONE comparison that go into the Venn diagram.
#   pts:     data of plot_volcano(): gene_id, log2FC, padj, neglog10 (one row per gene)
#   brush:   the rectangle dragged on that volcano (input$..._brush), or NULL
#   de_only: TRUE = of the genes inside the rectangle keep only DE genes
# No rectangle: all DE genes (FDR < fdr and |log2FC| >= lfc).
venn_gene_set <- function(pts, brush = NULL, de_only = TRUE, fdr = 0.05, lfc = 1) {
  de <- is_de(pts$log2FC, pts$padj, fdr, lfc)
  if (is.null(brush)) return(pts$gene_id[de])
  inside <- pts$log2FC   >= brush$xmin & pts$log2FC   <= brush$xmax &
            pts$neglog10 >= brush$ymin & pts$neglog10 <= brush$ymax
  pts$gene_id[inside & (de | !de_only)]
}

# Region key of every gene that is in at least one set.
#   sets: list of 2-3 gene vectors. Returns a named vector: gene -> key, e.g. "110"
venn_membership <- function(sets) {
  genes <- unique(unlist(sets, use.names = FALSE))
  if (!length(genes)) return(setNames(character(0), character(0)))
  bits <- lapply(sets, function(s) as.integer(genes %in% s))
  setNames(do.call(paste0, unname(bits)), genes)
}

# All region keys for k sets, e.g. k = 2: "10" "01" "11"
venn_keys <- function(k) {
  g <- expand.grid(rep(list(0:1), k))
  setdiff(do.call(paste0, unname(as.list(g))), strrep("0", k))
}

# "110" -> c(TRUE, TRUE, FALSE)
venn_key_bits <- function(key) strsplit(key, "")[[1]] == "1"

# Region key in words, for titles
venn_region_name <- function(key, labels) {
  inn <- venn_key_bits(key)
  if (all(inn)) return(if (length(labels) == 2) "shared by both comparisons" else
                       paste("shared by all", length(labels), "comparisons"))
  if (sum(inn) == 1) return(paste("only in", labels[inn]))
  paste0("in ", paste(labels[inn], collapse = " and "), ", not in ", paste(labels[!inn], collapse = ", "))
}

# Circle centres (all radius 1): two on top, the third below, as in a classic Venn diagram
venn_circles <- function(k) {
  if (k == 2) data.frame(x = c(-0.6, 0.6), y = c(0, 0))
  else        data.frame(x = c(-0.6, 0.6, 0), y = c(0.35, 0.35, -0.69))
}

# Which region contains the point (x, y)? Returns its key, or NULL outside every circle.
venn_region_at <- function(x, y, k) {
  cc  <- venn_circles(k)
  key <- paste(as.integer((x - cc$x)^2 + (y - cc$y)^2 <= 1), collapse = "")
  if (grepl("1", key)) key else NULL
}

# Where to write the count of each region: the middle of the region, found as the
# grid point that is farthest from every circle line.
venn_label_positions <- function(k) {
  cc  <- venn_circles(k)
  g   <- expand.grid(x = seq(-1.7, 1.7, 0.02), y = seq(-1.8, 1.4, 0.02))
  r   <- vapply(seq_len(k), function(i) sqrt((g$x - cc$x[i])^2 + (g$y - cc$y[i])^2), numeric(nrow(g)))
  key <- apply(r <= 1, 1, function(b) paste(as.integer(b), collapse = ""))
  gap <- apply(abs(r - 1), 1, min)                  # distance to the nearest circle line
  do.call(rbind, lapply(venn_keys(k), function(ky) {
    i <- which(key == ky)
    i <- i[gap[i] >= max(gap[i]) - 1e-6]            # ties are symmetric: use their average
    data.frame(key = ky, x = mean(g$x[i]), y = mean(g$y[i]))
  }))
}

# Outline of one region (to highlight the clicked one). It is made of the parts of each
# circle that lie on the correct side (inside / outside) of all the other circles.
venn_region_outline <- function(key, k) {
  cc <- venn_circles(k); inn <- venn_key_bits(key)
  th <- seq(0, 2 * pi, length.out = 721)
  do.call(rbind, lapply(seq_len(k), function(i) {
    d  <- data.frame(x = cc$x[i] + cos(th), y = cc$y[i] + sin(th))
    ok <- rep(TRUE, nrow(d))
    for (j in setdiff(seq_len(k), i))
      ok <- ok & (((d$x - cc$x[j])^2 + (d$y - cc$y[j])^2 <= 1) == inn[j])
    d$arc <- paste(i, cumsum(c(TRUE, diff(ok) != 0)))   # one group per unbroken arc
    d[ok, ]
  }))
}


# =============================================================================
# V2. Direction of change (trend)
# =============================================================================

# One row per gene of a Venn region: trend + log2FC and FDR in every chosen comparison.
#   tables: named list of DE tables (DESeq2 or edgeR: gene_id, log2FC, padj), one per comparison
#   key:    the region. Only comparisons whose set contains the genes are used for the trend;
#           the others are written as "-" in `pattern`
# trend:   "Same direction" / "Different trends" ("One comparison" if the region is in one set only)
# pattern: direction in each comparison, in the order chosen, e.g. "Down / Up / Up"
#          (Up = higher in the numerator, the first group of the comparison name)
venn_gene_table <- function(genes, tables, key) {
  labs <- names(tables); inn <- venn_key_bits(key)
  get  <- function(col) {
    m <- vapply(tables, function(d) as.numeric(d[[col]][match(genes, d$gene_id)]), numeric(length(genes)))
    matrix(m, nrow = length(genes), dimnames = list(genes, labs))
  }
  fc <- get("log2FC"); fdr <- get("padj")
  dirs <- ifelse(fc > 0, "Up", "Down")
  dirs[, !inn] <- "-"
  n_up <- rowSums(dirs == "Up")
  out <- data.frame(gene = genes,
                    trend = if (sum(inn) == 1) rep("One comparison", length(genes)) else
                      ifelse(n_up == 0 | n_up == sum(inn), "Same direction", "Different trends"),
                    pattern = apply(dirs, 1, paste, collapse = " / "),
                    stringsAsFactors = FALSE)
  colnames(fc) <- paste0("log2FC_", labs); colnames(fdr) <- paste0("FDR_", labs)
  out <- cbind(out, fc, fdr)
  # genes with different trends first, then the most significant
  best <- suppressWarnings(apply(fdr[, inn, drop = FALSE], 1, min, na.rm = TRUE))
  out  <- out[order(out$trend != "Different trends", best), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# log2FC matrix (genes x comparisons) back from venn_gene_table(), for the heatmaps
venn_fc_matrix <- function(tab, labs) {
  m <- as.matrix(tab[paste0("log2FC_", labs)])
  dimnames(m) <- list(tab$gene, labs)
  m
}


# =============================================================================
# V3. Plots
# =============================================================================

# Small volcano for dragging a rectangle (same points as the "Volcano" tab, less text)
venn_plot_volcano <- function(pts, label, fdr = 0.05, lfc = 1) {
  de <- is_de(pts$log2FC, pts$padj, fdr, lfc)
  pts$call <- factor(ifelse(!de, "NS", ifelse(pts$log2FC > 0, "Up", "Down")), levels = c("Up", "Down", "NS"))
  xm <- max(abs(pts$log2FC), na.rm = TRUE)
  ggplot(pts, aes(log2FC, neglog10, colour = call)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_colour_manual(values = c(Up = "#c0392b", Down = "#2e6fb5", NS = "grey75"), guide = "none") +
    geom_vline(xintercept = c(-lfc, lfc), linetype = 2, colour = "grey40") +
    geom_hline(yintercept = -log10(fdr), linetype = 2, colour = "grey40") +
    coord_cartesian(xlim = c(-xm, xm)) + theme_bw(base_size = plot_font_size() - 2) +
    theme(plot.title = element_text(size = plot_font_size() - 2, face = "bold")) +
    labs(title = label, x = "log2 fold change", y = "-log10 FDR",
         subtitle = sprintf("DE: %d up, %d down", sum(pts$call == "Up"), sum(pts$call == "Down")))
}

# Venn diagram of 2-3 gene sets. Circles have equal size (areas are NOT proportional).
#   member:   venn_membership(); labels: comparison names; selected: key of the outlined region
venn_plot <- function(member, labels, selected = NULL) {
  k  <- length(labels); cc <- venn_circles(k)
  th <- seq(0, 2 * pi, length.out = 181)
  set_n <- vapply(seq_len(k), function(i) sum(substr(member, i, i) == "1"), integer(1))
  leg   <- sprintf("%s (%d genes)", labels, set_n)               # legend text
  circ  <- do.call(rbind, lapply(seq_len(k), function(i)
    data.frame(set = leg[i], x = cc$x[i] + cos(th), y = cc$y[i] + sin(th))))
  circ$set <- factor(circ$set, levels = leg)
  num   <- venn_label_positions(k)
  num$n <- vapply(num$key, function(ky) sum(member == ky), integer(1))

  p <- ggplot(circ, aes(x, y)) +
    geom_polygon(aes(fill = set, group = set), alpha = 0.6, colour = "grey30", linewidth = 0.4) +
    scale_fill_manual(values = setNames(VENN_COLOURS[seq_len(k)], leg), name = NULL)
  if (!is.null(selected))
    p <- p + geom_path(data = venn_region_outline(selected, k), aes(x, y, group = arc),
                       linewidth = 1.6, colour = "black", lineend = "round")
  p + geom_text(data = num, aes(x, y, label = n), size = 5.2) +
    coord_fixed() + theme_void(base_size = plot_font_size()) +
    theme(legend.position = "bottom", legend.direction = "vertical",
          legend.text = element_text(size = plot_font_size() - 2),
          plot.margin = margin(4, 4, 4, 4))
}

# Lines of a dendrogram from hclust(): leaves at 1..n (in drawing order), height from 0 to 1
venn_dendro_lines <- function(hc) {
  n <- length(hc$order); leaf <- numeric(n); leaf[hc$order] <- seq_len(n)
  h <- hc$height / max(hc$height, 1e-9)
  node <- numeric(n - 1); out <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    m  <- hc$merge[i, ]                                # negative = a leaf, positive = an earlier node
    at <- ifelse(m < 0, leaf[abs(m)], node[abs(m)])
    h0 <- ifelse(m < 0, 0, h[abs(m)])
    node[i]  <- mean(at)
    out[[i]] <- data.frame(p0 = c(at, at[1]), p1 = c(at, at[2]), h0 = c(h0, h[i]), h1 = h[i])
  }
  do.call(rbind, out)
}

# log2FC heatmap (rows = genes, columns = comparisons), clustered, drawn with ggplot2 so that
# a box can be dragged on it (a pheatmap drawing does not know where its rows are).
#   m:     log2FC matrix (genes x comparisons); trend: trend of each gene (same order)
#   cap:   colour range +/- cap; NULL = automatic (99th percentile of |log2FC|)
#   names: show gene names
# Returns list(plot, rows); rows = data frame gene, y (y = the row's position on the plot)
venn_heatmap <- function(m, trend, cap = NULL, title = NULL, names = nrow(m) <= 150) {
  n <- nrow(m); k <- ncol(m)
  m0 <- m; m0[!is.finite(m0)] <- 0                     # clustering cannot handle missing values
  hr <- if (n > 1 && n <= VENN_MAX_CLUSTER) hclust(dist(m0)) else NULL       # genes
  hc <- if (k > 2 && n > 0) hclust(dist(t(m0))) else NULL                    # comparisons
  row_ord <- if (!is.null(hr)) hr$order else order(rowMeans(m0))
  col_ord <- if (!is.null(hc)) hc$order else seq_len(k)
  m <- m[row_ord, col_ord, drop = FALSE]; trend <- trend[row_ord]

  auto <- is.null(cap)
  if (auto) cap <- max(1, ceiling(2 * quantile(abs(m), 0.99, na.rm = TRUE, names = FALSE)) / 2)
  rows <- data.frame(gene = rownames(m), y = n:1)      # first gene of the dendrogram on top
  d <- data.frame(x = rep(seq_len(k), each = n), y = rep(rows$y, k),
                  v = pmin(pmax(as.vector(m), -cap), cap))      # values beyond the cap get the end colour

  p <- ggplot(d, aes(x, y)) +
    (if (n > 200) geom_raster(aes(fill = v)) else geom_tile(aes(fill = v))) +
    scale_fill_gradient2(low = "#2e6fb5", mid = "white", high = "#e31a1c", midpoint = 0,
                         limits = c(-cap, cap), name = "log2FC")
  if (!is.null(hr)) {                                  # gene dendrogram, left of the tiles
    s <- venn_dendro_lines(hr); w <- 0.3 * k
    p <- p + geom_segment(data = s, aes(x = 0.45 - w * h0, xend = 0.45 - w * h1,
                                        y = n + 1 - p0, yend = n + 1 - p1), linewidth = 0.25)
  }
  if (!is.null(hc)) {                                  # comparison dendrogram, above the tiles
    s <- venn_dendro_lines(hc); ht <- 0.10 * n; y0 <- n + 0.5 + 0.01 * n
    p <- p + geom_segment(data = s, aes(x = p0, xend = p1, y = y0 + ht * h0, yend = y0 + ht * h1),
                          linewidth = 0.4)
  }
  mixed <- rows$y[trend == "Different trends"]         # black marks, right of the tiles
  if (length(mixed))
    p <- p + annotate("rect", xmin = k + 0.54, xmax = k + 0.54 + 0.05 * k,
                      ymin = mixed - 0.5, ymax = mixed + 0.5, fill = "black")
  fs <- plot_font_size()
  p <- p +
    scale_x_continuous(breaks = seq_len(k), labels = colnames(m), expand = expansion(mult = 0.01)) +
    scale_y_continuous(breaks = if (names) rows$y else NULL, labels = if (names) rows$gene else NULL,
                       position = "right", expand = expansion(mult = 0.005)) +
    theme_minimal(base_size = fs) +
    theme(panel.grid = element_blank(), axis.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = fs - 3, colour = "black"),
          axis.text.y.right = element_text(size = if (n <= 60) 9 else if (n <= 100) 7 else 5,
                                           face = "italic", colour = "black"),
          plot.title = element_text(size = fs - 1, face = "bold"), plot.title.position = "plot",
          plot.caption = element_text(size = fs - 4, hjust = 0), plot.caption.position = "plot",
          # room on the left for the slanted comparison names (longer names need more)
          plot.margin = margin(4, 4, 4, 24 + 3 * max(0, nchar(colnames(m)[1]) - 14)),
          legend.position = "top", legend.key.height = unit(8, "pt"), legend.title = element_text(size = fs - 3),
          legend.text = element_text(size = fs - 4)) +
    labs(title = title, caption = paste0(if (length(mixed)) "Black marks: different trends\n" else "",
                                         if (any(abs(m) > cap, na.rm = TRUE)) sprintf("Colours capped at +/-%s", cap) else ""))
  list(plot = p, rows = rows)
}


# =============================================================================
# V4. User interface
# =============================================================================

# Sidebar controls of the Venn tab (app.R shows them only while that tab is open)
venn_sidebar_ui <- function() {
  tagList(
    selectizeInput("venn_cmps", sprintf("Comparisons in the Venn diagram (2 or %d)", VENN_MAX),
                   choices = NULL, multiple = TRUE,
                   options = list(maxItems = VENN_MAX, plugins = list("remove_button"))),
    checkboxInput("venn_de_only", "Rectangle: keep only DE genes inside it", TRUE),
    helpText("DE = FDR and |log2FC| cut-offs of tab 2. Untick to use every gene inside a rectangle."),
    numericInput("venn_cap", "Heatmap colour cap, +/- log2FC (blank = auto)", NA, min = 0.5, step = 0.5),
    selectInput("venn_pick", "Genes in heatmap C", c("Box dragged on heatmap B" = "box")),
    hr(),
    strong("Genes in each set"),
    verbatimTextOutput("venn_status"))
}

# The "Venn diagram" tab
venn_tab_ui <- function() {
  # one small volcano + its own brush (rectangle)
  vol <- function(i) plotOutput(paste0("venn_vol", i), height = 260,
                                brush = brushOpts(paste0("venn_brush", i), resetOnNew = TRUE))
  tabPanel(VENN_TAB,
    h4("Choose the genes"),
    helpText("All DE genes are used until you drag a rectangle on a volcano; then that comparison uses only the",
             "genes inside it. To keep up AND down genes, drag across the full width.",
             "Click outside a rectangle to clear it."),
    fluidRow(column(4, vol(1)), column(4, vol(2)),
             column(4, conditionalPanel("input.venn_cmps && input.venn_cmps.length > 2", vol(3)))),
    uiOutput("venn_note"),
    hr(),
    fluidRow(
      column(4, h4("A. Shared genes"), helpText("Click a region to show its genes in heatmap B."),
             plotOutput("venn_plot", height = 430, click = "venn_click"), plot_download_ui("dl_venn")),
      column(4, h4("B. Genes of the clicked region"), helpText("Drag a box over rows to show them in heatmap C."),
             # direction = "y": the box always spans all columns, so it selects whole rows (genes)
             plotOutput("venn_hm", height = 600,
                        brush = brushOpts("venn_hm_brush", direction = "y", resetOnNew = TRUE)),
             plot_download_ui("dl_venn_hm")),
      column(4, h4("C. Chosen genes"), helpText("Genes in the box, or of the trend chosen in the sidebar."),
             plotOutput("venn_hm2", height = "auto"), plot_download_ui("dl_venn_hm2"))),
    hr(),
    h4(textOutput("venn_table_title")),
    radioButtons("venn_list", NULL, c("Genes of heatmap B (clicked region)" = "region",
                                      "Genes of heatmap C (chosen genes)" = "chosen"), inline = TRUE),
    uiOutput("venn_copy"),
    actionButton("venn_to_explore", "Show these genes in 7. Explore", icon = icon("arrow-right"),
                 class = "btn-primary"),
    downloadButton("dl_venn_genes", "Download genes"),
    br(), br(),
    DTOutput("venn_table"))
}


# =============================================================================
# V5. Server
# =============================================================================

# Called once at the end of server() in app.R.
#   rv:                 the app's reactive values (rv$de = results of tab 2)
#   ex_mat:             reactive with the data matrix of "7. Explore" (for the button that sends genes there)
#   add_plot_download:  app.R's helper that fills a plot_download_ui() button
venn_server <- function(input, output, session, rv, ex_mat, add_plot_download) {

  # ---- Comparisons: new DE results -> new choices (the first 3 are selected)
  observeEvent(rv$de, {
    labs <- if (is.null(rv$de)) character(0) else rv$de$comparisons$label
    updateSelectizeInput(session, "venn_cmps", choices = labs, selected = head(labs, VENN_MAX))
  }, ignoreNULL = FALSE)

  # DE tables of the chosen comparisons and method (the same "Method" button as the other plots)
  v_in <- reactive({
    validate(need(rv$de, "Run differential expression in tab '2. Design & run' first."))
    labs <- head(intersect(input$venn_cmps, rv$de$comparisons$label), VENN_MAX)
    validate(need(length(labs) >= 2, "Choose 2 or 3 comparisons in the sidebar."))
    edger <- input$method == "edgeR" && !is.null(rv$de$edger)
    list(labs = labs, tables = (if (edger) rv$de$edger else rv$de$deseq)[labs],
         method = if (edger) "edgeR" else "DESeq2", fdr = rv$de$fdr, lfc = rv$de$lfc)
  })

  # ---- Volcanoes: points of every comparison (exactly those of the "Volcano" tab)
  v_points <- reactive({
    v <- v_in()
    lapply(v$tables, function(d) plot_volcano(d, "a", "b", fdr_cutoff = v$fdr, lfc_cutoff = v$lfc, n_label = 0)$data)
  })
  lapply(seq_len(VENN_MAX), function(i) {
    output[[paste0("venn_vol", i)]] <- renderPlot({
      v <- v_in(); req(i <= length(v$labs))
      venn_plot_volcano(v_points()[[i]], v$labs[i], v$fdr, v$lfc)
    }, res = 96)
  })

  # Rectangle on each volcano (NULL = none). Each time a volcano is drawn the browser reports "no
  # rectangle" again; a reactiveVal passes on real changes only. Without it the gene sets would be
  # rebuilt for nothing, which redraws the heatmaps and resets the box and the trend menu.
  v_brush <- lapply(seq_len(VENN_MAX), function(i) {
    box <- reactiveVal(NULL)
    observe({
      b <- input[[paste0("venn_brush", i)]]
      box(if (!is.null(b)) b[c("xmin", "xmax", "ymin", "ymax")])
    }, priority = 10)                                # before the plots and tables that use it
    box
  })

  # ---- Gene sets: all DE genes, or the genes inside each comparison's rectangle
  v_sets <- reactive({
    v <- v_in(); pts <- v_points()
    setNames(lapply(seq_along(v$labs), function(i)
      venn_gene_set(pts[[i]], v_brush[[i]](), isTRUE(input$venn_de_only), v$fdr, v$lfc)), v$labs)
  })
  v_member <- reactive(venn_membership(v_sets()))

  output$venn_status <- renderText({
    v <- v_in(); n <- lengths(v_sets())
    how <- vapply(seq_along(n), function(i)
      if (is.null(v_brush[[i]]())) "all DE" else "rectangle", character(1))
    paste0("Method: ", v$method, "\nFDR < ", v$fdr, ", |log2FC| >= ", v$lfc, "\n\n",
           paste0(names(n), "\n  ", n, " genes (", how, ")", collapse = "\n"))
  })

  # "Up" means higher in the numerator, so directions can only be compared between
  # comparisons that have the same denominator (e.g. all vs Control): say so if they do not.
  output$venn_note <- renderUI({
    v   <- v_in()
    den <- unique(rv$de$comparisons$den[match(v$labs, rv$de$comparisons$label)])
    if (length(den) > 1)
      div(class = "alert alert-warning", style = "margin-top: 10px;",
          sprintf("These comparisons have different reference groups (%s), so up / down does not mean the same in each.",
                  paste(den, collapse = ", ")))
  })

  # ---- A. Venn diagram; the clicked region is remembered (start: the centre = shared by all)
  clicked <- reactiveVal(NULL)
  observeEvent(input$venn_click, {
    key <- venn_region_at(input$venn_click$x, input$venn_click$y, length(v_in()$labs))
    if (!is.null(key)) clicked(key)                  # clicks outside the circles are ignored
  })
  v_region <- reactive({
    k <- length(v_in()$labs)
    if (is.null(clicked()) || nchar(clicked()) != k) strrep("1", k) else clicked()
  })
  p_venn <- reactive({
    validate(need(length(v_member()) > 0, "No genes in any set. Use a larger rectangle or weaker cut-offs (tab 2)."))
    venn_plot(v_member(), v_in()$labs, v_region())
  })
  output$venn_plot <- renderPlot(p_venn(), res = 96)

  # ---- B. Genes of the clicked region, with their trend, and their log2FC heatmap
  v_table <- reactive({
    key <- v_region(); genes <- names(v_member())[v_member() == key]
    validate(need(length(genes) > 0, "No genes in this region of the Venn diagram."))
    venn_gene_table(genes, v_in()$tables, key)
  })
  v_cap <- reactive(if (is.numeric(input$venn_cap) && !is.na(input$venn_cap) && input$venn_cap > 0) input$venn_cap)
  # title of a heatmap: number of genes + how many have different trends
  hm_title <- function(tab) {
    n <- sum(tab$trend == "Different trends")
    paste0(nrow(tab), " gene", if (nrow(tab) != 1) "s",
           if (tab$trend[1] != "One comparison") sprintf("\n%d with different trends", n))
  }
  v_hm <- reactive({
    tab <- v_table()
    venn_heatmap(venn_fc_matrix(tab, v_in()$labs), tab$trend, v_cap(), hm_title(tab), names = nrow(tab) <= 50)
  })
  output$venn_hm <- renderPlot(v_hm()$plot, res = 96)

  # ---- C. Genes chosen from heatmap B: the box, or every gene with a given trend
  # Choices follow the genes of the region: "different trends" + each direction pattern
  observeEvent(v_table(), {
    tab <- v_table(); ch <- c("Box dragged on heatmap B" = "box")
    if (any(tab$trend == "Different trends"))
      ch <- c(ch, setNames("mixed", sprintf("All with different trends (%d)", sum(tab$trend == "Different trends"))))
    pat <- sort(table(tab$pattern), decreasing = TRUE)
    ch  <- c(ch, setNames(paste0("p:", names(pat)), sprintf("%s (%d)", names(pat), as.integer(pat))))
    old <- isolate(input$venn_pick)
    updateSelectInput(session, "venn_pick", choices = ch, selected = if (old %in% ch) old else "box")
  })
  v_chosen <- reactive({
    tab <- v_table(); pick <- input$venn_pick
    if (pick == "box") {
      b <- input$venn_hm_brush
      validate(need(b, "Drag a box over rows of heatmap B, or choose a trend under 'Genes in heatmap C' (sidebar)."))
      r   <- v_hm()$rows
      tab <- tab[tab$gene %in% r$gene[r$y >= b$ymin & r$y <= b$ymax], , drop = FALSE]   # rows whose middle is inside
    } else if (pick == "mixed") {
      tab <- tab[tab$trend == "Different trends", , drop = FALSE]
    } else tab <- tab[paste0("p:", tab$pattern) == pick, , drop = FALSE]
    validate(need(nrow(tab) > 0, "No genes chosen."))
    tab
  })
  v_hm2 <- reactive({
    tab <- v_chosen()
    venn_heatmap(venn_fc_matrix(tab, v_in()$labs), tab$trend, v_cap(), hm_title(tab))
  })
  # Taller plot for more genes, so that the gene names stay readable (names shown up to 150 genes)
  n_chosen <- function() tryCatch(nrow(v_chosen()), error = function(e) 1)
  output$venn_hm2 <- renderPlot(v_hm2()$plot, res = 96,
                                height = function() { n <- n_chosen(); if (n > 150) 600 else max(600, 220 + 13 * n) })

  # ---- Gene table: genes of heatmap B or C
  v_list <- reactive(if (input$venn_list == "chosen") v_chosen() else v_table())
  output$venn_table_title <- renderText(tryCatch(
    sprintf("%d genes: %s%s", nrow(v_list()), venn_region_name(v_region(), v_in()$labs),
            if (input$venn_list == "chosen") " (chosen for heatmap C)" else ""),
    error = function(e) "Genes"))
  output$venn_table <- renderDT({
    t <- v_list(); num <- vapply(t, is.numeric, logical(1))
    t[num] <- lapply(t[num], signif, 3)
    datatable(t, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE))
  })
  # Gene names ready to copy (comma separated)
  output$venn_copy <- renderUI({
    t <- tryCatch(v_list(), error = function(e) NULL); req(t)
    tags$textarea(readonly = NA, rows = 3, onclick = "this.select();", title = "Click to select all, then copy",
                  style = "width: 100%; font-family: monospace; font-size: 12px;", paste(t$gene, collapse = ", "))
  })
  # File names: region + comparisons, e.g. "Venn_DESeq2_111_DrugA_vs_Control__DrugB_vs_Control"
  v_file <- function(what) function()
    paste(what, v_in()$method, v_region(), paste(v_in()$labs, collapse = "__"), sep = "_")
  output$dl_venn_genes <- downloadHandler(
    filename = function() paste0(v_file(if (input$venn_list == "chosen") "Venn_chosen_genes" else "Venn_genes")(), ".csv"),
    content  = function(file) write.csv(v_list(), file, row.names = FALSE))

  # ---- Send the listed genes to "7. Explore" (replaces its gene selection) and open that tab
  observeEvent(input$venn_to_explore, {
    t <- tryCatch(v_list(), error = function(e) NULL)
    m <- tryCatch(ex_mat(), error = function(e) NULL)
    if (is.null(t) || is.null(m)) {
      showNotification(if (is.null(t)) "No genes listed yet." else
        "7. Explore has no data yet (check its sidebar 'Data' settings).", type = "warning")
      return()
    }
    # the table is sorted (different trends first, then by FDR), so the first genes are the ones to keep
    found <- match_genes(head(t$gene, VENN_MAX_EXPLORE), rownames(m), quiet = TRUE)
    updateSelectizeInput(session, "ex_genes", choices = rownames(m), server = TRUE, selected = found)
    updateNavbarPage(session, "main_nav", selected = "7. Explore")
    showNotification(paste0(length(found), " of ", nrow(t), " genes sent to 7. Explore",
                            if (nrow(t) > VENN_MAX_EXPLORE) " (the first ones of the table; more would be slow to draw)", "."),
                     type = "message", duration = 8)
  })

  # ---- Plot downloads (given as drawing functions, so that the font sizes set above are kept)
  as_drawing <- function(p) { force(p); function() print(p) }
  add_plot_download("dl_venn",     reactive(as_drawing(p_venn())),     v_file("Venn"), 6, 6.5)
  add_plot_download("dl_venn_hm",  reactive(as_drawing(v_hm()$plot)),  v_file("Venn_heatmap_region"), 5, 8)
  add_plot_download("dl_venn_hm2", reactive(as_drawing(v_hm2()$plot)), v_file("Venn_heatmap_chosen"), 5,
                    function() { n <- n_chosen(); if (n > 150) 8 else max(6, heatmap_height(n)) })
}

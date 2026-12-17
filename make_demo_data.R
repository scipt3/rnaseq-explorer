# =============================================================================
# make_demo_data.R — builds demo_data.RData, the app's built-in demo data
#
# Only needed to rebuild the file; the app itself just loads demo_data.RData.
#
# Data:  GEO series GSE60450, mouse mammary gland (public)
#        Basal and luminal cells of virgin, pregnant and lactating mice, 2 mice per group
#        Fu NY, et al. (2015) Nature Cell Biology 17:365-375, PubMed 25730472
#        Gene counts made by the authors with featureCounts (Entrez gene IDs)
# Genes: NCBI Gene symbols of mouse protein-coding genes (table in the goatools repository)
#
# Run in the app folder:  source("make_demo_data.R")     (needs internet)
#
# demo_data.RData holds
#   cts   data frame: column "Gene" (symbol) + one column of raw counts per sample
#   meta  data frame: Sample, Condition
#   len   gene lengths in bp, named by symbol (used for TPM / FPKM)
# =============================================================================

counts_url  <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60450/suppl/",
                      "GSE60450_Lactation-GenewiseCounts.txt.gz")
symbols_url <- paste0("https://raw.githubusercontent.com/tanghaibao/goatools/main/",
                      "goatools/test_data/genes_NCBI_10090_ProteinCoding.py")

# Copies already on this computer are used instead of downloading, if their paths are set here
counts_file  <- Sys.getenv("DEMO_COUNTS_FILE")
symbols_file <- Sys.getenv("DEMO_SYMBOLS_FILE")
if (!nzchar(counts_file))  download.file(counts_url,  counts_file  <- tempfile(fileext = ".txt.gz"), mode = "wb")
if (!nzchar(symbols_file)) download.file(symbols_url, symbols_file <- tempfile(fileext = ".py"),     mode = "wb")

# ---- 1. Counts: columns EntrezGeneID, Length, then one per sample ------------
x <- read.delim(counts_file, check.names = FALSE)        # reads .gz files too
names(x) <- sub("^MCL1[-.]([A-Z]{2}).*", "\\1", names(x))  # "MCL1-DG_BC2CTUACXX_..." -> "DG"

# ---- 2. Samples and groups ---------------------------------------------------
# D* = basal cells, L* = luminal cells. The first group is the app's default reference.
meta <- data.frame(
  Sample    = c("LA", "LB", "LC", "LD", "LE", "LF", "DG", "DH", "DI", "DJ", "DK", "DL"),
  Condition = rep(c("Lum_Virgin", "Lum_Preg", "Lum_Lact", "Bas_Virgin", "Bas_Preg", "Bas_Lact"), each = 2))
stopifnot(setequal(setdiff(names(x), c("EntrezGeneID", "Length")), meta$Sample))

# ---- 3. Entrez ID -> gene symbol (protein-coding genes only) -----------------
txt <- grep("GeneID=[0-9]+,.*Symbol='", readLines(symbols_file, warn = FALSE), value = TRUE)
sym <- setNames(sub(".*[ (]Symbol='([^']+)'.*", "\\1", txt), sub(".*[ (]GeneID=([0-9]+),.*", "\\1", txt))
x$Gene <- unname(sym[as.character(x$EntrezGeneID)])
x <- x[!is.na(x$Gene), ]
x <- x[!duplicated(x$Gene), ]
x <- x[order(x$Gene), ]

# ---- 4. Save -----------------------------------------------------------------
cts <- data.frame(Gene = x$Gene, x[meta$Sample], check.names = FALSE, row.names = NULL)
len <- setNames(x$Length, x$Gene)
save(cts, meta, len, file = "demo_data.RData", compress = "xz")
message("demo_data.RData: ", nrow(cts), " genes x ", nrow(meta), " samples")

args <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(args) >= 1) args[[1]] else "C:/microeco_runtime/protocol_run/Output/1.Amplicon"
out_dir <- if (length(args) >= 2) args[[2]] else "C:/microeco_runtime/analysis_summary"
.libPaths(c("C:/microeco_runtime/library", .libPaths()))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

one_line <- function(pattern) {
  x <- Sys.glob(file.path(run_dir, pattern))
  if (!length(x)) return(NULL)
  x[[1]]
}

read_result <- function(pattern) {
  p <- one_line(pattern)
  if (is.null(p)) return(NULL)
  read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
}

audit <- list()
audit$microeco_version <- as.character(packageVersion("microeco"))
audit$r_version <- R.version.string

# Basic dimensions
e <- new.env(parent = emptyenv())
load(file.path(run_dir, "Stage2_amplicon_microtable", "amplicon_16S_microtable_raw.RData"), envir = e)
raw <- e$amplicon_16S_microtable_raw
audit$raw_samples <- nrow(raw$sample_table)
audit$raw_features <- nrow(raw$otu_table)
audit$raw_sample_depth_range <- range(colSums(raw$otu_table))
audit$sample_table_columns <- colnames(raw$sample_table)
audit$compartment_counts <- as.list(table(raw$sample_table$Compartment))
audit$cropping_counts <- as.list(table(raw$sample_table$Cropping))
audit$fertilization_counts <- as.list(table(raw$sample_table$Fertilization))
audit$group_counts <- as.list(table(raw$sample_table$Group))

e2 <- new.env(parent = emptyenv())
load(file.path(run_dir, "Stage2_amplicon_microtable", "amplicon_16S_microtable.RData"), envir = e2)
clean <- e2$amplicon_16S_microtable
audit$clean_samples <- nrow(clean$sample_table)
audit$clean_features <- nrow(clean$otu_table)
audit$clean_sample_depth_range <- range(colSums(clean$otu_table))
audit$kingdom_counts <- as.list(table(clean$tax_table$Kingdom))

e3 <- new.env(parent = emptyenv())
load(file.path(run_dir, "Stage2_amplicon_microtable", "amplicon_16S_microtable_rarefy.RData"), envir = e3)
rar <- e3$amplicon_16S_microtable_rarefy
audit$rarefied_samples <- nrow(rar$sample_table)
audit$rarefied_features <- nrow(rar$otu_table)
audit$rarefied_depths <- as.list(summary(colSums(rar$otu_table)))

# Normalized objects: dimensions, and value ranges for abundances/size factors
norm_files <- sort(Sys.glob(file.path(run_dir, "Stage2_amplicon_microtable", "amplicon_16S_microtable_*.RData")))
norm_files <- norm_files[!grepl("raw|rarefy_withalphadiv", basename(norm_files))]
norm_rows <- list()
for (f in norm_files) {
  ee <- new.env(parent = emptyenv())
  ok <- tryCatch({load(f, envir = ee); TRUE}, error = function(err) FALSE)
  if (!ok) next
  nm <- grep("^amplicon_16S_microtable", ls(ee), value = TRUE)
  if (!length(nm)) next
  obj <- ee[[nm[[1]]]]
  vals <- as.numeric(as.matrix(obj$otu_table))
  norm_rows[[length(norm_rows) + 1L]] <- data.frame(
    normalization = sub("\\.RData$", "", basename(f)),
    samples = nrow(obj$sample_table),
    features = nrow(obj$otu_table),
    min_value = min(vals, na.rm = TRUE),
    median_value = median(vals, na.rm = TRUE),
    max_value = max(vals, na.rm = TRUE)
  )
}
norm_summary <- do.call(rbind, norm_rows)
write.csv(norm_summary, file.path(out_dir, "normalization_summary.csv"), row.names = FALSE)

# Core taxa
core_membership <- read.csv(file.path(run_dir, "Stage3_coremicrobiome", "Coretaxa_calc_compartments.csv"))
audit$core_membership <- as.list(table(core_membership$compartment))
core_intersection <- read.csv(file.path(run_dir, "Stage3_coremicrobiome", "Coretaxa_intersection.csv"), row.names = NULL)
write.csv(core_intersection, file.path(out_dir, "core_intersection_clean.csv"), row.names = FALSE)

# Alpha diversity and metadata
ea <- new.env(parent = emptyenv())
load(file.path(run_dir, "Stage4_AlphaDiversity", "amplicon_16S_microtable_rarefy_withalphadiv.RData"), envir = ea)
alpha_obj <- ea$tmp_microtable
meta <- alpha_obj$sample_table
alpha <- alpha_obj$alpha_diversity
stopifnot(identical(rownames(meta), rownames(alpha)))
ad <- cbind(meta, alpha)
write.csv(data.frame(sample = rownames(ad), ad, check.names = FALSE),
          file.path(out_dir, "alpha_with_metadata.csv"), row.names = FALSE)

group_summary <- function(group_cols, measures = c("Observed", "Shannon", "Pielou", "InvSimpson")) {
  key <- interaction(ad[group_cols], drop = TRUE, lex.order = TRUE)
  out <- list()
  for (lev in levels(key)) {
    idx <- which(key == lev)
    for (m in measures) {
      x <- ad[[m]][idx]
      out[[length(out) + 1L]] <- data.frame(
        grouping = paste(group_cols, collapse = "+"),
        group = lev,
        measure = m,
        n = length(x),
        mean = mean(x),
        sd = sd(x),
        median = median(x),
        min = min(x),
        max = max(x)
      )
    }
  }
  do.call(rbind, out)
}
alpha_group_summary <- rbind(
  group_summary("Compartment"),
  group_summary("Cropping"),
  group_summary("Fertilization"),
  group_summary(c("Compartment", "Fertilization")),
  group_summary(c("Compartment", "Cropping", "Fertilization"))
)
write.csv(alpha_group_summary, file.path(out_dir, "alpha_group_summary.csv"), row.names = FALSE)

# Copy selected statistical tables unchanged for easy inspection
copies <- c(
  "Stage4_AlphaDiversity/AlphaDiv_Cropping_bycompart_wilcox.csv",
  "Stage4_AlphaDiversity/AlphaDiv_Fertilization_bycompart_wilcox.csv",
  "Stage4_AlphaDiversity/AlphaDiv_Fertilization_bycompart_KW_dunn.csv",
  "Stage4_AlphaDiversity/AlphaDiv_Cropping_Fertilization_bycompart_twowayanova.csv",
  "Stage4_AlphaDiversity/AlphaDiv_Cropping_Fertilization_bycompart_twowayanova_allmeasures.csv",
  "Stage4_AlphaDiversity/AlphaDiv_Cropping_Fertilization_Compartment_lm_heatmap.png" ,
  "Stage4_AlphaDiversity/AlphaDiv_Env_bulksoil_correlation.csv",
  "Stage5_BetaDiversity/BetaDiv_rarefy_rhizo_perMANOVA_oneway_all.csv",
  "Stage5_BetaDiversity/BetaDiv_rarefy_rhizo_perMANOVA_twoway.csv",
  "Stage5_BetaDiversity/BetaDiv_rarefy_rhizo_ANOSIM_all.csv",
  "Stage5_BetaDiversity/BetaDiv_rarefy_rhizo_dbRDA_termssig.csv",
  "Stage5_BetaDiversity/BetaDiv_rarefy_rhizo_dbRDA_axissig.csv",
  "Stage5_BetaDiversity/BetaDiv_mantel_rhizo_bray.csv",
  "Stage5_BetaDiversity/BetaDiv_mantel_rhizo_bray_partial.csv"
)
for (rel in copies) {
  src <- file.path(run_dir, rel)
  if (file.exists(src)) file.copy(src, file.path(out_dir, basename(rel)), overwrite = TRUE)
}

saveRDS(audit, file.path(out_dir, "audit_summary.rds"))
cat("Extraction complete. Outputs written to", out_dir, "\n")

args <- commandArgs(trailingOnly = TRUE)
stage6 <- if (length(args) >= 1) args[[1]] else "C:/microeco_runtime/protocol_run/Output/1.Amplicon/Stage6_Diff_abund"
out_dir <- if (length(args) >= 2) args[[2]] else "C:/microeco_runtime/analysis_summary"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

short_taxon <- function(x) {
  x <- sub(".*\\|", "", x)
  x <- sub("^g__", "", x)
  x
}

files <- sort(Sys.glob(file.path(stage6, "Diff_abund*.csv")))
rows <- list()
objects <- list()
for (i in seq_along(files)) {
  d <- tryCatch(
    read.csv(files[[i]], row.names = 1, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(d)) next
  objects[[basename(files[[i]])]] <- d
  sig <- if ("Significance" %in% names(d)) grepl("*", d$Significance, fixed = TRUE) else rep(FALSE, nrow(d))
  taxa_col <- intersect(c("Taxa"), names(d))
  n_taxa <- if (length(taxa_col)) length(unique(d$Taxa)) else NA_integer_
  n_sig_taxa <- if (length(taxa_col) && any(sig)) length(unique(d$Taxa[sig])) else 0L
  rows[[length(rows) + 1L]] <- data.frame(
    file = basename(files[[i]]),
    rows = nrow(d),
    unique_taxa = n_taxa,
    significant_rows = sum(sig, na.rm = TRUE),
    significant_unique_taxa = n_sig_taxa
  )
}
summary <- do.call(rbind, rows)
write.csv(summary, file.path(out_dir, "diff_file_summary.csv"), row.names = FALSE)

# Genus-level LEfSe results
lefse <- objects[["Diff_abund_test_Genus_singlefactor_lefse.csv"]]
if (!is.null(lefse)) {
  lefse$Genus <- short_taxon(lefse$Taxa)
  lefse <- lefse[order(lefse$Group, -lefse$LDA), ]
  top <- do.call(rbind, lapply(split(lefse, lefse$Group), head, 12))
  write.csv(top[, c("Group", "Genus", "LDA", "P.unadj", "P.adj", "Significance")],
            file.path(out_dir, "lefse_genus_top.csv"), row.names = FALSE)
}

# Beta-regression genus associations
betad <- objects[["Diff_abund_diff_betareg.csv"]]
if (!is.null(betad)) {
  betad$Genus <- short_taxon(betad$Taxa)
  betad_sig <- betad[grepl("*", betad$Significance, fixed = TRUE), ]
  betad_sig <- betad_sig[order(betad_sig$P.unadj), ]
  write.csv(betad_sig[, c("Genus", "Factors", "R2", "Estimate", "Std.Error", "P.unadj", "Significance")],
            file.path(out_dir, "beta_regression_significant.csv"), row.names = FALSE)
}

# Beta-regression taxon-environment correlations
corr <- objects[["Diff_abund_env_cor_betareg.csv"]]
if (!is.null(corr)) {
  corr$Genus <- short_taxon(corr$Taxa)
  corr <- corr[order(corr$AdjPvalue, corr$Pvalue), ]
  write.csv(corr[, c("Genus", "Env", "Correlation", "Pvalue", "AdjPvalue", "Significance")],
            file.path(out_dir, "beta_regression_envcor_all.csv"), row.names = FALSE)
  write.csv(head(corr, 30)[, c("Genus", "Env", "Correlation", "Pvalue", "AdjPvalue", "Significance")],
            file.path(out_dir, "beta_regression_envcor_top30.csv"), row.names = FALSE)
}
cat("Differential-abundance summaries written to", out_dir, "\n")

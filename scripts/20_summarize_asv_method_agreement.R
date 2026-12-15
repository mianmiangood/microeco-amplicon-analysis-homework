args <- commandArgs(trailingOnly = TRUE)
stage6 <- if (length(args) >= 1) args[[1]] else "C:/microeco_runtime/protocol_run/Output/1.Amplicon/Stage6_Diff_abund"
out_dir <- if (length(args) >= 2) args[[2]] else "C:/microeco_runtime/analysis_summary"
.libPaths(c("C:/microeco_runtime/library", .libPaths()))
suppressPackageStartupMessages({library(microeco); library(magrittr)})
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

load(file.path(stage6, "tmp_microtable_rhizo.RData"))
object_files <- c(
  tmp_metagenomeSeq = "metagenomeSeq",
  tmp_ALDEx2_t = "ALDEx2_t",
  tmp_ALDEx2_kw = "ALDEx2_kw",
  tmp_DESeq2 = "DESeq2",
  tmp_edgeR = "edgeR",
  tmp_ancombc2 = "ancombc2",
  tmp_linda = "linda",
  tmp_maaslin = "maaslin",
  tmp_GMPR_wilcox = "wilcox_GMPR",
  tmp_Wrench_wilcox = "wilcox_Wrench"
)
for (nm in names(object_files)) {
  load(file.path(stage6, paste0("ASV_Fertilization_", object_files[[nm]], ".RData")))
}

significant_ids <- function(obj, abundance_only = FALSE) {
  d <- obj$res_diff
  if (abundance_only) d <- d[d$by_group == "abundance", , drop = FALSE]
  ids <- d$Taxa[grepl("*", d$Significance, fixed = TRUE)]
  unique(sub(".*\\|", "", ids))
}

diff_list <- list(
  metagenomeSeq = significant_ids(tmp_metagenomeSeq),
  ALDEx2_t = significant_ids(tmp_ALDEx2_t),
  ALDEx2_kw = significant_ids(tmp_ALDEx2_kw),
  DESeq2 = significant_ids(tmp_DESeq2),
  edgeR = significant_ids(tmp_edgeR),
  ancombc2 = significant_ids(tmp_ancombc2),
  linda = significant_ids(tmp_linda),
  maaslin = significant_ids(tmp_maaslin, TRUE),
  GMPR_wilcox = significant_ids(tmp_GMPR_wilcox),
  Wrench_wilcox = significant_ids(tmp_Wrench_wilcox)
)

counts <- data.frame(
  method = names(diff_list),
  significant_ASVs = vapply(diff_list, length, integer(1)),
  stringsAsFactors = FALSE
)
write.csv(counts, file.path(out_dir, "asv_method_sig_counts.csv"), row.names = FALSE)

all_ids <- rownames(tmp_microtable_rhizo$otu_table)
membership <- as.data.frame(lapply(diff_list, function(x) as.integer(all_ids %in% x)))
rownames(membership) <- all_ids
write.csv(data.frame(ASV = rownames(membership), membership, check.names = FALSE),
          file.path(out_dir, "asv_method_membership.csv"), row.names = FALSE)

mt <- microtable$new(otu_table = membership, tax_table = tmp_microtable_rhizo$tax_table)
venn <- trans_venn$new(mt, ratio = "numratio", name_joint = "-")
intersections <- venn$data_summary
intersections <- data.frame(combination = rownames(intersections), intersections,
                            check.names = FALSE, row.names = NULL)
intersections <- intersections[intersections$Counts > 0, ]
intersections <- intersections[order(-intersections$Counts), ]
write.csv(intersections, file.path(out_dir, "asv_method_intersections.csv"), row.names = FALSE)

consensus_methods <- counts$method[counts$significant_ASVs > 0]
consensus <- membership[rowSums(membership[, consensus_methods, drop = FALSE]) == length(consensus_methods), , drop = FALSE]
write.csv(data.frame(ASV = rownames(consensus), consensus, check.names = FALSE),
          file.path(out_dir, "asv_consensus_across_significant_methods.csv"), row.names = FALSE)
overview <- data.frame(
  tested_ASVs = nrow(membership),
  detected_by_at_least_one_method = sum(rowSums(membership) > 0),
  significant_by_all_positive_methods = nrow(consensus),
  consensus_percent_of_detected = 100 * nrow(consensus) / sum(rowSums(membership) > 0)
)
write.csv(overview, file.path(out_dir, "asv_method_overview.csv"), row.names = FALSE)
cat("ASV method agreement written to", out_dir, "\n")

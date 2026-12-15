# Recovery continuation for the official Step 12 script.
# Upstream output before MaAsLin3 Fertilization is retained.
# MaAsLin3's long per-feature PNG paths exceed Windows' device path limit;
# only its optional plots are disabled and its tabular output is unchanged.

library(microeco)
library(magrittr)
.libPaths(c("C:/microeco_runtime/library", .libPaths()))

output_dir <- "./Output/1.Amplicon/Stage6_Diff_abund"
load(file.path(output_dir, "tmp_microtable_rhizo.RData"))

group <- "Fertilization"
taxlevel <- "ASV"

# Failed upstream step: MaAsLin3 with optional plots disabled.
method <- "maaslin"
tmp_maaslin <- trans_diff$new(
  dataset = tmp_microtable_rhizo,
  method = method,
  group = group,
  taxa_level = taxlevel,
  standardize = FALSE,
  fixed_effects = group,
  maaslin_output_folder = "../maaslin_recovery_threegroups",
  plot_summary_plot = FALSE,
  plot_associations = FALSE
)
write.csv(
  tmp_maaslin$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_singlefactor_threegroups_", method, ".csv"))
)
save(
  tmp_maaslin,
  file = file.path(output_dir, paste0("ASV_Fertilization_", method, ".RData")),
  compress = TRUE
)

# Continue the remaining official Step 12 code.
tmp <- trans_norm$new(tmp_microtable_rhizo)
norm_obj <- tmp$norm(method = "GMPR")
norm_obj$add_rownames2tax("ASV")
norm_obj$cal_abund(rel = FALSE)
method <- "wilcox"
tmp_GMPR_wilcox <- trans_diff$new(
  dataset = norm_obj, method = method, group = group, taxa_level = taxlevel
)
write.csv(
  tmp_GMPR_wilcox$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_singlefactor_threegroups_", method, "_GMPR.csv"))
)
save(
  tmp_GMPR_wilcox,
  file = file.path(output_dir, paste0("ASV_Fertilization_", method, "_GMPR.RData")),
  compress = TRUE
)

tmp <- trans_norm$new(tmp_microtable_rhizo)
norm_obj <- tmp$norm(method = "Wrench", condition = group)
norm_obj$add_rownames2tax("ASV")
norm_obj$cal_abund(rel = FALSE)
method <- "wilcox"
tmp_Wrench_wilcox <- trans_diff$new(
  dataset = norm_obj, method = method, group = group, taxa_level = taxlevel
)
write.csv(
  tmp_Wrench_wilcox$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_singlefactor_threegroups_", method, "_Wrench.csv"))
)
save(
  tmp_Wrench_wilcox,
  file = file.path(output_dir, paste0("ASV_Fertilization_", method, "_Wrench.RData")),
  compress = TRUE
)

formula <- "Cropping+Fertilization"
taxlevel <- "ASV"

method <- "DESeq2"
tmp <- trans_diff$new(
  dataset = tmp_microtable_rhizo, method = method, group = formula, taxa_level = taxlevel
)
write.csv(
  tmp$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_multifactor_", method, ".csv"))
)

method <- "ancombc2"
tmp <- trans_diff$new(
  dataset = tmp_microtable_rhizo, method = method, group = NULL,
  fix_formula = formula, taxa_level = taxlevel
)
write.csv(
  tmp$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_multifactor_", method, ".csv"))
)

method <- "linda"
tmp <- trans_diff$new(
  dataset = tmp_microtable_rhizo, method = method, group = formula, taxa_level = taxlevel
)
write.csv(
  tmp$res_diff,
  file.path(output_dir, paste0("Diff_abund_test_ASV_multifactor_", method, ".csv"))
)

cat("STEP 12 RECOVERY FINISHED:", format(Sys.time(), tz = "Asia/Shanghai"), "\n")

options(timeout = 1000)
options(repos = c(CRAN = "https://cloud.r-project.org"))
options(BioC_mirror = "https://bioconductor.org")
.libPaths(c("C:/microeco_runtime/library", .libPaths()))

core <- c(
  "microeco", "BiocManager", "readxl", "magrittr", "ggplot2", "dplyr",
  "tibble", "data.table", "reshape2", "ggpubr", "aplot", "ggh4x",
  "cowplot", "GUniFrac", "agricolae", "FSA", "rcompanion",
  "performance", "ggraph", "igraph", "file2meco"
)

missing <- core[!vapply(core, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing)
}

cat("Session info after core installation:\n")
print(sessionInfo())
cat("\nRequested package status:\n")
for (pkg in core) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (ok) as.character(packageVersion(pkg)) else NA_character_
  cat(sprintf("%-18s %-5s %s\n", pkg, ok, ver))
}

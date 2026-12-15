options(timeout = 1000)
options(repos = c(CRAN = "https://cloud.r-project.org"))
options(BioC_mirror = "https://bioconductor.org")
.libPaths(c("C:/microeco_runtime/library", .libPaths()))

install_cran <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) install.packages(missing, ask = FALSE)
}

cran_pkgs <- c("lmerTest", "GMPR", "multcompView", "rstatix")
bioc_pkgs <- c(
  "metagenomeSeq", "ALDEx2", "ANCOMBC", "edgeR", "DESeq2",
  "maaslin3", "MicrobiomeStat", "phyloseq", "microbiome", "Wrench",
  "ggtree", "ropls"
)

install_cran(cran_pkgs)
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("\n=== Installing Bioconductor package:", pkg, "===\n")
    try(BiocManager::install(pkg, ask = FALSE, update = FALSE), silent = FALSE)
  }
}

for (pkg in c(cran_pkgs, bioc_pkgs)) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  ver <- if (ok) as.character(packageVersion(pkg)) else NA_character_
  cat(sprintf("%-18s %-5s %s\n", pkg, ok, ver))
}

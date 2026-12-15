args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else "C:/microeco_runtime/analysis_summary"
repo_dir <- if (length(args) >= 2) args[[2]] else "C:/microeco_runtime/protocol_run"
.libPaths(c("C:/microeco_runtime/library", .libPaths()))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ip <- installed.packages(library = "C:/microeco_runtime/library")
ip <- as.data.frame(ip[, c("Package", "Version", "Built"), drop = FALSE])
ip <- ip[order(tolower(ip$Package)), ]
write.csv(ip, file.path(out_dir, "installed_packages.csv"), row.names = FALSE)

official_inputs <- sort(Sys.glob(file.path(repo_dir, "Input", "1.Amplicon", "QIIME2_qza", "*")))
official_inputs <- c(
  official_inputs,
  file.path(repo_dir, "Input", "1.Amplicon", "Sample_info.xlsx")
)
hashes <- data.frame(
  file = basename(official_inputs),
  md5 = unname(tools::md5sum(official_inputs))
)
write.csv(hashes, file.path(out_dir, "input_md5.csv"), row.names = FALSE)

capture.output(
  {
    cat("R:", R.version.string, "\n")
    cat("Platform:", R.version$platform, "\n")
    cat("microeco:", as.character(packageVersion("microeco")), "\n")
    cat("file2meco:", as.character(packageVersion("file2meco")), "\n")
    cat("Protocol commit: a24f82eec6e4812fdfe86281f32da4b506621008\n")
    cat("Tutorial commit: see reports/source_commits.txt\n")
    cat("\nSession info:\n")
    print(sessionInfo())
  },
  file = file.path(out_dir, "environment_manifest.txt")
)
cat("Environment manifest written to", out_dir, "\n")

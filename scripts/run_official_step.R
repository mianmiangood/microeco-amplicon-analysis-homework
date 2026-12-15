args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: run_official_step.R <Rcode/Step_file.R> <log_name>")
}

.libPaths(c("C:/microeco_runtime/library", .libPaths()))
options(timeout = 1000)

log_path <- file.path("..", "reports", args[[2]])
log_con <- file(log_path, open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
on.exit({
  sink()
  close(log_con)
}, add = TRUE)

cat("STEP:", args[[1]], "\n")
cat("WORKING DIRECTORY:", getwd(), "\n")
cat("STARTED:", format(Sys.time(), tz = "Asia/Shanghai"), "\n")
cat("R:", R.version.string, "\n")
cat("MICROECO:", as.character(packageVersion("microeco")), "\n\n")

source(args[[1]], echo = TRUE, max.deparse.length = Inf, chdir = FALSE)

cat("\n\nFINISHED:", format(Sys.time(), tz = "Asia/Shanghai"), "\n")
sessionInfo()

args <- commandArgs(trailingOnly = TRUE)
ml_dir <- if (length(args) >= 1) args[[1]] else "C:/microeco_runtime/protocol_run/Output/1.Amplicon/Stage7_Machine_learning"
out_dir <- if (length(args) >= 2) args[[2]] else "C:/microeco_runtime/analysis_summary"
.libPaths(c("C:/microeco_runtime/library", .libPaths()))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

short_feature <- function(x) {
  x <- gsub("`", "", x)
  y <- sub(".*\\|g__", "", x)
  y <- sub("\\|s__.*", "", y)
  blank_genus <- y == ""
  y[blank_genus & grepl("\\|ASV_", x)] <- sub(".*\\|", "", x[blank_genus & grepl("\\|ASV_", x)])
  y[blank_genus & !grepl("\\|ASV_", x)] <- "unclassified"
  y[y == x] <- sub(".*\\|", "", x[y == x])
  y
}

load_t1 <- function(file) {
  e <- new.env(parent = emptyenv())
  load(file.path(ml_dir, file), envir = e)
  e$t1
}

classification <- list(
  ASV_Cropping = load_t1("Classification_ASV_model_rf_train_predict.RData"),
  Genus_Cropping = load_t1("Classification_Genus_Cropping_model_rf_train_predict.RData"),
  Genus_Fertilization = load_t1("Classification_Genus_Fertilization_model_rf_train_predict.RData")
)

class_rows <- list()
selected_rows <- list()
for (nm in names(classification)) {
  obj <- classification[[nm]]
  stats <- obj$res_confusion_stats
  predictors <- setdiff(colnames(obj$data_train), "Response")
  class_rows[[nm]] <- data.frame(
    model = nm,
    selected_features = length(predictors),
    train_n = nrow(obj$data_train),
    test_n = nrow(obj$data_test),
    Accuracy = stats["Accuracy", 1],
    Kappa = stats["Kappa", 1],
    AccuracyLower = stats["AccuracyLower", 1],
    AccuracyUpper = stats["AccuracyUpper", 1],
    AccuracyNull = stats["AccuracyNull", 1],
    AccuracyPValue = stats["AccuracyPValue", 1],
    McnemarPValue = stats["McnemarPValue", 1],
    stringsAsFactors = FALSE
  )
  if (length(predictors) <= 75) {
    selected_rows[[nm]] <- data.frame(model = nm, feature = short_feature(predictors))
  }
}
write.csv(do.call(rbind, class_rows), file.path(out_dir, "ml_classification_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, selected_rows), file.path(out_dir, "ml_boruta_selected_features.csv"), row.names = FALSE)

# Top variable-importance features from official output tables
imp_files <- c(
  ASV_Cropping = "Classification_ASV_model_rf_feature_importance.csv",
  Genus_Fertilization = "Classification_Genus_Fertilization_model_rf_feature_importance.csv",
  pH_Regression = "Regression_Genus_pH_model_rf_feature_importance.csv"
)
imp_top <- list()
for (nm in names(imp_files)) {
  p <- file.path(ml_dir, imp_files[[nm]])
  if (!file.exists(p)) next
  d <- read.csv(p, row.names = 1, check.names = FALSE)
  score_col <- intersect(c("Overall", "IncNodePurity"), names(d))
  if (!length(score_col)) next
  d <- d[order(-d[[score_col[[1]]]]), , drop = FALSE]
  imp_top[[nm]] <- data.frame(
    model = nm,
    feature = short_feature(rownames(d)[seq_len(min(15, nrow(d)))]),
    score = d[[score_col[[1]]]][seq_len(min(15, nrow(d)))],
    stringsAsFactors = FALSE
  )
}
write.csv(do.call(rbind, imp_top), file.path(out_dir, "ml_top15_importance.csv"), row.names = FALSE)

# Regression pH
reg <- load_t1("Regression_Genus_pH_model_rf_train_predict.RData")
reg_stats <- reg$res_regression_stats
reg_out <- data.frame(
  response = "pH",
  train_n = nrow(reg$data_train),
  test_n = nrow(reg$data_test),
  RMSE = reg_stats["RMSE", 1],
  Rsquared = reg_stats["Rsquared", 1],
  MAE = reg_stats["MAE", 1],
  predictors = ncol(reg$data_train) - 1,
  stringsAsFactors = FALSE
)
write.csv(reg_out, file.path(out_dir, "ml_ph_regression_summary.csv"), row.names = FALSE)

# Classification RF vs SVM resampled metrics
p <- file.path(ml_dir, "Classification_Genus_multiple_models_metrics_reshaped.csv")
if (file.exists(p)) {
  m <- read.csv(p, check.names = FALSE)
  m <- m[, c("Model", "Metric", "Value")]
  agg <- aggregate(Value ~ Model + Metric, m, function(x) c(mean = mean(x), sd = sd(x), min = min(x), max = max(x)))
  wide <- data.frame(Model = agg$Model, Metric = agg$Metric,
                     mean = agg$Value[, "mean"], sd = agg$Value[, "sd"],
                     min = agg$Value[, "min"], max = agg$Value[, "max"],
                     check.names = FALSE, stringsAsFactors = FALSE)
  write.csv(wide, file.path(out_dir, "ml_multimodel_metrics_summary.csv"), row.names = FALSE)
}

cat("ML summaries written to", out_dir, "\n")

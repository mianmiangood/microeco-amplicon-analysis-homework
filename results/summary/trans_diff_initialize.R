{
    if (is.null(p_adjust_method)) {
        message("Redefine p_adjust_method = ", sQuote("fdr"), 
            " instead of NULL. To disable p value adjustment, please set p_adjust_method = ", 
            sQuote("none"), " ...")
        p_adjust_method <- "fdr"
    }
    if (is.null(dataset)) {
        self$method <- NULL
        message("Input dataset is NULL. Please run the functions with customized data ...")
    }
    else {
        if (method %in% c("maaslin2", "maaslin3")) {
            method <- "maaslin"
        }
        method <- match.arg(method, c("lefse", "rf", "metastat", 
            "metagenomeSeq", "KW", "KW_dunn", "wilcox", "t.test", 
            "anova", "scheirerRayHare", "lm", "ancombc2", "ALDEx2_t", 
            "ALDEx2_kw", "DESeq2", "edgeR", "linda", "maaslin", 
            "betareg", "lme", "glmm", "glmm_beta", "VIP"))
        tmp_dataset <- clone(dataset)
        tmp_dataset$tidy_dataset()
        sampleinfo <- tmp_dataset$sample_table
        if (is.null(group) & !method %in% c("anova", "scheirerRayHare", 
            "lm", "betareg", "lme", "glmm", "glmm_beta", "maaslin", 
            "ancombc2", "linda", "DESeq2")) {
            stop("The group parameter is necessary for differential test method: ", 
                method, " !")
        }
        if (!is.null(group)) {
            if (!method %in% c("linda", "DESeq2")) {
                if (!group %in% colnames(sampleinfo)) {
                  stop("Please provide a correct colname of sample_table for group parameter!")
                }
                if (length(group) > 1) {
                  stop("Please provide only one colname of sample_table for group parameter!")
                }
            }
            if (group %in% colnames(sampleinfo)) {
                if (all(table(as.character(sampleinfo[, group])) <= 
                  1)) {
                  stop("No duplicate samples were detected. Please provide a valid column name for the group parameter!")
                }
                if (is.factor(sampleinfo[, group])) {
                  self$group_order <- levels(sampleinfo[, group])
                  sampleinfo[, group] %<>% as.character
                }
                else {
                  self$group_order <- unique(as.character(sampleinfo[, 
                    group]))
                }
            }
        }
        if (!is.null(by_group) & !is.null(group)) {
            if (by_group %in% colnames(sampleinfo) & group %in% 
                colnames(sampleinfo)) {
                bg_group_num <- tapply(as.character(sampleinfo[, 
                  group]), as.character(sampleinfo[, by_group]), 
                  function(x) length(unique(x)))
                if (length(bg_group_num) > 0 && all(bg_group_num < 
                  2, na.rm = TRUE)) {
                  stop("The by_group parameter must be at a higher level than the group parameter: none of the levels of ", 
                    by_group, " contains at least 2 levels of the group ", 
                    group, ". Please check (or swap) the two parameters!")
                }
            }
        }
        output <- NULL
        check_taxa_abund(tmp_dataset)
        if (method == "lefse") {
            if (lefse_norm > 0) {
                tmp_dataset$taxa_abund %<>% lapply(function(x) {
                  if (nrow(x) == 1) {
                    x[1, ] <- 1
                    x
                  }
                  else {
                    as.data.frame(apply(x, 2, function(y) {
                      y/sum(y)
                    }))
                  }
                })
            }
            first_check <- unlist(lapply(tmp_dataset$taxa_abund, 
                function(x) {
                  any(grepl("\t|\n", rownames(x)))
                }))
            if (any(first_check)) {
                check_which <- names(tmp_dataset$taxa_abund)[first_check]
                stop("There are abnormal characters (\\t or \\n) in the row names of abundance table at level: ", 
                  paste0(check_which, collapse = " "), " ! Please fix it in tax_table and rerun cal_abund function in microtable object!")
            }
        }
        if (method %in% c("metastat", "metagenomeSeq", "DESeq2", 
            "edgeR", "ALDEx2_t", "ALDEx2_kw", "ancombc2", "linda", 
            "maaslin")) {
            if (taxa_level == "all") {
                message("The taxa_level parameter cannot be 'all' for the current method! Automatically change it to 'ASV' ...")
                taxa_level <- "ASV"
            }
        }
        if (identical(tolower(as.character(taxa_level)), "all")) {
            abund_table <- do.call(rbind, unname(tmp_dataset$taxa_abund))
        }
        else {
            if (!taxa_level %in% names(tmp_dataset$taxa_abund)) {
                if (!taxa_level %in% colnames(tmp_dataset$tax_table)) {
                  message("Provided taxa_level: ", taxa_level, 
                    " not in tax_table of input data set; use features in otu_table ...")
                  if ("add_rownames2tax" %in% names(tmp_dataset)) {
                    tmp_dataset$add_rownames2tax(use_name = taxa_level)
                  }
                  else {
                    tmp_dataset$add_rownames2taxonomy(use_name = taxa_level)
                  }
                }
                suppressMessages(tmp_dataset$cal_abund(rel = TRUE))
            }
            abund_table <- tmp_dataset$taxa_abund[[taxa_level]]
        }
        message(nrow(abund_table), " input features ...")
        filter_output <- filter_lowabund_feature(abund_table = abund_table, 
            filter_thres = filter_thres)
        abund_table <- filter_output$abund_table
        filter_features <- filter_output$filter_features
        if (method %in% c("lefse", "rf", "KW", "KW_dunn", "wilcox", 
            "t.test", "anova", "scheirerRayHare", "lm", "betareg", 
            "lme", "glmm", "glmm_beta", "VIP")) {
            if (remove_unknown) {
                abund_table %<>% {
                  .[!grepl("__$|uncultured$|Incertae..edis$|_sp$", 
                    rownames(.), ignore.case = TRUE), ]
                }
                message(nrow(abund_table), " features are remained after removing unknown features ...")
                if (nrow(abund_table) == 0) {
                  stop("No available feature! Please set the parameter: remove_unknown = FALSE")
                }
            }
            if (method == "lefse") {
                if (lefse_norm > 0) {
                  abund_table %<>% {
                    . * lefse_norm
                  }
                  self$lefse_norm <- lefse_norm
                }
            }
            if (method %in% c("KW", "KW_dunn", "wilcox", "t.test", 
                "anova", "scheirerRayHare", "lm", "betareg", 
                "lme", "glmm", "glmm_beta")) {
                abund_foralpha <- abund_table
                if (!is.null(transformation)) {
                  message("Perform data transformation with method: ", 
                    transformation, " ...")
                  tmp <- suppressMessages(trans_norm$new(as.data.frame(t(abund_foralpha))))
                  abund_foralpha <- tmp$norm(method = transformation) %>% 
                    t %>% as.data.frame
                }
                if (method == "KW_dunn") {
                  abund_foralpha %<>% .[apply(., 1, function(x) {
                    length(unique(x)) != 1
                  }), ]
                }
                if (method %in% c("betareg", "glmm_beta")) {
                  if (any(abund_foralpha > 1)) {
                    abund_foralpha %<>% {
                      ./(max(.) + beta_pseudo)
                    }
                  }
                  if (any(abund_foralpha == 0)) {
                    abund_foralpha[abund_foralpha == 0] <- beta_pseudo
                  }
                  if (any(abund_foralpha == 1)) {
                    abund_foralpha[abund_foralpha == 1] <- 1/(1 + 
                      beta_pseudo)
                  }
                }
                tem_data <- clone(tmp_dataset)
                tem_data$alpha_diversity <- as.data.frame(t(abund_foralpha))
                tem_data1 <- suppressMessages(trans_alpha$new(dataset = tem_data, 
                  group = group, by_group = by_group, by_ID = by_ID))
                tem_data1$cal_diff(method = method, p_adjust_method = p_adjust_method, 
                  alpha = alpha, ...)
                output <- tem_data1$res_diff
                if (!is.null(tem_data1$res_model)) {
                  self$res_model <- tem_data1$res_model
                  message("The original ", method, " models list is stored in object$res_model ...")
                }
                colnames(output)[colnames(output) == "Measure"] <- "Taxa"
                method <- tem_data1$cal_diff_method
                if ("Letter" %in% colnames(output)) {
                  output <- cbind.data.frame(output, Significance = output$Letter)
                }
            }
        }
        if (method %in% c("lefse", "rf")) {
            group_vec <- sampleinfo[, group] %>% as.factor
            comparisions <- paste0(levels(group_vec), collapse = " - ")
            message("Start Kruskal-Wallis rank sum test for ", 
                group, " ...")
            res_class <- suppressWarnings(lapply(seq_len(nrow(abund_table)), 
                function(x) private$test_mark(abund_table[x, 
                  ], group_vec, method = "kruskal.test")))
            pvalue_raw <- unlist(lapply(res_class, function(x) x$p_value))
            names(pvalue_raw) <- rownames(abund_table)
            pvalue_raw[is.nan(pvalue_raw)] <- 1
            message(sum(pvalue_raw < alpha), " taxa found significant ...")
            pvalue <- p.adjust(pvalue_raw, method = p_adjust_method)
            sel_taxa <- pvalue < alpha
            message("After P value adjustment, ", sum(sel_taxa), 
                " taxa found significant ...")
            private$check_taxa_number(sel_taxa, p_adjust_method)
            abund_table_sub <- abund_table[sel_taxa, ]
            pvalue_sub <- pvalue[sel_taxa]
            class_taxa_median_sub <- lapply(res_class, function(x) x$med) %>% 
                do.call(cbind, .) %>% .[, sel_taxa]
        }
        if (method == "rf") {
            nametable <- cbind.data.frame(name = rownames(abund_table_sub), 
                repl = paste0("t", 1:nrow(abund_table_sub)), 
                stringsAsFactors = FALSE)
            rownames(nametable) <- nametable$repl
            predictors <- t(abund_table_sub)
            colnames(predictors) <- nametable$repl
            res <- NULL
            if (all(table(as.character(sampleinfo[, group])) < 
                4)) {
                if (nresam < 1) {
                  message("The sample number in all your group less than 4, automatically set nresam = 1 for random forest analysis !")
                  nresam <- 1
                }
            }
            for (num in seq_len(boots)) {
                sample_names_resample <- rownames(predictors)[base::sample(1:nrow(predictors), 
                  size = ceiling(nrow(predictors) * nresam))]
                predictors_sub <- predictors[sample_names_resample, 
                  ]
                sampleinfo_resample <- sampleinfo[sample_names_resample, 
                  , drop = FALSE]
                if (length(unique(sampleinfo_resample[, group])) != 
                  length(unique(sampleinfo[, group])) | min(table(sampleinfo_resample[, 
                  group])) < 2) {
                  next
                }
                rf_data <- data.frame(response = as.factor(sampleinfo_resample[, 
                  group]), predictors_sub, stringsAsFactors = FALSE)
                tem_classify <- randomForest::randomForest(response ~ 
                  ., data = rf_data, importance = TRUE, ...)
                imp <- randomForest::importance(tem_classify, 
                  type = rf_imp_type)
                colnames(imp)[1] <- num
                if (is.null(res)) {
                  res <- imp
                }
                else {
                  res <- cbind(res, imp[rownames(res), , drop = FALSE])
                }
            }
            if (is.null(res)) {
                stop("Random forest analysis failed: no valid bootstrap result was generated. Please check whether each group has at least 2 samples!")
            }
            res <- apply(res, 1, mean) %>% as.data.frame
            use_method <- ifelse(length(levels(group_vec)) > 
                2, "Kruskal-Wallis rank sum test & Random Forest", 
                "Wilcoxon rank sum test & Random Forest")
            Taxa_name <- nametable[rownames(res), "name"]
            res <- data.frame(Comparison = comparisions, Taxa = Taxa_name, 
                Group = apply(class_taxa_median_sub, 2, function(x) rownames(class_taxa_median_sub)[which.max(x)])[Taxa_name], 
                Method = use_method, Metric = res[, 1], stringsAsFactors = FALSE)
            output <- dplyr::arrange(res, dplyr::desc(Metric))
            if (rf_imp_type == 1) {
                colnames(output)[colnames(output) == "Metric"] <- "MeanDecreaseAccuracy"
            }
            else {
                colnames(output)[colnames(output) == "Metric"] <- "MeanDecreaseGini"
            }
            rownames(output) <- output$Taxa
            output$P.unadj <- pvalue_raw[as.character(output$Taxa)]
            output$P.adj <- pvalue_sub[as.character(output$Taxa)]
            output$Significance <- generate_p_siglabel(output$P.adj, 
                nonsig = "ns")
        }
        if (method == "VIP") {
            if (!requireNamespace("ropls", quietly = TRUE)) {
                stop("Please first install the ropls package from Bioconductor!")
            }
            n_groups <- length(unique(as.character(sampleinfo[, 
                group])))
            ordination_method <- ifelse(n_groups == 2, "OPLS-DA", 
                "PLS-DA")
            sig_method <- ifelse(n_groups == 2, "wilcox", "KW")
            message("Use ", ordination_method, " for VIP calculation with ", 
                n_groups, " groups ...")
            message("Use ", sig_method, " for significance test ...")
            tem_data <- clone(tmp_dataset)
            tem_data$otu_table <- abund_table
            tem_data$tax_table <- NULL
            tem_data$phylo_tree <- NULL
            tem_data$rep_fasta <- NULL
            tem_beta <- suppressMessages(trans_beta$new(dataset = tem_data, 
                group = group))
            ordination_error <- tryCatch(tem_beta$cal_ordination(method = ordination_method, 
                ...), error = function(e) e)
            if (inherits(ordination_error, "error")) {
                warning("The ", ordination_method, " model failed with default parameters: ", 
                  conditionMessage(ordination_error), "\nRetrying with predI = 1", 
                  ifelse(ordination_method == "OPLS-DA", " and orthoI = 1", 
                    ""), " to force model building. ", "Please interpret the VIP results with caution.")
                dot_args <- list(...)
                dot_args$predI <- 1
                dot_args$ncomp <- 1
                if (ordination_method == "OPLS-DA") {
                  dot_args$orthoI <- 1
                }
                tryCatch(do.call(tem_beta$cal_ordination, c(list(method = ordination_method), 
                  dot_args)), error = function(e) {
                  stop("The ", ordination_method, " model failed again after forcing predI = 1: ", 
                    conditionMessage(e), ". The original error was: ", 
                    conditionMessage(ordination_error))
                })
            }
            model <- tem_beta$res_ordination$model
            vip_values <- model@vipVn
            vip_df <- data.frame(Taxa = names(vip_values), VIP = as.numeric(vip_values), 
                stringsAsFactors = FALSE)
            tem_data$taxa_abund$forvip <- abund_table
            sig_diff <- trans_diff$new(dataset = tem_data, method = sig_method, 
                group = group, taxa_level = "forvip", filter_thres = 0, 
                alpha = alpha, p_adjust_method = p_adjust_method, 
                remove_unknown = FALSE)
            sig_table <- sig_diff$res_diff
            output <- merge(sig_table, vip_df, by = "Taxa", all.x = TRUE)
            output <- dplyr::arrange(output, dplyr::desc(VIP))
            rownames(output) <- NULL
            use_method <- ifelse(n_groups == 2, "OPLS-DA VIP & Wilcoxon rank sum test", 
                "PLS-DA VIP & Kruskal-Wallis test")
            output$Method <- use_method
            col_order <- intersect(c("Comparison", "Taxa", "Group", 
                "Method", "VIP", "log2FoldChange", "P.unadj", 
                "P.adj", "Significance"), colnames(output))
            output <- output[, col_order, drop = FALSE]
        }
        if (method == "lefse") {
            all_class_pairs <- combn(unique(as.character(group_vec)), 
                2)
            if (!is.null(lefse_subgroup)) {
                message("Start lefse subgroup biomarkers check for ", 
                  lefse_subgroup, " ...")
                all_sub_number <- as.data.table(sampleinfo)[, 
                  .N, by = c(group, lefse_subgroup)] %>% as.data.frame %>% 
                  .$N
                if (all(all_sub_number < lefse_min_subsam)) {
                  stop("All sample numbers for subgroups < ", 
                    lefse_min_subsam, "! Please consider using small lefse_min_subsam parameter!")
                }
                remove_list_total <- list()
                for (i in seq_len(ncol(all_class_pairs))) {
                  y1 <- all_class_pairs[, i]
                  y1_sub_pairs <- expand.grid(unique(sampleinfo[sampleinfo[, 
                    group] == y1[1], lefse_subgroup]), unique(sampleinfo[sampleinfo[, 
                    group] == y1[2], lefse_subgroup]), stringsAsFactors = FALSE) %>% 
                    t
                  y1_sub_pairs <- y1_sub_pairs[, unlist(lapply(1:ncol(y1_sub_pairs), 
                    function(x) {
                      ifelse(any(c(sum(sampleinfo[, group] == 
                        y1[1] & sampleinfo[, lefse_subgroup] == 
                        y1_sub_pairs[1, x]) < lefse_min_subsam, 
                        sum(sampleinfo[, group] == y1[2] & sampleinfo[, 
                          lefse_subgroup] == y1_sub_pairs[2, 
                          x]) < lefse_min_subsam)), FALSE, TRUE)
                    })), drop = FALSE]
                  if (ncol(y1_sub_pairs) == 0) 
                    next
                  res_sub_total <- list()
                  for (j in 1:ncol(y1_sub_pairs)) {
                    y2 <- y1_sub_pairs[, j]
                    abund_table_sub_y2 <- abund_table_sub[, c(rownames(sampleinfo[sampleinfo[, 
                      group] == y1[1] & sampleinfo[, lefse_subgroup] == 
                      y2[1], ]), rownames(sampleinfo[sampleinfo[, 
                      group] == y1[2] & sampleinfo[, lefse_subgroup] == 
                      y2[2], ]))]
                    group_vec_sub2 <- c(sampleinfo[sampleinfo[, 
                      group] == y1[1] & sampleinfo[, lefse_subgroup] == 
                      y2[1], group], sampleinfo[sampleinfo[, 
                      group] == y1[2] & sampleinfo[, lefse_subgroup] == 
                      y2[2], group])
                    res_sub <- lapply(seq_len(nrow(abund_table_sub_y2)), 
                      function(x) private$test_mark(abund_table_sub_y2[x, 
                        ], group_vec_sub2))
                    res_sub_total[[j]] <- res_sub
                  }
                  raw_median <- class_taxa_median_sub[y1, ] %>% 
                    {
                      .[1, ] > .[2, ]
                    } %>% as.vector
                  check_median_sub <- sapply(res_sub_total, function(x) unlist(lapply(x, 
                    function(y) {
                      y$med[y1, 1] %>% {
                        .[1] > .[2]
                      }
                    }))) %>% as.data.frame
                  check_median_sub[] <- lapply(check_median_sub, 
                    function(x) x == raw_median)
                  check_p_sub <- sapply(res_sub_total, function(x) unlist(lapply(x, 
                    function(y) y$p_value))) %>% as.data.frame
                  if (is.null(lefse_sub_alpha)) {
                    lefse_sub_alpha <- alpha
                  }
                  else {
                    if (!is.numeric(lefse_sub_alpha)) {
                      stop("Please provide numeric value for lefse_sub_alpha parameter!")
                    }
                  }
                  if (lefse_sub_strict) {
                    remove_list <- unlist(lapply(seq_len(nrow(check_median_sub)), 
                      function(x) {
                        if (all(unlist(check_p_sub[x, ]) < lefse_sub_alpha)) {
                          if (all(unlist(check_median_sub[x, 
                            ]))) {
                            FALSE
                          }
                          else {
                            TRUE
                          }
                        }
                        else {
                          TRUE
                        }
                      }))
                  }
                  else {
                    remove_list <- unlist(lapply(seq_len(nrow(check_median_sub)), 
                      function(x) {
                        if (all(unlist(check_median_sub[x, ]))) {
                          FALSE
                        }
                        else {
                          if (any(check_p_sub[x, !unlist(check_median_sub[x, 
                            ])] < lefse_sub_alpha)) {
                            TRUE
                          }
                          else {
                            FALSE
                          }
                        }
                      }))
                  }
                  remove_list_total[[i]] <- remove_list
                }
                if (!identical(remove_list_total, list())) {
                  remove_list_total %<>% do.call(cbind, .) %>% 
                    apply(., 1, any)
                  message("Remove ", sum(remove_list_total), 
                    " biomarkers after subgroup check ...")
                  abund_table_sub %<>% .[!remove_list_total, 
                    ]
                  if (nrow(abund_table_sub) == 0) {
                    stop("No biomarkers remained after subgroup check! stop running!")
                  }
                  pvalue_sub %<>% .[!remove_list_total]
                  class_taxa_median_sub %<>% .[, !remove_list_total]
                }
            }
            res_lda <- list()
            for (num in seq_len(boots)) {
                res_lda_pair <- list()
                sample_names_resample <- colnames(abund_table_sub)[base::sample(1:ncol(abund_table_sub), 
                  size = ceiling(ncol(abund_table_sub) * nresam))]
                abund_table_sub_resample <- abund_table_sub[, 
                  sample_names_resample]
                sampleinfo_resample <- sampleinfo[sample_names_resample, 
                  , drop = FALSE]
                if (sum(table(as.character(sampleinfo_resample[, 
                  group])) > 1) < 2) {
                  res_lda[[num]] <- rep(list(NA), ncol(all_class_pairs))
                  next
                }
                for (i in seq_len(ncol(all_class_pairs))) {
                  sel_samples <- sampleinfo_resample[, group] %in% 
                    all_class_pairs[, i]
                  if (length(table(as.character(sampleinfo_resample[sel_samples, 
                    group]))) < 2) {
                    res_lda_pair[[i]] <- NA
                    next
                  }
                  if (min(table(as.character(sampleinfo_resample[sel_samples, 
                    group]))) < 2) {
                    res_lda_pair[[i]] <- NA
                    next
                  }
                  group_vec_lda <- sampleinfo_resample[sel_samples, 
                    group] %>% as.character %>% as.factor
                  abund_table_sub_lda <- abund_table_sub_resample[, 
                    sel_samples]
                  abund_table_sub_lda %<>% .[apply(., 1, sd) > 
                    1e-10, ]
                  if (is.null(lefse_subgroup)) {
                    abund1 <- cbind.data.frame(t(abund_table_sub_lda), 
                      Group = group_vec_lda)
                  }
                  else {
                    subgroup_vec <- sampleinfo_resample[sel_samples, 
                      lefse_subgroup] %>% as.character %>% as.factor
                    abund1 <- cbind.data.frame(t(abund_table_sub_lda), 
                      Group = group_vec_lda, lefse_subgroup = subgroup_vec)
                  }
                  check_res <- tryCatch({
                    mod1 <- MASS::lda(Group ~ ., abund1, tol = 1e-10)
                    TRUE
                  }, error = function(e) FALSE)
                  if (!isTRUE(check_res)) {
                    res_lda_pair[[i]] <- NA
                    next
                  }
                  else {
                    w <- mod1$scaling[, 1]
                    if (is.null(names(w))) {
                      names(w) <- rownames(mod1$scaling)
                    }
                    w_unit <- w/sqrt(sum(w^2))
                    w_unit %<>% {
                      .[!grepl("lefse_subgroup", names(.))]
                    }
                    ss <- abund1[, !colnames(abund1) %in% c("Group", 
                      "lefse_subgroup")]
                    xy_matrix <- as.matrix(ss)
                    LD <- xy_matrix %*% w_unit
                    effect_size <- tapply(LD, group_vec_lda, 
                      mean) %>% as.vector %>% {
                      .[1] - .[2]
                    } %>% abs
                    coeff <- abs(w_unit * effect_size)
                    coeff[is.nan(coeff)] <- 0
                    names(coeff) %<>% gsub("^`|`$", "", .)
                    rres <- mod1$means %>% as.data.frame
                    colnames(rres) %<>% gsub("^`|`$", "", .)
                    rres <- rres[, rownames(abund_table_sub_lda), 
                      drop = FALSE]
                    rres1 <- apply(rres, 2, function(x) abs(x[1] - 
                      x[2]))
                    res_lda_pair[[i]] <- (rres1 + coeff[names(rres1)]) * 
                      0.5
                  }
                }
                res_lda[[num]] <- res_lda_pair
            }
            res <- sapply(rownames(abund_table_sub), function(k) {
                unlist(lapply(seq_len(ncol(all_class_pairs)), 
                  function(p) {
                    unlist(lapply(res_lda, function(x) {
                      x[[p]][k]
                    })) %>% .[!is.na(.)] %>% mean
                  })) %>% .[!is.na(.)] %>% .[!is.nan(.)] %>% 
                  max
            })
            res <- sapply(res, function(x) {
                log10(1 + abs(x)) * ifelse(x > 0, 1, -1)
            })
            output <- cbind.data.frame(Group = apply(class_taxa_median_sub, 
                2, function(x) rownames(class_taxa_median_sub)[which.max(x)]), 
                LDA = res, P.unadj = pvalue_raw[names(pvalue_sub)], 
                P.adj = pvalue_sub)
            output %<>% .[order(.$LDA, decreasing = TRUE), ]
            output <- cbind.data.frame(Comparison = comparisions, 
                Taxa = rownames(output), Method = "LEfSe", output)
            message("Minimum LDA score: ", range(output$LDA)[1], 
                " maximum LDA score: ", range(output$LDA)[2])
            output$Significance <- generate_p_siglabel(output$P.adj, 
                nonsig = "ns")
        }
        if (method %in% c("metastat", "metagenomeSeq", "ALDEx2_t", 
            "edgeR")) {
            tmp_dataset$sample_table %<>% dropallfactors
            if (is.null(group_choose_paired)) {
                all_name <- combn(unique(as.character(sampleinfo[, 
                  group])), 2)
            }
            else {
                all_name <- combn(unique(group_choose_paired), 
                  2)
            }
            message("Total ", ncol(all_name), " paired group for test ...")
            output <- data.frame()
        }
        if (method == "metastat") {
            ranknumber <- which(colnames(tmp_dataset$tax_table) %in% 
                taxa_level)
            abund <- tmp_dataset$otu_table
            tax <- tmp_dataset$tax_table[, 1:ranknumber, drop = FALSE]
            merged_taxonomy <- apply(tax, 1, paste, collapse = "|")
            abund1 <- cbind.data.frame(Display = merged_taxonomy, 
                abund) %>% reshape2::melt(id.var = "Display", 
                value.name = "Abundance", variable.name = "Sample")
            abund1 <- data.table(abund1)[, `:=`(sum_abund, sum(Abundance)), 
                by = list(Display, Sample)] %>% .[, `:=`(c("Abundance"), 
                NULL)] %>% setkey(Display, Sample) %>% unique() %>% 
                as.data.frame()
            new_abund <- as.data.frame(data.table::dcast(data.table(abund1), 
                Display ~ Sample, value.var = list("sum_abund"))) %>% 
                `row.names<-`(.[, 1]) %>% .[, -1, drop = FALSE]
            new_abund <- new_abund[order(apply(new_abund, 1, 
                mean), decreasing = TRUE), rownames(sampleinfo), 
                drop = FALSE]
            for (i in 1:ncol(all_name)) {
                message(paste0("Run ", i, " : ", paste0(as.character(all_name[, 
                  i]), collapse = " - "), " ..."))
                use_data <- new_abund[, unlist(lapply(as.character(all_name[, 
                  i]), function(x) which(as.character(sampleinfo[, 
                  group]) %in% x)))]
                use_data %<>% .[!grepl("__$", rownames(.)), ]
                use_data <- use_data[apply(use_data, 1, sum) != 
                  0, ]
                group_count <- sum(as.character(sampleinfo[, 
                  group]) == as.character(all_name[1, i])) + 
                  1
                res <- private$calculate_metastat(inputdata = use_data, 
                  g = group_count)
                add_name <- paste0(as.character(all_name[, i]), 
                  collapse = " - ") %>% rep(., nrow(res))
                res <- cbind.data.frame(compare = add_name, res)
                output <- rbind.data.frame(output, res)
            }
            output %<>% dropallfactors(unfac2num = TRUE)
            colnames(output)[1:2] <- c("Comparison", "Taxa")
            max_group <- lapply(seq_len(nrow(output)), function(x) {
                group_select <- unlist(strsplit(output[x, "Comparison"], 
                  split = " - "))
                ifelse(output[x, "mean(group1)"] > output[x, 
                  "mean(group2)"], group_select[1], group_select[2])
            }) %>% unlist
            output$Significance <- generate_p_siglabel(output$qvalue, 
                nonsig = "ns")
            output <- data.frame(output, Group = max_group)
        }
        if (method == "metagenomeSeq") {
            if (!require("metagenomeSeq")) {
                stop("metagenomeSeq package not installed !")
            }
            if (!require("Biobase")) {
                stop("Biobase package not installed !")
            }
            for (i in 1:ncol(all_name)) {
                message(paste0("Run ", i, " : ", paste0(as.character(all_name[, 
                  i]), collapse = " - "), " ...\n"))
                use_dataset <- clone(tmp_dataset)
                use_dataset$sample_table %<>% .[.[, group] %in% 
                  as.character(all_name[, i]), , drop = FALSE]
                newdata <- private$generate_microtable_unrel(use_dataset, 
                  taxa_level, filter_thres, filter_features)
                obj <- newMRexperiment(newdata$otu_table, phenoData = AnnotatedDataFrame(newdata$sample_table))
                obj_1 <- cumNorm(obj)
                pd <- pData(obj)
                if (group != "Group") {
                  if ("Group" %in% colnames(pd)) {
                    pd <- pd[, colnames(pd) != "Group", drop = FALSE]
                  }
                  colnames(pd)[which(colnames(pd) == group)] <- "Group"
                }
                mod <- model.matrix(~1 + Group, data = pd)
                objres1 <- fitFeatureModel(obj_1, mod)
                tb <- data.frame(logFC = objres1@fitZeroLogNormal$logFC, 
                  se = objres1@fitZeroLogNormal$se)
                p <- objres1@pvalues
                if (p_adjust_method == "ihw-ubiquity" | p_adjust_method == 
                  "ihw-abundance") {
                  padj <- MRihw(objres1, p, p_adjust_method, 
                    0.1)
                }
                else {
                  padj <- p.adjust(p, method = p_adjust_method)
                }
                srt <- order(p, decreasing = FALSE)
                valid <- 1:length(padj)
                if (metagenomeSeq_count > 0) {
                  np <- rowSums(objres1@counts)
                  valid <- intersect(valid, which(np >= metagenomeSeq_count))
                }
                srt <- srt[which(srt %in% valid)]
                res <- cbind(tb[, 1:2], p)
                res <- cbind(res, padj)
                res <- as.data.frame(res[srt, ])
                colnames(res) <- c(colnames(tb)[1:2], "P.unadj", 
                  "P.adj")
                res <- cbind.data.frame(Taxa = rownames(res), 
                  res)
                rownames(res) <- NULL
                add_name <- paste0(as.character(all_name[, i]), 
                  collapse = " - ") %>% rep(., nrow(res))
                res <- cbind.data.frame(Comparison = add_name, 
                  res)
                output <- rbind.data.frame(output, res)
            }
        }
        if (method == "DESeq2") {
            if (!require("DESeq2")) {
                stop("DESeq2 package is not installed !")
            }
            use_dataset <- clone(tmp_dataset)
            newdata <- private$generate_microtable_unrel(use_dataset, 
                taxa_level, filter_thres, filter_features)
            dot_args <- list(...)
            if (is.null(group)) {
                if (!"formula" %in% names(dot_args)) {
                  stop("Either group or formula parameter should be provided!")
                }
                group <- trimws(as.character(dot_args[["formula"]]))
            }
            if (!grepl("^~", group)) {
                group <- paste0("~", group)
            }
            use_formula <- stats::as.formula(group)
            dot_args[["formula"]] <- NULL
            deseq_obj <- DESeqDataSetFromMatrix(countData = newdata$otu_table, 
                colData = newdata$sample_table, design = use_formula)
            res_deseq <- tryCatch(do.call(DESeq, c(list(deseq_obj), 
                dot_args)), error = function(e) e)
            if (inherits(res_deseq, "error")) {
                if (!"sfType" %in% names(dot_args) && grepl("every gene contains at least one zero", 
                  conditionMessage(res_deseq), fixed = TRUE)) {
                  message("DESeq2 size factor estimation failed with the default 'ratio' method; retry with sfType = 'poscounts' ...")
                  res_deseq <- do.call(DESeq, c(list(deseq_obj), 
                    dot_args, list(sfType = "poscounts")))
                }
                else {
                  stop(res_deseq)
                }
            }
            self$res_diff_raw <- res_deseq
            message("Original result is stored in object$res_diff_raw ...")
            message("Merge the output tables ...")
            group %<>% gsub("^~", "", .) %>% trimws()
            if (grepl("+", group, fixed = TRUE)) {
                method <- paste0("DESeq formula: ", group)
            }
            all_groups <- strsplit(group, split = "+", fixed = TRUE) %>% 
                unlist %>% gsub("^\\s+|\\s+$", "", .)
            output <- data.frame()
            res_names <- resultsNames(res_deseq) %>% .[. != "Intercept"]
            for (i in res_names) {
                res <- results(res_deseq, name = i)
                res <- data.frame(res)
                if (grepl("_vs_", i, fixed = TRUE)) {
                  num <- lapply(all_groups, function(j) {
                    pmatch(j, i)
                  }) %>% unlist %>% {
                    !is.na(.)
                  } %>% which
                  i <- gsub(paste0(all_groups[num], "_"), "", 
                    i, fixed = TRUE)
                  res$Comparison <- gsub("_vs_", " - ", i, fixed = TRUE)
                }
                else {
                  res$Comparison <- i
                }
                res$Taxa <- rownames(res)
                rownames(res) <- NULL
                output <- rbind.data.frame(output, res)
            }
            colnames(output)[colnames(output) == "padj"] <- "P.adj"
            colnames(output)[colnames(output) == "pvalue"] <- "P.unadj"
            other_cols <- setdiff(colnames(output), c("Comparison", 
                "Taxa"))
            output <- output[, c("Comparison", "Taxa", other_cols), 
                drop = FALSE]
        }
        if (method == "edgeR") {
            if (!require("edgeR")) {
                stop("edgeR package is not installed!")
            }
            for (i in 1:ncol(all_name)) {
                message(paste0("Run ", i, " : ", paste0(as.character(all_name[, 
                  i]), collapse = " - "), " ...\n"))
                use_dataset <- clone(tmp_dataset)
                use_dataset$sample_table %<>% .[.[, group] %in% 
                  as.character(all_name[, i]), , drop = FALSE]
                newdata <- private$generate_microtable_unrel(use_dataset, 
                  taxa_level, filter_thres, filter_features)
                y <- DGEList(counts = newdata$otu_table, group = newdata$sample_table[, 
                  group])
                z <- calcNormFactors(y)
                z <- estimateTagwiseDisp(estimateCommonDisp(z))
                res_raw <- exactTest(z)
                st <- topTags(res_raw, n = nrow(newdata$otu_table), 
                  adjust.method = p_adjust_method, sort.by = "PValue")
                res <- st@.Data[[1]]
                colnames(res)[colnames(res) == "PValue"] <- "P.unadj"
                colnames(res)[colnames(res) == "FDR"] <- "P.adj"
                res <- cbind.data.frame(Taxa = rownames(res), 
                  res)
                rownames(res) <- NULL
                add_name <- paste0(as.character(all_name[, i]), 
                  collapse = " - ") %>% rep(., nrow(res))
                res <- cbind.data.frame(Comparison = add_name, 
                  res)
                output <- rbind.data.frame(output, res)
            }
        }
        if (method %in% c("ALDEx2_t", "ALDEx2_kw")) {
            if (!require("ALDEx2")) {
                stop("ALDEx2 package is not installed !")
            }
        }
        if (method == "ALDEx2_t") {
            for (i in 1:ncol(all_name)) {
                message(paste0("Run ", i, " : ", paste0(as.character(all_name[, 
                  i]), collapse = " - "), " ...\n"))
                use_dataset <- clone(tmp_dataset)
                use_dataset$sample_table %<>% .[.[, group] %in% 
                  as.character(all_name[, i]), , drop = FALSE]
                newdata <- private$generate_microtable_unrel(use_dataset, 
                  taxa_level, filter_thres, filter_features)
                res_raw <- ALDEx2::aldex(newdata$otu_table, newdata$sample_table[, 
                  group], test = "t", ...)
                res <- cbind.data.frame(Taxa = rownames(res_raw), 
                  res_raw)
                rownames(res) <- NULL
                add_name <- paste0(as.character(all_name[, i]), 
                  collapse = " - ") %>% rep(., nrow(res))
                res <- cbind.data.frame(Comparison = add_name, 
                  res) %>% .[, !grepl("^rab\\.", colnames(.))]
                output <- rbind.data.frame(output, res)
            }
        }
        if (method == "ALDEx2_kw") {
            use_dataset <- clone(tmp_dataset)
            use_dataset$sample_table %<>% dropallfactors
            newdata <- private$generate_microtable_unrel(use_dataset, 
                taxa_level, filter_thres, filter_features)
            res_raw <- ALDEx2::aldex(newdata$otu_table, newdata$sample_table[, 
                group], test = "kw", ...)
            res <- cbind.data.frame(Taxa = rownames(res_raw), 
                res_raw)
            comparisions <- paste0(unique(as.character(use_dataset$sample_table[, 
                group])), collapse = " - ")
            output <- cbind.data.frame(Comparison = comparisions, 
                res)
        }
        if (method %in% c("ALDEx2_t", "ALDEx2_kw")) {
            if (!any(colnames(output) %in% ALDEx2_sig)) {
                stop("ALDEx2_sig is not found in the result! Please check the input!")
            }
            else {
                output$P.adj <- output[, ALDEx2_sig %>% .[. %in% 
                  colnames(output)] %>% .[1]]
            }
        }
        if (method == "ancombc2") {
            if (!require("ANCOMBC")) {
                stop("ANCOMBC package is not installed !")
            }
            if (!require("file2meco")) {
                stop("Please install file2meco package! The function meco2phyloseq is required!")
            }
            use_dataset <- clone(tmp_dataset)
            newdata <- private$generate_microtable_unrel(use_dataset, 
                taxa_level, filter_thres, filter_features)
            newdata <- file2meco::meco2phyloseq(newdata)
            all_parameters <- c(as.list(environment()), list(...))
            if ("fix_formula" %in% names(all_parameters)) {
                res_raw <- ANCOMBC::ancombc2(newdata, tax_level = NULL, 
                  assay_name = "counts", group = group, ...)
            }
            else {
                res_raw <- ANCOMBC::ancombc2(newdata, tax_level = NULL, 
                  assay_name = "counts", group = group, fix_formula = group, 
                  ...)
            }
            self$res_diff_raw <- res_raw
            tmp <- res_raw$res
            if (is.null(tmp)) {
                stop("The res in the ancombc2 results is NULL!")
            }
            message("Converting res to long format ...")
            need_prefix <- c("lfc_", "se_", "W_", "p_", "q_", 
                "diff_", "diff_robust_", "passed_ss_")
            miss_prefix <- need_prefix[!vapply(need_prefix, function(x) any(grepl(paste0("^", 
                x), colnames(tmp))), logical(1))]
            if (length(miss_prefix) > 0) {
                stop("Unexpected ancombc2 result columns: ", 
                  paste(miss_prefix, collapse = " "), " not found! Please check the version of the ANCOMBC package!")
            }
            res_convert <- data.frame()
            for (i in seq_len(nrow(tmp))) {
                taxon_data <- tmp[i, ]
                raw_colnames <- colnames(taxon_data)
                all_factors <- raw_colnames %>% .[grepl("lfc_", 
                  .)] %>% gsub("lfc_", "", .)
                res_convert <- rbind(res_convert, data.frame(Taxa = tmp[i, 
                  "taxon"], Factors = all_factors, lfc = taxon_data %>% 
                  .[, grepl("^lfc_", raw_colnames)] %>% unlist, 
                  se = taxon_data %>% .[, grepl("^se_", raw_colnames)] %>% 
                    unlist, W = taxon_data %>% .[, grepl("^W_", 
                    raw_colnames)] %>% unlist, P.unadj = taxon_data %>% 
                    .[, grepl("^p_", raw_colnames)] %>% unlist, 
                  P.adj = taxon_data %>% .[, grepl("^q_", raw_colnames)] %>% 
                    unlist, diff = taxon_data %>% .[, grepl("^diff_", 
                    raw_colnames) & !grepl("_robust_", raw_colnames)] %>% 
                    unlist, diff_robust = taxon_data %>% .[, 
                    grepl("^diff_robust_", raw_colnames)] %>% 
                    unlist, passed_ss = taxon_data %>% .[, grepl("^passed_ss_", 
                    raw_colnames)] %>% unlist))
            }
            output <- res_convert
        }
        if (method == "linda") {
            if (!require("MicrobiomeStat")) {
                stop("MicrobiomeStat package is not installed!")
            }
            use_dataset <- clone(tmp_dataset)
            newdata <- private$generate_microtable_unrel(use_dataset, 
                taxa_level, filter_thres, filter_features)
            dot_args <- list(...)
            if (is.null(group)) {
                if (!"formula" %in% names(dot_args)) {
                  stop("Either group or formula parameter should be provided!")
                }
                group <- trimws(as.character(dot_args[["formula"]]))
                if (!grepl("^~", group)) {
                  stop("The input formula parameter should start with ~! Please read the document of formula parameter of MicrobiomeStat::linda function!")
                }
            }
            else {
                if (!grepl("^~", group)) {
                  group <- paste0("~", group)
                }
            }
            dot_args[["formula"]] <- NULL
            res <- do.call(MicrobiomeStat::linda, c(list(as.matrix(newdata$otu_table), 
                newdata$sample_table, formula = group, feature.dat.type = "count"), 
                dot_args))
            self$res_diff_raw <- res
            message("Original result is stored in object$res_diff_raw ...")
            message("Merge the output tables ...")
            group %<>% gsub("^~", "", .) %>% trimws()
            output <- data.frame()
            if (grepl("+", group, fixed = TRUE) | grepl("*", 
                group, fixed = TRUE)) {
                for (i in names(res$output)) {
                  tmp <- res$output[[i]]
                  tmp <- data.frame(Taxa = rownames(tmp), Factors = i, 
                    tmp)
                  output %<>% rbind(., tmp)
                }
                method <- paste0("linda formula: ", group)
            }
            else {
                if (group %in% colnames(newdata$sample_table)) {
                  all_groups <- newdata$sample_table[, group] %>% 
                    as.character %>% unique
                  for (i in names(res$output)) {
                    tmp <- res$output[[i]]
                    tmp_group_element1 <- gsub(group, "", i, 
                      fixed = TRUE)
                    tmp_group_element2 <- paste0(group, all_groups) %>% 
                      .[!. %in% names(res$output)] %>% gsub(group, 
                      "", .)
                    tmp <- data.frame(Comparison = paste0(tmp_group_element1, 
                      " - ", tmp_group_element2), Taxa = rownames(tmp), 
                      tmp)
                    output %<>% rbind(., tmp)
                  }
                }
                else {
                  stop("The group is not found in the column names of sample_table! Skip the merging step!")
                }
            }
            colnames(output)[colnames(output) %in% c("pvalue", 
                "padj")] <- c("P.unadj", "P.adj")
        }
        if (method == "maaslin") {
            sample_info_tmp <- tmp_dataset$sample_table
            id_cols <- colnames(sample_info_tmp)[vapply(sample_info_tmp, 
                function(x) {
                  !is.numeric(x) & length(unique(as.character(x))) == 
                    nrow(sample_info_tmp)
                }, logical(1))]
            env_cols_use <- setdiff(colnames(sample_info_tmp), 
                id_cols)
            if (length(env_cols_use) == 0) {
                stop("No available metadata column for maaslin analysis! Please check the sample_table of the input dataset!")
            }
            message("Metadata columns used for maaslin: ", paste(env_cols_use, 
                collapse = " "), " ...")
            use_dataset_maaslin <- clone(tmp_dataset)
            for (cn in env_cols_use) {
                if (is.character(use_dataset_maaslin$sample_table[, 
                  cn]) & length(unique(use_dataset_maaslin$sample_table[, 
                  cn])) > 2) {
                  use_dataset_maaslin$sample_table[, cn] %<>% 
                    factor
                }
            }
            tmp_trans_env <- trans_env$new(dataset = use_dataset_maaslin, 
                env_cols = env_cols_use)
            tmp_trans_env$cal_cor(use_data = taxa_level, method = method, 
                filter_thres = filter_thres, ...)
            output <- tmp_trans_env$res_cor
            colnames(output)[colnames(output) == "Env"] <- "Factors"
            colnames(output)[colnames(output) == "Pvalue"] <- "P.unadj"
            colnames(output)[colnames(output) == "AdjPvalue"] <- "P.adj"
            self$res_trans_env <- tmp_trans_env
            message("Raw trans_env object for maaslin is stored in object$res_trans_env ...")
        }
        if (grepl("lefse", method, ignore.case = TRUE)) {
            if (lefse_norm > 0) {
                tmp_abund_alpha <- abund_table_sub/lefse_norm
            }
            else {
                tmp_abund_alpha <- abund_table_sub
            }
        }
        else {
            if (grepl("rf", method, ignore.case = TRUE)) {
                tmp_abund_alpha <- abund_table_sub
            }
            else {
                tmp_abund_alpha <- abund_table
            }
        }
        if (!is.null(group)) {
            if (group %in% colnames(sampleinfo)) {
                tmp_mt <- clone(tmp_dataset)
                tmp_mt$alpha_diversity <- as.data.frame(t(tmp_abund_alpha))
                tmp_alpha <- suppressMessages(trans_alpha$new(dataset = tmp_mt, 
                  group = group, by_group = by_group))
                self$res_abund_tmp <- tmp_alpha
                res_abund <- tmp_alpha$data_stat
                colnames(res_abund)[colnames(res_abund) == "Measure"] <- "Taxa"
            }
            else {
                res_abund <- NULL
            }
        }
        else {
            res_abund <- NULL
        }
        if (is.null(res_abund)) {
            res_abund <- reshape2::melt(rownames_to_column(abund_table, 
                "Taxa"), id.vars = "Taxa")
        }
        self$res_abund <- res_abund
        message("Taxa abundance table is stored in object$res_abund ...")
        if (!is.null(output)) {
            if ("P.adj" %in% colnames(output)) {
                if (!"Significance" %in% colnames(output)) {
                  output$Significance <- generate_p_siglabel(output$P.adj, 
                    nonsig = "")
                }
            }
        }
        if (method == "ancombc2") {
            message("Original ancombc2 results are stored in object$res_diff_raw ...")
            if (!is.null(output)) {
                message("Converted test result is stored in object$res_diff ...")
            }
            method <- "ancombc2_formula"
        }
        else {
            message(method, " analysis result is stored in object$res_diff ...")
        }
        if (!is.null(output)) {
            if ("Factors" %in% colnames(output)) {
                output[, "Factors"] %<>% gsub("\\s+$", "", .)
            }
            if (!"Method" %in% colnames(output)) {
                output$Method <- method
            }
        }
        self$res_diff <- output
        self$method <- method
        self$taxa_level <- taxa_level
        self$abund_table <- abund_table
        self$by_group <- by_group
    }
}

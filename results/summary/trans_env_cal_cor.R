{
    if (is.null(self$data_env)) {
        stop("The data_env is NULL! Please check the data input when create the object !")
    }
    env_data <- self$data_env
    if (lifecycle::is_present(cor_method)) {
        lifecycle::deprecate_warn("1.14.1", "cal_cor(cor_method)", 
            "cal_cor(method)")
        method <- cor_method
    }
    if (lifecycle::is_present(tmp_output_maaslin)) {
        lifecycle::deprecate_warn("2.1.0", "cal_cor(tmp_output_maaslin)", 
            "cal_cor(maaslin_output_folder)")
        maaslin_output_folder <- tmp_output_maaslin
    }
    if (method %in% c("maaslin2", "maaslin3")) {
        method <- "maaslin"
    }
    method <- match.arg(method, c("pearson", "spearman", "kendall", 
        "maaslin"))
    p_adjust_type <- match.arg(p_adjust_type, c("All", "Taxa", 
        "Env"))
    if (method != "maaslin") {
        env_data <- private$check_numeric(env_data)
    }
    if (!is.null(add_abund_table)) {
        if (!any(rownames(add_abund_table) %in% rownames(env_data))) {
            stop("Please check provided add_abund_table! Row names of add_abund_table must be sample names!")
        }
        use_sample_overlap <- intersect(rownames(add_abund_table), 
            rownames(env_data))
        if (length(use_sample_overlap) < nrow(add_abund_table)) {
            message(length(use_sample_overlap), " of ", nrow(add_abund_table), 
                " sample(s) in add_abund_table are used for the correlation analysis after intersecting with the environmental data ...")
        }
        abund_table <- add_abund_table
    }
    else {
        check_taxa_abund(self$dataset)
        if (use_data %in% names(self$dataset$taxa_abund)) {
            abund_table <- self$dataset$taxa_abund[[use_data]]
        }
        else {
            if (!grepl("all|other", use_data, ignore.case = TRUE)) {
                stop("Unknown use_data parameter input!")
            }
            abund_table <- do.call(rbind, unname(self$dataset$taxa_abund))
            if (anyDuplicated(rownames(abund_table))) {
                message(sum(duplicated(rownames(abund_table))), 
                  " duplicated feature name(s) found after merging all the taxonomic tables; keep the first occurrence ...")
                abund_table <- abund_table[!duplicated(rownames(abund_table)), 
                  , drop = FALSE]
            }
            if (use_data == "other") {
                if (is.null(other_taxa)) {
                  stop("The other_taxa parameter must be provided when use_data = 'other'!")
                }
                if (any(is.na(other_taxa))) {
                  other_taxa %<>% .[!is.na(.)]
                  message("NA is found in provided other_taxa. Filter out NA ...")
                }
                other_taxa <- unique(other_taxa)
                missing_taxa <- setdiff(other_taxa, rownames(abund_table))
                if (length(missing_taxa) > 0) {
                  message(length(missing_taxa), " provided taxon/taxa not found in the abundance table and ignored: ", 
                    paste0(head(missing_taxa, 10), collapse = "; "), 
                    if (length(missing_taxa) > 10) 
                      " ..."
                    else "")
                }
                other_taxa <- intersect(other_taxa, rownames(abund_table))
                if (length(other_taxa) == 0) {
                  stop("Provided other_taxa is unavailable! Please check the taxonomic information in other_taxa parameter!")
                }
                abund_table <- abund_table[other_taxa, , drop = FALSE]
            }
        }
        if (filter_unknown) {
            abund_table %<>% .[!grepl("__$", rownames(.)), ]
        }
        if (nrow(abund_table) == 0) {
            stop("No available feature! Please check the input data!")
        }
        filter_output <- filter_lowabund_feature(abund_table = abund_table, 
            filter_thres = filter_thres)
        abund_table <- filter_output$abund_table
        if (use_data %in% names(self$dataset$taxa_abund) & !is.null(use_taxa_num)) {
            if (nrow(abund_table) > use_taxa_num) {
                abund_table %<>% .[1:use_taxa_num, ]
            }
        }
        abund_table %<>% t %>% as.data.frame
    }
    if (!is.null(group_use)) {
        if (is.null(group_select)) {
            stop("You select group_use parameter, but no group_select parameter provided!")
        }
        if (is.null(self$dataset)) {
            stop("The group_use parameter requires a dataset in the object! Please provide dataset when creating the object !")
        }
        check_table_variable(self$dataset$sample_table, group_use, 
            "group_use", "object$dataset$sample_table")
        sel_sample_names <- self$dataset$sample_table %>% .[.[, 
            group_use] %in% group_select, ] %>% rownames
        sel_sample_names <- intersect(sel_sample_names, rownames(abund_table))
        if (length(sel_sample_names) == 0) {
            stop("No sample is selected by the group_use and group_select parameters! Please check the input values !")
        }
        abund_table %<>% .[sel_sample_names, , drop = FALSE]
    }
    env_data %<>% .[rownames(.) %in% rownames(abund_table), , 
        drop = FALSE]
    abund_table %<>% .[rownames(env_data), , drop = FALSE]
    if (method == "maaslin") {
        if (!requireNamespace("maaslin3", quietly = TRUE)) {
            stop("Please first install maaslin3 with the command: install.packages('maaslin3') !")
        }
        fit_data <- maaslin3::maaslin3(abund_table, env_data, 
            output = maaslin_output_folder, ...)
        res_path <- file.path(maaslin_output_folder, "all_results.tsv")
        if (!file.exists(res_path)) {
            stop("The result file '", res_path, "' is not found! Please check the ", 
                "maaslin_output_folder parameter and whether maaslin3 finished successfully !")
        }
        res <- read.delim(res_path)
        colnames(res)[colnames(res) == "model"] <- "by_group"
        colnames(res)[colnames(res) == "feature"] <- "Taxa"
        colnames(res)[colnames(res) == "metadata"] <- "Env"
        colnames(res)[colnames(res) == "pval_joint"] <- "Pvalue"
        colnames(res)[colnames(res) == "qval_joint"] <- "AdjPvalue"
    }
    else {
        if (is.null(by_group)) {
            groups <- rep("All", nrow(env_data))
        }
        else {
            if (is.null(self$dataset)) {
                stop("The by_group parameter requires a dataset in the object! Please provide dataset when creating the object !")
            }
            if (is.character(by_group)) {
                check_table_variable(self$dataset$sample_table, 
                  by_group, "by_group", "object$dataset$sample_table")
            }
            groups <- self$dataset$sample_table[rownames(env_data), 
                by_group] %>% as.character
            message("Perform correlation by the groups in ", 
                by_group, " of sample_table, respectively ...")
            group_tab <- table(groups)
            small_groups <- names(group_tab)[group_tab < 3]
            if (length(small_groups) > 0) {
                message("Skip the group(s) with less than 3 samples in the by_group: ", 
                  paste0(small_groups, " (n = ", as.integer(group_tab[small_groups]), 
                    ")", collapse = "; "), " ...")
                keep_groups <- !groups %in% small_groups
                groups <- groups[keep_groups]
                abund_table <- abund_table[keep_groups, , drop = FALSE]
                env_data <- env_data[keep_groups, , drop = FALSE]
            }
            if (length(groups) == 0) {
                stop("No group has enough samples (>= 3) for the correlation analysis! Please check the by_group parameter input !")
            }
        }
        comb_names <- expand.grid(unique(groups), colnames(abund_table), 
            colnames(env_data)) %>% t %>% as.data.frame(stringsAsFactors = FALSE)
        if (partial) {
            if (!requireNamespace("ppcor", quietly = TRUE)) {
                stop("Please first install ppcor with the command: install.packages('ppcor') !")
            }
            message("Conduct partial correlation ...")
            if (is.null(partial_fix)) {
                res <- sapply(comb_names, function(x) {
                  input_partial <- cbind.data.frame(abund_table[groups == 
                    x[1], x[2], drop = FALSE], env_data[groups == 
                    x[1], ])
                  raw_res <- ppcor::pcor(input_partial, method = method)
                  c(x, Correlation = raw_res$estimate[x[2], x[3]], 
                    Pvalue = raw_res$p.value[x[2], x[3]])
                })
            }
            else {
                if (!all(partial_fix %in% colnames(env_data))) {
                  stop("Please provide correct partial_fix! Must be environmental variable names!")
                }
                comb_names <- comb_names[, !(unlist(comb_names[3, 
                  ]) %in% partial_fix)]
                res <- sapply(comb_names, function(x) {
                  input_partial <- cbind.data.frame(abund_table[groups == 
                    x[1], x[2], drop = FALSE], env_data[groups == 
                    x[1], x[3], drop = FALSE], env_data[groups == 
                    x[1], partial_fix, drop = FALSE])
                  raw_res <- ppcor::pcor(input_partial, method = method)
                  c(x, Correlation = raw_res$estimate[x[2], x[3]], 
                    Pvalue = raw_res$p.value[x[2], x[3]])
                })
            }
        }
        else {
            res <- sapply(comb_names, function(x) {
                suppressWarnings(cor.test(abund_table[groups == 
                  x[1], x[2]], env_data[groups == x[1], x[3]], 
                  method = method)) %>% {
                  c(x, Correlation = unname(.$estimate), Pvalue = unname(.$p.value))
                }
            })
        }
        res %<>% t %>% as.data.frame(stringsAsFactors = FALSE)
        colnames(res) <- c("by_group", "Taxa", "Env", "Correlation", 
            "Pvalue")
        res$Pvalue %<>% as.numeric
        res$Correlation %<>% as.numeric
        res$AdjPvalue <- rep(0, nrow(res))
        if (p_adjust_type == "All") {
            res$AdjPvalue <- p.adjust(res$Pvalue, method = p_adjust_method)
        }
        else {
            choose_col <- which(c("Taxa", "Env") %in% p_adjust_type) + 
                1
            for_select <- comb_names[choose_col, ] %>% unlist %>% 
                unique
            for (i in for_select) {
                row_sel <- res[, p_adjust_type] == i
                res$AdjPvalue[row_sel] <- p.adjust(res[row_sel, 
                  "Pvalue"], method = p_adjust_method)
            }
        }
    }
    res$Significance <- generate_p_siglabel(res$AdjPvalue)
    if (complete_cases) {
        res <- res[complete.cases(res), ]
    }
    if (taxa_name_full == FALSE) {
        res$Taxa %<>% gsub(".*__(.*?)$", "\\1", .)
    }
    self$res_cor <- res
    message("The correlation result is stored in object$res_cor ...")
    self$cal_cor_method <- method
    invisible(self)
}

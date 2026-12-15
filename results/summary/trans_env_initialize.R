{
    if (is.null(dataset)) {
        message("The dataset not provided. Remember to provide additional data in the correponding function ...")
    }
    if (is.null(add_data)) {
        if (!is.null(env_cols)) {
            if (is.null(dataset)) {
                stop("The env_cols parameter can not be used when dataset is NULL! Please provide dataset when creating the object, or use the add_data parameter instead !")
            }
            env_data <- dataset$sample_table[, env_cols, drop = FALSE]
        }
        else {
            env_data <- NULL
            message("Both env_cols and add_data are NULL. Remember to provide additional data in the correponding function ...")
        }
    }
    else {
        if (is.null(dataset)) {
            env_data <- add_data
        }
        else {
            if (!any(rownames(add_data) %in% rownames(dataset$sample_table))) {
                stop("No valid rowname in add_data! Rownames must be sample names in the input add_data!")
            }
            env_data <- add_data[rownames(add_data) %in% rownames(dataset$sample_table), 
                , drop = FALSE]
        }
    }
    if (!is.null(dataset)) {
        use_dataset <- clone(dataset)
        if (!is.null(env_data)) {
            inter_sum <- sum(rownames(use_dataset$sample_table) %in% 
                rownames(env_data))
            if (inter_sum < nrow(use_dataset$sample_table)) {
                message(nrow(use_dataset$sample_table) - inter_sum, 
                  " sample(s) not found in environmental data ...")
                filter_names <- use_dataset$sample_table %>% 
                  rownames %>% .[!. %in% rownames(env_data)]
                message("Filter sample(s): ", paste(filter_names, 
                  collapse = " "), " ...")
                use_dataset$sample_table %<>% base::subset(rownames(.) %in% 
                  rownames(env_data))
                use_dataset$tidy_dataset(main_data = FALSE)
                message("The pruned microtable is stored in object$dataset ...")
            }
            env_data %<>% .[rownames(use_dataset$sample_table), 
                , drop = FALSE]
        }
        self$dataset <- use_dataset
    }
    else {
        self$dataset <- NULL
    }
    if (!is.null(env_data)) {
        if (complete_na) {
            env_data[env_data == ""] <- NA
            env_data %<>% dropallfactors(., unfac2num = TRUE)
            env_data[] <- lapply(env_data, function(x) {
                if (is.character(x)) 
                  as.factor(x)
                else x
            })
            env_data %<>% mice::mice(print = FALSE) %>% mice::complete(., 
                1)
        }
        if (character2numeric) {
            env_data %<>% dropallfactors(., unfac2num = TRUE, 
                char2num = TRUE)
        }
        if (standardize) {
            check_cols <- !vapply(env_data, is.numeric, logical(1))
            if (any(check_cols)) {
                stop("The standardize parameter requires all the columns in the environmental data to be numeric; non-numeric column(s): ", 
                  paste0(colnames(env_data)[check_cols], collapse = " "), 
                  ". Please use the character2numeric parameter or provide numeric data when creating the object !")
            }
            env_data %<>% decostand(., method = "standardize", 
                MARGIN = 2)
        }
    }
    self$data_env <- env_data
    if (!is.null(env_data)) {
        message("Env data is stored in object$data_env ...")
    }
}

library(maaslin3)

setwd("/path/to/output")

cvd_metadata <- read.delim("/path/to/output/metadata_set.tsv", sep = "\t", row.names = 1, check.names = F)
cvd_abundance_data <- read.delim("/path/to/input/metagenomics_feature_table/species_relab_166.txt", sep = "\t", row.names = 1, check.names = F)  ##row = SampleID, col = taxa
stopifnot(setequal(rownames(cvd_metadata), rownames(cvd_abundance_data)))
cvd_abundance_data <- cvd_abundance_data[rownames(cvd_metadata), ]

cvd_metadata$Group_ord <- factor(
  cvd_metadata$Group,
  levels = c("SA", "ACS", "HFrEF"),
  ordered = TRUE
)

out_root <- "/path/to/output/maaslin3_species/inner"
dir.create(out_root, recursive = TRUE, showWarnings = F)
p_cutoff <- 0.05
maaslin_seed <- 42  # MaAsLin3 median comparison uses Monte Carlo simulation

write_tsv <- function(df, path, quote = F) {
  write.table(df, path, sep = "\t", quote = quote, row.names = F)
}

# Fit MaAsLin3 on training samples, then transform evaluation samples with the training feature set
run_fold <- function(train_ids, eval_ids, fit_dir) {
  dir.create(fit_dir, recursive = TRUE, showWarnings = F)
  writeLines(train_ids, file.path(fit_dir, "train_ids.txt"))
  writeLines(eval_ids, file.path(fit_dir, "eval_ids.txt"))

  set.seed(maaslin_seed)
  fit_data <- maaslin3(
    input_data        = cvd_abundance_data[train_ids, ],
    input_metadata    = cvd_metadata[train_ids, c("age", "sex", "BMI", "antacid_ppi", "Group_ord")],
    output            = fit_dir,
    formula           = "~ age + sex + BMI + antacid_ppi + Group_ord",
    min_abundance     = 0.01,
    min_prevalence    = 0.20,
    normalization     = "NONE",
    transform         = "LOG",
    standardize       = TRUE,
    correction        = "BH",
    plot_summary_plot = FALSE,
    plot_associations = FALSE,
    verbosity         = "WARN",
    cores             = 7
  )

  train_trans <- read.delim(file.path(fit_dir, "features", "data_transformed.tsv"), sep = "\t", row.names = 1, check.names = F)
  eval_norm <- maaslin_normalize(cvd_abundance_data[eval_ids, ], output = NULL, normalization = "NONE")
  eval_trans <- maaslin_transform(eval_norm[, colnames(train_trans), drop = F], output = NULL, transform = "LOG")
  write_tsv(data.frame(feature = rownames(eval_trans), eval_trans, check.names = F),
            file.path(fit_dir, "features", "data_transformed_eval.tsv"))

  read.delim(file.path(fit_dir, "all_results.tsv"), sep = "\t", check.names = F)
}

groupL_all <- list()
selected_all <- list()
fit_log <- list()

for (k in 1:5) {
  inner_col <- paste0("inner_o", k)
  for (j in 1:4) {
    # Inner training = outer training samples (outer_fold != k) outside inner fold j
    in_outer_train <- !is.na(cvd_metadata[[inner_col]])
    train_ids <- rownames(cvd_metadata)[in_outer_train & cvd_metadata[[inner_col]] != j]
    eval_ids <- rownames(cvd_metadata)[in_outer_train & cvd_metadata[[inner_col]] == j]
    fit_dir <- file.path(out_root, sprintf("outer%d_inner%d", k, j))
    cat(sprintf("=== outer %d / inner %d : train %d, validation %d ===\n", k, j, length(train_ids), length(eval_ids)))

    res <- tryCatch(run_fold(train_ids, eval_ids, fit_dir), error = function(e) e)
    if (inherits(res, "error")) {
      fit_log[[length(fit_log) + 1]] <- data.frame(
        outer_fold_id = k, inner_fold_id = j, n_train = length(train_ids), n_eval = length(eval_ids),
        n_features_tested = NA, n_error_GroupL = NA, n_aMRS = NA, n_paMRS = NA, seed = maaslin_seed,
        status = gsub("[\t\n]", " ", conditionMessage(res))
      )
      next
    }

    # Linear ordinal contrast; aMRS from abundance and paMRS from prevalence models (nominal p < 0.05)
    res_L <- res[res$name == "Group_ord.L", ]
    res_L$error_flag <- !(is.na(res_L$error) | res_L$error == "")
    res_L$score <- ifelse(res_L$model == "abundance", "aMRS", "paMRS")
    res_L$selected <- !res_L$error_flag & !is.na(res_L$pval_individual) & res_L$pval_individual < p_cutoff
    res_L <- cbind(outer_fold_id = k, inner_fold_id = j, res_L)

    sel <- res_L[res_L$selected, c("outer_fold_id", "inner_fold_id", "score", "feature", "coef", "stderr",
                                   "pval_individual", "qval_individual", "N", "N_not_zero")]
    sel <- sel[order(sel$score, sel$pval_individual), ]
    write_tsv(sel, file.path(fit_dir, "MRS_selected_features.tsv"))

    groupL_all[[length(groupL_all) + 1]] <- res_L
    selected_all[[length(selected_all) + 1]] <- sel
    fit_log[[length(fit_log) + 1]] <- data.frame(
      outer_fold_id = k, inner_fold_id = j, n_train = length(train_ids), n_eval = length(eval_ids),
      n_features_tested = length(unique(res$feature)), n_error_GroupL = sum(res_L$error_flag),
      n_aMRS = sum(sel$score == "aMRS"), n_paMRS = sum(sel$score == "paMRS"), seed = maaslin_seed, status = "ok"
    )
  }
}

fit_log <- do.call(rbind, fit_log)
write_tsv(do.call(rbind, groupL_all), file.path(out_root, "inner_GroupL_all_results.tsv"), quote = T)
write_tsv(do.call(rbind, selected_all), file.path(out_root, "inner_MRS_selected_features.tsv"))
write_tsv(fit_log, file.path(out_root, "inner_fit_log.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out_root, "sessionInfo.txt"))

print(fit_log)

library(maaslin3)

setwd("/path/to/output")

cvd_metadata <- read.delim("/path/to/output/metadata_set.tsv", sep = "\t", row.names = 1, check.names = F)
metabolites_raw <- read.csv("/path/to/input/metabolomics_feature_table/data.csv", row.names = 1)  ##row = SampleID, col = metabolites (make.names IDs as in feature name map)
feature_map <- read.delim("/path/to/input/metabolomics_feature_table/Metabolomics_feature_name_map.tsv", sep = "\t", check.names = F)

# Keep the 166 samples in metadata_set and check group labels
stopifnot(all(rownames(cvd_metadata) %in% rownames(metabolites_raw)))
group_map <- c(Angina = "SA", MI = "ACS", HF = "HFrEF")
stopifnot(all(group_map[metabolites_raw[rownames(cvd_metadata), "Group"]] == cvd_metadata$Group))
metabolites_df <- metabolites_raw[rownames(cvd_metadata), setdiff(colnames(metabolites_raw), "Group")]
stopifnot(setequal(colnames(metabolites_df), feature_map$feature))

cvd_metadata$Group_ord <- factor(
  cvd_metadata$Group,
  levels = c("SA", "ACS", "HFrEF"),
  ordered = TRUE
)

out_root <- "/path/to/output/maaslin3_metabolomics/outer"
dir.create(out_root, recursive = TRUE, showWarnings = F)
q_cutoff <- 0.05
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
    input_data     = metabolites_df[train_ids, ],
    input_metadata = cvd_metadata[train_ids, c("age", "sex", "BMI", "antacid_ppi", "Group_ord")],
    output         = fit_dir,
    formula        = "~ Group_ord + age + sex + BMI + antacid_ppi",
    normalization  = "NONE",
    transform      = "LOG",
    standardize    = FALSE,
    min_prevalence = 0,
    min_abundance  = 0,
    correction     = "BH",
    plot_summary_plot = FALSE,
    plot_associations = FALSE,
    verbosity      = "WARN",
    cores          = 7
  )

  train_trans <- read.delim(file.path(fit_dir, "features", "data_transformed.tsv"), sep = "\t", row.names = 1, check.names = F)
  eval_norm <- maaslin_normalize(metabolites_df[eval_ids, ], output = NULL, normalization = "NONE")
  eval_trans <- maaslin_transform(eval_norm[, colnames(train_trans), drop = F], output = NULL, transform = "LOG")
  write_tsv(data.frame(feature = rownames(eval_trans), eval_trans, check.names = F),
            file.path(fit_dir, "features", "data_transformed_eval.tsv"))

  read.delim(file.path(fit_dir, "all_results.tsv"), sep = "\t", check.names = F)
}

groupL_all <- list()
selected_all <- list()
fit_log <- list()

for (k in 1:5) {
  # Outer training = outer_fold != k, outer test = outer_fold == k
  train_ids <- rownames(cvd_metadata)[cvd_metadata$outer_fold != k]
  eval_ids <- rownames(cvd_metadata)[cvd_metadata$outer_fold == k]
  fit_dir <- file.path(out_root, sprintf("outer%d", k))
  cat(sprintf("=== outer %d : train %d, test %d ===\n", k, length(train_ids), length(eval_ids)))

  res <- tryCatch(run_fold(train_ids, eval_ids, fit_dir), error = function(e) e)
  if (inherits(res, "error")) {
    fit_log[[length(fit_log) + 1]] <- data.frame(
      outer_fold_id = k, n_train = length(train_ids), n_eval = length(eval_ids),
      n_features_tested = NA, n_error_GroupL = NA, n_MetRS = NA, seed = maaslin_seed,
      status = gsub("[\t\n]", " ", conditionMessage(res))
    )
    next
  }

  # Linear ordinal contrast in the abundance model (q < 0.05)
  res_L <- res[res$name == "Group_ord.L", ]
  res_L$error_flag <- !(is.na(res_L$error) | res_L$error == "")
  res_L$feature_names <- feature_map$feature_names[match(res_L$feature, feature_map$feature)]
  res_L$selected <- res_L$model == "abundance" & !res_L$error_flag &
    !is.na(res_L$qval_individual) & res_L$qval_individual < q_cutoff
  res_L <- cbind(outer_fold_id = k, res_L)

  sel <- res_L[res_L$selected, c("outer_fold_id", "feature", "feature_names", "coef", "stderr",
                                 "pval_individual", "qval_individual", "N", "N_not_zero")]
  sel <- sel[order(sel$qval_individual), ]
  write_tsv(sel, file.path(fit_dir, "MetRS_selected_features.tsv"))

  groupL_all[[length(groupL_all) + 1]] <- res_L
  selected_all[[length(selected_all) + 1]] <- sel
  fit_log[[length(fit_log) + 1]] <- data.frame(
    outer_fold_id = k, n_train = length(train_ids), n_eval = length(eval_ids),
    n_features_tested = length(unique(res$feature)), n_error_GroupL = sum(res_L$error_flag & res_L$model == "abundance"),
    n_MetRS = nrow(sel), seed = maaslin_seed, status = "ok"
  )
}

fit_log <- do.call(rbind, fit_log)
write_tsv(do.call(rbind, groupL_all), file.path(out_root, "outer_GroupL_all_results.tsv"), quote = T)
write_tsv(do.call(rbind, selected_all), file.path(out_root, "outer_MetRS_selected_features.tsv"))
write_tsv(fit_log, file.path(out_root, "outer_fit_log.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out_root, "sessionInfo.txt"))

print(fit_log)

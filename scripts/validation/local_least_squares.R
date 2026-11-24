#!/usr/bin/env Rscript
##
## Local least squares imputation (pcaMethods::llsImpute) through the article's
## pipeline and holdout.
##
## Bobak et al. 2020 found regression-based imputers (LASSO, local least squares)
## to preserve differentially expressed genes best. This script runs local least
## squares on the centered matrix (k = 10 neighbor genes, as for the other
## neighbor methods), with the same ComBat model, test and masks as the article:
##   - the full cohort: DEGs by gene coverage against the softImpute list;
##   - the three masking schemes: accuracy of the imputed values, and the DEG
##     holdout by whether the gene keeps a real value in the reference dataset;
##   - for genes whose reference block is masked: the split by whether GSE9984,
##     the other dataset with both trimesters, still measures the gene, with the
##     calls of dissection and of softImpute on the same genes alongside
##     (read from data/pipeline/routes/partB_calls_*.csv).
##
## Run from the repository root (after routes_dissection_and_harmonizr.R):
##   Rscript scripts/validation/local_least_squares.R --config=config/main.yaml [--k=10]
## Output: data/pipeline/lls/ (or --out=<dir>).
## By default the two block masking schemes are run (about one minute per run).
## Random-cell masking leaves a gap in nearly every gene, so local least squares
## must fit every gene and takes hours; request it with
##   --lls_schemes=random_cells --out=data/pipeline/lls/random_cells

HOLDOUT_DEFAULT_OUT <- "data/pipeline/lls"
source("scripts/validation/_holdout_common.R")
suppressPackageStartupMessages(library(pcaMethods))
config$paths$reference_de <- file.path(config$paths$output, "difexp_softimpute_combat_ref.tsv")
D <- prepare_data(config); tools <- make_de_tools(D, config)
K <- as.integer(get_arg("k", "10"))
SECOND <- "GSE9984"   # the only dataset besides the reference with both trimesters
SCHEMES <- split_arg("lls_schemes", c("gene_dataset_block", "progressive_tax_block"))

lls_raw <- function(inc) {            # genes x samples in; llsImpute wants samples x genes
  X <- inc$matrix
  r <- llsImpute(t(X), k = K, center = FALSE, completeObs = TRUE, correlation = "pearson", allVariables = FALSE)
  Z <- t(completeObs(r)); dimnames(Z) <- dimnames(X); list(matrix = Z)
}
run <- function(inc, mask, keep = rep(TRUE, nrow(inc$matrix))) {
  imp <- impute_centred(inc, lls_raw)
  cor <- tools$combat_correct(imp$matrix[keep, , drop = FALSE])
  de <- tools$de_fit(cor, mask); de$sig <- sig_call(de$logFC, de$adj.P.Val)
  list(imp = imp$matrix, de = de)
}

## ------------------------------------------------------------- full cohort
strat <- ifelse(D$n_ds_per_gene == length(D$datasets), "all_datasets",
         ifelse(D$presence[, REF_BATCH], "partial_ref_measured", "ref_not_measured"))
names(strat) <- D$genes
full <- run(D$incomplete, D$orig_mask); log_msg("full cohort done")
base <- read.delim(config$paths$reference_de); base$sig <- sig_call(base$logFC, base$adj.P.Val)
fs <- full$de$sig[match(D$genes, full$de$gene)] %in% TRUE
bs <- base$sig[match(D$genes, base$gene)] %in% TRUE
by_stratum <- function(g, name) data.frame(stratum = name, genes = sum(g), deg_lls = sum(fs & g), deg_softimpute = sum(bs & g),
  shared = sum(fs & bs & g), jaccard = sum(fs & bs & g) / max(1, sum((fs | bs) & g)),
  fdr05_lls = sum(full$de$adj.P.Val[match(D$genes, full$de$gene)][g] < 0.05, na.rm = TRUE),
  max_abs_logFC_lls = max(abs(full$de$logFC[match(D$genes, full$de$gene)][g]), na.rm = TRUE))
A <- rbind(do.call(rbind, lapply(c("all_datasets", "partial_ref_measured", "ref_not_measured"), function(s) by_stratum(strat == s, s))),
           by_stratum(rep(TRUE, length(D$genes)), "all"))
write.csv(A, file.path(OUT_DIR, "lls_full_by_stratum.csv"), row.names = FALSE); print(A, digits = 3, row.names = FALSE)
write.csv(full$de, file.path(OUT_DIR, "lls_difexp.csv"), row.names = FALSE)

## ----------------------------------------------------------------- holdout
acc <- list(); per_gene <- list()
for (scheme in SCHEMES) for (rep in 1:3) {
  tag <- sprintf("%s_rep%d", scheme, rep)
  mk <- readRDS(file.path("data/pipeline/holdout/main/masks", paste0(tag, ".rds"))); vis <- mk$gene_visibility
  new_mask <- matrix(FALSE, nrow(D$X), ncol(D$X), dimnames = dimnames(D$X)); new_mask[mk$mask_idx] <- TRUE
  inc <- D$incomplete; inc$matrix[mk$mask_idx] <- NA_real_
  r <- run(inc, D$orig_mask | new_mask, !vis$lost_group)
  truth <- D$X[mk$mask_idx]; fill <- r$imp[mk$mask_idx]
  acc[[tag]] <- data.frame(scheme = scheme, rep = rep, cells = length(truth), r = cor(truth, fill),
                           rmse = sqrt(mean((truth - fill)^2)), mae = mean(abs(truth - fill)))
  second_masked <- rowSums(new_mask[, D$ds_of_sample[colnames(D$X)] == SECOND, drop = FALSE]) > 0
  sc <- vis$n_masked_cells > 0; g <- D$genes[sc]
  pg <- data.frame(scheme = scheme, rep = rep, gene = g, ref_visible = vis$ref_batch_visible[sc], second_visible = !second_masked[sc],
    lost_group = vis$lost_group[sc], true_lls = fs[sc], true_softimpute = bs[sc],
    call_lls = r$de$sig[match(g, r$de$gene)] %in% TRUE, logFC_lls = r$de$logFC[match(g, r$de$gene)],
    logFC_full_lls = full$de$logFC[match(g, full$de$gene)], call_dissection = NA, call_softimpute = NA)
  rf <- file.path("data/pipeline/routes", paste0("partB_calls_", tag, ".csv"))
  if (file.exists(rf)) { routes <- read.csv(rf, stringsAsFactors = FALSE); m <- match(g, routes$gene)
    pg$call_dissection <- routes$sig_hz_mod_ref[m] %in% TRUE; pg$call_softimpute <- routes$sig_softimpute[m] %in% TRUE }
  per_gene[[tag]] <- pg; log_msg(tag, " done")
}
acc <- do.call(rbind, acc); x <- do.call(rbind, per_gene)
write.csv(acc, file.path(OUT_DIR, "lls_accuracy_by_repeat.csv"), row.names = FALSE)
accs <- do.call(rbind, lapply(split(acc, acc$scheme), function(d) data.frame(scheme = d$scheme[1], cells = mean(d$cells),
  r = mean(d$r), r_sd = sd(d$r), rmse = mean(d$rmse), rmse_sd = sd(d$rmse), mae = mean(d$mae), mae_sd = sd(d$mae))))
write.csv(accs, file.path(OUT_DIR, "lls_accuracy.csv"), row.names = FALSE); print(accs, digits = 4, row.names = FALSE)
write.csv(x, file.path(OUT_DIR, "lls_holdout_per_gene.csv"), row.names = FALSE)

## pooled over repeats; truth = the local-least-squares run on the unmasked matrix (as for every imputer of the article)
hold <- do.call(rbind, lapply(split(x, list(x$scheme, x$ref_visible), drop = TRUE), function(d) {
  tr <- d$true_lls; ca <- d$call_lls; ok <- !is.na(d$logFC_lls) & tr
  data.frame(scheme = d$scheme[1], ref_visible = d$ref_visible[1], genes = nrow(d), true_degs = sum(tr), recovered = sum(ca & tr),
    false_calls = sum(ca & !tr), sens_pct = 100 * sum(ca & tr) / sum(tr), spec_pct = 100 * (1 - sum(ca & !tr) / sum(!tr)),
    precision_pct = 100 * sum(ca & tr) / max(1, sum(ca)),
    abs_logFC_ratio_true_degs = if (sum(ok) > 0) median(abs(d$logFC_lls[ok]) / abs(d$logFC_full_lls[ok])) else NA,
    true_degs_softimpute = sum(d$true_softimpute), recovered_vs_softimpute = sum(ca & d$true_softimpute), false_vs_softimpute = sum(ca & !d$true_softimpute)) }))
hold <- hold[order(hold$scheme, !hold$ref_visible), ]
write.csv(hold, file.path(OUT_DIR, "lls_holdout.csv"), row.names = FALSE); print(hold, digits = 3, row.names = FALSE)

## genes with the reference block masked, split by GSE9984; truth = the article's list, as for dissection
xb <- x[x$scheme != "random_cells" & !x$ref_visible, ]
if (nrow(xb) == 0) { cat("ALL DONE\n"); quit(save = "no") }
split2 <- do.call(rbind, lapply(split(xb, list(xb$scheme, xb$second_visible), drop = TRUE), function(d) data.frame(
  scheme = d$scheme[1], second_two_group_dataset_visible = d$second_visible[1], genes = nrow(d), not_testable = sum(d$lost_group),
  true_degs = sum(d$true_softimpute), lls_calls = sum(d$call_lls), lls_calls_true = sum(d$call_lls & d$true_softimpute),
  dissection_calls = sum(d$call_dissection), dissection_calls_true = sum(d$call_dissection & d$true_softimpute),
  softimpute_calls = sum(d$call_softimpute), softimpute_calls_true = sum(d$call_softimpute & d$true_softimpute))))
split2 <- split2[order(split2$scheme, !split2$second_two_group_dataset_visible), ]
write.csv(split2, file.path(OUT_DIR, "lls_holdout_by_two_group_dataset.csv"), row.names = FALSE); print(split2, row.names = FALSE)
cat("ALL DONE\n")

#!/usr/bin/env Rscript
# Why does the DEG list grow when GSE9984 is left out?
#
# Re-runs batch correction + DE on the full cohort and without GSE9984 (same
# lean pipeline and reused imputed matrix as leave_one_dataset_out.R), keeps
# the corrected matrices, and describes the genes that are DEGs only without
# GSE9984: their status in the full-data run, the overall change of fold
# changes, and the within-dataset fold changes of the two datasets that hold
# both trimesters.
#
# Run from repo root:
#   Rscript scripts/validation/lodo_gse9984_added_degs.R
#
# Writes data/pipeline/validation/lodo_gse9984_added_degs.tsv (summary) and
#        data/pipeline/validation/lodo_gse9984_per_gene.tsv   (per gene).

suppressPackageStartupMessages(source("scripts/lib/subsampling.R"))
DROPPED <- "GSE9984"; REF <- "GSE100051"
OUT_DIR <- "data/pipeline/validation"
config <- load_config("config/validation.yaml")
DATA <- load_pipeline_data(config)
ref_genes <- rownames(DATA$ref_imputed)
DATA$exprs_list <- lapply(DATA$exprs_list, function(m) m[rownames(m) %in% ref_genes, , drop = FALSE])
DATA$phenodata$ga_weeks <- compute_ga_weeks(DATA$phenodata)

## The lean pipeline of the stability tests, returning the corrected matrix too.
run_keep <- function(exprs_list, pdata, ref_imputed) {
  coverage   <- imputed_gene_group_coverage(exprs_list, pdata, config)
  exprs_list <- drop_genes(exprs_list, coverage$gene[!coverage$in_both_groups])
  incomplete <- create_incomplete_matrix(exprs_list, min_datasets = config$coverage$min_datasets %||% 1L)
  mask <- is.na(incomplete$matrix)
  merged <- ref_imputed[rownames(incomplete$matrix), colnames(incomplete$matrix)]
  pd <- phenodata_for(pdata, colnames(merged))
  covariates <- informative_covariates(pd, config$phenotype$covariates %||% c())
  corrected <- combat_correct(merged, as.factor(pd[[DATASET_ID]]), combat_model_matrix(pd, config, covariates),
                              ref_batch = config$normalization$ref_batch)
  mask <- mask[rownames(corrected), , drop = FALSE]
  de <- fit_limma(corrected, de_design(pd, config, covariates),
                  imputed_cell_weights(mask, config$de$imputed_cell_weight))
  list(de = de, corrected = corrected, mask = mask, pd = pd)
}
full <- run_keep(DATA$exprs_list, DATA$phenodata, DATA$ref_imputed)
keep <- DATA$phenodata[[SAMPLE_ID]][DATA$phenodata[[DATASET_ID]] != DROPPED]
sub  <- subsample_exprs_list(DATA$exprs_list, DATA$phenodata, keep)
drop <- run_keep(sub$exprs_list, sub$phenodata, DATA$ref_imputed)

f <- full$de; d <- drop$de
stopifnot(identical(f$gene, d$gene))
## the re-run must reproduce the stored full-data result
ref <- DATA$ref_de; rownames(ref) <- ref$gene
stopifnot(max(abs(f$logFC - ref[f$gene, "logFC"])) < 1e-8)
G <- f$gene
sf <- is_significant(f); sd <- is_significant(d)
new <- sd & !sf; lost <- sf & !sd

## second-minus-first mean within one dataset, measured cells only
within <- function(ds) {
  s <- full$pd[[SAMPLE_ID]][full$pd[[DATASET_ID]] == ds]
  g <- full$pd$trimester[match(s, full$pd[[SAMPLE_ID]])]
  x <- full$corrected[G, s, drop = FALSE]; x[full$mask[G, s]] <- NA
  rowMeans(x[, g == "Second trimester", drop = FALSE]) - rowMeans(x[, g == "First trimester", drop = FALSE])
}
w_ref <- within(REF); w_drop <- within(DROPPED)
in_ref  <- G %in% rownames(DATA$exprs_list[[REF]])
in_drop <- G %in% rownames(DATA$exprs_list[[DROPPED]])
both <- new & in_ref & in_drop
sgn  <- sign(f$logFC)

summary_tab <- data.frame(metric = character(), value = numeric())
put <- function(m, v) summary_tab[nrow(summary_tab) + 1, ] <<- list(m, v)
put("n_deg_full", sum(sf)); put("n_deg_without", sum(sd))
put("n_kept", sum(sf & sd)); put("n_new", sum(new)); put("n_lost", sum(lost))
put("new_fdr_sig_in_full", sum(f$adj.P.Val[new] < 0.05))
put("new_same_direction", sum(sign(f$logFC[new]) == sign(d$logFC[new])))
put("new_abs_logfc_full_min", min(abs(f$logFC[new]))); put("new_abs_logfc_full_median", median(abs(f$logFC[new])))
put("new_abs_logfc_full_max", max(abs(f$logFC[new])))
put("new_measured_by_reference", sum(new & in_ref))
put("slope_without_on_full_all_genes", unname(coef(lm(d$logFC ~ f$logFC))[2]))
put("slope_without_on_full_reference_genes", unname(coef(lm(d$logFC[in_ref] ~ f$logFC[in_ref]))[2]))
put("n_fdr_sig_full", sum(f$adj.P.Val < 0.05)); put("n_fdr_sig_without", sum(d$adj.P.Val < 0.05))
put("new_median_within_logfc_GSE100051", median((w_ref * sgn)[both]))
put("new_median_within_logfc_GSE9984", median((w_drop * sgn)[both]))
put("n_deg_without_outside_reference", sum(sd & !in_ref))

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
write.table(summary_tab, file.path(OUT_DIR, "lodo_gse9984_added_degs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = G, logFC_full = signif(f$logFC, 6), adjP_full = signif(f$adj.P.Val, 4),
                       logFC_without = signif(d$logFC, 6), adjP_without = signif(d$adj.P.Val, 4),
                       deg_full = sf, deg_without = sd, in_GSE100051 = in_ref, in_GSE9984 = in_drop,
                       within_logFC_GSE100051 = signif(w_ref, 5), within_logFC_GSE9984 = signif(w_drop, 5)),
            file.path(OUT_DIR, "lodo_gse9984_per_gene.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_tab, row.names = FALSE)

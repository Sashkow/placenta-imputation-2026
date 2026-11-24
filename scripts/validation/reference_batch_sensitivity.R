#!/usr/bin/env Rscript
## Full-cohort run with another reference batch. The article uses GSE100051 (49 samples,
## 11,761 genes). The only other dataset with both trimesters is GSE9984 (8 samples,
## 16,924 genes). Same imputed matrix, same ComBat model, same limma test with weight 0
## on imputed cells; only the reference batch changes.
## Run from the repository root:
##   Rscript scripts/validation/reference_batch_sensitivity.R --config=config/main.yaml
## Output: data/pipeline/routes/reference_batch_sensitivity.csv and
##         data/pipeline/routes/reference_batch_GSE9984_difexp.csv
HOLDOUT_DEFAULT_OUT <- "data/pipeline/routes"
source("scripts/validation/_holdout_common.R")
config$paths$reference_de <- file.path(config$paths$output, "difexp_softimpute_combat_ref.tsv")
D <- prepare_data(config)
ALT <- get_arg("ref", "GSE9984")
imputed <- as.matrix(read.delim(file.path(config$paths$output, "exprs_imputed_softimpute.tsv"), check.names = FALSE, row.names = 1))
imputed <- imputed[D$genes, colnames(D$X)]
base <- read.delim(config$paths$reference_de, stringsAsFactors = FALSE); base$sig <- sig_call(base$logFC, base$adj.P.Val)
run <- function(ref) { cfg <- config; cfg$normalization$combat_ref$ref_batch <- ref
  tools <- make_de_tools(D, cfg); de <- tools$de_fit(tools$combat_correct(imputed), D$orig_mask); de$sig <- sig_call(de$logFC, de$adj.P.Val); de }
chk <- run(REF_BATCH); stopifnot(max(abs(chk$logFC - base$logFC[match(chk$gene, base$gene)])) < 1e-6)   # reproduces the article
alt <- run(ALT); write.csv(alt, file.path(OUT_DIR, paste0("reference_batch_", ALT, "_difexp.csv")), row.names = FALSE)
in_main <- D$presence[, REF_BATCH]; in_alt <- D$presence[, ALT]
strata <- list(all = rep(TRUE, length(D$genes)), measured_by_both = in_main & in_alt, only_GSE100051 = in_main & !in_alt,
               only_alternative = !in_main & in_alt, neither = !in_main & !in_alt)
i <- match(D$genes, alt$gene); j <- match(D$genes, base$gene)
out <- do.call(rbind, lapply(names(strata), function(s) { g <- strata[[s]]; a <- alt$sig[i][g] %in% TRUE; b <- base$sig[j][g] %in% TRUE
  data.frame(alternative_reference = ALT, stratum = s, genes = sum(g), deg_alternative = sum(a), deg_article = sum(b), shared = sum(a & b),
    fdr05_alternative = sum(alt$adj.P.Val[i][g] < 0.05), fdr05_article = sum(base$adj.P.Val[j][g] < 0.05),
    max_abs_logFC_alternative = if (sum(g)) max(abs(alt$logFC[i][g])) else NA, max_abs_logFC_article = if (sum(g)) max(abs(base$logFC[j][g])) else NA,
    logFC_r = if (sum(g) > 2) cor(alt$logFC[i][g], base$logFC[j][g]) else NA,
    logFC_slope = if (sum(g) > 2) unname(coef(lm(alt$logFC[i][g] ~ base$logFC[j][g]))[2]) else NA) }))
write.csv(out, file.path(OUT_DIR, "reference_batch_sensitivity.csv"), row.names = FALSE); print(out, row.names = FALSE, digits = 3)

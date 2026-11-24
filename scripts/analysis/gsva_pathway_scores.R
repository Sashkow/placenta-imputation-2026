#!/usr/bin/env Rscript
##
## Per-sample pathway scores (GSVA) on three matrices: what a complete matrix gives.
##
## GSVA scores every sample for every gene set. It is run on
##   - the completed, batch-corrected matrix of the article (softImpute + reference-batch ComBat),
##   - the matrix of the dissection route (ComBat within blocks of genes, gaps left empty),
##   - the uncorrected merged matrix with gaps (the input of the batch-in-the-model route),
## for GO Biological Process terms with 15-500 tested genes. On the two matrices with
## gaps GSVA discards missing values (use = "na.rm"). For each matrix the script reports
## how many terms get a score in every sample and how much of the score variance dataset
## and trimester explain. On the completed matrix the scores are compared between the
## trimesters (limma, design of the article) and with the over-representation result.
##
## Needs data/pipeline/routes/corrected_hz_mod_ref.rds (routes_dissection_and_harmonizr.R).
## Run from the repository root:
##   Rscript scripts/analysis/gsva_pathway_scores.R --config=config/main.yaml
## Output: data/pipeline/gsva/ (or --out=<dir>).

HOLDOUT_DEFAULT_OUT <- "data/pipeline/gsva"
source("scripts/validation/_holdout_common.R")
suppressPackageStartupMessages({ library(GSVA); library(limma); library(org.Hs.eg.db); library(GO.db) })
config$paths$reference_de <- file.path(config$paths$output, "difexp_softimpute_combat_ref.tsv")
D <- prepare_data(config); ph <- config$phenotype; pd <- D$pd
cat("GSVA", as.character(packageVersion("GSVA")), "\n")

## ---- matrices (same genes and samples)
completed <- as.matrix(read.delim(file.path(config$paths$output, "exprs_softimpute_combat_ref.tsv"), check.names = FALSE, row.names = 1))
completed <- completed[D$genes, rownames(pd)]
dissection <- readRDS("data/pipeline/routes/corrected_hz_mod_ref.rds")[D$genes, rownames(pd)]
uncorrected <- D$X[D$genes, rownames(pd)]
stopifnot(!anyNA(completed))

## ---- gene sets: GO Biological Process with descendant terms, 15-500 tested genes
go <- as.list(org.Hs.egGO2ALLEGS); ont <- Ontology(names(go)); go <- go[!is.na(ont) & ont == "BP"]
sets <- lapply(go, function(g) intersect(unique(g), D$genes)); n <- lengths(sets); sets <- sets[n >= 15 & n <= 500]
cat("GO BP terms scored:", length(sets), "\n")

score <- function(X, use) gsva(gsvaParam(X, sets, kcdf = "Gaussian", minSize = 15, maxSize = 500, use = use), verbose = FALSE)
S <- list(completed = score(completed, "everything"), dissection = score(dissection, "na.rm"), uncorrected = score(uncorrected, "na.rm"))
saveRDS(S$completed, file.path(OUT_DIR, "gsva_scores_completed.rds"))

grp <- factor(pd[[ph$group_column]], levels = c(ph$baseline, ph$contrast)); ds <- factor(pd[[DATASET_ID]])
r2 <- function(M, f) median(apply(M, 1, function(y) summary(lm(y ~ f))$r.squared))
by_matrix <- do.call(rbind, lapply(names(S), function(m) { M <- S[[m]]; ok <- rowSums(is.na(M)) == 0
  data.frame(matrix = m, share_cells_missing = mean(is.na(get(m))), terms = nrow(M), terms_scored_in_every_sample = sum(ok),
             terms_with_missing_scores = sum(!ok), median_r2_dataset = r2(M[ok, , drop = FALSE], ds), median_r2_trimester = r2(M[ok, , drop = FALSE], grp),
             correlation_with_completed = median(sapply(rownames(M)[ok], function(i) cor(M[i, ], S$completed[i, ]))), stringsAsFactors = FALSE) }))
write.csv(by_matrix, file.path(OUT_DIR, "gsva_by_matrix.csv"), row.names = FALSE); print(by_matrix, row.names = FALSE, digits = 3)

## ---- trimester test of the scores from the completed matrix, and the over-representation result
design <- de_design(pd, config, informative_covariates(pd, ph$covariates %||% character(0)))
t <- topTable(eBayes(lmFit(S$completed, design)), coef = 2, number = Inf, sort.by = "none")
ora <- read.csv(file.path(config$paths$output, "enrichment", "enrichment_full_541_GO_BP.csv"), stringsAsFactors = FALSE)
ref_measured <- setNames(D$presence[, REF_BATCH], D$genes)
res <- data.frame(go = rownames(S$completed), term = unname(Term(rownames(S$completed))), genes = lengths(sets)[rownames(S$completed)],
  share_genes_not_in_reference = sapply(sets[rownames(S$completed)], function(g) mean(!ref_measured[g])),
  difference_second_minus_first = t$logFC, adj.P.Val = t$adj.P.Val, enriched_in_541_degs = rownames(S$completed) %in% ora$ID[ora$qvalue < 0.05],
  stringsAsFactors = FALSE)
within <- function(d) { w <- ds == d; rowMeans(S$completed[, w & grp == ph$contrast, drop = FALSE]) - rowMeans(S$completed[, w & grp == ph$baseline, drop = FALSE]) }
for (d in c("GSE100051", "GSE9984")) res[[paste0("difference_within_", d)]] <- within(d)
write.csv(res[order(res$adj.P.Val), ], file.path(OUT_DIR, "gsva_go_bp_trimester.csv"), row.names = FALSE)
e <- res$enriched_in_541_degs
summary_tab <- data.frame(
  name = c("terms_scored", "terms_fdr05", "enriched_terms_in_ora", "enriched_terms_scored", "enriched_terms_higher_in_second_trimester", "enriched_terms_fdr05",
           "r_with_GSE100051_alone", "r_with_GSE9984_alone"),
  value = c(nrow(res), sum(res$adj.P.Val < 0.05), sum(ora$qvalue < 0.05), sum(e), sum(res$difference_second_minus_first[e] > 0), sum(res$adj.P.Val[e] < 0.05),
            cor(res$difference_second_minus_first, res$difference_within_GSE100051), cor(res$difference_second_minus_first, res$difference_within_GSE9984)))
write.csv(summary_tab, file.path(OUT_DIR, "gsva_summary.csv"), row.names = FALSE); print(summary_tab, row.names = FALSE, digits = 4)

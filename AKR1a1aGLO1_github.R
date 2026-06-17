options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(stringr)
  library(org.Dr.eg.db)
  library(edgeR)
  library(ggplot2)
  library(FactoMineR)
  library(factoextra)
  library(corrplot)
  library(pheatmap)
  library(clusterProfiler)
  library(GSEABase)
  library(GSVA)
  library(MatrixGenerics)
  library(msigdbr)
  library(limma)
  library(tidyverse)
  library(ggthemes)
  library(ggprism)
  library(Hmisc)
})

## ==================== 0. Paths and inputs
project_dir <- "."
results_dir <- file.path(project_dir, "results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

rawcount_candidates <- c(
  file.path(project_dir, "rawcount.txt"),
  file.path(project_dir, "raw_counts.txt")
)
rawcount_file <- rawcount_candidates[file.exists(rawcount_candidates)][1]
if (is.na(rawcount_file)) {
  stop("Cannot find rawcount input file. Expected one of: rawcount.txt or raw_counts.txt")
}

gmt_file <- file.path(project_dir, "MsigDB", "v7.1", "c2.cp.kegg.v7.1.symbols.gmt")

## ==================== 1. Read data
rawcount <- read.table(
  rawcount_file,
  row.names = 1,
  sep = "\t",
  header = TRUE,
  check.names = FALSE
)
sample_cols <- colnames(rawcount)
rawcount0 <- rawcount

ids2 <- toTable(org.Dr.egSYMBOL)
ids4 <- toTable(org.Dr.egENSEMBL)
ids3 <- merge(ids2, ids4, by = "gene_id", all = FALSE)
ids3 <- ids3[!duplicated(ids3$ensembl_id), ]

rawcount0 <- cbind(ensembl_id = rownames(rawcount0), rawcount0)
rawcount0 <- merge(rawcount0, ids3, by = "ensembl_id", all = FALSE)

# Only aggregate expression columns, not annotation columns.
rawcount0 <- aggregate(rawcount0[, sample_cols, drop = FALSE], by = list(rawcount0$symbol), FUN = mean)
rawcount0 <- merge(rawcount0, ids3, by.x = "Group.1", by.y = "symbol", all.x = TRUE)
rawcount0 <- rawcount0[!duplicated(rawcount0$Group.1), ]
rownames(rawcount0) <- rawcount0$ensembl_id
rawcount <- rawcount0[, sample_cols, drop = FALSE]

## Sample groups inferred from column names
samples <- colnames(rawcount)
group <- data.frame(
  samples = samples,
  group = sub("_[0-9]+$", "", samples),
  stringsAsFactors = FALSE
)
expected_groups <- c("WT", "akr1a1a_KO", "glo1_KO", "DKO")
unknown_groups <- setdiff(unique(group$group), expected_groups)
if (length(unknown_groups) > 0) {
  stop("Unexpected sample groups: ", paste(unknown_groups, collapse = ", "))
}
group$group <- factor(group$group, levels = expected_groups)
group_list <- as.character(group$group)

## ==================== 2. Expression preprocessing
keep <- rowSums(rawcount) / ncol(rawcount) >= 10
filter_count <- rawcount[keep, , drop = FALSE]

express_cpm <- log2(cpm(filter_count) + 1)
exprSet <- express_cpm

cpmcounts <- data.frame(express_cpm)
cpmcounts$symbol <- ids3$symbol[match(rownames(cpmcounts), ids3$ensembl_id)]
write.csv(cpmcounts, file.path(results_dir, "cpmcounts.csv"), row.names = TRUE)

## ==================== 3. QC plots
plot_data <- data.frame(
  expression = c(exprSet),
  sample = rep(colnames(exprSet), each = nrow(exprSet))
)

p <- ggplot(plot_data, aes(x = sample, y = expression, fill = sample))
p1 <- p + geom_boxplot() +
  theme(axis.text.x = element_text(angle = 90)) +
  xlab(NULL) + ylab("log2(CPM+1)")
pdf(file.path(results_dir, "sample_boxplot.pdf"), width = 8, height = 7)
print(p1)
dev.off()

p2 <- p + geom_violin() +
  theme(axis.text = element_text(size = 12), axis.text.x = element_text(angle = 90)) +
  xlab(NULL) + ylab("log2(CPM+1)")
pdf(file.path(results_dir, "sample_violin.pdf"), width = 6, height = 8)
print(p2)
dev.off()

p3 <- ggplot(plot_data, aes(x = expression)) +
  geom_density(aes(fill = sample, colour = sample), alpha = 0.1) +
  xlab("log2(CPM+1)")
pdf(file.path(results_dir, "sample_density.pdf"), width = 7, height = 8)
print(p3)
dev.off()

sampleTree <- hclust(dist(t(express_cpm)), method = "average")
pdf(file.path(results_dir, "sampletree.pdf"), width = 8, height = 10)
plot(sampleTree)
dev.off()

dat <- as.data.frame(t(express_cpm))
dat$group_list <- group_list
dat_pca <- PCA(dat[, -ncol(dat)], graph = FALSE)
p_pca <- fviz_pca_ind(
  dat_pca,
  geom.ind = "point",
  fill.ind = dat$group_list,
  palette = c("#1B191999", "#ED000099", "#D5CE18", "#42B54099"),
  addEllipses = TRUE,
  pointshape = 21,
  legend.title = "Groups"
) + theme_bw() + theme(legend.position = c(0.86, 0.136))
pdf(file.path(results_dir, "sample_PCA.pdf"), width = 6, height = 6)
print(p_pca)
dev.off()

M <- cor(express_cpm)
anno <- data.frame(sampleType = group_list)
rownames(anno) <- colnames(express_cpm)
ann_colors <- list(sampleType = c(
  "DKO" = "#42B54099",
  "glo1_KO" = "#D5CE18",
  "akr1a1a_KO" = "#ED000099",
  "WT" = "#1B191999"
))
p_cor <- pheatmap::pheatmap(
  M,
  display_numbers = TRUE,
  annotation_col = anno,
  annotation_colors = ann_colors,
  fontsize = 12,
  cellheight = 30,
  cellwidth = 30,
  cluster_rows = FALSE,
  cluster_cols = FALSE
)
pdf(file.path(results_dir, "sample_cor.pdf"), width = 13, height = 11)
print(p_cor)
dev.off()

## ==================== 4. GSVA
# GSVA 1.46.0 + DelayedMatrixStats 1.20.0 can pass useNames=NA to
# matrixStats::rowSds(), which matrixStats 1.5.0 rejects. Override the
# matrix method to use a concrete logical value for compatibility.
if (packageVersion("GSVA") <= "1.46.0" && packageVersion("matrixStats") >= "1.5.0") {
  suppressWarnings(setMethod(
    "rowSds",
    "matrix_OR_array_OR_table_OR_numeric",
    function(x, rows = NULL, cols = NULL, na.rm = FALSE, center = NULL, ..., useNames = FALSE) {
      matrixStats::rowSds(
        x,
        rows = rows,
        cols = cols,
        na.rm = na.rm,
        center = center,
        ...,
        useNames = useNames
      )
    }
  ))
}

express_cpm_symbol <- data.frame(GeneID = rownames(express_cpm), express_cpm)
express_cpm_symbol <- merge(ids3, express_cpm_symbol, by.x = "ensembl_id", by.y = "GeneID")
exprSet_gsva <- express_cpm_symbol
rownames(exprSet_gsva) <- exprSet_gsva$symbol
exprSet_gsva <- exprSet_gsva[, !(colnames(exprSet_gsva) %in% c("gene_id", "symbol", "ensembl_id")), drop = FALSE]
exprSet_gsva <- as.matrix(exprSet_gsva)

if (file.exists(gmt_file)) {
  geneset <- getGmt(gmt_file)
  geneset_ids <- unique(unlist(lapply(geneset, geneIds), use.names = FALSE))
  overlap_n <- sum(rownames(exprSet_gsva) %in% geneset_ids)
} else {
  overlap_n <- 0
}

# Fall back to zebrafish-native KEGG sets when the local GMT is missing or
# uses a gene identifier namespace that does not match this expression matrix.
if (overlap_n == 0) {
  geneset_df <- msigdbr(
    species = "Danio rerio",
    collection = "C2",
    subcollection = "CP:KEGG_LEGACY"
  ) %>%
    dplyr::select(gs_name, gene_symbol)
  geneset <- split(x = geneset_df$gene_symbol, f = geneset_df$gs_name)
}

es_max <- gsva(exprSet_gsva, geneset, kcdf = "Gaussian", mx.diff = FALSE, verbose = TRUE, parallel.sz = 1)

p_gsva <- pheatmap::pheatmap(
  es_max,
  fontsize_row = 8,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  height = 11,
  show_colnames = FALSE
)
pdf(file.path(results_dir, "GSVAoverall.pdf"), width = 18, height = 20)
print(p_gsva)
dev.off()

## ==================== 5. Helper functions
get_samples_by_prefix <- function(mat, prefix) {
  grep(paste0("^", prefix, "_"), colnames(mat), value = TRUE)
}

subset_two_groups <- function(mat, prefix_a, prefix_b, label_a, label_b) {
  samples_a <- get_samples_by_prefix(mat, prefix_a)
  samples_b <- get_samples_by_prefix(mat, prefix_b)
  selected_samples <- c(samples_a, samples_b)
  group_list <- c(rep(label_a, length(samples_a)), rep(label_b, length(samples_b)))
  list(expr = mat[, selected_samples, drop = FALSE], group_list = group_list)
}

run_gsva_limma <- function(es_mat, prefix_a, prefix_b, label_a, label_b, contrast_label, output_group) {
  tmp <- subset_two_groups(es_mat, prefix_a, prefix_b, label_a, label_b)
  aes_max <- tmp$expr
  group_list <- tmp$group_list
  design <- model.matrix(~0 + factor(group_list))
  colnames(design) <- levels(factor(group_list))
  rownames(design) <- colnames(aes_max)
  contrast.matrix <- makeContrasts(contrasts = contrast_label, levels = design)
  fit <- lmFit(aes_max, design)
  fit2 <- contrasts.fit(fit, contrast.matrix)
  fit2 <- eBayes(fit2)
  tempOutput <- topTable(fit2, coef = 1, n = Inf)
  nrDEG <- na.omit(tempOutput)
  sig <- nrDEG[nrDEG$adj.P.Val < 0.05, , drop = FALSE]
  sig$group <- output_group
  sig$pathway <- rownames(sig)
  sig
}

run_deg_limma <- function(count_mat, prefix_a, prefix_b, label_a, label_b, contrast_label, output_file) {
  tmp <- subset_two_groups(count_mat, prefix_a, prefix_b, label_a, label_b)
  exprSet <- tmp$expr
  group_list <- tmp$group_list

  design <- model.matrix(~0 + factor(group_list))
  colnames(design) <- levels(factor(group_list))
  rownames(design) <- colnames(exprSet)
  cont.matrix <- makeContrasts(contrasts = contrast_label, levels = design)

  dge <- DGEList(counts = exprSet)
  v <- voom(dge, design, plot = TRUE, normalize = "quantile")
  fit <- lmFit(v, design)
  fit2 <- contrasts.fit(fit, cont.matrix)
  fit2 <- eBayes(fit2)

  tmp_deg <- topTable(fit2, coef = contrast_label, n = Inf, adjust.method = "BH")
  deg <- na.omit(tmp_deg)
  deg$regulated <- "normal"

  fc_cutoff <- 1.5
  pvalue <- 0.05
  loc_up <- intersect(which(deg$logFC > log2(fc_cutoff)), which(deg$P.Value < pvalue))
  loc_down <- intersect(which(deg$logFC < -log2(fc_cutoff)), which(deg$P.Value < pvalue))
  deg$regulated[loc_up] <- "up"
  deg$regulated[loc_down] <- "down"

  deg <- cbind(GeneID = rownames(deg), deg)
  deg_symbol <- merge(ids3, deg, by.x = "ensembl_id", by.y = "GeneID", all.y = FALSE)
  write.table(deg_symbol, file.path(results_dir, output_file), row.names = FALSE, sep = "\t", quote = FALSE)
  deg_symbol
}

plot_volcano <- function(dat, title_text, out_file) {
  p <- ggplot(dat, aes(x = logFC, y = -log10(P.Value), color = regulated)) +
    geom_point(alpha = 0.5, size = 1.8) +
    theme_bw(base_size = 20) +
    xlab("log2FC") + ylab("-log10(Pvalue)") +
    scale_colour_manual(values = c("down" = "blue", "normal" = "black", "up" = "red")) +
    xlim(-4, 4) +
    ylim(0, 10) +
    labs(title = title_text)
  pdf(file.path(results_dir, out_file), width = 6, height = 5)
  print(p)
  dev.off()
}

plot_gsva_by_comparison <- function(dat, fill_color, out_file) {
  comps <- levels(droplevels(dat$comparison))
  pdf(file.path(results_dir, out_file), width = 10, height = 8)
  for (comp_name in comps) {
    dat_sub <- dat[dat$comparison == comp_name, , drop = FALSE]
    if (nrow(dat_sub) == 0) {
      next
    }
    dat_sub <- dat_sub %>% arrange(score_plot)
    dat_sub$id <- factor(dat_sub$id, levels = dat_sub$id)
    p <- ggplot(dat_sub, aes(x = id, y = score_plot)) +
      geom_col(fill = fill_color) +
      coord_flip() +
      xlab("") +
      ylab("-log10(P.Value) of GSVA score") +
      ggtitle(as.character(comp_name)) +
      theme_prism(border = TRUE) +
      theme(axis.text.y = element_text(size = 11, color = "black")) +
      theme_bw()
    print(p)
  }
  dev.off()
}

## ==================== 6. GSVA differential analysis
DKO_vs_WT_GSVA_sig <- run_gsva_limma(es_max, "WT", "DKO", "WT", "DKO", "DKO-WT", "DKO_vs._WT")
Glo1KO_vs_WT_GSVA_sig <- run_gsva_limma(es_max, "WT", "glo1_KO", "WT", "Glo1KO", "Glo1KO-WT", "Glo1_KO_vs._WT")
Akr1a1aKO_vs_WT_GSVA_sig <- run_gsva_limma(es_max, "WT", "akr1a1a_KO", "WT", "Akr1a1aKO", "Akr1a1aKO-WT", "Akr1a1a_KO_vs._WT")
DKO_vs_Akr1a1aKO_GSVA_sig <- run_gsva_limma(es_max, "akr1a1a_KO", "DKO", "Akr1a1aKO", "DKO", "DKO-Akr1a1aKO", "DKO_vs._Akr1a1a_KO")
DKO_vs_Glo1KO_GSVA_sig <- run_gsva_limma(es_max, "glo1_KO", "DKO", "Glo1KO", "DKO", "DKO-Glo1KO", "DKO_vs._Glo1_KO")

GSVA_all <- rbind(
  DKO_vs_Akr1a1aKO_GSVA_sig,
  DKO_vs_Glo1KO_GSVA_sig,
  DKO_vs_WT_GSVA_sig,
  Akr1a1aKO_vs_WT_GSVA_sig,
  Glo1KO_vs_WT_GSVA_sig
)

dat_plot <- data.frame(
  id = GSVA_all$pathway,
  p = GSVA_all$P.Value,
  lgfc = GSVA_all$logFC,
  comparison = GSVA_all$group
)
dat_plot$group <- ifelse(dat_plot$lgfc > 0, 1, -1)
dat_plot$lg_p <- -log10(dat_plot$p) * dat_plot$group
dat_plot$id <- str_replace(dat_plot$id, "KEGG_", "")
dat_plot$threshold <- factor(
  ifelse(abs(dat_plot$p) <= 0.05, ifelse(dat_plot$lgfc > 0, "Up", "Down"), "Not"),
  levels = c("Up", "Down", "Not")
)
dat_plot$comparison <- factor(
  dat_plot$comparison,
  levels = c("DKO_vs._WT", "Akr1a1a_KO_vs._WT", "Glo1_KO_vs._WT", "DKO_vs._Akr1a1a_KO", "DKO_vs._Glo1_KO")
)
dat_plot <- dat_plot[dat_plot$p < 0.001, , drop = FALSE]
dat_plot$id <- capitalize(tolower(dat_plot$id))
dat_plot <- dat_plot %>% arrange(lg_p)
alevel <- dat_plot$id[!duplicated(dat_plot$id)]
dat_plot$id <- factor(dat_plot$id, levels = alevel)

p_bar <- ggplot(dat_plot, aes(x = id, y = lg_p, fill = threshold)) +
  facet_wrap(~comparison, ncol = 5) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up" = "orange", "Not" = "#cccccc", "Down" = "skyblue")) +
  geom_hline(yintercept = 0, color = "darkblue", size = 0.5, lty = "dashed") +
  xlab("") +
  ylab("-log10(P.Value) of GSVA score") +
  guides(fill = "none") +
  theme_prism(border = TRUE) +
  theme(axis.text.y = element_text(size = 12, color = "black")) +
  theme_bw()
ggsave(file.path(results_dir, "GSVA_all_repeat_pvalue.pdf"), p_bar, width = 15, height = 14)

dat_plot_up <- dat_plot[dat_plot$lgfc > 0, , drop = FALSE]
if (nrow(dat_plot_up) > 0) {
  dat_plot_up$score_plot <- dat_plot_up$lg_p
  plot_gsva_by_comparison(dat_plot_up, "orange", "GSVA_upregulated.pdf")
}

dat_plot_down <- dat_plot[dat_plot$lgfc < 0, , drop = FALSE]
if (nrow(dat_plot_down) > 0) {
  dat_plot_down$score_plot <- abs(dat_plot_down$lg_p)
  plot_gsva_by_comparison(dat_plot_down, "skyblue", "GSVA_downregulated.pdf")
}

## ==================== 7. Gene-level limma differential analysis
DEG_limma_voom_DKO_WT_symbol <- run_deg_limma(filter_count, "WT", "DKO", "WT", "DKO", "DKO-WT", "DEG_limma_voom_DKO_WT_symbol.xls")
DEG_limma_voom_Akr1a1aKO_WT_symbol <- run_deg_limma(filter_count, "WT", "akr1a1a_KO", "WT", "akr1a1aKO", "akr1a1aKO-WT", "DEG_limma_voom_Akr1a1aKO_WT.xls")
DEG_limma_voom_Glo1KO_WT_symbol <- run_deg_limma(filter_count, "WT", "glo1_KO", "WT", "Glo1KO", "Glo1KO-WT", "DEG_limma_voom_Glo1KO_WT.xls")
DEG_limma_voom_DKO_Akr1a1aKO_symbol <- run_deg_limma(filter_count, "akr1a1a_KO", "DKO", "Akr1a1aKO", "DKO", "DKO-Akr1a1aKO", "DEG_limma_voom_DKO_Akr1a1aKO_symbol.xls")
DEG_limma_voom_DKO_Glo1KO_symbol <- run_deg_limma(filter_count, "glo1_KO", "DKO", "Glo1KO", "DKO", "DKO-Glo1KO", "DEG_limma_voom_DKO_Glo1KO_symbol.xls")

plot_volcano(DEG_limma_voom_DKO_WT_symbol, "DKO_vs._WT", "volcanoDKO_vs._WT.pdf")
plot_volcano(DEG_limma_voom_DKO_Akr1a1aKO_symbol, "DKO_vs._Akr1a1a_KO", "volcanoDKO_vs._Akr1a1a_KO.pdf")
plot_volcano(DEG_limma_voom_DKO_Glo1KO_symbol, "DKO_vs._Glo1_KO", "volcanoDKO_vs._Glo1_KO.pdf")
plot_volcano(DEG_limma_voom_Akr1a1aKO_WT_symbol, "Akr1a1a_KO_vs._WT", "volcanoAkr1a1a_KO_vs._WT.pdf")
plot_volcano(DEG_limma_voom_Glo1KO_WT_symbol, "Glo1_KO_vs._WT", "volcanoGlo1_KO_vs._WT.pdf")

## ==================== 8. Heatmap
DKO_WT_symbol_DEG <- DEG_limma_voom_DKO_WT_symbol[DEG_limma_voom_DKO_WT_symbol$regulated != "normal", "symbol"]
heat_dat <- express_cpm_symbol[match(DKO_WT_symbol_DEG, express_cpm_symbol$symbol), ]
rownames(heat_dat) <- heat_dat$symbol
heat_dat <- heat_dat[, !(colnames(heat_dat) %in% c("gene_id", "symbol", "ensembl_id")), drop = FALSE]

heat_group <- data.frame(group = group_list)
rownames(heat_group) <- colnames(heat_dat)

p_heat <- pheatmap(
  as.matrix(heat_dat),
  scale = "row",
  show_colnames = TRUE,
  show_rownames = FALSE,
  cluster_cols = FALSE,
  annotation_col = heat_group,
  main = "limma's DEG"
)
pdf(file.path(results_dir, "DKO_vs._WT_heatmap.pdf"), width = 17, height = 17)
print(p_heat)
dev.off()

save(list = ls(), file = file.path(results_dir, "lishu_environment.RData"))
writeLines(capture.output(sessionInfo()), con = file.path(results_dir, "sessionInfo.txt"))

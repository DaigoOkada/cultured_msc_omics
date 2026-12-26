# Compare RNA expression and Hallmark enrichment across adjacent DP1 cell states.
out_path <- "./scrna_aging_transitions"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

# Pool cells across passages without adjusting for passage.
input_rds <- "./scrna_preprocess/DP1_passaging_obj.rds"
seed <- 1234

library(Seurat)
library(ggplot2)
library(clusterProfiler)

save_plot <- function(p, filename, width, height) {
  ggsave(file.path(out_path, filename), plot = p, width = width, height = height, units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
}

paper_theme <- theme_classic(base_size = 17, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), plot.title = element_text(face = "bold", size = 20), plot.title.position = "plot", plot.subtitle = element_text(size = 13),
  legend.position = "bottom", plot.caption = element_text(size = 11, hjust = 0), plot.caption.position = "plot", plot.margin = margin(12, 12, 12, 12))

# Combine clusters C3 through C6 into the cycling group.
message("Reading the Seurat RDS...")
obj <- readRDS(input_rds)
obj$comparison_group <- paste0("C", obj$seurat_clusters)
obj$comparison_group[obj$comparison_group %in% c("C3", "C4", "C5", "C6")] <- "Cycling"
Idents(obj) <- "comparison_group"

if (length(Layers(obj[["RNA"]], search = "^data")) > 1) {
  obj <- JoinLayers(obj, assay = "RNA", layers = "data")
}
stopifnot("data" %in% Layers(obj[["RNA"]]))

groups <- c("Cycling", "C1", "C0", "C8")
cell_counts <- table(group = factor(obj$comparison_group, levels = groups))
stopifnot(all(cell_counts > 0))
write.csv(as.data.frame(cell_counts, responseName = "n_cells"), file.path(out_path, "group_cell_counts.csv"), row.names = FALSE)

# Average normalized expression on the linear scale.
mean_expression <- AverageExpression(obj, assays = "RNA", group.by = "comparison_group", layer = "data", verbose = FALSE)$RNA
mean_expression <- as.matrix(mean_expression[, groups, drop = FALSE])
write.csv(mean_expression, file.path(out_path, "mean_normalized_expression_by_group.csv"))

# Compute log2 fold changes for each destination group relative to its preceding group.
comparison_labels <- c(D1 = "Cycling -> C1", D2 = "C1 -> C0", D3 = "C0 -> C8")
from_state <- c(D1 = "Cycling", D2 = "C1", D3 = "C0")
to_state <- c(D1 = "C1", D2 = "C0", D3 = "C8")
genes <- rownames(obj[["RNA"]])
log_fc <- matrix(NA_real_, length(genes), 3, dimnames = list(genes, names(comparison_labels)))
detection <- matrix(NA_real_, length(genes), 4, dimnames = list(genes, groups))
selected <- matrix(FALSE, length(genes), 3, dimnames = dimnames(log_fc))

for (comparison in names(comparison_labels)) {
  message("FoldChange: ", comparison_labels[comparison])
  result <- FoldChange(obj, ident.1 = to_state[comparison], ident.2 = from_state[comparison], assay = "RNA", slot = "data", fc.name = "avg_log2FC")
  result <- result[genes, , drop = FALSE]
  write.csv(result, file.path(out_path, paste0(comparison, "_FoldChange.csv")))
  log_fc[, comparison] <- result$avg_log2FC
  detection[, to_state[comparison]] <- result$pct.1
  detection[, from_state[comparison]] <- result$pct.2
  selected[, comparison] <- (result$pct.1 > 0.01 | result$pct.2 > 0.01) & is.finite(result$avg_log2FC)
}

write.csv(log_fc, file.path(out_path, "cluster_log2FC_all_genes.csv"))
write.csv(detection, file.path(out_path, "detection_fraction_by_group.csv"))
write.csv(data.frame(comparison = names(comparison_labels), definition = unname(comparison_labels)), file.path(out_path, "comparisons.csv"), row.names = FALSE)

# Use genes passing all three filters for correlations and apply each filter separately for GSEA.
correlation_genes <- rowSums(selected) == 3
correlation_fc <- log_fc[correlation_genes, , drop = FALSE]
stopifnot(nrow(correlation_fc) > 2, all(is.finite(correlation_fc)))
write.csv(data.frame(gene = genes, selected, included_in_correlation = correlation_genes), file.path(out_path, "gene_filter.csv"), row.names = FALSE)
write.csv(correlation_fc, file.path(out_path, "correlation_log2FC.csv"))
rm(obj)
gc()

# Compare log2 fold changes using Pearson and Spearman correlations.
for (method in c("pearson", "spearman")) {
  correlation <- cor(correlation_fc, method = method)
  write.csv(correlation, file.path(out_path, paste0(method, "_correlation.csv")))
  plot_data <- as.data.frame(as.table(correlation))
  names(plot_data) <- c("x", "y", "correlation")
  plot_data$x <- factor(plot_data$x, levels = c("D1", "D2", "D3"))
  plot_data$y <- factor(plot_data$y, levels = c("D3", "D2", "D1"))
  p <- ggplot(plot_data, aes(x, y, fill = correlation)) + geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%.3f", correlation)), size = 6) + coord_equal() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), breaks = c(-1, 0, 1), name = "Correlation") +
    labs(title = paste0(tools::toTitleCase(method), " correlation of adjacent changes"), subtitle = "Cluster-level log2 fold changes", x = NULL, y = NULL, caption = "D1: Cycling to C1 | D2: C1 to C0 | D3: C0 to C8") +
    paper_theme + theme(axis.line = element_blank(), axis.ticks = element_blank()) +
    guides(fill = guide_colourbar(barwidth = grid::unit(55, "mm"), barheight = grid::unit(4, "mm"), title.position = "top"))
  save_plot(p, paste0("log2FC_", method, "_correlation.png"), 7.5, 7)
}

# Show pairwise scatterplots below the diagonal and correlation coefficients above it.
panel_scatter <- function(x, y, ...) {
  points(x, y, pch = 16, cex = 0.22, col = adjustcolor("#1A6A87", alpha.f = 0.18))
  abline(h = 0, v = 0, col = "grey75", lwd = 0.7)
}
panel_correlation <- function(x, y, ...) {
  original <- par("usr")
  on.exit(par(usr = original))
  par(usr = c(0, 1, 0, 1))
  text(0.5, 0.65, sprintf("Pearson r = %.3f", cor(x, y)), cex = 0.9)
  text(0.5, 0.35, sprintf("Spearman = %.3f", cor(x, y, method = "spearman")), cex = 0.9)
}
panel_histogram <- function(x, ...) {
  original <- par("usr")
  on.exit(par(usr = original))
  h <- hist(x, breaks = 35, plot = FALSE)
  par(usr = c(original[1:2], 0, max(h$counts) * 1.5))
  rect(head(h$breaks, -1), 0, tail(h$breaks, -1), h$counts, col = "#8CAEBB", border = "white")
}
ragg::agg_png(file.path(out_path, "log2FC_coplot.png"), width = 9, height = 9, units = "in", res = 600, pointsize = 16)
par(family = "Arial")
pairs(correlation_fc, labels = unname(comparison_labels), lower.panel = panel_scatter, upper.panel = panel_correlation, diag.panel = panel_histogram, gap = 0.7, cex.labels = 1.0,
main = "Cluster-level log2 fold changes")
dev.off()

# Rank genes by log2 fold change for Hallmark GSEA in each comparison.
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
gene_pairs <- unique(hallmark[, c("gs_name", "gene_symbol")])
write.csv(gene_pairs, file.path(out_path, "Hallmark_gene_sets.csv"), row.names = FALSE)
writeLines(paste(unique(hallmark$db_version), collapse = ", "), file.path(out_path, "MSigDB_version.txt"))
gene_sets <- split(gene_pairs$gene_symbol, gene_pairs$gs_name)
stopifnot(length(gene_sets) == 50)

gsea_results <- data.frame()
coverage_all <- data.frame()
capture.output(clusterProfiler::GSEA, file = file.path(out_path, "GSEA_function_used.txt"))
capture.output(formals(enrichit::gsea), file = file.path(out_path, "GSEA_backend_defaults.txt"))

for (comparison in c("D1", "D2", "D3")) {
  message("Hallmark GSEA: ", comparison_labels[comparison])
  pct_from <- detection[rownames(log_fc), from_state[comparison]]
  pct_to <- detection[rownames(log_fc), to_state[comparison]]
  use <- (pct_from > 0.01 | pct_to > 0.01) & is.finite(log_fc[, comparison])
  gene_ranks <- log_fc[use, comparison]
  names(gene_ranks) <- rownames(log_fc)[use]
  gene_ranks <- sort(gene_ranks, decreasing = TRUE)
  write.csv(data.frame(gene = names(gene_ranks), log2FC = unname(gene_ranks)), file.path(out_path, paste0(comparison, "_GSEA_gene_ranks.csv")), row.names = FALSE)

  coverage <- data.frame(ID = names(gene_sets), comparison = comparison, n_genes = 0L)
  for (i in seq_along(gene_sets)) {
    coverage$n_genes[i] <- length(intersect(gene_sets[[i]], names(gene_ranks)))
  }
  coverage$tested <- coverage$n_genes >= 10 & coverage$n_genes <= 500
  coverage_all <- rbind(coverage_all, coverage)

  # Restrict gene sets to the ranked genes before applying size limits.
  term2gene <- gene_pairs[gene_pairs$gene_symbol %in% names(gene_ranks), , drop = FALSE]
  set.seed(seed)
  # Retain nonsignificant results for the heatmap.
  gsea <- clusterProfiler::GSEA(geneList = gene_ranks, TERM2GENE = term2gene, pvalueCutoff = 1, nPermSimple = 10000)
  saveRDS(gsea, file.path(out_path, paste0(comparison, "_Hallmark_GSEA.rds")))
  if (is.null(gsea)) next
  result <- as.data.frame(gsea@result)
  for (column in names(result)) {
    if (is.list(result[[column]])) result[[column]] <- sapply(result[[column]], paste, collapse = ";")
  }
  write.csv(result, file.path(out_path, paste0(comparison, "_Hallmark_GSEA.csv")), row.names = FALSE)
  result$comparison <- rep(comparison, nrow(result))
  gsea_results <- rbind(gsea_results, result)

  # Plot up to ten significant pathways with the largest absolute NES.
  top <- result[!is.na(result$p.adjust) & result$p.adjust <= 0.05, , drop = FALSE]
  if (nrow(top) == 0) next
  top <- head(top[order(abs(top$NES), decreasing = TRUE), , drop = FALSE], 10)
  top <- top[order(top$NES), , drop = FALSE]
  top$pathway <- gsub("_", " ", sub("^HALLMARK_", "", top$ID))
  top$pathway <- factor(top$pathway, levels = top$pathway)
  p <- ggplot(top, aes(NES, pathway, fill = NES > 0)) + geom_col(width = 0.75) + geom_vline(xintercept = 0, colour = "grey40") +
    scale_fill_manual(values = c("FALSE" = "#2166AC", "TRUE" = "#B2182B"), guide = "none") +
    labs(title = comparison_labels[comparison], subtitle = "Hallmark GSEA: top 10 by absolute NES, BH FDR <= 0.05", x = "Normalized enrichment score (NES)", y = NULL) + paper_theme
  save_plot(p, paste0(comparison, "_Hallmark_GSEA_top10.png"), 11, 7)
}

# Use the adjusted P values from each comparison to classify pathways.
if (nrow(gsea_results) == 0) {
  gsea_results <- data.frame(ID = character(), comparison = character(), NES = numeric(), pvalue = numeric(), p.adjust = numeric())
}
write.csv(coverage_all, file.path(out_path, "Hallmark_gene_coverage.csv"), row.names = FALSE)
gsea_results <- merge(coverage_all, gsea_results, by = c("ID", "comparison"), all.x = TRUE)
gsea_results$significant <- !is.na(gsea_results$p.adjust) & gsea_results$p.adjust <= 0.05
gsea_results$status <- "NS"
gsea_results$status[gsea_results$tested & !is.finite(gsea_results$NES)] <- "NA"
gsea_results$status[!gsea_results$tested] <- "NT"
gsea_results$status[gsea_results$significant] <- "Significant"
write.csv(gsea_results, file.path(out_path, "Hallmark_GSEA.csv"), row.names = FALSE)

# Label finite scores and color only significant results.
gsea_results$pathway <- gsub("_", " ", sub("^HALLMARK_", "", gsea_results$ID))
gsea_results$pathway <- factor(gsea_results$pathway, levels = rev(sort(unique(gsea_results$pathway))))
gsea_results$comparison <- factor(gsea_results$comparison, levels = c("D1", "D2", "D3"))
gsea_results$label <- gsea_results$status
has_NES <- gsea_results$tested & is.finite(gsea_results$NES)
gsea_results$label[has_NES] <- sprintf("%.2f", gsea_results$NES[has_NES])
gsea_results$display_NES <- gsea_results$NES
gsea_results$display_NES[!gsea_results$significant] <- NA_real_
p <- ggplot(gsea_results, aes(comparison, pathway, fill = display_NES)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey85", name = "NES") +
  scale_x_discrete(labels = comparison_labels) +
  labs(title = "", subtitle = "", x = NULL, y = NULL,
  caption = "") +
  paper_theme + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = 13), axis.text.x = element_text(size = 14)) +
  guides(fill = guide_colourbar(barwidth = grid::unit(65, "mm"), barheight = grid::unit(4, "mm"), title.position = "top"))
save_plot(p, "Hallmark_GSEA.png", 12, 16)

capture.output(sessionInfo(), file = file.path(out_path, "sessionInfo.txt"))
message("Results saved to: ", out_path)

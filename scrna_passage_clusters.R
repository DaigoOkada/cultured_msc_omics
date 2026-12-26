# Track DP1 cell clusters, marker expression and gene set enrichment across passages.
out_path <- "./scrna_passage_clusters/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

input_rds <- "./scrna_preprocess/DP1_passaging_obj.rds"

library(Seurat)
library(ggplot2)
save_plot <- function(name, plot, width = 7.2, height = 5.2) {
  ggsave(file.path(out_path, paste0(name, ".png")), plot = plot, width = width, height = height, dpi = 600, bg = "white")
}

save_table <- function(name, data) {
  write.csv(data, file.path(out_path, name), row.names = FALSE)
}

paper_theme <- theme_classic(base_size = 17, base_family = "Arial") +
  theme(axis.text = element_text(size = 16, colour = "black"), axis.title = element_text(size = 18, face = "bold")) +
  theme(strip.text = element_text(size = 16, face = "bold"), strip.background = element_blank()) +
  theme(legend.text = element_text(size = 15), legend.title = element_text(size = 16)) +
  theme(plot.title = element_text(size = 20, face = "bold"), plot.subtitle = element_text(size = 14), plot.caption = element_text(size = 12)) +
  theme(plot.margin = margin(8, 12, 8, 8))

# Align cell metadata with the saved UMAP coordinates.
obj <- readRDS(input_rds)
DefaultAssay(obj) <- "RNA"
cells <- obj[[]]
cells$cell <- rownames(cells)

# Barcode suffixes -1 through -16 correspond to passages 6 through 21.
cells$passage <- NA_integer_
for (p in 6:21) {
  suffix <- paste0("-", p - 5)
  cells$passage[endsWith(cells$cell, suffix)] <- p
}
stopifnot(!anyNA(cells$passage), identical(sort(unique(cells$passage)), 6:21))

cols <- c(C0 = "#B43339", C1 = "#AD7210", C2 = "#92965A", C3 = "#4F8728", C4 = "#008776", C5 = "#37424F", C6 = "#379BCC", C7 = "#284E9B", C8 = "#9C56A3", C9 = "#A67588", C10 = "#786E8A")
cells$cluster <- factor(paste0("C", cells$seurat_clusters), levels = names(cols))
umap <- Embeddings(obj, reduction = "umap")
stopifnot(!anyNA(cells$cluster), !anyDuplicated(cells$cell), !anyDuplicated(rownames(umap)), setequal(cells$cell, rownames(umap)))
umap <- umap[cells$cell, , drop = FALSE]
cells$UMAP1 <- umap[, 1]
cells$UMAP2 <- umap[, 2]

# Use the same randomized drawing order for both UMAP panels.
set.seed(1234)
plot_cells <- cells[sample.int(nrow(cells)), ]
p_umap <- ggplot(plot_cells, aes(x = UMAP1, y = UMAP2)) + coord_equal() + paper_theme
p <- p_umap + geom_point(aes(colour = passage), size = 0.23) +
  scale_colour_viridis_c(name = "Passage", breaks = c(6, 9, 12, 15, 18, 21)) +
  guides(colour = guide_colourbar(theme = theme(legend.key.height = grid::unit(38, "mm"))))
save_plot("01_UMAP_passage", p)

centres <- aggregate(cbind(UMAP1, UMAP2) ~ cluster, data = cells, FUN = median)
p <- p_umap + geom_point(aes(colour = cluster), size = 0.23) +
  scale_colour_manual(values = cols, guide = "none") +
  geom_label(data = centres, aes(label = cluster), size = 5.3, fontface = "bold", family = "Arial", label.padding = grid::unit(0.12, "lines"))
save_plot("UMAP_clusters", p)

# Calculate percentages within each passage, including clusters with zero cells.
counts <- table(passage = cells$passage, cluster = cells$cluster)
fractions <- as.data.frame(counts, responseName = "n_cells")
passage_totals <- rowSums(counts)
fractions$percent <- 100 * fractions$n_cells / passage_totals[as.character(fractions$passage)]
fractions$passage <- as.integer(as.character(fractions$passage))
fractions <- fractions[order(fractions$passage, fractions$cluster), ]
save_table("cluster_fractions.csv", fractions)

p <- ggplot(fractions, aes(x = passage, y = percent, colour = cluster)) +
  geom_point() +
  geom_smooth(method = "loess", formula = y ~ x, span = 0.65, method.args = list(degree = 1), se = FALSE, linewidth = 0.8) +
  facet_wrap(~cluster, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = cols, guide = "none") + scale_x_continuous(breaks = c(6, 11, 16, 21)) +
  scale_y_continuous(limits = c(0, NA), oob = scales::squish, breaks = scales::breaks_pretty(3)) +
  labs(x = "Passage", y = "Fraction of cells (%)", caption = "Each panel has its own y-axis scale.") + paper_theme
save_plot("cluster_fractions", p, 7.5, 9)

# Score the SenMayo and osteoblast gene sets in each cell.
# SenMayo gene set from Saul et al. (doi:10.1038/s41467-022-32552-1).
cgp <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP")
senmayo_genes <- unique(cgp$gene_symbol[cgp$gs_name == "SAUL_SEN_MAYO"])
senmayo_genes <- intersect(senmayo_genes, rownames(obj[["RNA"]]))
stopifnot(length(senmayo_genes) > 0)
obj <- Seurat::AddModuleScore(obj, features = list(senmayo_genes), assay = "RNA", name = "SenMayo", seed = 20261102)
cells$SenMayo <- obj[[]][cells$cell, "SenMayo1"]

osteoblast_genes <- c("RUNX2", "SP7", "ALPL", "BGLAP", "IBSP", "SPP1", "DLX5", "SATB2")
osteoblast_genes <- intersect(osteoblast_genes, rownames(obj[["RNA"]]))
stopifnot(length(osteoblast_genes) > 0)
obj <- Seurat::AddModuleScore(obj, features = list(osteoblast_genes), assay = "RNA", name = "Osteoblast", seed = 20261102)
cells$Osteoblast <- obj[[]][cells$cell, "Osteoblast1"]

# Summarize module scores and cell cycle composition by cluster.
stopifnot(all(cells$Phase %in% c("G1", "S", "G2M")))
phase <- factor(cells$Phase, levels = c("G1", "S", "G2M"))
cluster <- droplevels(cells$cluster)
phase_counts <- table(cluster, phase)
state <- data.frame(cluster = factor(rownames(phase_counts), levels = levels(cluster)), n_cells = as.integer(rowSums(phase_counts)))
state$SenMayo <- as.numeric(tapply(cells$SenMayo, cluster, mean))
state$Osteoblast <- as.numeric(tapply(cells$Osteoblast, cluster, mean))
state$G1_pct <- 100 * phase_counts[, "G1"] / state$n_cells
state$S_pct <- 100 * phase_counts[, "S"] / state$n_cells
state$G2M_pct <- 100 * phase_counts[, "G2M"] / state$n_cells
state$cycling_pct <- state$S_pct + state$G2M_pct
save_table("cluster_scores_and_cycle.csv", state)

vln <- ggplot(cells, aes(x = cluster, fill = cluster)) +
  geom_violin(scale = "width", linewidth = 0.3) + stat_summary(fun = median, geom = "point", size = 1.2) +
  scale_fill_manual(values = cols, guide = "none") + labs(x = "Cluster", y = "RNA module score") +
  paper_theme + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14))
p_senmayo <- vln + aes(y = SenMayo) + ggtitle("SenMayo")
p_osteoblast <- vln + aes(y = Osteoblast) + ggtitle("Osteoblast")
save_plot("SenMayo_module_score", p_senmayo)
save_plot("Osteoblast_module_score", p_osteoblast)

cycle_g1 <- data.frame(cluster = state$cluster, phase = "G1", percent = state$G1_pct)
cycle_cycling <- data.frame(cluster = state$cluster, phase = "S + G2M", percent = state$cycling_pct)
cycle <- rbind(cycle_g1, cycle_cycling)
cycle$phase <- factor(cycle$phase, levels = c("S + G2M", "G1"))
stopifnot(all(abs(state$G1_pct + state$cycling_pct - 100) < 1e-8))
p <- ggplot(cycle, aes(x = cluster, y = percent, fill = phase)) +
  geom_col(position = position_stack(reverse = TRUE)) + scale_fill_manual(values = c("S + G2M" = "#CB7024", "G1" = "#C7D1D9")) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Cluster", y = "Cells in cluster (%)", fill = NULL) +
  paper_theme + theme(legend.position = "top")
save_plot("cell_cycle", p)

# Average marker expression by cluster and passage, including cells with zero expression.
artifact_clusters <- c("C2", "C9", "C10")
markers <- c(ITGA6 = "CD49f (ITGA6)", ITGA4 = "CD49d (ITGA4)", CD274 = "PD-L1 (CD274)", ICAM1 = "CD54 (ICAM1)", ANPEP = "CD13 (ANPEP)", DPP4 = "CD26 (DPP4)", EPHA2 = "EPHA2", NFIC = "NFIC")
rna <- LayerData(obj, assay = "RNA", layer = "data")
stopifnot(all(names(markers) %in% rownames(rna)), setequal(colnames(rna), cells$cell))
marker_rna <- as.matrix(rna[names(markers), cells$cell, drop = FALSE])
groups <- fractions[!(fractions$cluster %in% artifact_clusters), c("passage", "cluster", "n_cells")]
marker_table <- data.frame()

for (i in seq_len(nrow(groups))) {
  group <- groups[i, ]
  in_group <- cells$passage == group$passage & cells$cluster == group$cluster
  mean_rna <- rep(NA_real_, length(markers))
  if (group$n_cells > 0) {
    mean_rna <- rowMeans(marker_rna[, in_group, drop = FALSE])
  }
  group_means <- data.frame(passage = group$passage, cluster = group$cluster, n_cells = group$n_cells, gene = names(markers), mean_logRNA = unname(mean_rna))
  marker_table <- rbind(marker_table, group_means)
}
save_table("marker_RNA_by_cluster_passage.csv", marker_table)

for (gene in names(markers)) {
  observed <- marker_table[marker_table$gene == gene & marker_table$n_cells > 0, ]
  for_curve <- observed[observed$n_cells >= 30, ]
  p <- ggplot(observed, aes(x = passage, y = mean_logRNA, colour = cluster)) +
    geom_point(size = 1.5) +
    geom_smooth(data = for_curve, method = "loess", formula = y ~ x, span = 0.65, method.args = list(degree = 1), se = FALSE, linewidth = 0.8) +
    scale_colour_manual(values = cols, breaks = setdiff(names(cols), artifact_clusters)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) + scale_x_continuous(breaks = c(6, 9, 12, 15, 18, 21)) +
    scale_y_continuous(limits = c(0, NA), oob = scales::squish) +
    labs(title = markers[[gene]], x = "Passage", y = "Mean log1p(CP10k)", colour = "Cluster", caption = "LOESS curves use groups with at least 30 cells.") +
    paper_theme + theme(legend.position = "bottom")
  save_plot(gene, p)
}

# Compare C7 with all other clusters within each passage using high-quality G1 cells.
g1 <- cells[cells$Phase == "G1" & cells$nFeature_RNA >= 2000 & cells$nCount_RNA >= 5000 & cells$percent.mt < 5, ]
matched <- data.frame(passage = 6:21, n_target = 0L, n_other = 0L, used = FALSE)
log_fc <- matrix(NA_real_, nrow = nrow(rna), ncol = nrow(matched))
target_detection <- log_fc
other_detection <- log_fc

for (i in seq_len(nrow(matched))) {
  same_passage <- g1[g1$passage == matched$passage[i], ]
  target_cells <- same_passage$cell[same_passage$cluster == "C7"]
  other_cells <- same_passage$cell[same_passage$cluster != "C7"]
  matched$n_target[i] <- length(target_cells)
  matched$n_other[i] <- length(other_cells)
  if (length(target_cells) < 30 || length(other_cells) < 30) next
  matched$used[i] <- TRUE

  target_rna <- rna[, target_cells, drop = FALSE]
  other_rna <- rna[, other_cells, drop = FALSE]
  target_mean <- Matrix::rowMeans(expm1(target_rna))
  other_mean <- Matrix::rowMeans(expm1(other_rna))
  log_fc[, i] <- log2((target_mean + 0.1) / (other_mean + 0.1))
  target_detection[, i] <- Matrix::rowMeans(target_rna > 0)
  other_detection[, i] <- Matrix::rowMeans(other_rna > 0)
}
stopifnot(any(matched$used))
save_table("C7_cell_counts.csv", matched)

# Weight eligible passages equally and require at least 10% mean detection in either group.
fc <- data.frame(gene = rownames(rna))
fc$mean_log2FC <- rowMeans(log_fc[, matched$used, drop = FALSE])
fc$target_detection <- rowMeans(target_detection[, matched$used, drop = FALSE])
fc$other_detection <- rowMeans(other_detection[, matched$used, drop = FALSE])
save_table("C7_all_gene_fold_changes.csv", fc)
ranking <- fc[fc$target_detection >= 0.10 | fc$other_detection >= 0.10, ]
ranking <- ranking[order(-ranking$mean_log2FC, ranking$gene, method = "radix"), ]
save_table("C7_gene_ranking.csv", ranking)
gene_ranks <- setNames(ranking$mean_log2FC, ranking$gene)

# Test GO biological processes with 15 to 500 genes in the ranking.
go_bp <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
term_genes <- unique(go_bp[go_bp$gene_symbol %in% ranking$gene, c("gs_name", "gene_symbol")])
gene_sets <- split(term_genes$gene_symbol, term_genes$gs_name)
set.seed(1234)
terms <- enrichit::gsea(gene_ranks, gene_sets = gene_sets, minGSSize = 15, maxGSSize = 500, nPermSimple = 10000, eps = 0, verbose = FALSE)
stopifnot(nrow(terms) > 0)
terms$p.adjust <- p.adjust(terms$pvalue, method = "BH")
terms <- terms[order(terms$p.adjust, -abs(terms$NES)), ]
terms$process <- tolower(gsub("_", " ", sub("^GOBP_", "", terms$ID)))
save_table("C7_GSEA_GO_BP.csv", terms)

top10 <- terms[is.finite(terms$p.adjust) & terms$p.adjust < 0.05, ]
top10 <- top10[order(abs(top10$NES), decreasing = TRUE), ]
top10 <- head(top10, 10)
if (nrow(top10) > 0) {
  top10$label <- stringr::str_wrap(top10$process, width = 38)
  p <- ggplot(top10, aes(x = NES, y = reorder(label, NES))) +
    geom_col(fill = "#356994") + geom_vline(xintercept = 0, linewidth = 0.4) +
    labs(x = "Normalized enrichment score", y = NULL) + paper_theme + theme(axis.text.y = element_text(size = 13))
} else {
  p <- ggplot() + annotate("text", x = 0, y = 0, label = "No GO terms met FDR < 0.05.") + theme_void()
}
comparison_label <- paste0("C7 vs other high-quality G1 cells in ", sum(matched$used), " matched passages")
p <- p + labs(title = "GO Biological Process in C7", subtitle = "Top terms by |NES| at BH FDR < 0.05", caption = comparison_label) + theme(plot.title.position = "plot")
save_plot("C7_GO_BP_top10", p, 8.5, 7.5)

bone <- terms[grepl("OSTEOBLAST|OSSIFICATION|BONE_MINERALIZATION|BONE_DEVELOPMENT", terms$ID), ]
save_table("C7_GSEA_GO_BP_bone.csv", bone)

# Show the four selected bone formation terms with finite scores regardless of significance.
bone_ids <- c("GOBP_OSTEOBLAST_DIFFERENTIATION", "GOBP_OSSIFICATION", "GOBP_BONE_DEVELOPMENT", "GOBP_BONE_MINERALIZATION")
focus <- bone[bone$ID %in% bone_ids & is.finite(bone$NES), ]
if (nrow(focus) > 0) {
  focus$label <- paste0(focus$process, "\nBH FDR = ", formatC(focus$p.adjust, format = "g", digits = 2))
  p <- ggplot(focus, aes(x = NES, y = reorder(label, NES))) +
    geom_col(fill = "#356994", width = 0.62) + geom_vline(xintercept = 0, linewidth = 0.4) +
    labs(title = "Osteoblast and bone formation processes", subtitle = comparison_label, x = "Normalized enrichment score", y = NULL) +
    paper_theme + theme(plot.title.position = "plot", axis.text.y = element_text(size = 14))
  save_plot("C7_GO_BP_bone", p, 8, 5)
}

# Export UMAP coordinates and cluster labels in matching barcode order for RNA velocity.
cluster_export <- data.frame(seurat_clusters = as.character(cells$cluster), row.names = cells$cell)
stopifnot(identical(rownames(umap), rownames(cluster_export)))
write.csv(umap, file.path(out_path, "seurat_umap.csv"))
write.csv(cluster_export, file.path(out_path, "seurat_clusters.csv"))

# Compare SSEA3-positive and SSEA3-negative cells in the DP1 CITE-seq sample.
out_path <- "./citeseq_ssea3/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(magick)

tmp_sample <- "DP1_SSEA3"
data_path <- "./shizui_data_win/CITEseq_SSEA3_RH260820801/DP1/filtered_feature_bc_matrix"
sc.data <- Read10X(data.dir = data_path)
obj_ori <- CreateSeuratObject(counts = sc.data[["Gene Expression"]], project = "CITEseq")
adt <- sc.data[["Antibody Capture"]]
common.cells <- intersect(colnames(obj_ori), colnames(adt))
obj_ori <- subset(x = obj_ori, cells = common.cells)
tab1 <- data.frame()
tab1[tmp_sample, "Non_QC"] <- ncol(obj_ori)
adt <- adt[, common.cells]
obj_ori[["ADT"]] <- CreateAssayObject(counts = adt)
DefaultAssay(obj_ori) <- "RNA"
# Filter cells by detected gene count and mitochondrial RNA fraction.
obj_ori[["percent.mt"]] <- PercentageFeatureSet(obj_ori, pattern = "^MT-")
obj <- obj_ori
features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
obj <- subset(obj, subset = nFeature_RNA > 200 & percent.mt < 10)
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
# Score cell cycle phases and cluster cells for doublet detection.
s.genes   <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes
s.genes.use   <- intersect(s.genes, rownames(obj))
g2m.genes.use <- intersect(g2m.genes, rownames(obj))
obj <- CellCycleScoring(obj, s.features = s.genes.use, g2m.features = g2m.genes.use, set.ident = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:50)
obj <- FindClusters(obj, resolution = 0.4)
obj <- RunUMAP(obj, dims = 1:50)
# Select the DoubletFinder pK with the highest BC metric.
sweep.res <- paramSweep(obj, PCs = 1:50, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
best.pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
nExp <- round(ncol(obj) * 0.06)  # Assume a 6% doublet rate before homotypic adjustment.
homotypic.prop <- modelHomotypic(obj$seurat_clusters)
nExp.adj <- round(nExp * (1 - homotypic.prop))
obj <- doubletFinder(obj, PCs = 1:50, pN = 0.25, pK = best.pK, nExp = nExp.adj, sct = FALSE)
df.col <- grep("^DF.classifications_", colnames(obj@meta.data), value = TRUE)
singlet.cells <- rownames(obj@meta.data)[obj@meta.data[[df.col[length(df.col)]]] == "Singlet"]
obj <- subset(obj, cells = singlet.cells)
# Recompute normalization, cell cycle scores and clusters using singlets only.
DefaultAssay(obj) <- "RNA"
obj@reductions <- list()
obj@graphs <- list()
obj@neighbors <- list()
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
s.genes.use   <- intersect(cc.genes.updated.2019$s.genes, rownames(obj))
g2m.genes.use <- intersect(cc.genes.updated.2019$g2m.genes, rownames(obj))
obj <- CellCycleScoring(obj, s.features = s.genes.use, g2m.features = g2m.genes.use, set.ident = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj))
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:50)
obj <- FindClusters(obj, resolution = 0.4)
obj <- RunUMAP(obj, dims = 1:50)
tab1[tmp_sample, "QC"] <- ncol(obj)
saveRDS(obj, file = paste0(out_path, tmp_sample, "_obj.rds"))

obj_qc <- obj
qc_levels <- as.character(sort(as.numeric(unique(as.character(obj_qc$seurat_clusters)))))
base_cols <- c("blue", "orange", "green", "red", "purple", "brown", "pink", "gold", "grey40")
if(length(qc_levels) <= length(base_cols)){
    qc_cols <- base_cols[1:length(qc_levels)]
}else{
    qc_cols <- grDevices::rainbow(length(qc_levels))
}
names(qc_cols) <- qc_levels
obj_qc$seurat_clusters <- factor(as.character(obj_qc$seurat_clusters), levels = qc_levels)

count_qc <- table(obj_qc$seurat_clusters)
write.csv(count_qc, file = paste0(out_path, tmp_sample, "_cluster_counts_qc_noqc.csv"))

p <- DimPlot(obj_qc, reduction = "umap", group.by = "seurat_clusters", label = TRUE, label.size = 12, pt.size = 2, cols = qc_cols) +
    labs(title = NULL, x = "UMAP1", y = "UMAP2") +
    theme_classic(base_size = 32) +
    theme(
        plot.title = element_blank(),
        axis.title = element_text(size = 40, face = "bold"),
        axis.title.x = element_text(margin = margin(t = 20)),
        axis.title.y = element_text(margin = margin(r = 20)),
        axis.text = element_text(size = 32),
        legend.title = element_text(size = 34),
        legend.text = element_text(size = 30),
        text = element_text(size = 32)
    )

ggsave(paste0(out_path, tmp_sample, "_umap.png"), plot = p, width = 12, height = 10, dpi = 300)

# Calculate cluster percentages among retained cells.
cluster_labels <- obj_qc$seurat_clusters
cluster_counts <- table(cluster_labels)
tab_perc <- round(cluster_counts / sum(cluster_counts) * 100, 2)
pie_cols <- qc_cols[names(cluster_counts)]
png(paste0(out_path, tmp_sample, "_pie_clusters.png"), width = 1800, height = 1800, res = 300)
par(mar = c(6, 6, 6, 4), mgp = c(2.5, 2.5, 0))
pie(cluster_counts, labels = paste0("C", names(cluster_counts), ": ", tab_perc, "%"), col = pie_cols, cex = 1.4)
mtext("Percentages", side = 3, line = 2, cex = 2)
dev.off()

prop_tab <- round((cluster_counts / sum(cluster_counts)) * 100, 2)
names(prop_tab) <- paste0("C", names(cluster_counts))
prop_tab <- as.matrix(prop_tab,ncol=1)
write.csv(prop_tab, file = paste0(out_path, tmp_sample, "_cluster_proportions_qc.csv"))

# Compare RNA quality metrics and cell cycle scores across clusters.
features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "S.Score", "G2M.Score")
obj_qc[["seurat_clusters"]] <- factor(as.character(obj_qc@meta.data[, "seurat_clusters"]), levels = qc_levels)
for(j in 1:length(features)){
    png(paste0(out_path, tmp_sample, "_", features[j], ".png"), width = 1800, height = 1500, res = 300)
    p <- VlnPlot(obj_qc, features = features[j], ncol = 1, group.by = "seurat_clusters", cols = qc_cols, pt.size = 0) +
        labs(x = "Cluster", title = features[j]) +
        theme_classic(base_size = 30) +
        theme(
            axis.text.x = element_text(size = 30, face = "bold", margin = margin(t = 10)),
            axis.text.y = element_text(size = 30, face = "bold", margin = margin(r = 10)),
            axis.title.x = element_text(size = 38, face = "bold", margin = margin(t = 15)),
            axis.title.y = element_text(size = 38, face = "bold", margin = margin(r = 15)),
            plot.title = element_text(size = 40, face = "bold", hjust = 0.5, margin = margin(b = 20)),
            plot.margin = margin(t = 30, r = 30, b = 30, l = 30),
            legend.text = element_text(size = 30),
            legend.title = element_text(size = 34),
            legend.position = "none",
            strip.text = element_text(size = 34, face = "bold"),
            text = element_text(size = 32)
        )
    print(p)
    dev.off()
}
write.csv(tab1, file = paste0(out_path, "QC_vs_NonQC_cell_counts.csv"))

sample <- tmp_sample
files <- file.path(out_path, paste0(sample, c("_nCount_RNA.png", "_nFeature_RNA.png", "_percent.mt.png", "_S.Score.png", "_G2M.Score.png")))
imgs <- image_read(files)
out <- image_montage(imgs, geometry="+1+1", tile="5x1")
image_write(out, path=file.path(out_path, paste0(sample, "_QC.png")), format="png")

library(limma)
library(enrichit)
set.seed(1)
ssea_path <- out_path
csv <- function(x, name) write.csv(x, file.path(ssea_path, name), row.names = FALSE)
plot_save <- function(p, name, width = 9, height = 6) {
    ggsave(file.path(ssea_path, name), p, width = width, height = height, dpi = 300)
}

# Define SSEA3 positivity as a raw antibody count greater than four.
adt <- GetAssayData(obj_qc, assay = "ADT", layer = "counts")
stopifnot("SSEA3" %in% rownames(adt))
obj_qc$SSEA3_count <- as.numeric(adt["SSEA3", colnames(obj_qc)])
obj_qc$SSEA3_status <- factor(ifelse(obj_qc$SSEA3_count > 4, "Positive", "Negative"), levels = c("Negative", "Positive"))
d <- obj_qc[[]]
d$cluster <- droplevels(factor(d$seurat_clusters))
d$Phase <- droplevels(factor(d$Phase))
stopifnot(all(table(d$SSEA3_status) >= 3),
          all(complete.cases(d[, c("cluster", "S.Score", "G2M.Score", "Phase")])))
csv(data.frame(cell = rownames(d), d), "cell_metadata_SSEA3.csv")
csv(as.data.frame(table(SSEA3_count = d$SSEA3_count)), "SSEA3_count_distribution.csv")

# Show the count distribution and highlight positive cells on the UMAP.
p <- ggplot(d, aes(SSEA3_count)) +
    geom_histogram(binwidth = 1, boundary = -0.5, fill = "grey50") +
    geom_vline(xintercept = 4.5, color = "red", linetype = 2, linewidth = 1.5) +
    labs(title = NULL, x = "SSEA3 raw count", y = "Cells") +
    theme_classic(base_size = 32) +
    theme(
        plot.title = element_blank(),
        axis.title = element_text(size = 40, face = "bold"),
        axis.title.x = element_text(margin = margin(t = 20)),
        axis.title.y = element_text(margin = margin(r = 20)),
        axis.text = element_text(size = 32),
        legend.title = element_text(size = 34),
        legend.text = element_text(size = 30),
        text = element_text(size = 32)
    )
ggsave(paste0(out_path, "SSEA3_count_histogram.png"), plot = p, width = 12, height = 10, dpi = 600)

p <- DimPlot(obj_qc, reduction = "umap", group.by = "SSEA3_status", cols = c(Negative = "grey80", Positive = "red"), order = "Positive", pt.size = 2) +
    labs(title = NULL, x = "UMAP1", y = "UMAP2") +
    theme_classic(base_size = 32) +
    theme(
        plot.title = element_blank(),
        axis.title = element_text(size = 40, face = "bold"),
        axis.title.x = element_text(margin = margin(t = 20)),
        axis.title.y = element_text(margin = margin(r = 20)),
        axis.text = element_text(size = 32),
        legend.title = element_text(size = 34),
        legend.text = element_text(size = 30),
        text = element_text(size = 32)
    )
ggsave(paste0(out_path, "UMAP_SSEA3_positive_red.png"), plot = p, width = 12, height = 10, dpi = 600)

# Test expressed genes for differences by SSEA3 status, adjusting for cluster and cell cycle scores.
rna <- GetAssayData(obj_qc, assay = "RNA", layer = "data")
rna <- rna[Matrix::rowSums(rna) > 0, rownames(d), drop = FALSE]
design <- model.matrix(~ SSEA3_status + cluster + S.Score + G2M.Score, data = d)
stopifnot(qr(design)$rank == ncol(design))
fit <- lmFit(as.matrix(rna), design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
deg <- topTable(fit, coef = "SSEA3_statusPositive", number = Inf, sort.by = "P")
deg$gene <- rownames(deg)
csv(deg, "SSEA3_DEG_all.csv")
csv(subset(deg, adj.P.Val < 0.05 & logFC > 0), "SSEA3_DEG_positive_up.csv")
csv(subset(deg, adj.P.Val < 0.05 & logFC < 0), "SSEA3_DEG_positive_down.csv")

# Test Hallmark overrepresentation separately for genes upregulated and downregulated in positive cells.
hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
term2gene <- unique(hallmark[, c("gs_name", "gene_symbol")])
background <- intersect(deg$gene[is.finite(deg$P.Value)], hallmark$gene_symbol)
genes <- list(Positive_up = subset(deg, adj.P.Val < 0.05 & logFC > 0)$gene, Positive_down = subset(deg, adj.P.Val < 0.05 & logFC < 0)$gene)
for (direction in names(genes)) {
    selected <- intersect(genes[[direction]], background)
    if (length(selected) == 0) next

    ora <- clusterProfiler::enricher(gene = selected, universe = background, TERM2GENE = term2gene, pAdjustMethod = "BH")
    ora <- as.data.frame(ora)
    if (nrow(ora) == 0) next

    ora <- ora[order(ora$p.adjust, ora$pvalue), ]
    if(nrow(ora) == 0){
        csv(data.frame(), paste0("Hallmark_ORA_", direction, "_all.csv"))
        next
    }
    csv(ora, paste0("Hallmark_ORA_", direction, "_all.csv"))
    csv(subset(ora, p.adjust < 0.05), paste0("Hallmark_ORA_", direction, "_FDR05.csv"))

    p <- ggplot(ora, aes(-log10(p.adjust), reorder(Description, -log10(p.adjust)), fill = p.adjust < 0.05)) +
        geom_col() +
        scale_fill_manual(values = c("FALSE" = "grey75", "TRUE" = "firebrick")) +
        labs(title = NULL, x = "-log10(BH FDR)", y = NULL, fill = "FDR < 0.05") +
        theme_classic(base_size = 32) +
        theme(plot.title = element_blank(),
        axis.title = element_text(size = 40, face = "bold"), axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)),
        axis.text = element_text(size = 32), legend.title = element_text(size = 34), legend.text = element_text(size = 30), text = element_text(size = 32))

    ggsave(file.path(out_path, paste0("Hallmark_ORA_", direction, ".png")), plot = p, width = 24, height = max(10, nrow(ora) * 0.5 + 2), dpi = 600)
}

large_theme <- theme_classic(base_size = 32) + theme(axis.title = element_text(size = 40, face = "bold"),
axis.title.x = element_text(margin = margin(t = 20)), axis.title.y = element_text(margin = margin(r = 20)), axis.text = element_text(size = 32),
legend.title = element_text(size = 34), legend.text = element_text(size = 30), text = element_text(size = 32))

# Summarize the mean and variance of CLR-normalized antibody counts.
obj_adt <- NormalizeData(obj_qc, assay = "ADT", normalization.method = "CLR", margin = 2, verbose = FALSE)
adt_norm <- GetAssayData(obj_adt, assay = "ADT", layer = "data")
mv <- data.frame(protein = rownames(adt_norm), mean = Matrix::rowMeans(adt_norm), variance = apply(as.matrix(adt_norm), 1, var))
csv(mv, "surface_protein_CLR_mean_variance.csv")

p <- ggplot(mv, aes(mean, variance)) +
    geom_point(color = "grey60", size = 3) +
    geom_point(data = subset(mv, protein == "SSEA3"), color = "red", size = 5) +
    geom_text(data = subset(mv, protein == "SSEA3"), aes(label = protein), color = "red", vjust = -1, size = 10) +
    labs(x = "Mean (ADT CLR)", y = "Variance (ADT CLR)") +
    large_theme
ggsave(file.path(out_path, "surface_protein_CLR_mean_variance.png"), plot = p, width = 12, height = 10, dpi = 600)

# Identify the cluster with the lowest median mitochondrial RNA fraction.
mt <- aggregate(percent.mt ~ seurat_clusters, data = obj_qc[[]], FUN = median)
names(mt) <- c("cluster", "median_percent_mt")
low_cluster <- as.character(mt$cluster[which.min(mt$median_percent_mt)])
mt$selected <- as.character(mt$cluster) == low_cluster
print(mt)
message("Low-mito cluster: ", low_cluster)
csv(mt, "cluster_median_percent_mt.csv")

p <- DimPlot(obj_qc, reduction = "umap", group.by = "seurat_clusters", label = TRUE, label.size = 10, pt.size = 1) +
    labs(title = paste0("Low-mito cluster: ", low_cluster), x = "UMAP1", y = "UMAP2") +
    large_theme
ggsave(file.path(out_path, "UMAP_cluster_reference_lowmito.png"), plot = p, width = 12, height = 10, dpi = 600)

# Test enrichment of SSEA3-positive cells in this cluster at each raw count threshold.
adt_raw <- GetAssayData(obj_adt, assay = "ADT", layer = "counts")
ssea3 <- as.numeric(adt_raw["SSEA3", colnames(obj_adt)])
low <- as.character(obj_adt$seurat_clusters) == low_cluster
stopifnot(!anyNA(low), any(low), any(!low))
thresholds <- c(0, 1, 2, 4, 8, 16)
results <- list()

for (cutoff in thresholds) {
    positive <- ssea3 > cutoff
    obj_adt$SSEA3_cutoff <- factor(ifelse(positive, "Positive", "Negative"), levels = c("Negative", "Positive"))

    p <- DimPlot(obj_adt, reduction = "umap", group.by = "SSEA3_cutoff", cols = c(Negative = "grey80", Positive = "red"), order = "Positive", pt.size = 2) +
        labs(title = paste0("SSEA3 raw count > ", cutoff), subtitle = sprintf("Positive: %d (%.2f%%)", sum(positive), 100 * mean(positive)), x = "UMAP1", y = "UMAP2") +
        large_theme
    ggsave(file.path(out_path, paste0("UMAP_SSEA3_gt", cutoff, ".png")), plot = p, width = 12, height = 10, dpi = 600)

    if (!any(positive) || all(positive)) next
    tab <- table(factor(low, levels = c(TRUE, FALSE)), factor(positive, levels = c(TRUE, FALSE)))
    ft <- fisher.test(tab, alternative = "greater")
    results[[length(results) + 1]] <- data.frame(cutoff = cutoff, cluster = low_cluster, n_cells = sum(low), positive = sum(low & positive), positive_percent = 100 * mean(positive[low]), other_positive_percent = 100 * mean(positive[!low]), OR = unname(ft$estimate), p_value = ft$p.value)
}

# Apply the BH correction across thresholds for the selected cluster.
if (length(results) > 0) {
    result <- do.call(rbind, results)
    result$FDR <- p.adjust(result$p_value, "BH")
    csv(result, "SSEA3_lowmito_cluster_Fisher.csv")
    print(result)
}

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

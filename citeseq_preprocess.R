# Preprocess RNA and antibody counts for five CITE-seq samples.
out_path <- "./citeseq_preprocess/"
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

# Process each sample separately and track cell counts before and after filtering.
sample_can <- c("DP1-A", "DP1-B", "DP74-B", "DP75-B", "DP264-B")
dp_id <- c("DP1", "DP1", "DP74", "DP75", "DP264")
batch <- c("A", "B", "B", "B", "B")
tab1 <- matrix(NA, nrow=length(sample_can), ncol=2)
rownames(tab1) <- sample_can
colnames(tab1) <- c("QC", "Non_QC")
n_samples <- length(sample_can)
for(i in 1:n_samples){
    tmp_sample <- sample_can[i]
    tmp_dp <- dp_id[i]
    tmp_batch <- batch[i]
    set.seed(1234)
    if(tmp_sample == "DP1-A"){
        data_path <- "./shizui_data_win/CITEseq_DP1-A_figshare/filtered_feature_bc_matrix/"
    } else {
        data_path <- paste0("./shizui_data_win/CITEseq_OCM_figshare/", tmp_dp, "/sample_filtered_feature_bc_matrix/")
    }
    sc.data <- Read10X(data.dir = data_path)
    obj_ori <- CreateSeuratObject(counts = sc.data[["Gene Expression"]], project = "CITEseq")
    adt <- sc.data[["Antibody Capture"]]
    common.cells <- intersect(colnames(obj_ori), colnames(adt))
    obj_ori <- subset(x = obj_ori, cells = common.cells)
    tab1[tmp_sample, "Non_QC"] <- ncol(obj_ori)
    adt <- adt[, common.cells]
    obj_ori[["ADT"]] <- CreateAssayObject(counts = adt)
    DefaultAssay(obj_ori) <- "RNA"
    obj_ori[["percent.mt"]] <- PercentageFeatureSet(obj_ori, pattern = "^MT-")
    obj <- obj_ori
    # Keep barcodes retained by EmptyDrops before filtering on RNA quality.
    ok_cells <- read.csv(paste0("./citeseq_emptydrops0825/", tmp_sample, "_not_emptydrops.csv"), row.names = 1)
    ok_cells <- as.character(ok_cells[,1])
    ok_cells <- intersect(ok_cells, colnames(obj))
    obj <- subset(obj, cells = ok_cells)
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
}
write.csv(tab1, file = paste0(out_path, "QC_vs_NonQC_cell_counts.csv"))

# Combine the five quality control panels for each sample.
sample_can <- c("DP1-A", "DP1-B", "DP74-B", "DP75-B", "DP264-B")
for(sample in sample_can){
    files <- file.path(out_path, paste0(sample, c("_nCount_RNA.png", "_nFeature_RNA.png", "_percent.mt.png", "_S.Score.png", "_G2M.Score.png")))
    imgs <- image_read(files)
    out <- image_montage(imgs, geometry="+1+1", tile="5x1")
    image_write(out, path=file.path(out_path, paste0(sample, "_QC.png")), format="png")
}

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

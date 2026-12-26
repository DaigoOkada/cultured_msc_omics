# Identify RNA and protein markers of aged clusters in five CITE-seq samples.
out_path <-  "./citeseq_aging_markers/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(Seurat)
library(ggplot2)
library(pheatmap)
library(clusterProfiler)
library(msigdbr)
library(car)
library(VennDiagram)
library(ggrepel)
library(openxlsx)
set.seed(1234)

# Load one sample from batch A and four from batch B.
set.seed(1234)
data_path <- "./citeseq_preprocess/"
obj_p5 <- readRDS(paste0(data_path, "DP1-A_obj.rds"))
obj_dp1 <- readRDS(paste0(data_path, "DP1-B_obj.rds"))
obj_dp74 <- readRDS(paste0(data_path, "DP74-B_obj.rds"))
obj_dp75 <- readRDS(paste0(data_path, "DP75-B_obj.rds"))
obj_dp264 <- readRDS(paste0(data_path, "DP264-B_obj.rds"))
obj_list <- list("DP1-A"=obj_p5, "DP1-B" = obj_dp1, "DP74-B" = obj_dp74, "DP75-B" = obj_dp75, "DP264-B" = obj_dp264)
sample_names_fig <- c("DP1-A", "DP1-B", "DP74-B", "DP75-B", "DP264-B")
samples <- names(obj_list)

# Use sample-specific cluster labels for aged cells and the two exclusion groups.
aged_cluster <- list("DP1-A"=2, "DP1-B"=0, "DP74-B"=1, "DP75-B"=c(0, 7, 6), "DP264-B"=2)
artifact_cluster <- list("DP1-A"=5, "DP1-B"=6, "DP74-B"=7, "DP75-B"=8, "DP264-B"=6)
lowmito_cluster <- list("DP1-A"=6, "DP1-B"=7, "DP74-B"=8, "DP75-B"=c(9, 10), "DP264-B"=7)
msig_h <- msigdbr(species = "Homo sapiens", category = "H")
focused_protein_list <- list()
result_list <- list()
marker_posi_strict <- list()
marker_nega_strict <- list()
res_cl_aged_used_list <- list()
tab_phase_list <- list()
tab_aged_list <- list()
res_cl_list <- list()
aged_gsea_list <- list()
for(i in 1:length(obj_list)){
    sample_name <- samples[i]
    tmp_aged_cluster <- as.character(aged_cluster[[sample_name]])
    tmp_artifact_cluster <- as.character(artifact_cluster[[sample_name]])
    tmp_lowmito_cluster <- as.character(lowmito_cluster[[sample_name]])
    obj <- obj_list[[i]]
    obj$Cell.Cycle <- pmax(obj$S.Score, obj$G2M.Score)

    # Match CLR-normalized antibody counts to the protein names for each batch.
    if(sample_name == "DP1-A"){
        protein_names <- read.csv("./mac0706/citeseq_marker_names/protein_names.csv", header=TRUE, stringsAsFactors=FALSE, row.names=1)
        prot_mean_var <- read.csv("./citeseq_dp1_protvars0826/prot_mean_variance.csv", row.names = 1)
        u_A <- rownames(prot_mean_var)[prot_mean_var$Mean >= 2 | prot_mean_var$Variance >= 0.1]
        DefaultAssay(obj) <- "ADT"
        obj <- NormalizeData(obj, normalization.method = "CLR", margin = 2, verbose = FALSE)
        prot_norm <- t(obj[["ADT"]]@data)
        stopifnot(all(rownames(protein_names) == colnames(prot_norm)))
        prot_norm2 <- prot_norm
        new_names <- protein_names[colnames(prot_norm2), "x_name"]
        colnames(prot_norm2) <- new_names
    } else {
        protein_names <- read.csv("./mac0706/citeseq_sekison0430_dev/protein_names_new.csv", header=TRUE, stringsAsFactors=FALSE, row.names=1)
        prot_mean_var <- read.csv("./citeseq_sekison_int0826/prot_mean_variance.csv", row.names = 1)
        u_B <- rownames(prot_mean_var)[prot_mean_var$Mean >= 2 | prot_mean_var$Variance >= 0.1]
        DefaultAssay(obj) <- "ADT"
        obj <- NormalizeData(obj, normalization.method = "CLR", margin = 2, verbose = FALSE)
        prot_norm <- t(obj[["ADT"]]@data)
        stopifnot(all(rownames(protein_names) == colnames(prot_norm)))
        prot_norm2 <- prot_norm
        new_names <- protein_names[colnames(prot_norm2), "x_name"]
        colnames(prot_norm2) <- new_names
    }

    # Exclude artifact clusters and clusters with low mitochondrial RNA fractions.
    meta <- obj@meta.data
    remove_clusters <- as.character(c(tmp_artifact_cluster, tmp_lowmito_cluster))
    cells_use <- rownames(meta)[!(as.character(meta$seurat_clusters) %in% remove_clusters)]
    obj_main <- subset(obj, cells = cells_use)

    # Compare RNA expression in aged clusters with the remaining clusters.
    Idents(obj_main) <- "seurat_clusters"
    other_clusters <- setdiff(unique(obj_main$seurat_clusters), c(tmp_aged_cluster, tmp_artifact_cluster, tmp_lowmito_cluster))
    res_cl <- FoldChange(obj_main, ident.1=tmp_aged_cluster, ident.2=other_clusters, assay="RNA", slot="data", fc.name="avg_log2FC")
    res_cl$gene <- rownames(res_cl)
    res_cl_list[[sample_name]] <- res_cl
    write.csv(res_cl, file = paste0(out_path, paste0(sample_name,"markers_agedcluster.csv")))
    res_cl2  <- res_cl[ (res_cl$pct.1 > 0.01 | res_cl$pct.2 > 0.01) & is.finite(res_cl$avg_log2FC) & !is.na(res_cl$avg_log2FC), , drop = FALSE]
    print(dim(res_cl2))
    # Rank genes by log2 fold change for Hallmark GSEA.
    set.seed(1234)
    gene_ranks <- res_cl2$avg_log2FC
    names(gene_ranks) <- rownames(res_cl2)
    gene_ranks <- sort(gene_ranks, decreasing = TRUE)
    gsea_h <- GSEA(geneList = gene_ranks, TERM2GENE = msig_h[, c("gs_name", "gene_symbol")], pvalueCutoff = 0.05,  nPermSimple = 10000)
    out_csv <- paste0(out_path, sample_name, "_agedcluster_gsea_hallmark.csv")
    write.csv(as.data.frame(gsea_h@result), file = out_csv, row.names = FALSE)
    df <- gsea_h@result
    aged_gsea_list[[sample_name]] <- df
    if(nrow(df) > 0){
        tops <- min(10, nrow(df))
        df_top10 <- df[order(abs(df$NES), decreasing=TRUE)[1:tops], ]
        df_top10 <- df_top10[order(df_top10$NES, decreasing=FALSE), ]
        df_top10$Description <- factor(df_top10$Description, levels = df_top10$Description)
        df_top10$Description <- gsub("^HALLMARK_", "", df_top10$Description)
        png(paste0(out_path, sample_name, "_agedcluster_gsea_top10_bar_NES.png"), width=1400, height=900)
        par(mar=c(10,55,10,2), mgp=c(5,2.2,0), tck=-0.02)
        bp <- barplot(df_top10$NES, horiz=TRUE, names.arg=df_top10$Description, las=1, xlab="", cex.axis=3.5, cex.names=3.0)
        mtext(paste0("Cluster ", tmp_aged_cluster), side=3, line=3.5, cex=5, font=2)
        mtext("NES", side=1, line=6.5, cex=4)
        dev.off()
    }else{
        write.csv(df, file = paste0(out_path, sample_name, "_NO_significant_results.csv"), row.names = FALSE)
    }

    # Retain protein markers that pass the batch-specific mean or variance filter.
    DefaultAssay(obj_main) <- "ADT"
    res_cl_aged <- FindMarkers(obj_main, ident.1 = tmp_aged_cluster, ident.2 = other_clusters, assay = "ADT", slot = "data", min.pct = 0, logfc.threshold = 0)
    used_protein_names <- rownames(prot_mean_var)[prot_mean_var$Mean >= 2 | prot_mean_var$Variance >= 0.1]
    used_protein_id <- rownames(protein_names)[protein_names[, "x_name"] %in% used_protein_names]
    res_cl_aged_used <- res_cl_aged[rownames(res_cl_aged) %in% used_protein_id, , drop = FALSE]
    rownames(res_cl_aged_used) <- protein_names[rownames(res_cl_aged_used), "x_name"]
    res_cl_aged_used_list[[sample_name]] <- res_cl_aged_used
    write.csv(res_cl_aged_used, file=paste0(out_path, sample_name, "_prot_agedcluster.csv"))

    # Model each protein by aged cluster membership and cell cycle phase (G1 versus other phases).
    res <- data.frame(Protein=used_protein_names, Cls.P=NA, Cls.Effects=NA, Cycle.P=NA, Cycle.Effects=NA, stringsAsFactors=FALSE)
    prot_norm_main <- prot_norm2[colnames(obj_main), used_protein_names]
    meta_main <- obj_main@meta.data[rownames(prot_norm_main), , drop = FALSE]
    cluster_labels <- meta_main$seurat_clusters
    cycle <- ifelse(meta_main$Phase == "G1", 0, 1)
    for(j in seq_along(used_protein_names)){
        tmp_prot <- used_protein_names[j]
        y <- prot_norm_main[, tmp_prot]
        cluster <- ifelse(cluster_labels %in% tmp_aged_cluster, 1, 0)
        df <- data.frame(y=y, cycle=cycle, cluster=cluster)
        fit <- lm(y ~ cluster + cycle, data=df)
        sm <- summary(fit)
        res$Cls.P[j] <- sm$coefficients["cluster","Pr(>|t|)"]
        res$Cls.Effects[j] <- sm$coefficients["cluster","Estimate"]
        res$Cycle.P[j] <- sm$coefficients["cycle","Pr(>|t|)"]
        res$Cycle.Effects[j] <- sm$coefficients["cycle","Estimate"]
    }
    write.csv(res, file=paste0(out_path, sample_name, "_aged_prot_marker_ccregression.csv"))
    Cls.P.adj <- p.adjust(res$Cls.P, method = "bonferroni")
    Cycle.P.adj <- p.adjust(res$Cycle.P, method = "bonferroni")
    rownames(res) <- res$Protein
    result_list[[sample_name]] <- res

    # Require significant effects in the same direction in both protein analyses.
    marker_positive1 <- rownames(res_cl_aged_used)[which(res_cl_aged_used$p_val_adj < 0.05 & res_cl_aged_used$avg_log2FC > 0.1)]
    marker_positive2 <- res$Protein[which(Cls.P.adj < 0.05 & res$Cls.Effects > 0)]
    marker_posi_strict[[sample_name]] <- intersect(marker_positive1, marker_positive2)
    marker_negative1 <- rownames(res_cl_aged_used)[which(res_cl_aged_used$p_val_adj < 0.05 & res_cl_aged_used$avg_log2FC < -0.1)]
    marker_negative2 <- res$Protein[which(Cls.P.adj < 0.05 & res$Cls.Effects < 0)]
    marker_nega_strict[[sample_name]] <- intersect(marker_negative1, marker_negative2)

    # Average each protein by aged cluster status and separately by cell cycle phase.
    DefaultAssay(obj_main) <- "ADT"
    obj_main$aged_cluster <- ifelse(obj_main$seurat_clusters %in% tmp_aged_cluster, "Aged", "Others")
    used_protein_id2 <-  rownames(protein_names)
    tab_aged <- data.frame()
    tab_phase <- data.frame()
    for(feat in used_protein_id2){
        tmp_name <- protein_names[feat, "x_name"]

        dat_feat <- FetchData(obj_main, vars=c(feat, "aged_cluster", "Phase"), layer="data")
        colnames(dat_feat)[1] <- "value"

        tmp_aged <- aggregate(value ~ aged_cluster, data=dat_feat, FUN=mean)
        tmp_aged$protein <- tmp_name
        tmp_aged$sample <- sample_names_fig[i]
        tab_aged <- rbind(tab_aged, tmp_aged)

        tmp_phase <- aggregate(value ~ Phase, data=dat_feat, FUN=mean)
        tmp_phase$protein <- tmp_name
        tmp_phase$sample <- sample_names_fig[i]
        tab_phase <- rbind(tab_phase, tmp_phase)
    }
    tab_phase_list[[sample_name]] <- tab_phase
    tab_aged_list[[sample_name]] <- tab_aged

    # Recluster the retained cells using RNA and export the UMAP with the original aged cell labels.
    obj_main_re <- obj_main
    DefaultAssay(obj_main_re) <- "RNA"
    obj_main_re <- NormalizeData(obj_main_re, normalization.method = "LogNormalize", scale.factor = 10000)
    obj_main_re <- FindVariableFeatures(obj_main_re, selection.method = "vst", nfeatures = 2000)
    s.genes   <- cc.genes.updated.2019$s.genes
    g2m.genes <- cc.genes.updated.2019$g2m.genes
    s.genes.use   <- intersect(s.genes, rownames(obj_main_re))
    g2m.genes.use <- intersect(g2m.genes, rownames(obj_main_re))
    obj_main_re <- ScaleData(obj_main_re, features = VariableFeatures(obj_main_re))
    obj_main_re <- RunPCA(obj_main_re, features = VariableFeatures(obj_main_re), npcs = 50, verbose = FALSE)
    obj_main_re <- FindNeighbors(obj_main_re, dims = 1:50)
    tmp_resolution <- 0.4
    obj_main_re <- FindClusters(obj_main_re, resolution = tmp_resolution)
    obj_main_re <- RunUMAP(obj_main_re, dims = 1:50)
    saveRDS(obj_main_re, file = paste0(out_path, sample_name, "_obj_main_re.rds"))
    obj_main_re$aged_cluster <- as.factor(obj_main_re$aged_cluster)
    umap <- Embeddings(obj_main_re, reduction = "umap")
    write.csv(umap, file = file.path(out_path, paste0(sample_name, "_umap_sub.csv")), quote = FALSE)
    clu <- data.frame(seurat_clusters = as.character(obj_main_re$aged_cluster))
    rownames(clu) <- colnames(obj_main_re)
    write.csv(clu, file = file.path(out_path, paste0(sample_name, "_clusters_sub.csv")), quote = FALSE)
}

write.xlsx(res_cl_list, file=paste0(out_path, "res_cl_list.xlsx"), rowNames=TRUE)
write.xlsx(aged_gsea_list, file=paste0(out_path, "aged_gsea_list.xlsx"), rowNames=TRUE)
write.xlsx(res_cl_aged_used_list, file=paste0(out_path, "res_cl_protein.xlsx"), rowNames=TRUE)
write.xlsx(result_list, file=paste0(out_path, "result_cc.xlsx"), rowNames=TRUE)

# Keep markers with consistent direction across all five samples.
all_posi_s_prot <- Reduce(intersect, marker_posi_strict)
all_nega_s_prot <- Reduce(intersect, marker_nega_strict)
write.table(all_posi_s_prot, file=paste0(out_path, "all_posi_s_prot.txt"), row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(all_nega_s_prot, file=paste0(out_path, "all_nega_s_prot.txt"), row.names=FALSE, col.names=FALSE, quote=FALSE)

for(i in 1:length(samples)){
    sample_name <- samples[i]

    # Label shared markers on each sample's volcano plot.
    res_cl_aged_used <- res_cl_aged_used_list[[sample_name]]
    vol <- res_cl_aged_used
    vol$marker <- rownames(vol)
    padj <- vol$p_val_adj
    padj[padj == 0] <- .Machine$double.xmin
    vol$p_val_adj <- padj
    vol$neglog10_padj <- -log10(vol$p_val_adj)
    vol$sig <- "NS"
    posi_idx <- vol$p_val_adj < 0.05 & vol$avg_log2FC > 0
    nega_idx <- vol$p_val_adj < 0.05 & vol$avg_log2FC < 0
    vol$sig[posi_idx] <- "Up"
    vol$sig[nega_idx] <- "Down"
    vol$sig <- factor(vol$sig, levels=c("Down", "NS", "Up"))

    xmin <- min(c(vol$avg_log2FC, 0), na.rm=TRUE)
    xmax <- max(c(vol$avg_log2FC, 0), na.rm=TRUE)
    xmargin <- (xmax - xmin) * 0.1
    if(!is.finite(xmargin) || xmargin == 0) xmargin <- 1

    p <- ggplot(vol, aes(x=avg_log2FC, y=neglog10_padj, color=sig)) +
        geom_point(size=4, alpha=1) +
        xlim(xmin - xmargin, xmax + xmargin) +
        ylim(0, max(vol$neglog10_padj, na.rm=TRUE) * 1.2) +
        geom_text_repel(data=vol[rownames(vol) %in% c(all_posi_s_prot, all_nega_s_prot), ], aes(label=marker), color="black", size=6, box.padding=0.5, point.padding=0.3, max.overlaps=Inf, min.segment.length=0) +
        scale_color_manual(values=c("Down"="blue", "NS"="grey70", "Up"="red")) +
        geom_vline(xintercept=0, linetype="dashed", color="black", linewidth=1.2) +
        geom_hline(yintercept=-log10(0.05), linetype="dashed", color="black", linewidth=1.2) +
        labs(x="avg_log2FC", y="-log10 adjusted P value", color=NULL, title=sample_names_fig[i]) +
        theme(
            axis.text.x=element_text(size=28, margin=margin(t=10)),
            axis.text.y=element_text(size=28, margin=margin(r=10)),
            axis.title.x=element_text(size=28, margin=margin(t=15)),
            axis.title.y=element_text(size=28, margin=margin(r=15)),
            plot.title=element_text(size=28, hjust=0.5, margin=margin(b=20)),
            plot.margin=margin(t=30, r=30, b=30, l=30),
            legend.text=element_text(size=16),
            legend.title=element_text(size=18),
            legend.position="none"
        )
    ggsave(filename=paste0(out_path, sample_name, "_volcano_res_cl_aged_used.png"), plot=p, width=7, height=6, dpi=300)

    # Compare the cluster and cell cycle coefficients for each protein.
    res <- result_list[[sample_name]]
    Cls.P.adj <- p.adjust(res$Cls.P, method="bonferroni")
    Cycle.P.adj <- p.adjust(res$Cycle.P, method="bonferroni")
    cls_sig <- Cls.P.adj < 0.05
    cc_sig <- Cycle.P.adj < 0.05
    res$col <- "black"
    res$col[cls_sig & !cc_sig] <- "red"
    res$col[!cls_sig & cc_sig] <- "blue"
    res$col[cls_sig & cc_sig] <- "purple"
    res$label <- ifelse(res$Protein %in% c(all_posi_s_prot, all_nega_s_prot), res$Protein, NA)

    xmax <- max(abs(res$Cls.Effects), na.rm=TRUE) * 1.3
    ymax <- max(abs(res$Cycle.Effects), na.rm=TRUE) * 1.3
    if(!is.finite(xmax) || xmax == 0) xmax <- 1
    if(!is.finite(ymax) || ymax == 0) ymax <- 1

    p <- ggplot(res, aes(x=Cls.Effects, y=Cycle.Effects)) +
        geom_point(aes(color=col), size=8) +
        scale_color_identity() +
        geom_hline(yintercept=0, linetype="dashed", color="grey50", linewidth=1.2) +
        geom_vline(xintercept=0, linetype="dashed", color="grey50", linewidth=1.2) +
        geom_text_repel(data=res[res$Protein %in% c(all_posi_s_prot, all_nega_s_prot), ], aes(label=Protein), color="black", size=6, box.padding=0.5, point.padding=0.3, max.overlaps=Inf, min.segment.length=0) +
        xlim(-xmax, xmax) +
        ylim(-ymax, ymax) +
        labs(x="Aged Cluster Effects", y="Cell Cycle Effects", title=sample_names_fig[i]) +
        theme_classic() +
        theme(
            axis.text.x=element_text(size=28, margin=margin(t=10)),
            axis.text.y=element_text(size=28, margin=margin(r=10)),
            axis.title.x=element_text(size=28, margin=margin(t=15)),
            axis.title.y=element_text(size=28, margin=margin(r=15)),
            plot.title=element_text(size=32, face="bold", hjust=0.5, margin=margin(b=20)),
            plot.margin=margin(t=30, r=30, b=30, l=30)
        )
    ggsave(filename=paste0(out_path, sample_name, "_aged_cellcycle_effects.png"), plot=p, width=8, height=8, dpi=120)
}

# Correlate protein effects across samples using proteins common to all five.
common_all <- Reduce(intersect, lapply(result_list, rownames))
cls_eff_mat <- sapply(result_list, function(x) x[common_all, "Cls.Effects"])
cycle_eff_mat <- sapply(result_list, function(x) x[common_all, "Cycle.Effects"])
colnames(cls_eff_mat) <- colnames(cycle_eff_mat) <- c("DP1-A", "DP1-B", "DP74-B", "DP75-B", "DP264-B")
cls_cor <- cor(cls_eff_mat, use = "pairwise.complete.obs")
cycle_cor <- cor(cycle_eff_mat, use = "pairwise.complete.obs")
cls_num <- matrix(sprintf("%.2f", cls_cor), nrow = nrow(cls_cor))
rownames(cls_num) <- rownames(cls_cor)
colnames(cls_num) <- colnames(cls_cor)
cycle_num <- matrix(sprintf("%.2f", cycle_cor), nrow = nrow(cycle_cor))
rownames(cycle_num) <- rownames(cycle_cor)
colnames(cycle_num) <- colnames(cycle_cor)

png(paste0(out_path, "cls_effects_correlation_heatmap.png"), width = 3600, height = 3300, res = 300)
pheatmap(
    cls_cor,
    display_numbers = cls_num,
    number_color = "black",
    fontsize_number = 34,
    fontsize = 36,
    fontsize_row = 36,
    fontsize_col = 36,
    main = "",
    border_color = NA,
    cellwidth = 90,
    cellheight = 90,
    cluster_rows = FALSE,
    cluster_cols = FALSE
)
dev.off()

png(paste0(out_path, "cycle_effects_correlation_heatmap.png"), width = 3600, height = 3300, res = 300)
pheatmap(
    cycle_cor,
    display_numbers = cycle_num,
    number_color = "black",
    fontsize_number = 34,
    fontsize = 36,
    fontsize_row = 36,
    fontsize_col = 36,
    main = "",
    border_color = NA,
    cellwidth = 90,
    cellheight = 90,
    cluster_rows = FALSE,
    cluster_cols = FALSE
)
dev.off()

# Compare the sets of proteins retained in each batch.
venn_list <- list(Dataset_A = u_A, Dataset_B = u_B)
png(paste0(out_path, "venn_used_proteins_publication.png"), width = 2400, height = 2400, res = 300)
grid.newpage()
draw.pairwise.venn(
    area1 = length(venn_list$Dataset_A),
    area2 = length(venn_list$Dataset_B),
    cross.area = length(intersect(venn_list$Dataset_A, venn_list$Dataset_B)),
    category = c("Dataset A", "Dataset B"),
    fill = c("pink", "lightblue"),
    alpha = c(0.6, 0.6),
    lwd = 3,
    col = c("black", "black"),
    cex = 3.5,
    fontface = "bold",
    cat.cex = 3.5,
    cat.fontface = "bold",
    cat.pos = c(-20, 20),
    cat.dist = c(0.06, 0.06),
    margin = 0.12
)
dev.off()

# Plot mean protein levels by aged cluster status.
df <- do.call(rbind, tab_aged_list)
df$aged_cluster <- factor(df$aged_cluster, levels=c("Others", "Aged"))
df$sample <- factor(df$sample)
common_target <- intersect(u_A, u_B)
for(prot in common_target){

    df_sub <- df[df$protein == prot, ]

    p <- ggplot(df_sub, aes(x=aged_cluster, y=value, group=sample)) +
        geom_line(aes(linetype=sample), linewidth=1.2, color="black") +
        geom_point(aes(shape=sample), size=5, color="black") +
        labs(x=NULL, y="", title=prot, linetype="Donor", shape="Donor") +
        theme(
            axis.text.x=element_text(size=28, margin=margin(t=10)),
            axis.text.y=element_text(size=28, margin=margin(r=10)),
            axis.title.x=element_text(size=28, margin=margin(t=15)),
            axis.title.y=element_text(size=28, margin=margin(r=15)),
            plot.title=element_text(size=28, hjust=0.5, margin=margin(b=20)),
            plot.margin=margin(t=30, r=30, b=30, l=30),
            legend.text=element_text(size=16),
            legend.title=element_text(size=18)
        )

    ggsave(filename=paste0(out_path, "aged_vs_others_", prot, ".png"), plot=p, width=7, height=6, dpi=300)
}

# Plot mean protein levels by cell cycle phase.
df <- do.call(rbind, tab_phase_list)
df$Phase <- factor(df$Phase, levels=c("G1", "S", "G2M"))
df$sample <- factor(df$sample)
for(prot in common_target){

    df_sub <- df[df$protein == prot, ]

    p <- ggplot(df_sub, aes(x=Phase, y=value, group=sample)) +
        geom_line(aes(linetype=sample), linewidth=1.2, color="black") +
        geom_point(aes(shape=sample), size=5, color="black") +
        labs(x=NULL, y="", title=prot, linetype="Donor", shape="Donor") +
        theme(
            axis.text.x=element_text(size=28, margin=margin(t=10)),
            axis.text.y=element_text(size=28, margin=margin(r=10)),
            axis.title.x=element_text(size=28, margin=margin(t=15)),
            axis.title.y=element_text(size=28, margin=margin(r=15)),
            plot.title=element_text(size=28, hjust=0.5, margin=margin(b=20)),
            plot.margin=margin(t=30, r=30, b=30, l=30),
            legend.text=element_text(size=16),
            legend.title=element_text(size=18)
        )

    ggsave(filename=paste0(out_path, "phase_", prot, ".png"), plot=p, width=7, height=6, dpi=300)
}

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

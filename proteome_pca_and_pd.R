# Analyze proteome changes across passages and cumulative population doublings (PD).
out_path <- "./proteome_pca_and_pd/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(openxlsx)
library(ggplot2)
library(clusterProfiler)
library(msigdbr)
library(limma)
library(ggrepel)
library(pheatmap)

line_colors <- c("DP1"="#D55E00", "DP11"="#777777", "DP27"="#111111", "DP31"="#009E73", "DP74"="#B79F00", "DP264"="#0072B2", "DP296"="#CC79A7")
line_shapes <- c("DP1"=16, "DP11"=17, "DP27"=15, "DP31"=18, "DP74"=8, "DP264"=3, "DP296"=7)

plot_theme <- theme_classic(base_size=7) + theme(axis.title=element_text(size=6.5), axis.text=element_text(size=6), plot.title=element_text(size=7.5, face="bold", hjust=0.5), axis.line=element_line(linewidth=0.20), axis.ticks=element_line(linewidth=0.18), axis.ticks.length=grid::unit(0.7, "mm"), plot.margin=margin(1, 1, 1, 1, "mm"), legend.position="none")
save_plot <- function(p, name, width, height) {
    ggsave(file.path(out_path, paste0(name, ".png")), p, width=width, height=height, units="mm", dpi=1000, bg="white", device=ragg::agg_png)
}

Sys.setenv(R_USER_CACHE_DIR=file.path(out_path, "cache"))
msig_h <- msigdbr(species="Homo sapiens", collection="H")
writeLines(paste("MSigDB version:", paste(unique(msig_h$db_version), collapse=", ")), file.path(out_path, "Hallmark_version.txt"))

# Keep proteins with finite, positive log-transformed intensities in all samples.
dat <- read.xlsx("./shizui_data_win/KK3705/KK3705_解析結果.xlsx", sheet=1)
prot_annot <- dat[,1:10]
rownames(prot_annot) <- dat$Master.accession.number
stopifnot(all(prot_annot$Species == "Homo sapiens"))
mat <- log1p(as.matrix(dat[,11:59]))
rownames(mat) <- dat$Master.accession.number
mat <- mat[rowSums(!is.finite(mat) | mat <= 0) == 0, , drop=FALSE]
means <- apply(mat, 1, mean)
png(paste0(out_path, "mean_hist_raw.png"), width=2200, height=1400, res=120)
par(mar=c(5,5,4,2), mgp=c(3,1,0), tck=-0.02)
hist(means, breaks=50, main="Mean of log1p-transformed protein intensities", xlab="Mean", ylab="Frequency")
dev.off()
donor <- sapply(colnames(mat), function(chr) strsplit(chr, "_")[[1]][2])
passage <- as.integer(sub("^P", "", sapply(colnames(mat), function(chr) strsplit(chr, "_")[[1]][3])))
batch <- sapply(colnames(mat), function(chr) strsplit(chr, "-")[[1]][1])

# Fit a separate PCA for each cell line.
unq_donor <- c("DP31", "DP74", "DP264", "DP296")
stopifnot(setequal(unique(donor), unq_donor))
pca_scores <- list()
pc1_rot_mat <- matrix(NA, nrow=nrow(mat), ncol=length(unq_donor))
rownames(pc1_rot_mat) <- rownames(mat)
colnames(pc1_rot_mat) <- unq_donor
pc2_rot_mat <- matrix(NA, nrow=nrow(mat), ncol=length(unq_donor))
rownames(pc2_rot_mat) <- rownames(mat)
colnames(pc2_rot_mat) <- unq_donor
for(i in seq_along(unq_donor)){
    tmp_donor <- unq_donor[i]
    mat_sub <- mat[,donor == tmp_donor]
    passage_sub <- passage[donor == tmp_donor]
    ord <- order(passage_sub)
    mat_sub_sort <- mat_sub[,ord]
    passage_sub_sort <- passage_sub[ord]
    mat_sub_sort <- mat_sub_sort[rowSums(is.na(mat_sub_sort)) == 0,]
    passage_num <- passage_sub_sort
    pca <- prcomp(t(mat_sub_sort))
    # Orient PC1 so that its rank correlation with passage is nonnegative.
    if(cor(pca$x[, 1], passage_num, method="spearman") < 0){
        pca$x[, 1] <- -pca$x[, 1]
        pca$rotation[, 1] <- -pca$rotation[, 1]
    }
    # Check the passage-based batch assignments against the sample identifiers.
    batch_sub <- ifelse(seq_along(passage_num) <= 4, "Batch 1", "Batch 2")
    stopifnot(all(batch[donor == tmp_donor][ord] == ifelse(batch_sub == "Batch 1", "KK3626", "KK3705")))
    pca_scores[[tmp_donor]] <- data.frame(sample=colnames(mat_sub_sort), line=tmp_donor, passage=passage_num, batch=batch_sub, pca$x[, 1:4])
    pc1_rot_mat[,tmp_donor] <- pca$rotation[,1]
    pc2_rot_mat[,tmp_donor] <- pca$rotation[,2]
    # Use PC1 and PC2 loadings to rank genes for Hallmark GSEA.
    n_pc_gsea <- min(2, ncol(pca$rotation))

    for(pc in seq_len(n_pc_gsea)){
        set.seed(1234)
        gene_ranks <- pca$rotation[,pc]
        names(gene_ranks) <- prot_annot[rownames(pca$rotation), "Master.Gene.Symbol"]
        gene_ranks <- gene_ranks[is.finite(gene_ranks)]
        gene_ranks <- gene_ranks[!is.na(names(gene_ranks)) & names(gene_ranks) != ""]

        gene_ranks_tmp <- tapply(gene_ranks, names(gene_ranks), function(x) x[which.max(abs(x))])
        gene_ranks <- as.numeric(gene_ranks_tmp)
        names(gene_ranks) <- names(gene_ranks_tmp)
        gene_ranks <- sort(gene_ranks, decreasing=TRUE)

        gsea_h <- GSEA(geneList=gene_ranks, TERM2GENE=msig_h[,c("gs_name", "gene_symbol")], pvalueCutoff=1, pAdjustMethod="BH", nPermSimple=10000, seed=TRUE, verbose=FALSE)
        df_gsea <- as.data.frame(gsea_h@result)

        out_csv <- paste0(out_path, tmp_donor, "_PC", pc, "_rotation_gsea_hallmark.csv")
        write.csv(df_gsea, file=out_csv, row.names=FALSE)

        # Plot only pathways with BH-adjusted P values below 0.05.
        df_gsea <- df_gsea[which(df_gsea$p.adjust < 0.05), , drop=FALSE]
        if(nrow(df_gsea) > 0){
            tops <- min(10, nrow(df_gsea))
            df_top10 <- df_gsea[order(abs(df_gsea$NES), decreasing=TRUE)[seq_len(tops)],,drop=FALSE]
            df_top10 <- df_top10[order(df_top10$NES, decreasing=FALSE),,drop=FALSE]
            df_top10$Description <- gsub("^HALLMARK_", "", df_top10$Description)

            png(paste0(out_path, tmp_donor, "_PC", pc, "_rotation_gsea_top10_bar_NES.png"), width=2200, height=1400, res=120)
            par(mar=c(12,60,12,4), mgp=c(6,2.5,0), tck=-0.02)
            barplot(df_top10$NES, horiz=TRUE, names.arg=df_top10$Description, las=1, xlab="", cex.axis=4, cex.names=2.8)
            mtext(paste0(tmp_donor, " PC", pc), side=3, line=4, cex=4.5, font=2)
            mtext("NES", side=1, line=7, cex=4)
            dev.off()
        }else{
            write.csv(df_gsea, file=paste0(out_path, tmp_donor, "_PC", pc, "_NO_significant_results.csv"), row.names=FALSE)
        }
    }

    passage_name <- paste0("P", passage_num)
    passage_label <- ifelse(seq_along(passage_num) %in% c(1, length(passage_num)), passage_name, "")
    sample_shape <- ifelse(batch_sub == "Batch 1", 17, 16)
    df <- data.frame(sample=passage_label, passage=passage_num, shape=sample_shape, PC1=pca$x[,1], PC2=pca$x[,2])

    p <- ggplot(df, aes(x=PC1, y=PC2)) +
      geom_path(linewidth=0.22, color="#929292") +
      geom_point(aes(color=passage, shape=shape), size=1.25) +
      geom_text_repel(aes(label=sample), size=2.15, seed=42, max.overlaps=Inf, min.segment.length=0, segment.size=0.15, box.padding=0.10) +
      scale_color_viridis_c(option="D", limits=c(4, 21), end=0.9) + scale_shape_identity() +
      scale_x_continuous(breaks=scales::breaks_pretty(n=3), expand=expansion(mult=0.18)) +
      scale_y_continuous(breaks=scales::breaks_pretty(n=3), expand=expansion(mult=0.22)) +
      xlab(paste0("PC1 (", round(100 * summary(pca)$importance[2,1], 1), "%)")) +
      ylab(paste0("PC2 (", round(100 * summary(pca)$importance[2,2], 1), "%)")) +
      labs(title=tmp_donor) +
      plot_theme

    save_plot(p, paste0(tmp_donor, "_PC1_PC2"), 40, 30.5)

    df <- data.frame(sample=passage_label, passage=passage_num, shape=sample_shape, PC3=pca$x[,3], PC4=pca$x[,4])

    p <- ggplot(df, aes(x=PC3, y=PC4)) +
      geom_path(linewidth=0.22, color="#929292") +
      geom_point(aes(color=passage, shape=shape), size=1.25) +
      geom_text_repel(aes(label=sample), size=2.15, seed=42, max.overlaps=Inf, min.segment.length=0, segment.size=0.15, box.padding=0.10) +
      scale_color_viridis_c(option="D", limits=c(4, 21), end=0.9) + scale_shape_identity() +
      scale_x_continuous(breaks=scales::breaks_pretty(n=3), expand=expansion(mult=0.18)) +
      scale_y_continuous(breaks=scales::breaks_pretty(n=3), expand=expansion(mult=0.22)) +
      xlab(paste0("PC3 (", round(100 * summary(pca)$importance[2,3], 1), "%)")) +
      ylab(paste0("PC4 (", round(100 * summary(pca)$importance[2,4], 1), "%)")) +
      labs(title=tmp_donor) +
      plot_theme

    save_plot(p, paste0(tmp_donor, "_PC3_PC4"), 40, 30.5)
}

write.csv(do.call(rbind, pca_scores), file.path(out_path, "PCA_scores.csv"), row.names=FALSE)

p_batch <- ggplot(data.frame(batch=factor(c("Batch 1", "Batch 2"), levels=c("Batch 1", "Batch 2"))), aes(x=1, y=1, shape=batch)) +
    geom_point(size=1.5) +
    scale_shape_manual(values=c("Batch 1"=17, "Batch 2"=16), name="Batch") +
    theme_void(base_size=6) +
    theme(legend.position="bottom", legend.title=element_text(size=7, face="bold"), legend.text=element_text(size=6))
save_plot(cowplot::get_legend(p_batch), "Batch_key", 50, 12)

# Correlate protein loadings between cell lines for each component.
cor_mat_pc1 <- cor(pc1_rot_mat, use="pairwise.complete.obs")
cor_mat_pc2 <- cor(pc2_rot_mat, use="pairwise.complete.obs")
for(pc in 1:2){
    cor_mat <- get(paste0("cor_mat_pc", pc))
    # Save signed correlations and plot their absolute values.
    write.csv(cor_mat, file.path(out_path, paste0("PC", pc, "_rotation_correlation.csv")))
    p <- pheatmap(abs(cor_mat), cluster_rows=FALSE, cluster_cols=FALSE, display_numbers=TRUE, number_format="%.2f", number_color=ifelse(abs(cor_mat) > 0.75, "white", "#111111"), fontsize=6, fontsize_number=6, cellwidth=4.55 * 72 / 25.4, cellheight=4.55 * 72 / 25.4, angle_col="45", color=colorRampPalette(c("white", "#34699A"))(100), breaks=seq(0, 1, length.out=101), border_color="white", legend_breaks=c(0, 0.5, 1), main=paste0("PC", pc, " |Pearson r|"), silent=TRUE)
    save_plot(p$gtable, paste0("PC", pc, "_heatmap"), 60, 50)
}

p_bar <- ggplot(data.frame(x = 1:2, passage = c(4, 21)), aes(x, x, color = passage)) +
    geom_point() +
    scale_color_viridis_c(name = "Passage", option = "D", limits = c(4, 21), breaks = c(4, 21), end = 0.9) +
    guides(color = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = grid::unit(30, "mm"), barheight = grid::unit(2.5, "mm"))) +
    theme_void(base_size = 6) +
    theme(legend.position = "bottom", legend.title = element_text(size = 7, face = "bold"), legend.text = element_text(size = 6), legend.margin = margin(0, 0, 0, 0))

scale_bar <- cowplot::get_legend(p_bar)
ggsave(file.path(out_path, "Passage_scale_bar.png"), scale_bar, width = 40, height = 15, units = "mm", dpi = 1000, bg = "white", device = ragg::agg_png)

# Match cumulative PD by cell line and passage.
cpd_path <- "./CPD_7l_1026/"
cpd <- do.call(rbind, lapply(unique(donor), function(id) read.csv(file.path(cpd_path, paste0(id, "_cumulative_PD.csv")))))
cpd_key <- paste(cpd$line, cpd$passage, sep="_")
stopifnot(!anyDuplicated(cpd_key))
cumulative_PD <- cpd$cumulative_PD[match(paste(donor, passage, sep="_"), cpd_key)]
stopifnot(all(is.finite(cumulative_PD)))

# Test the association of protein abundance with cumulative PD, adjusting for donor and batch.
meta <- data.frame(donor=factor(donor, levels=unq_donor), passage=passage, cumulative_PD=cumulative_PD, batch=factor(batch))
rownames(meta) <- colnames(mat)
design <- model.matrix(~ donor + cumulative_PD + batch, data=meta)
stopifnot(qr(design)$rank == ncol(design))
fit <- lmFit(mat, design)
fit <- eBayes(fit)
res_PD <- topTable(fit, coef="cumulative_PD", number=Inf, adjust.method="BH", sort.by="P")
res_PD$Master.accession.number <- rownames(res_PD)
res_PD$Master.Gene.Symbol <- prot_annot[rownames(res_PD), "Master.Gene.Symbol"]
res_PD$Master.protein.name <- prot_annot[rownames(res_PD), "Master.protein.name"]
res_PD <- res_PD[,c("Master.accession.number", "Master.Gene.Symbol", "Master.protein.name", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
write.csv(res_PD, file=paste0(out_path, "cumulative_PD_associated_proteins_limma.csv"), row.names=FALSE)

volcano_df <- res_PD
volcano_df$neglog10FDR <- -log10(pmax(volcano_df$adj.P.Val, .Machine$double.xmin))
volcano_df$Significance <- "NS"
volcano_df$Significance[volcano_df$adj.P.Val < 0.05 & volcano_df$logFC > 0] <- "Up"
volcano_df$Significance[volcano_df$adj.P.Val < 0.05 & volcano_df$logFC < 0] <- "Down"
volcano_df$label <- ""
sig_idx <- which(volcano_df$adj.P.Val < 0.05)
if(length(sig_idx) > 0){
    label_idx <- sig_idx[order(abs(volcano_df$t[sig_idx]), decreasing=TRUE)]
    label_idx <- label_idx[seq_len(min(20, length(label_idx)))]
    tmp_label <- volcano_df$Master.Gene.Symbol[label_idx]
    missing_label <- is.na(tmp_label) | tmp_label == ""
    tmp_label[missing_label] <- volcano_df$Master.accession.number[label_idx][missing_label]
    volcano_df$label[label_idx] <- tmp_label
}
p_volcano <- ggplot(volcano_df, aes(x=logFC, y=neglog10FDR)) +
    geom_point(aes(shape=Significance), size=6, alpha=0.8) +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", linewidth=1.4) +
    geom_vline(xintercept=0, linetype="dashed", linewidth=1.4) +
    geom_text_repel(aes(label=label), size=10, fontface="bold", box.padding=1.5, point.padding=1, min.segment.length=0, max.overlaps=Inf, force=15, force_pull=0.5, max.time=60, max.iter=100000, seed=1234) +
    xlab("Cumulative PD effect on log1p intensity") +
    ylab("-log10(FDR)") +
    ggtitle("Proteins associated with cumulative PD") +
    theme_bw(base_size=34) +
    theme(axis.title=element_text(size=42, face="bold"), axis.text=element_text(size=36), plot.title=element_text(size=44, face="bold", hjust=0.5), legend.title=element_text(size=34), legend.text=element_text(size=32), legend.position="right")
ggsave(filename=paste0(out_path, "cumulative_PD_associated_proteins_volcano.png"), plot=p_volcano, width=18, height=14, dpi=300)
write.csv(volcano_df, file=paste0(out_path, "cumulative_PD_associated_proteins_volcano.csv"), row.names=FALSE)

# Plot the selected proteins across passages for each cell line.
res_vol <- volcano_df
target_genes <- c("ITGA4", "ITGA6", "ICAM1", "DPP4", "ANPEP", "CD274")
cd_names <- c(ITGA4="CD49d", ITGA6="CD49f", ICAM1="CD54", DPP4="CD26", ANPEP="CD13", CD274="PD-L1")
for(gene in target_genes){
    acc <- prot_annot$Master.accession.number[prot_annot$Master.Gene.Symbol == gene]

    if(length(acc) != 1){
        warning(paste0("No unique accession number found for gene: ", gene))
        next
    }

    if(!(acc %in% rownames(mat))){
        warning(paste0("Accession number ", acc, " not found in the matrix"))
        next
    }

    type <- res_vol[acc, "Significance"]
    df <- data.frame(passage=passage, expression=as.numeric(mat[acc, ]), line=factor(donor, levels=c("DP31", "DP74", "DP264", "DP296")))

    title_name <- paste0(gene, "-", type)
    if(gene %in% names(cd_names)){
        title_name <- paste0(cd_names[gene], " (", gene, ")", "-", type)
    }

    p <- ggplot(df, aes(x=passage, y=expression, color=line, shape=line)) +
        geom_point(size=5) +
        geom_smooth(method="gam", formula=y ~ s(x, k=3), se=FALSE) +
        scale_color_manual(values=line_colors) +
        scale_shape_manual(values=line_shapes) +
        theme_classic(base_size=24) +
        labs(title=title_name, x="Passage", y="log1p protein intensity", color="Line", shape="Line") +
        theme(plot.title=element_text(size=30, face="bold", hjust=0.5), axis.title=element_text(size=28, face="bold"), axis.text=element_text(size=24), legend.title=element_text(size=24), legend.text=element_text(size=22), legend.position="right")

    ggsave(paste0(out_path, sprintf("%02d_", match(gene, target_genes)), gene, "_", acc, ".png"), plot=p, width=9, height=7, units="in", dpi=600, bg="white")
}

# Compare saved proteome and methylation PC scores within each line.
meth_dir <- "./methylation_pca"
prot_all <- read.csv("./proteome_pca_and_pd/PCA_scores.csv")
res <- data.frame()
for(lin in c("DP31", "DP74", "DP264", "DP296")){
    meth <- readRDS(file.path(meth_dir, paste0(lin, "_pca.rds")))$x
    prot <- prot_all[prot_all$line == lin, ]

    # Match samples by line and passage and verify batch concordance.
    sample_id <- paste0(lin, "_P", prot$passage)
    idx <- match(sample_id, rownames(meth))
    meth_passage <- as.integer(sub(".*_P", "", rownames(meth)))
    meth_batch <- ifelse(meth_passage %in% sort(meth_passage)[1:4], "Batch 1", "Batch 2")
    stopifnot(nrow(prot) > 0, !anyDuplicated(sample_id), !anyDuplicated(rownames(meth)), !anyNA(idx), all(meth_batch[idx] == prot$batch))

    for(pc in paste0("PC", 1:4)){
        r <- cor(meth[idx, pc], prot[[pc]], method="pearson")
        rho <- cor(prot[[pc]], prot$passage, method="spearman")
        res <- rbind(res, data.frame(line=lin, PC=pc, n=nrow(prot), methyl_protein_r=r, methyl_protein_abs_r=abs(r), protein_passage_rho=rho))
    }
}
write.csv(res, file.path(out_path, "PC_score_correlations.csv"), row.names=FALSE)

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

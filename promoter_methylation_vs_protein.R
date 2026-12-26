# Identify promoter CpGs and proteins with opposite trends across cumulative population doublings.
out_path <- "./promoter_methylation_vs_protein/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(openxlsx)
library(ggplot2)

line_colors <- c("DP1"="#D55E00", "DP11"="#777777", "DP27"="#111111", "DP31"="#009E73", "DP74"="#B79F00", "DP264"="#0072B2", "DP296"="#CC79A7")
line_shapes <- c("DP1"=16, "DP11"=17, "DP27"=15, "DP31"=18, "DP74"=8, "DP264"=3, "DP296"=7)

# Match CpGs within 1,500 bp upstream of a gene to protein results by gene symbol.
prot_limma_res <- read.csv("./proteome_pca_and_pd/cumulative_PD_associated_proteins_volcano.csv")
rownames(prot_limma_res) <- prot_limma_res$Master.accession.number
stopifnot(!anyDuplicated(rownames(prot_limma_res)))
tmp <- read.csv("./methylation_pd_markers/R2_selected_markers.csv", row.names=1)
tmp2 <- read.csv("./methylation_pd_markers/R2_selected_negative_markers.csv", row.names=1)
annot <- read.csv("./mac0706/rh_methy_data0315/annotation.csv", row.names=1)
prom_annot <- annot[which(annot$Gene.Inside == "upstream" & abs(annot$Gene.Distance) <= 1500), ]
posi_cg <- intersect(rownames(tmp), rownames(prom_annot))
min_r2 <- apply(tmp[posi_cg, c("DP1_R2", "DP11_R2", "DP27_R2", "DP31_R2", "DP74_R2", "DP264_R2", "DP296_R2")], 1, min)
posi_cg_genes <- cbind(min_r2, prom_annot[posi_cg, c("Gene.Symbol", "GeneID")])
posi_proteo_type <- matrix(NA, nrow=nrow(posi_cg_genes), ncol=2)
colnames(posi_proteo_type) <- c("proteo_type", "proteo_accession")
for(i in seq_len(nrow(posi_cg_genes))){
    gene <- posi_cg_genes[i, "Gene.Symbol"]
    idx <- which(prot_limma_res$Master.Gene.Symbol == gene)
    if(length(idx) == 1){
        posi_proteo_type[i, 1] <- prot_limma_res[idx, "Significance"]
        posi_proteo_type[i, 2] <- prot_limma_res[idx, "Master.accession.number"]
    }else if(length(idx) > 1){
        posi_proteo_type[i, 1] <- "multiple"
        posi_proteo_type[i, 2] <- NA
    }
}
posi_cg_genes <- cbind(posi_cg_genes, posi_proteo_type)
posi_cg_genes_promdown <- posi_cg_genes[which(posi_cg_genes[, "proteo_type"] == "Down"), ]
# Pair decreasing promoter methylation with increasing protein abundance.
nega_cg <- intersect(rownames(tmp2), rownames(prom_annot))
min_r2 <- apply(tmp2[nega_cg, c("DP1_R2", "DP11_R2", "DP27_R2", "DP31_R2", "DP74_R2", "DP264_R2", "DP296_R2")], 1, min)
nega_cg_genes <- cbind(min_r2, prom_annot[nega_cg, c("Gene.Symbol", "GeneID")])
nega_proteo_type <- matrix(NA, nrow=nrow(nega_cg_genes), ncol=2)
colnames(nega_proteo_type) <- c("proteo_type", "proteo_accession")
for(i in seq_len(nrow(nega_cg_genes))){
    gene <- nega_cg_genes[i, "Gene.Symbol"]
    idx <- which(prot_limma_res$Master.Gene.Symbol == gene)
    if(length(idx) == 1){
        nega_proteo_type[i, 1] <- prot_limma_res[idx, "Significance"]
        nega_proteo_type[i, 2] <- prot_limma_res[idx, "Master.accession.number"]
    }else if(length(idx) > 1){
        nega_proteo_type[i, 1] <- "multiple"
        nega_proteo_type[i, 2] <- NA
    }
}
nega_cg_genes <- cbind(nega_cg_genes, nega_proteo_type)
nega_cg_genes_promup <- nega_cg_genes[which(nega_cg_genes[, "proteo_type"] == "Up"), ]
cg_prot_sig <- rbind(posi_cg_genes_promdown, nega_cg_genes_promup)
write.csv(cg_prot_sig, paste0(out_path, "cg_prot_sig.csv"), row.names=TRUE)

# Keep proteins with finite, positive log-transformed intensities across samples.
dat <- read.xlsx("./shizui_data_win/KK3705/KK3705_解析結果.xlsx", sheet=1)
prot_annot <- dat[,1:10]
rownames(prot_annot) <- dat$Master.accession.number
stopifnot(all(prot_annot$Species == "Homo sapiens"))
mat <- log1p(as.matrix(dat[,11:59]))
rownames(mat) <- dat$Master.accession.number
mat <- mat[rowSums(!is.finite(mat) | mat <= 0) == 0, , drop=FALSE]
means <- apply(mat, 1, mean)
donor <- sapply(colnames(mat), function(chr) strsplit(chr, "_")[[1]][2])
passage <- as.integer(sub("^P", "", sapply(colnames(mat), function(chr) strsplit(chr, "_")[[1]][3])))
batch <- sapply(colnames(mat), function(chr) strsplit(chr, "-")[[1]][1])

# Plot protein abundance by passage for genes with opposing trends.
res_vol <- prot_limma_res
target_genes <- unique(cg_prot_sig[, "Gene.Symbol"])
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
    type <- res_vol[acc,"Significance"]
    df <- data.frame(passage=passage, expression=as.numeric(mat[acc,]), line=factor(donor, levels=c("DP31", "DP74", "DP264", "DP296")))
    title_name <- paste0(gene, "-", type)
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

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

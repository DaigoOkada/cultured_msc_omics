# Plot proteome loading correlations and Hallmark enrichment for PC1 and PC2.
out_path <- "./proteome_heatmaps/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(ggplot2)
library(pheatmap)
in_path <- "./proteome_pca_and_pd"
unq_donor <- c("DP31", "DP74", "DP264", "DP296")

# Show signed Pearson correlations between cell lines.
cols <- colorRampPalette(c("#174A7E", "#78ADD2", "#FFFFFF", "#E99589", "#A51C30"), space="Lab")(201)

for(pc in 1:2){
    filename <- file.path(in_path, paste0("PC", pc, "_rotation_correlation.csv"))
    cor_mat <- read.csv(filename, row.names=1, check.names=FALSE)
    cor_mat <- as.matrix(cor_mat[unq_donor, unq_donor])

    labels <- matrix(sprintf("%+.2f", cor_mat), nrow=nrow(cor_mat))
    labels[round(cor_mat, 2) == 0] <- "0.00"
    labels[is.na(cor_mat)] <- ""

    text_col <- ifelse(abs(cor_mat) >= 0.65, "white", "#171717")
    cell_size <- 8 * 72 / 25.4
    ticks <- c(-1, -0.5, 0, 0.5, 1)
    tick_labels <- c("-1.0", "-0.5", "0", "+0.5", "+1.0")

    p <- pheatmap(cor_mat, cluster_rows=FALSE, cluster_cols=FALSE, display_numbers=labels, number_color=text_col, fontsize=8, fontsize_number=7, cellwidth=cell_size, cellheight=cell_size, angle_col="45", color=cols, breaks=seq(-1, 1, length.out=202), border_color="white", na_col="#EEEEEE", legend_breaks=ticks, legend_labels=tick_labels, main=paste0("PC", pc, " (Pearson r)"), silent=TRUE)

    ggsave(file.path(out_path, paste0("PC", pc, "_heatmap.png")), plot=p$gtable, width=60, height=56, units="mm", dpi=1000, device=ragg::agg_png, bg="white")
}

# Combine all 50 Hallmark pathways across the four lines for each component.
for(pc in 1:2){
    df <- data.frame()
    for(lin in unq_donor){
        filename <- file.path(in_path, paste0(lin, "_PC", pc, "_rotation_gsea_hallmark.csv"))
        tmp <- read.csv(filename)
        stopifnot(nrow(tmp) == 50, !anyDuplicated(tmp$ID))
        df <- rbind(df, data.frame(line=lin, pathway=tmp$ID, NES=tmp$NES, FDR=tmp$p.adjust))
    }

    df$pathway <- gsub("_", " ", sub("^HALLMARK_", "", df$pathway))
    stopifnot(length(unique(df$pathway)) == 50)
    df$pathway <- factor(df$pathway, levels=rev(sort(unique(df$pathway))))
    df$line <- factor(df$line, levels=unq_donor)

    # Label each tile with its NES and use gray for nonsignificant results.
    df$label <- sprintf("%.2f", df$NES)
    df$display_NES <- df$NES
    df$display_NES[is.na(df$FDR) | df$FDR > 0.05] <- NA

    p <- ggplot(df, aes(x=line, y=pathway, fill=display_NES)) +
        geom_tile(colour="white", linewidth=0.4) +
        geom_text(aes(label=label), size=4) +
        scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0, na.value="grey85", name="NES") +
        labs(x=NULL, y=NULL) +
        theme_classic(base_size=17, base_family="Arial") +
        theme(axis.text=element_text(colour="black"), axis.line=element_blank(), axis.ticks=element_blank()) +
        theme(axis.text.y=element_text(size=13), axis.text.x=element_text(size=14)) +
        theme(legend.position="bottom", plot.margin=margin(12, 12, 12, 12)) +
        guides(fill=guide_colourbar(barwidth=grid::unit(65, "mm"), barheight=grid::unit(4, "mm"), title.position="top"))

    ggsave(file.path(out_path, paste0("PC", pc, "_Hallmark_GSEA_heatmap.png")), plot=p, width=12, height=16, units="in", dpi=600, device=ragg::agg_png, bg="white")
}

message("Saved: ", out_path)

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

# Run Hallmark GSEA on RNA fold changes from five CITE-seq samples.
library(clusterProfiler)
library(msigdbr)
library(ggplot2)
library(openxlsx)

in_path <- "./citeseq_aging_markers"
out_path <- "./citeseq_hallmark_gsea"
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

aged_cluster <- list("DP1-A" = 2, "DP1-B" = 0, "DP74-B" = 1, "DP75-B" = c(0, 7, 6), "DP264-B" = 2)
samples <- names(aged_cluster)
msig_h <- msigdbr(species = "Homo sapiens", collection = "H")
hallmarks <- sort(unique(msig_h$gs_name))
stopifnot(length(hallmarks) == 50)

aged_gsea_list <- list()
heat <- data.frame()

for (sample_name in samples) {
    # Rank genes detected in more than 1% of cells in either group.
    res_cl <- read.csv(file.path(in_path, paste0(sample_name, "markers_agedcluster.csv")), row.names = 1)
    keep <- (res_cl$pct.1 > 0.01 | res_cl$pct.2 > 0.01) & is.finite(res_cl$avg_log2FC)
    gene_ranks <- setNames(res_cl$avg_log2FC[keep], rownames(res_cl)[keep])
    gene_ranks <- sort(gene_ranks, decreasing = TRUE)

    # Apply gene set size limits after intersecting with the ranked genes.
    term_genes <- unique(msig_h[msig_h$gene_symbol %in% names(gene_ranks), c("gs_name", "gene_symbol")])
    gene_sets <- split(term_genes$gene_symbol, term_genes$gs_name)

    set.seed(1234)
    df <- enrichit::gsea(
        gene_ranks, gene_sets = gene_sets, minGSSize = 10, maxGSSize = 500,
        nPermSimple = 10000, eps = 0, verbose = FALSE
    )
    df$p.adjust <- p.adjust(df$pvalue, method = "BH")

    # Save all 50 Hallmark results for each sample.
    stopifnot(nrow(df) == 50, setequal(df$ID, hallmarks))
    df <- df[match(hallmarks, df$ID), , drop = FALSE]
    df$Description <- df$ID
    rownames(df) <- df$ID
    aged_gsea_list[[sample_name]] <- df
    write.csv(df, file.path(out_path, paste0(sample_name, "_agedcluster_gsea_hallmark.csv")), row.names = FALSE)

    # Use the BH-adjusted P value to select bars and color heatmap tiles.
    sig <- is.finite(df$p.adjust) & df$p.adjust <= 0.05 & is.finite(df$NES)
    heat <- rbind(heat, data.frame(sample = sample_name, pathway = df$ID, NES = df$NES,
                                  display_NES = ifelse(sig, df$NES, NA_real_)))

    # Show up to ten significant pathways with the largest absolute NES.
    top <- df[sig, ]
    if (nrow(top) == 0) next
    top <- head(top[order(abs(top$NES), decreasing = TRUE), ], 10)
    top <- top[order(top$NES), ]
    clusters <- aged_cluster[[sample_name]]
    title <- paste(if (length(clusters) == 1) "Cluster" else "Clusters", paste(clusters, collapse = ", "))

    png(file.path(out_path, paste0(sample_name, "_agedcluster_gsea_top10_bar_NES.png")), width = 1400, height = 900)
    par(mar = c(10, 55, 10, 2), mgp = c(5, 2.2, 0), tck = -0.02)
    barplot(top$NES, horiz = TRUE, names.arg = sub("^HALLMARK_", "", top$ID),
            las = 1, xlab = "", cex.axis = 3.5, cex.names = 3.0)
    mtext(title, side = 3, line = 3.5, cex = 5, font = 2)
    mtext("NES", side = 1, line = 6.5, cex = 4)
    dev.off()
}

write.xlsx(aged_gsea_list, file.path(out_path, "aged_gsea_list.xlsx"), rowNames = TRUE, overwrite = TRUE)

# Label all finite scores, including those for nonsignificant pathways.
heat$pathway <- factor(heat$pathway, levels = rev(hallmarks))
heat$sample <- factor(heat$sample, levels = samples)
heat$label <- ifelse(is.finite(heat$NES), sprintf("%.2f", heat$NES), "NA")

p <- ggplot(heat, aes(x = sample, y = pathway, fill = display_NES)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = label), size = 4) +
    scale_y_discrete(labels = function(x) gsub("_", " ", sub("^HALLMARK_", "", x))) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, na.value = "grey85", name = "NES") +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 17, base_family = "Arial") +
    theme(axis.text = element_text(colour = "black"), axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(size = 13), axis.text.x = element_text(size = 14),
          legend.position = "bottom", plot.margin = margin(12, 12, 12, 12)) +
    guides(fill = guide_colourbar(barwidth = grid::unit(65, "mm"), barheight = grid::unit(4, "mm"),
                                  title.position = "top"))

ggsave(file.path(out_path, "Hallmark_GSEA_heatmap.png"), plot = p, width = 12, height = 16,
       units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
capture.output(sessionInfo(), file = file.path(out_path, "session_info.txt"))

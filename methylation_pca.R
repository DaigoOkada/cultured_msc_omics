# Run methylation PCA separately for seven cell lines.
out_path <- "./methylation_pca/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(ggplot2)
library(grid)
library(ggrepel)
library(pheatmap)
library(data.table)

# Specify the passage samples for each line.
dp1_samples <- c("DP1_P10","DP1_P11","DP1_P12","DP1_P13","DP1_P14","DP1_P15","DP1_P16","DP1_P6","DP1_P7","DP1_P8","DP1_P9")
dp11_samples <- c("DP11_P10","DP11_P11","DP11_P12","DP11_P13","DP11_P14","DP11_P15","DP11_P16","DP11_P6","DP11_P7","DP11_P8","DP11_P9")
dp27_samples <- c("DP27_P10","DP27_P11","DP27_P12","DP27_P13","DP27_P14","DP27_P15","DP27_P6","DP27_P7","DP27_P8","DP27_P9")
dp31_samples <- c("DP31_P6","DP31_P7","DP31_P8","DP31_P9","DP31_P10","DP31_P11","DP31_P12","DP31_P13","DP31_P14","DP31_P15","DP31_P16","DP31_P17","DP31_P18","DP31_P19")
dp74_samples <- c("DP74_P8","DP74_P9","DP74_P10","DP74_P11","DP74_P12","DP74_P13","DP74_P14","DP74_P15","DP74_P16","DP74_P17","DP74_P18","DP74_P19","DP74_P20","DP74_P21")
dp264_samples <- c("DP264_P4","DP264_P5","DP264_P6","DP264_P7","DP264_P8","DP264_P9","DP264_P10","DP264_P11","DP264_P12","DP264_P13","DP264_P14","DP264_P15","DP264_P16","DP264_P17")
dp296_samples <- c("DP296_P6","DP296_P7","DP296_P8","DP296_P9","DP296_P10","DP296_P11","DP296_P12","DP296_P13","DP296_P14","DP296_P15","DP296_P16","DP296_P17","DP296_P18","DP296_P19")
dp_list <- list(dp1_samples, dp11_samples, dp27_samples, dp31_samples, dp74_samples, dp264_samples, dp296_samples)
names(dp_list) <- c("DP1", "DP11", "DP27", "DP31", "DP74", "DP264", "DP296")
files <- c("./mac0706/rh_methy_data0315/beta_matrix.csv", "./rh_methy_data0717/beta_matrix.csv")
groups <- list(c("DP1", "DP11", "DP27"), c("DP31", "DP74", "DP264", "DP296"))

plot_theme <- theme_classic(base_size = 7) + theme(axis.title = element_text(size = 6.5), axis.text = element_text(size = 6), plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5), axis.line = element_line(linewidth = 0.20), axis.ticks = element_line(linewidth = 0.18), axis.ticks.length = grid::unit(0.7, "mm"), plot.margin = margin(1, 1, 1, 1, "mm"), legend.position = "none")
save_plot <- function(p, name, width, height) {
    ggsave(file.path(out_path, paste0(name, ".png")), p, width = width, height = height, units = "mm", dpi = 1000, bg = "white", device = ragg::agg_png)
}
rotations <- list()
pca_scores <- list()

# Retain CpGs with finite values across the samples of each line and center without scaling.
for (k in seq_along(files)) {
    beta <- fread(files[k], data.table = FALSE, check.names = FALSE)
    rownames(beta) <- beta[, 1]
    beta <- beta[, -1, drop = FALSE]
    for (lin in groups[[k]]) {
        target_samples <- dp_list[[lin]]
        target_samples <- target_samples[order(as.numeric(sub(".*_P", "", target_samples)))]
        passage <- as.numeric(sub(".*_P", "", target_samples))
        b <- as.matrix(beta[, target_samples, drop = FALSE])
        b <- b[rowSums(!is.finite(b)) == 0, , drop = FALSE]
        pca <- prcomp(t(b), rank. = 4)
        if (cor(pca$x[, 1], passage, method = "spearman") < 0) {
            pca$x[, 1] <- -pca$x[, 1]
            pca$rotation[, 1] <- -pca$rotation[, 1]
        }
        saveRDS(pca, file.path(out_path, paste0(lin, "_pca.rds")))
        rotations[[lin]] <- pca$rotation[, 1:2, drop = FALSE]
        variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
        # In the second cohort, label the first four samples in passage order as batch 1.
        batch <- if (lin %in% groups[[2]]) ifelse(seq_along(passage) <= 4, "Batch 1", "Batch 2") else rep("Original cohort", length(passage))
        df <- data.frame(pca$x, passage=passage, label=ifelse(seq_along(passage) %in% c(1, length(passage)), paste0("P", passage), ""), shape=ifelse(batch == "Batch 1", 17, 16))
        pca_scores[[lin]] <- data.frame(sample=target_samples, line=lin, passage=passage, batch=batch, pca$x)
        for (axes in list(1:2, 3:4)) {
            p <- ggplot(df, aes(.data[[paste0("PC", axes[1])]], .data[[paste0("PC", axes[2])]])) +
                geom_path(linewidth = 0.22, color = "#929292") +
                geom_point(aes(color = passage, shape = shape), size = 1.25) +
                geom_text_repel(aes(label = label), size = 2.15, seed = 42, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.15, box.padding = 0.10) +
                scale_color_viridis_c(option = "D", limits = c(4, 21), end = 0.9) + scale_shape_identity() +
                scale_x_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = 0.18)) +
                scale_y_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = 0.22)) +
                labs(title = lin, x = sprintf("PC%d (%.1f%%)", axes[1], variance[axes[1]]), y = sprintf("PC%d (%.1f%%)", axes[2], variance[axes[2]])) + plot_theme
            save_plot(p, paste0(lin, "_PC", axes[1], "_PC", axes[2]), 40, 30.5)
        }
    }
}
write.csv(do.call(rbind, pca_scores), file.path(out_path, "PCA_scores.csv"), row.names=FALSE)

p_batch <- ggplot(data.frame(batch=factor(c("Batch 1", "Batch 2"), levels=c("Batch 1", "Batch 2"))), aes(x=1, y=1, shape=batch)) +
    geom_point(size=1.5) +
    scale_shape_manual(values=c("Batch 1"=17, "Batch 2"=16), name="Batch") +
    theme_void(base_size=6) +
    theme(legend.position="bottom", legend.title=element_text(size=7, face="bold"), legend.text=element_text(size=6))
save_plot(cowplot::get_legend(p_batch), "Batch_key", 50, 12)

# Correlate loadings using the CpGs shared by each pair of lines.
for (pc in c("PC1", "PC2")) {

    r <- matrix(NA_real_, length(dp_list), length(dp_list), dimnames = list(names(dp_list), names(dp_list)))

    for (i in rownames(r)) for (j in colnames(r)) {
        cg <- intersect(rownames(rotations[[i]]), rownames(rotations[[j]]))
        r[i, j] <- cor(rotations[[i]][cg, pc], rotations[[j]][cg, pc])
    }

    write.csv(r, file.path(out_path, paste0(pc, "_rotation_correlation.csv")))

    # Display signed correlations for PC1 and PC2.
    labels <- matrix(sprintf("%+.2f", r), nrow = nrow(r), dimnames = dimnames(r))
    labels[!is.na(r) & round(r, 2) == 0] <- "0.00"
    labels[is.na(r)] <- ""

    cols <- colorRampPalette(
        c("#174A7E", "#78ADD2", "#FFFFFF", "#E99589", "#A51C30"),
        space = "Lab"
    )(201)

    p <- pheatmap(
        r,
        cluster_rows = FALSE,
        cluster_cols = FALSE,
        display_numbers = labels,
        number_color = ifelse(r <= -0.65 | r >= 0.65, "white", "#171717"),
        fontsize = 8,
        fontsize_number = 7,
        cellwidth = 8 * 72 / 25.4,
        cellheight = 8 * 72 / 25.4,
        angle_col = "45",
        color = cols,
        breaks = seq(-1, 1, length.out = 202),
        border_color = "white",
        legend_breaks = c(-1, -0.5, 0, 0.5, 1),
        legend_labels = c("-1.0", "-0.5", "0", "+0.5", "+1.0"),
        na_col = "#EEEEEE",
        main = paste0(pc, " (Pearson r)"),
        silent = TRUE
    )

    save_plot(p$gtable, paste0(pc, "_rotation_heatmap"), 85, 75)
}

p_bar <- ggplot(data.frame(x = 1:2, passage = c(4, 21)), aes(x, x, color = passage)) +
    geom_point() +
    scale_color_viridis_c(name = "Passage", option = "D", limits = c(4, 21), breaks = c(4, 21), end = 0.9) +
    guides(color = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = grid::unit(30, "mm"), barheight = grid::unit(2.5, "mm"))) +
    theme_void(base_size = 6) +
    theme(legend.position = "bottom", legend.title = element_text(size = 7, face = "bold"), legend.text = element_text(size = 6), legend.margin = margin(0, 0, 0, 0))

scale_bar <- cowplot::get_legend(p_bar)
ggsave(file.path(out_path, "Passage_scale_bar.png"), scale_bar, width = 40, height = 15, units = "mm", dpi = 1000, bg = "white", device = ragg::agg_png)

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

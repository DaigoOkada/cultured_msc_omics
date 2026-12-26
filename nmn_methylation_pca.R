# Project control and NMN-treated samples onto reference methylation PCs.
out_path <- "./nmn_methylation_pca/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(data.table)
library(ggplot2)
beta <- fread("./hypo_nmn_methy_data1210/beta_ctrl_nmn.csv", data.table = FALSE, check.names = FALSE)
rownames(beta) <- beta[, 1]
beta <- beta[, -1, drop = FALSE]

library(ggrepel)

line_colors <- c("DP1"="#D55E00", "DP11"="#777777", "DP27"="#111111", "DP31"="#009E73", "DP74"="#B79F00", "DP264"="#0072B2", "DP296"="#CC79A7")
line_shapes <- c("DP1"=16, "DP11"=17, "DP27"=15, "DP31"=18, "DP74"=8, "DP264"=3, "DP296"=7)

# Define the reference samples for each cell line.
ref_files <- c("./mac0706/rh_methy_data0315/beta_matrix.csv", "./rh_methy_data0717/beta_matrix.csv")
ref_groups <- list(c("DP1", "DP11", "DP27"), c("DP31", "DP74", "DP264", "DP296"))
ref_passages <- list(DP1 = 6:16, DP11 = 6:16, DP27 = 6:15, DP31 = 6:19, DP74 = 8:21, DP264 = 4:17, DP296 = 6:19)
group_labels <- c("21" = "ctrl", "NMN100" = "NMN")
group_shapes <- c("21" = 21, "NMN100" = 24)
pc_names <- paste0("PC", 1:4)

meta <- data.frame(sample = colnames(beta), line = sub("_P.*", "", colnames(beta)), passage = as.numeric(sub(".*_P([0-9]+)_.*", "\\1", colnames(beta))))
meta$condition <- factor(sub(".*_", "", meta$sample), levels = names(group_labels))
stopifnot(!anyNA(meta$condition), all(table(meta$line, meta$condition) == 1L), all(meta$line %in% unlist(ref_groups)))

plot_theme <- theme_classic(base_size = 7) + theme(axis.title = element_text(size = 6.5), axis.text = element_text(size = 6), plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5), axis.line = element_line(linewidth = 0.20), axis.ticks = element_line(linewidth = 0.18), axis.ticks.length = grid::unit(0.7, "mm"), plot.margin = margin(1, 1, 1, 1, "mm"), legend.position = "none")
save_plot <- function(p, name, width = 40, height = 30.5) {
  ggsave(file.path(out_path, paste0(name, ".png")), p, width = width, height = height, units = "mm", dpi = 1000, bg = "white", device = ragg::agg_png)
}

mapped <- reference_scores <- cpg_counts <- list()
for (k in seq_along(ref_files)) {
  ref_beta <- fread(ref_files[k], data.table = FALSE, check.names = FALSE)
  rownames(ref_beta) <- ref_beta[, 1]
  ref_beta <- ref_beta[, -1, drop = FALSE]

  for (lin in intersect(ref_groups[[k]], unique(meta$line))) {
    passage <- ref_passages[[lin]]
    old_samples <- paste0(lin, "_P", passage)
    new <- meta[meta$line == lin, ]

    # Keep shared CpGs with finite values in all reference and treatment samples.
    cpg <- intersect(rownames(ref_beta), rownames(beta))
    b <- as.matrix(ref_beta[cpg, old_samples, drop = FALSE])
    n <- as.matrix(beta[cpg, new$sample, drop = FALSE])
    keep <- rowSums(!is.finite(b)) == 0 & rowSums(!is.finite(n)) == 0
    b <- b[keep, , drop = FALSE]
    n <- n[keep, , drop = FALSE]

    # Fit PCA on the reference samples alone and orient PC1 by passage before projection.
    pca <- prcomp(t(b), center = TRUE, scale. = FALSE, rank. = 4)
    if (cor(pca$x[, 1], passage, method = "spearman") < 0) {
      pca$x[, 1] <- -pca$x[, 1]
      pca$rotation[, 1] <- -pca$rotation[, 1]
    }
    new <- cbind(new, predict(pca, newdata = t(n)))
    mapped[[lin]] <- new
    saveRDS(pca, file.path(out_path, paste0(lin, "_common_pca.rds")))
    cpg_counts[[lin]] <- data.frame(line = lin, n_common = length(cpg), n_used = sum(keep), n_excluded = sum(!keep))

    # Overlay the two projected samples on the reference trajectory.
    batch <- if (lin %in% ref_groups[[2]]) ifelse(seq_along(passage) <= 4, "Batch 1", "Batch 2") else rep("Original cohort", length(passage))
    old <- data.frame(sample = old_samples, line = lin, passage = passage, batch = batch, pca$x)
    reference_scores[[lin]] <- old
    old$shape <- ifelse(batch == "Batch 1", 17, 16)
    old$label <- ifelse(seq_along(passage) %in% c(1, length(passage)), paste0("P", passage), "")
    new$shape <- unname(group_shapes[as.character(new$condition)])
    new$label <- unname(group_labels[as.character(new$condition)])
    labels <- rbind(old[, c(pc_names, "label")], new[, c(pc_names, "label")])
    variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

    for (axes in list(1:2, 3:4)) {
      p <- ggplot(old, aes(.data[[paste0("PC", axes[1])]], .data[[paste0("PC", axes[2])]])) +
        geom_path(linewidth = 0.22, color = "#929292") +
        geom_point(aes(color = passage, shape = shape), size = 1.25) +
        geom_point(data = new, aes(fill = passage, shape = shape), color = "#111111", size = 1.8, stroke = 0.25) +
        geom_text_repel(data = labels, aes(label = label), size = 2.15, seed = 42, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.15, box.padding = 0.10) +
        scale_color_viridis_c(option = "D", limits = c(4, 21), end = 0.9) +
        scale_fill_viridis_c(option = "D", limits = c(4, 21), end = 0.9) +
        scale_shape_identity() +
        scale_x_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = 0.18)) +
        scale_y_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = 0.22)) +
        labs(title = lin, x = sprintf("PC%d (%.1f%%)", axes[1], variance[axes[1]]), y = sprintf("PC%d (%.1f%%)", axes[2], variance[axes[2]])) + plot_theme
      save_plot(p, paste0(lin, "_PC", axes[1], "_PC", axes[2], "_common_mapped"))
    }
  }
}

pc_scores <- do.call(rbind, mapped)
rownames(pc_scores) <- NULL
stopifnot(setequal(pc_scores$sample, meta$sample), all(is.finite(as.matrix(pc_scores[, pc_names]))))
pc_scores$line <- factor(pc_scores$line, levels = names(line_colors))
write.csv(pc_scores, file.path(out_path, "common_mapped_PCA_scores.csv"), row.names = FALSE)
write.csv(do.call(rbind, reference_scores), file.path(out_path, "common_reference_PCA_scores.csv"), row.names = FALSE)
write.csv(do.call(rbind, cpg_counts), file.path(out_path, "common_CpG_counts.csv"), row.names = FALSE)

# Compare projected PC1 scores using a paired two-sided t-test by cell line.
ctrl <- pc_scores[pc_scores$condition == "21", ]
nmn <- pc_scores[pc_scores$condition == "NMN100", ]
nmn <- nmn[match(ctrl$line, nmn$line), ]
tt <- t.test(nmn$PC1, ctrl$PC1, paired = TRUE)
pc1_test <- data.frame(n_pairs = nrow(ctrl), mean_ctrl = mean(ctrl$PC1), mean_NMN = mean(nmn$PC1), difference_NMN_minus_ctrl = mean(nmn$PC1 - ctrl$PC1), t = unname(tt$statistic), df = unname(tt$parameter), p_value = tt$p.value, CI95_lower = tt$conf.int[1], CI95_upper = tt$conf.int[2])
write.csv(pc1_test, file.path(out_path, "common_PC1_paired_t_test.csv"), row.names = FALSE)
print(tt)

p_pc1 <- ggplot(pc_scores, aes(condition, PC1, group = line, color = line, shape = line)) +
  geom_line(linewidth = 0.22, alpha = 0.7) +
  geom_point(size = 1.25) +
  scale_color_manual(values = line_colors) +
  scale_shape_manual(values = line_shapes) +
  scale_x_discrete(labels = group_labels, expand = expansion(add = 0.4)) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = 0.10)) +
  labs(title = "PC1 score", x = NULL, y = "PC1 score", color = "Line", shape = "Line") + plot_theme
save_plot(p_pc1, "common_PC1_2groups", 50, 35)

p_line_key <- p_pc1 + theme(legend.position = "bottom", legend.title = element_text(size = 7, face = "bold"), legend.text = element_text(size = 6), legend.margin = margin(0, 0, 0, 0))
save_plot(cowplot::get_legend(p_line_key), "common_Line_key", 65, 12)
p_batch <- ggplot(data.frame(batch = factor(c("Batch 1", "Batch 2"), levels = c("Batch 1", "Batch 2"))), aes(x = 1, y = 1, shape = batch)) +
  geom_point(size = 1.5) +
  scale_shape_manual(values = c("Batch 1" = 17, "Batch 2" = 16), name = "Batch") +
  theme_void(base_size = 6) +
  theme(legend.position = "bottom", legend.title = element_text(size = 7, face = "bold"), legend.text = element_text(size = 6))
save_plot(cowplot::get_legend(p_batch), "common_Batch_key", 50, 12)
p_bar <- ggplot(data.frame(x = 1:2, passage = c(4, 21)), aes(x, x, color = passage)) +
  geom_point() +
  scale_color_viridis_c(name = "Passage", option = "D", limits = c(4, 21), breaks = c(4, 21), end = 0.9) +
  guides(color = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = grid::unit(30, "mm"), barheight = grid::unit(2.5, "mm"))) +
  theme_void(base_size = 6) +
  theme(legend.position = "bottom", legend.title = element_text(size = 7, face = "bold"), legend.text = element_text(size = 6), legend.margin = margin(0, 0, 0, 0))
save_plot(cowplot::get_legend(p_bar), "common_Passage_scale_bar", 40, 15)

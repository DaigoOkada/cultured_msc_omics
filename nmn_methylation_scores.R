# Compare methylation scores between paired control and NMN-treated samples.
out_path <- "./nmn_methylation_scores/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(data.table)
library(ggplot2)
beta <- fread("./hypo_nmn_methy_data1210/beta_ctrl_nmn.csv", data.table = FALSE)
rownames(beta) <- beta[,1]
beta <- beta[,-1]

line_colors <- c("DP1"="#D55E00", "DP11"="#777777", "DP27"="#111111", "DP31"="#009E73", "DP74"="#B79F00", "DP264"="#0072B2", "DP296"="#CC79A7")
line_shapes <- c("DP1"=16, "DP11"=17, "DP27"=15, "DP31"=18, "DP74"=8, "DP264"=3, "DP296"=7)

# Use CpGs with consistently positive or negative slopes across the reference lines.
posi_cpg_res <- read.csv("./methylation_pd_markers/R2_selected_markers.csv", row.names = 1)
posi_markers <- rownames(posi_cpg_res)
nega_cpg_res <- read.csv("./methylation_pd_markers/R2_selected_negative_markers.csv", row.names = 1)
nega_markers <- rownames(nega_cpg_res)

samples <- colnames(beta)
scores <- data.frame(sample = samples, line = sub("_P.*$", "", samples))
scores$line <- factor(scores$line, levels = unique(scores$line))
scores$condition <- factor(sub("^.*_", "", samples), levels = c("21", "NMN100"), labels = c("21", "NMN"))

# Require one control and one NMN sample per line.
stopifnot(!anyNA(scores$condition), all(table(scores$line, scores$condition) == 1L))
stopifnot(length(posi_markers) > 0, length(nega_markers) > 0)

# Subtract the mean beta value of loss markers from that of gain markers.
scores$mean_beta_up <- colMeans(beta[posi_markers, samples, drop = FALSE])
scores$mean_beta_down <- colMeans(beta[nega_markers, samples, drop = FALSE])
scores$aging_score <- scores$mean_beta_up - scores$mean_beta_down
stopifnot(all(is.finite(scores$aging_score)))

scores <- scores[order(scores$line, scores$condition), ]
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)
write.csv(scores, file.path(out_path, "methylation_aging_scores_21_vs_NMN.csv"), row.names = FALSE)

measures <- c(posi_markers_mean = "mean_beta_up", nega_markers_mean = "mean_beta_down", aging_score = "aging_score")
titles <- c(posi_markers_mean = "Gain", nega_markers_mean = "Loss", aging_score = "Total")

paired_results <- list()

for (plot_name in names(measures)) {
  df <- scores
  df$value <- df[[measures[[plot_name]]]]

  ctrl <- df[df$condition == "21", ]
  nmn <- df[df$condition == "NMN", ]
  stopifnot(!anyDuplicated(ctrl$line), !anyDuplicated(nmn$line), setequal(ctrl$line, nmn$line))
  nmn <- nmn[match(ctrl$line, nmn$line), ]
  stopifnot(all(is.finite(ctrl$value)), all(is.finite(nmn$value)))

  # Estimate the paired NMN minus control difference and its 95% confidence interval.
  tt <- t.test(nmn$value, ctrl$value, paired = TRUE)
  paired_results[[plot_name]] <- data.frame(score = plot_name, n_pairs = nrow(ctrl), mean_ctrl = mean(ctrl$value), mean_NMN = mean(nmn$value), difference_NMN_minus_ctrl = mean(nmn$value - ctrl$value), t = unname(tt$statistic), df = unname(tt$parameter), p_value = tt$p.value, CI95_lower = tt$conf.int[1], CI95_upper = tt$conf.int[2])

  p_label <- paste0("p = ", format.pval(tt$p.value, digits = 3))

  p <- ggplot(df, aes(x = condition, y = value, group = line, color = line, shape = line)) +
    geom_line(linewidth = 0.8, alpha = 0.7) +
    geom_point(size = 5) +
    scale_color_manual(values = line_colors) +
    scale_shape_manual(values = line_shapes) +
    scale_x_discrete(labels = c("21" = "ctrl", "NMN" = "NMN"), expand = expansion(add = 0.4)) +
    theme_classic(base_size = 28) +
    labs(title = titles[[plot_name]], subtitle = p_label, x = NULL, y = "Score", color = "Line", shape = "Line") +
    theme(plot.title = element_text(size = 32, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 28, hjust = 0.5),
          axis.title = element_text(size = 32, face = "bold"),
          axis.text = element_text(size = 32, color = "black"),
          legend.title = element_text(size = 26),
          legend.text = element_text(size = 24),
          legend.position = "right",
          legend.direction = "vertical",
          legend.key.height = unit(1.2, "cm"))

  legend <- cowplot::get_legend(p)
  ggsave(file.path(out_path, "NMN_legend.png"), legend, width = 2.2, height = 3.2, units = "in", dpi = 600, bg = "white")

  p <- p + theme(legend.position = "none")
  ggsave(file.path(out_path, paste0(plot_name, "_ctrl_vs_NMN.png")), plot = p, width = 8, height = 6, units = "in", dpi = 600, bg = "white")
}

# Report unadjusted P values for the three scores.
paired_results <- do.call(rbind, paired_results)
rownames(paired_results) <- NULL
print(paired_results)
write.csv(paired_results, file.path(out_path, "paired_t_test_21_vs_NMN.csv"), row.names = FALSE)

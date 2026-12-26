# Compare 48-hour changes in methylation scores per population doubling (PD) within cell lines.
out_path <- "./nmn_score_per_pd_48h/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(ggplot2)
scores <- read.csv("./nmn_methylation_scores/methylation_aging_scores_21_vs_NMN.csv")
slopes <- read.csv("./methylation_score_regression/score_vs_cumulative_PD_lm.csv")

# Convert the 48-hour growth ratios to population doublings.
growth <- data.frame(line = c("DP1", "DP11", "DP27", "DP74"))
growth$fold_ctrl <- c(1.638655, 1.833333, 1.896552, 1.500000)
growth$fold_NMN  <- c(2.100840, 1.833333, 2.155172, 2.000000)
growth$PD_ctrl <- log2(growth$fold_ctrl)
growth$PD_NMN  <- log2(growth$fold_NMN)

# Match the control and NMN endpoints by cell line.
ctrl <- subset(scores, condition == "21")
nmn <- subset(scores, condition == "NMN")
stopifnot(!anyDuplicated(ctrl$line), !anyDuplicated(nmn$line), !anyDuplicated(slopes[c("line", "score")]))
ctrl <- ctrl[match(growth$line, ctrl$line), ]
nmn <- nmn[match(growth$line, nmn$line), ]
stopifnot(identical(ctrl$line, growth$line), identical(nmn$line, growth$line), all(growth$PD_ctrl > 0), all(growth$PD_NMN > 0))

line_colors <- c(DP1 = "#D55E00", DP11 = "#777777", DP27 = "#111111", DP74 = "#B79F00")
line_shapes <- c(DP1 = 16, DP11 = 17, DP27 = 15, DP74 = 8)
titles <- c(mean_beta_up = "Gain", mean_beta_down = "Loss", aging_score = "Total")
pos <- position_dodge(width = 0.17)
results <- tests <- list()

for (key in names(titles)) {
    ref <- slopes[slopes$score == key, ]
    d <- growth
    d$score <- key
    d$ctrl_48h <- ctrl[[key]]
    d$NMN_48h <- nmn[[key]]
    d$slope <- ref$slope[match(d$line, ref$line)]
    stopifnot(all(is.finite(c(d$ctrl_48h, d$NMN_48h, d$slope))))

    # Estimate a common baseline for both conditions from the control endpoint and the reference slope.
    d$start_est <- d$ctrl_48h - d$slope * d$PD_ctrl
    d$change_ctrl <- d$ctrl_48h - d$start_est
    d$change_NMN  <- d$NMN_48h - d$start_est
    d$rate_ctrl <- d$change_ctrl / d$PD_ctrl
    d$rate_NMN  <- d$change_NMN / d$PD_NMN
    d$diff_per_PD <- d$rate_NMN - d$rate_ctrl
    results[[key]] <- d

    # Compare paired rates across cell lines. The control rate equals the reference slope by construction.
    tt <- t.test(d$rate_NMN, d$rate_ctrl, paired = TRUE)
    tests[[key]] <- data.frame(score = key, n_pairs = nrow(d), mean_ctrl = mean(d$rate_ctrl), mean_NMN = mean(d$rate_NMN),
                               mean_diff = mean(d$diff_per_PD), CI_low = tt$conf.int[1], CI_high = tt$conf.int[2], p_value = tt$p.value)

    df <- data.frame(line = rep(d$line, 2), condition = rep(c("ctrl", "NMN"), each = nrow(d)), rate = c(d$rate_ctrl, d$rate_NMN))
    p <- ggplot(df, aes(x = condition, y = rate, group = line, color = line, shape = line)) +
        geom_line(linewidth = 0.8, alpha = 0.7) +
        geom_point(size = 5) +
        scale_color_manual(values = line_colors) +
        scale_shape_manual(values = line_shapes) +
        scale_x_discrete(labels = c("ctrl" = "ctrl", "NMN" = "NMN"), expand = expansion(add = 0.4)) +
        theme_classic(base_size = 28) +
        labs(title = titles[[key]], subtitle = sprintf("p = %.3g", tt$p.value), x = NULL, y = "Score", color = "Line", shape = "Line") +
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
    ggsave(file.path(out_path, paste0(key, "_ctrl_vs_NMN.png")), plot = p, width = 8, height = 6, units = "in", dpi = 600, bg = "white")

}

tests <- do.call(rbind, tests)
tests$p_Holm <- p.adjust(tests$p_value, method = "holm")
print(tests, row.names = FALSE)
write.csv(do.call(rbind, results), file.path(out_path, "changes_by_DP.csv"), row.names = FALSE)
write.csv(tests, file.path(out_path, "paired_t_tests.csv"), row.names = FALSE)

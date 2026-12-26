# Compare population doublings (PD) over 48 hours between control and NMN-treated cells.
library(ggplot2)
out_path <- "./nmn_population_doublings_48h/"
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

# Fold growth is the cell count at 48 hours divided by the initial count.
lines <- c("DP1", "DP11", "DP27", "DP74")
fold_ctrl <- c(1.638655, 1.833333, 1.896552, 1.500000)
fold_NMN  <- c(2.100840, 1.833333, 2.155172, 2.000000)
PD_ctrl <- log2(fold_ctrl)
PD_NMN  <- log2(fold_NMN)

df <- data.frame(line = factor(rep(lines, 2), levels = lines), condition = rep(c("ctrl", "NMN"), each = length(lines)), PD = c(PD_ctrl, PD_NMN))
df$condition <- factor(df$condition, levels = c("ctrl", "NMN"))
tt <- t.test(PD_NMN, PD_ctrl, paired = TRUE)
print(data.frame(line = lines, ctrl = PD_ctrl, NMN = PD_NMN, difference = PD_NMN - PD_ctrl))
print(c(mean_ctrl = mean(PD_ctrl), mean_NMN = mean(PD_NMN)))
print(tt)

base_plot <- ggplot(df, aes(y = PD)) +
    scale_y_continuous(breaks = seq(0, 1.25, 0.25), expand = expansion(mult = c(0, 0.14))) +
    labs(title = "Population doublings over 48 h", x = NULL, y = "PD") +
    theme_classic(base_size = 22) +
    theme(plot.title = element_text(size = 25, face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 17, hjust = 0.5),
          axis.title = element_text(size = 24, face = "bold"), axis.text = element_text(size = 20, color = "black"))

pos <- position_dodge(width = 0.78)
p1 <- base_plot +
    geom_col(aes(x = line, fill = condition), position = pos, width = 0.68, color = "black", linewidth = 0.55) +
    geom_text(aes(x = line, group = condition, label = sprintf("%.2f", PD)), position = pos, vjust = -0.55, size = 5.4) +
    scale_fill_manual(values = c(ctrl = "#D6DBDF", NMN = "#2782B5"), name = NULL) +
    theme(legend.position = "top")

# Bars show group means and lines connect paired measurements.
line_colors <- c(DP1 = "#D55E00", DP11 = "#777777", DP27 = "#111111", DP74 = "#B79F00")
line_shapes <- c(DP1 = 16, DP11 = 17, DP27 = 15, DP74 = 8)
pair_pos <- position_dodge(width = 0.19)
p2 <- base_plot +
    stat_summary(aes(x = condition), fun = mean, geom = "col", width = 0.55, fill = "#EDF1F4", color = "black", linewidth = 0.6) +
    geom_line(aes(x = condition, group = line, color = line), position = pair_pos, linewidth = 0.8, alpha = 0.8) +
    geom_point(aes(x = condition, group = line, color = line, shape = line), position = pair_pos, size = 5) +
    scale_color_manual(values = line_colors) +
    scale_shape_manual(values = line_shapes) +
    labs(subtitle = sprintf("Paired t-test, p = %.3f  (n = %d)", tt$p.value, length(lines)), color = "Line", shape = "Line")

if (interactive()) {
    print(p1)
    print(p2)
}
ggsave(file.path(out_path, "PD_by_line.png"), plot = p1, width = 8, height = 6, dpi = 600, bg = "white", device = grDevices::png, type = "cairo")
ggsave(file.path(out_path, "PD_ctrl_vs_NMN.png"), plot = p2, width = 8, height = 6, dpi = 600, bg = "white", device = grDevices::png, type = "cairo")

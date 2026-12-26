# Compare protein selection across two CITE-seq batches.
out_path <- "./citeseq_protein_overlap/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

# Retain proteins that meet either the variance or the mean threshold.
var_thres <- 0.1
mean_thres <- 2
a <- read.csv("./citeseq_dp1_protvars0826/prot_mean_variance.csv", header=TRUE, stringsAsFactors=FALSE, row.names=1)
b <- read.csv("./citeseq_sekison_int0826/prot_mean_variance.csv", header=TRUE, stringsAsFactors=FALSE, row.names=1)
stopifnot( all(sort(rownames(a))==sort(rownames(b))))
used_proteins_a <- rownames(a)[which(a$Mean >= mean_thres | a$Variance >= var_thres)]
used_proteins_b <- rownames(b)[which(b$Mean >= mean_thres | b$Variance >= var_thres)]
venn_list <- list(BatchA=used_proteins_a, BatchB=used_proteins_b)
negative_marker <- c("CD45", "CD34", "CD14", "CD11b", "CD79a", "CD19", "HLA-DR")
stopifnot(any(!(negative_marker %in% used_proteins_a)))
stopifnot(any(!(negative_marker %in% used_proteins_b)))

library(ggplot2)
library(grid)
library(VennDiagram)

plot_theme <- theme_classic(base_size=8, base_family="Arial") +
    theme(plot.title=element_text(size=9, face="bold", hjust=0.5), axis.title=element_text(size=8), axis.text=element_text(size=7, color="#222222"), axis.line=element_line(linewidth=0.22), axis.ticks=element_line(linewidth=0.20), axis.ticks.length=unit(0.8, "mm"), plot.margin=margin(2, 3, 2, 2, "mm"), legend.position="none")

save_plot <- function(p, name, width=66, height=55){
    ggsave(file.path(out_path, paste0(name, ".png")), p, width=width, height=height, units="mm", dpi=1000, bg="white", device=ragg::agg_png)
    ggsave(file.path(out_path, paste0(name, ".pdf")), p, width=width, height=height, units="mm", bg="white", device=cairo_pdf, family="Arial")
}

# Use common axis limits for the two mean-variance plots.
mean_variance_plot <- function(d, title){
    d$selected <- d$Mean >= mean_thres | d$Variance >= var_thres
    labels <- d[c("CD73", "CD90", "CD105"), ]
    labels$label <- rownames(labels)
    labels$label_x <- if(title == "Dataset A") c(5.4, 5.8, 3.4) else c(4.9, 5.4, 4.0)
    labels$label_y <- if(title == "Dataset A") c(0.145, 0.335, 0.04) else c(0.23, 0.41, 0.04)
    labels$hjust <- c(0, 1, 0)
    labels$line_x <- labels$label_x + ifelse(labels$hjust == 0, -0.10, 0.10)
    ggplot(d, aes(x=Mean, y=Variance)) +
        geom_hline(yintercept=var_thres, color="#BF4B45", linewidth=0.25, linetype="dashed") +
        geom_vline(xintercept=mean_thres, color="#BF4B45", linewidth=0.25, linetype="dashed") +
        geom_point(aes(color=selected), size=1.15, alpha=0.9) +
        geom_segment(data=labels, aes(xend=line_x, yend=label_y), linewidth=0.25, color="#222222") +
        geom_point(data=labels, shape=21, size=1.5, fill="#C8393B", color="#222222", stroke=0.25) +
        geom_text(data=labels, aes(x=label_x, y=label_y, label=label, hjust=hjust), family="Arial", size=2.65, color="#111111") +
        scale_color_manual(values=c("FALSE"="#555B63", "TRUE"="#C8393B")) +
        scale_x_continuous(limits=c(0, 8), breaks=seq(0, 8, 2), expand=expansion(mult=c(0.02, 0.02))) +
        scale_y_continuous(limits=c(0, 0.75), breaks=seq(0, 0.6, 0.2), expand=expansion(mult=c(0.02, 0.02))) +
        labs(title=title, x="Mean", y="Variance") + plot_theme
}
plot_a <- mean_variance_plot(a, "Dataset A")
plot_b <- mean_variance_plot(b, "Dataset B")
save_plot(plot_a, "A_mean_variance")
save_plot(plot_b, "B_mean_variance")

# Scale the Venn diagram by the number of selected proteins in each set.
venn_list <- list(DatasetA=used_proteins_a, DatasetB=used_proteins_b)
invisible(ragg::agg_capture(width=66, height=55, units="mm", res=200))
venn <- draw.pairwise.venn(area1=length(venn_list$DatasetA), area2=length(venn_list$DatasetB), cross.area=length(intersect(venn_list$DatasetA, venn_list$DatasetB)), category=c("Dataset A", "Dataset B"), scaled=TRUE, fill=c("#E8A7A8", "#A3CDDE"), alpha=c(0.65, 0.65), lwd=0.7, col=c("#85474A", "#3C738A"), cex=9/12, fontface="plain", fontfamily="Arial", cat.cex=8.5/12, cat.fontface="bold", cat.fontfamily="Arial", cat.pos=c(-45, 45), cat.dist=c(0.10, 0.10), ext.text=TRUE, ext.percent=c(0.2, 0.2, 0.05), ext.pos=c(-90, 90), ext.dist=c(-0.13, -0.13), ext.line.lwd=0.6, ext.length=c(0.75, 0.75), margin=0.12, ind=FALSE)
invisible(dev.off())
venn_plot <- grobTree(venn)
save_plot(venn_plot, "venn_used_proteins_publication")

old_device <- cowplot::set_null_device("agg")
preview <- cowplot::plot_grid(plot_a, plot_b, venn_plot, nrow=1, rel_widths=c(1, 1, 1))
cowplot::set_null_device(old_device)
ggsave(file.path(out_path, "preview.png"), preview, width=198, height=55, units="mm", dpi=200, bg="white", device=ragg::agg_png)

print("Proteins only in Dataset A:")
x <- setdiff(venn_list$DatasetA, venn_list$DatasetB)
print(x)
write.csv(x, file=paste0(out_path, "proteins_only_A.csv"))
print("Proteins only in Dataset B:")
y <- setdiff(venn_list$DatasetB, venn_list$DatasetA)
print(y)
write.csv(y, file=paste0(out_path, "proteins_only_B.csv"))

print("Proteins in both Dataset A and Dataset B:")
z <- intersect(venn_list$DatasetA, venn_list$DatasetB)
print(z)
write.csv(z, file=paste0(out_path, "proteins_in_both_datasets.csv"))

# Export mean and variance for all proteins in both batches.
prots <- rownames(a)
x <- cbind(prots, a[prots, ], b[prots, ])
colnames(x) <- c("Protein", "Mean_A", "Variance_A", "Mean_B", "Variance_B")
write.csv(x, file=paste0(out_path, "Table_protein_mean_variance.csv"), row.names=FALSE)

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

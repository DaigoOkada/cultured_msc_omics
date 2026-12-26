# Compare methylation marker correlations across seven cell lines.
out_path <- "./methylation_marker_correlations/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(data.table)
library(ggplot2)
up <- read.csv("./methylation_pd_markers/R2_selected_markers.csv", row.names=1, check.names=FALSE)
down <- read.csv("./methylation_pd_markers/R2_selected_negative_markers.csv", row.names=1, check.names=FALSE)
lines <- c("DP1", "DP11", "DP27", "DP31", "DP74", "DP264", "DP296")

# Align regression intercepts and slopes by cell line.
up_intercept <- as.matrix(up[, paste0(lines, "_intercept")])
down_intercept <- as.matrix(down[, paste0(lines, "_intercept")])
up_slope <- as.matrix(up[, paste0(lines, "_slope")])
down_slope <- as.matrix(down[, paste0(lines, "_slope")])
stopifnot(all(is.finite(c(up_intercept, down_intercept, up_slope, down_slope))), all(up_slope > 0), all(down_slope < 0))
# Correlate CpG profiles across lines, counting each distinct pair once.
pair_cor <- function(up_values, down_values){

    up_up <- c()
    down_down <- c()
    up_down <- c()

    for(i in 1:(nrow(up_values) - 1)){
        for(j in (i + 1):nrow(up_values)){
            cpg1 <- up_values[i, ]
            cpg2 <- up_values[j, ]
            r <- cor(cpg1, cpg2)
            up_up <- c(up_up, r)
        }
    }

    for(i in 1:(nrow(down_values) - 1)){
        for(j in (i + 1):nrow(down_values)){
            cpg1 <- down_values[i, ]
            cpg2 <- down_values[j, ]
            r <- cor(cpg1, cpg2)
            down_down <- c(down_down, r)
        }
    }

    # Include every pair of increasing and decreasing CpGs.
    for(i in 1:nrow(up_values)){
        for(j in 1:nrow(down_values)){
            cpg1 <- up_values[i, ]
            cpg2 <- down_values[j, ]
            r <- cor(cpg1, cpg2)
            up_down <- c(up_down, r)
        }
    }

    return(list("Up-Up"=up_up, "Down-Down"=down_down, "Up-Down"=up_down))
}

plot_hist <- function(values, name){
    df <- stack(values)
    names(df) <- c("r", "group")
    df$group <- factor(df$group, levels=names(values))
    stats <- data.frame(group=names(values), n=lengths(values), median_r=sapply(values, median))

    p <- ggplot(df, aes(x=r, fill=group)) +
        geom_histogram(binwidth=0.05) +
        geom_vline(data=stats, aes(xintercept=median_r), linetype="dashed", linewidth=1.2) +
        facet_wrap(~group, nrow=1) +
        scale_fill_manual(values=c("Up-Up"="#697D8C", "Down-Down"="#009E73", "Up-Down"="#A64B4B", "Up"="#697D8C", "Down"="#009E73"), guide="none") +
        labs(x="Pearson correlation coefficient", y="Count") +
        theme_classic(base_size=22)

    ggsave(file.path(out_path, paste0(name, ".png")), p, width=12, height=5.5, dpi=600, bg="white")
    write.csv(stats, file.path(out_path, paste0(name, "_summary.csv")), row.names=FALSE)
}

# Compare intercepts and absolute slopes both across CpGs and within each CpG.
plot_hist(pair_cor(up_intercept, down_intercept), "intercepts")
plot_hist(pair_cor(abs(up_slope), abs(down_slope)), "slopes")
up_r <- sapply(seq_len(nrow(up)), function(i) cor(up_intercept[i, ], abs(up_slope[i, ])))
down_r <- sapply(seq_len(nrow(down)), function(i) cor(down_intercept[i, ], abs(down_slope[i, ])))
plot_hist(list(Up=up_r, Down=down_r), "intercept_slope")
write.csv(data.frame(cg=c(rownames(up), rownames(down)), r=c(up_r, down_r)), file.path(out_path, "intercept_slope_each_CpG.csv"), row.names=FALSE)

# Use measured beta values from passages 8 through 15.
samples <- unlist(lapply(lines, function(id) paste0(id, "_P", 8:15)))
beta1 <- fread("./mac0706/rh_methy_data0315/beta_matrix.csv", data.table = FALSE, check.names = FALSE)
rownames(beta1) <- beta1[,1]
beta1 <- beta1[,-1]
beta2 <- fread("./rh_methy_data0717/beta_matrix.csv", data.table = FALSE, check.names = FALSE)
rownames(beta2) <- beta2[,1]
beta2 <- beta2[,-1]
beta <- cbind(beta1, beta2)

# Check that each marker and passage is available for all seven lines.
cpgs <- c(rownames(up), rownames(down))
stopifnot(all(cpgs %in% rownames(beta)), all(samples %in% colnames(beta)))
beta <- as.matrix(beta[cpgs, samples, drop=FALSE])
stopifnot(all(is.finite(beta)))
stopifnot(all(samples %in% colnames(beta)), all(is.finite(beta)))
score_cor <- data.frame(passage=8:15, r=NA_real_)
for(passage in 8:15){
    u <- beta[rownames(up), paste0(lines, "_P", passage), drop=FALSE]
    d <- beta[rownames(down), paste0(lines, "_P", passage), drop=FALSE]
    plot_hist(pair_cor(u, d), paste0("P", passage))
    score_cor$r[score_cor$passage == passage] <- cor(colMeans(u), colMeans(d))
}

# Plot the correlation between the two marker means across lines at each passage.
write.csv(score_cor, file.path(out_path, "score_correlations.csv"), row.names=FALSE)
p <- ggplot(score_cor, aes(x=passage, y=r)) + geom_point(size=4) + geom_line() + scale_x_continuous(breaks=8:15) + coord_cartesian(ylim=c(-1, 1)) +
labs(x="Passage", y="Pearson r\nUp mean vs Down mean") + theme_classic(base_size=22)
ggsave(file.path(out_path, "score_correlations.png"), p, width=8, height=6, dpi=600, bg="white")

result <- data.frame()
analyses <- c("intercepts", "slopes", "intercept_slope", paste0("P", 8:15))
for(name in analyses){
    d <- read.csv(file.path(out_path, paste0(name, "_summary.csv")))
    unit <- if(name == "intercept_slope") "CpGs" else "CpG_pairs"
    row <- data.frame(analysis=name, group=d$group, n=d$n, n_unit=unit, statistic="median_Pearson_r", r=d$median_r)
    result <- rbind(result, row)
}
# Report the correlation across lines separately from the median pairwise CpG correlations.
scores <- read.csv(file.path(out_path, "score_correlations.csv"))
row <- data.frame(analysis=paste0("mean_scores_P", scores$passage), group="Up-Down", n=7, n_unit="lines", statistic="Pearson_r", r=scores$r)
result <- rbind(result, row)

result$analysis[result$analysis == "slopes"] <- "abs_slopes"
result$analysis[result$analysis == "intercept_slope"] <- "intercept_abs_slope"
result$r_3digits <- sprintf("%.3f", result$r)
write.csv(result, file.path(out_path, "manuscript_values.csv"), row.names=FALSE)

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

# Identify CpG markers of cumulative population doublings (PD) across seven cell lines.
out_path <- "./methylation_pd_markers/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(ggplot2)
library(grid)
library(pheatmap)
library(data.table)
library(ggrepel)

line_colors <- c("DP1"="#D55E00", "DP11"="#777777", "DP27"="#111111", "DP31"="#009E73", "DP74"="#B79F00", "DP264"="#0072B2", "DP296"="#CC79A7")
line_shapes <- c("DP1"=16, "DP11"=17, "DP27"=15, "DP31"=18, "DP74"=8, "DP264"=3, "DP296"=7)

beta1 <- fread("./mac0706/rh_methy_data0315/beta_matrix.csv", data.table = FALSE, check.names = FALSE)
rownames(beta1) <- beta1[,1]
beta1 <- beta1[,-1]
annot1 <- fread("./mac0706/rh_methy_data0315/annotation.csv", data.table = FALSE, check.names = FALSE)
rownames(annot1) <- annot1[,1]
annot1 <- annot1[,-1]

beta2 <- fread("./rh_methy_data0717/beta_matrix.csv", data.table = FALSE, check.names = FALSE)
rownames(beta2) <- beta2[,1]
beta2 <- beta2[,-1]
annot2 <- fread("./rh_methy_data0717/annotation.csv", data.table = FALSE, check.names = FALSE)
rownames(annot2) <- annot2[,1]
annot2 <- annot2[,-1]

# Combine the two beta matrices using shared CpGs.
stopifnot(all(annot1==annot2,na.rm=T))
tmp <- intersect(rownames(beta1), rownames(beta2))
beta <- cbind(beta1[tmp, ], beta2[tmp, ])
passage <- as.numeric(sub(".*_P", "", colnames(beta)))
donor <- sub("_P.*", "", colnames(beta))

# Define the passage series for each line.
dp1_samples <- c("DP1_P10","DP1_P11","DP1_P12","DP1_P13","DP1_P14","DP1_P15","DP1_P16","DP1_P6","DP1_P7","DP1_P8","DP1_P9")
dp11_samples <- c("DP11_P10","DP11_P11","DP11_P12","DP11_P13","DP11_P14","DP11_P15","DP11_P16","DP11_P6","DP11_P7","DP11_P8","DP11_P9")
dp27_samples <- c("DP27_P10","DP27_P11","DP27_P12","DP27_P13","DP27_P14","DP27_P15","DP27_P6","DP27_P7","DP27_P8","DP27_P9")
dp31_samples <- c("DP31_P6","DP31_P7","DP31_P8","DP31_P9","DP31_P10","DP31_P11","DP31_P12","DP31_P13","DP31_P14","DP31_P15","DP31_P16","DP31_P17","DP31_P18","DP31_P19")
dp74_samples <- c("DP74_P8","DP74_P9","DP74_P10","DP74_P11","DP74_P12","DP74_P13","DP74_P14","DP74_P15","DP74_P16","DP74_P17","DP74_P18","DP74_P19","DP74_P20","DP74_P21")
dp264_samples <- c("DP264_P4","DP264_P5","DP264_P6","DP264_P7","DP264_P8","DP264_P9","DP264_P10","DP264_P11","DP264_P12","DP264_P13","DP264_P14","DP264_P15","DP264_P16","DP264_P17")
dp296_samples <- c("DP296_P6","DP296_P7","DP296_P8","DP296_P9","DP296_P10","DP296_P11","DP296_P12","DP296_P13","DP296_P14","DP296_P15","DP296_P16","DP296_P17","DP296_P18","DP296_P19")
dp_list <- list(dp1_samples, dp11_samples, dp27_samples, dp31_samples, dp74_samples, dp264_samples, dp296_samples)
names(dp_list) <- c("DP1", "DP11", "DP27", "DP31", "DP74", "DP264", "DP296")

# Match passages to cumulative PD and filter CpGs within each line.
res <- list()

for(line_name in names(dp_list)){
    target_samples <- dp_list[[line_name]]
    stopifnot(all(target_samples %in% colnames(beta)))
    passage <- as.numeric(sub(".*_P", "", target_samples))
    cpd <- read.csv(paste0("./CPD_7l_1026/", line_name, "_cumulative_PD.csv"))
    stopifnot(!anyDuplicated(cpd$passage), all(cpd$line == line_name))
    cumulative_PD <- cpd$cumulative_PD[match(passage, cpd$passage)]
    stopifnot(all(is.finite(cumulative_PD)))
    beta_dp <- beta[,target_samples,drop=FALSE]
    beta_dp <- beta_dp[complete.cases(beta_dp),,drop=FALSE]
    sds <- apply(beta_dp, 1, sd, na.rm=TRUE)
    beta_dp <- beta_dp[which(sds > 0.01),,drop=FALSE]
    beta_dp <- as.matrix(beta_dp)

    # Fit a separate linear model of beta value against cumulative PD for each CpG.
    fit <- apply(beta_dp, 1, function(x){
        if(any(is.na(x))) return(c(R2=NA, slope=NA, intercept=NA))
        model <- lm(x ~ cumulative_PD)
        c(R2=summary(model)$r.squared, slope=coef(model)[2], intercept=coef(model)[1])
    })

    rownames(fit) <- paste0(line_name, "_", c("R2", "slope", "intercept"))
    res[[line_name]] <- t(fit)
    cat("Processed line:", line_name, "\n")
}

# Combine regression results for CpGs retained in all lines.
common_cpg <- Reduce(intersect, lapply(res, rownames))
res_common <- data.frame(cg=common_cpg)

for(line_name in names(res)){
    tmp <- res[[line_name]][common_cpg,,drop=FALSE]
    res_common <- cbind(res_common, tmp)
}

rownames(res_common) <- res_common$cg

# Require R-squared above 0.8 and a consistent slope sign in all seven lines.
thres <- 0.8

r2_df <- res_common[,c("DP1_R2", "DP11_R2", "DP27_R2", "DP31_R2", "DP74_R2", "DP264_R2", "DP296_R2")]
slope_df <- res_common[,c("DP1_slope", "DP11_slope", "DP27_slope", "DP31_slope", "DP74_slope", "DP264_slope", "DP296_slope")]
r2_top_idx <- apply(r2_df, 1, function(x) all(x > thres))
posi_markers <- rownames(r2_df)[r2_top_idx & apply(slope_df, 1, function(x) all(x > 0))]
nega_markers <- rownames(r2_df)[r2_top_idx & apply(slope_df, 1, function(x) all(x < 0))]
print(length(posi_markers))
print(length(nega_markers))
print(posi_markers)
print(nega_markers)

write.csv(res_common, file.path(out_path, "R2_all_markers.csv"), row.names=FALSE)
write.csv(res_common[res_common$cg %in% posi_markers,,drop=FALSE], file.path(out_path, "R2_selected_markers.csv"), row.names=FALSE)
write.csv(res_common[res_common$cg %in% nega_markers,,drop=FALSE], file.path(out_path, "R2_selected_negative_markers.csv"), row.names=FALSE)

# Calculate the aging score as the mean beta value of increasing markers minus that of decreasing markers.
stopifnot(length(posi_markers) > 0, length(nega_markers) > 0)
samples <- unlist(dp_list, use.names=FALSE)
scores <- data.frame(sample=samples, line=sub("_P.*", "", samples), passage=as.numeric(sub(".*_P", "", samples)))
scores$line <- factor(scores$line, levels=names(dp_list))
scores$mean_beta_up <- colMeans(beta[posi_markers, samples, drop=FALSE])
scores$mean_beta_down <- colMeans(beta[nega_markers, samples, drop=FALSE])
scores$aging_score <- scores$mean_beta_up - scores$mean_beta_down
stopifnot(all(is.finite(scores$aging_score)))
scores <- scores[order(scores$line, scores$passage), ]
write.csv(scores, file.path(out_path, "methylation_aging_scores.csv"), row.names=FALSE)

measures <- c(posi_markers_mean="mean_beta_up", nega_markers_mean="mean_beta_down", aging_score="aging_score")
titles <- c(posi_markers_mean="Up CpG mean", nega_markers_mean="Down CpG mean", aging_score="Aging score")
for(plot_name in names(measures)){
    df <- scores
    df$beta <- df[[measures[[plot_name]]]]
    p <- ggplot(df, aes(x=passage, y=beta, color=line, shape=line)) +
        geom_point(size=5) +
        geom_smooth(method="gam", formula=y ~ s(x, k=3), se=FALSE) +
        scale_color_manual(values=line_colors) +
        scale_shape_manual(values=line_shapes) +
        theme_classic(base_size=24) +
        labs(title=titles[[plot_name]], x="Passage", y=ifelse(plot_name == "aging_score", "Mean beta: Up - Down", "Mean beta"), color="Line", shape="Line") +
        theme(plot.title=element_text(size=28, face="bold", hjust=0.5), axis.title=element_text(size=26, face="bold"), axis.text=element_text(size=22), legend.title=element_text(size=22), legend.text=element_text(size=20))
    ggsave(file.path(out_path, paste0(plot_name, ".png")), plot=p, width=8, height=6, units="in", dpi=600, bg="white")
}

# Plot passage trajectories by cell line for each selected CpG.
out_dir <- file.path(out_path, "selected_markers")
dir.create(out_dir, showWarnings=FALSE)
for(marker in c(posi_markers, nega_markers)){
    df <- data.frame()

    for(line_name in names(dp_list)){
        samples <- dp_list[[line_name]]
        tmp <- data.frame(passage=as.numeric(sub(".*_P", "", samples)), beta=as.numeric(beta[marker,samples]), line=line_name)
        df <- rbind(df, tmp)
    }
  df$line <- factor(df$line, levels=c("DP1", "DP11", "DP27", "DP31", "DP74", "DP264", "DP296"))
  p <- ggplot(df, aes(x=passage, y=beta, color=line, shape=line)) +
      geom_point(size=3) +
      scale_color_manual(values=line_colors) +
      scale_shape_manual(values=line_shapes) +
      geom_smooth(method="gam", formula=y ~ s(x, k=3), se=FALSE) +
      theme_classic(base_size=24) +
      labs(title=marker, x="Passage", y="Beta") +
      theme(plot.title=element_text(size=28, face="bold", hjust=0.5), axis.title=element_text(size=26, face="bold"), axis.text=element_text(size=22), legend.title=element_text(size=22), legend.text=element_text(size=20))

  ggsave(file.path(out_dir, paste0(marker, ".png")), plot=p, width=5, height=4, units="in", dpi=600, bg="white")
}

sink(paste0(out_path, "session_info.txt"))
print(sessionInfo())
sink()

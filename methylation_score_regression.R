# Regress each methylation score on cumulative population doublings (PD) within each cell line.
out_path <- "./methylation_score_regression/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

scores <- read.csv("./methylation_pd_markers/methylation_aging_scores.csv")
pd_path <- "./CPD_7l_1026"
score_names <- c("mean_beta_up", "mean_beta_down", "aging_score")
score_names_used <- c("Gain", "Loss", "Total")
results <- list()

for (line_name in unique(scores$line)) {
    df <- scores[scores$line == line_name, ]
    pd <- read.csv(file.path(pd_path, paste0(line_name, "_cumulative_PD.csv")))
    stopifnot(all(pd$line == line_name), !anyDuplicated(pd$passage))
    df$cumulative_PD <- pd$cumulative_PD[match(df$passage, pd$passage)]
    stopifnot(all(is.finite(df$cumulative_PD)), length(unique(df$cumulative_PD)) >= 2)

    for (score_name in score_names) {
        df$value <- df[[score_name]]
        stopifnot(all(is.finite(df$value)))
        fit <- lm(value ~ cumulative_PD, data = df)
        results[[paste(line_name, score_name, sep = "_")]] <- data.frame(line = line_name, score = score_name, n = nrow(df), intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]), R2 = summary(fit)$r.squared)
    }
}

results <- do.call(rbind, results)
rownames(results) <- NULL
write.csv(results, file.path(out_path, "score_vs_cumulative_PD_lm.csv"), row.names = FALSE)
print(results, row.names = FALSE)

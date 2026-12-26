# Fit smoothing splines to DP1 protein abundance across passages.
out_path <-  "./proteome_dp1_splines/"
if(file.exists(out_path)){
    unlink(out_path, recursive=TRUE)
    dir.create(out_path)
}else{
    dir.create(out_path)
}

library(readxl)
library(mgcv)

raw <- read_excel("./shizui_data_win/DP1_keidai_prot/解析結果/KK3801_解析結果.xlsx", sheet=1)

# Order the DP1 samples by passage and check coverage from P6 to P21.
samples <- grep("^KK3801-[0-9]+_DP1_P[0-9]+$", names(raw), value=TRUE)
passage <- as.integer(sub(".*_P", "", samples))
samples <- samples[order(passage)]
passage <- sort(passage)
stopifnot(identical(passage, 6:21))

markers <- c(NFIC="NFIC", EPHA2="EPHA2", ITGA4="CD49d", ITGA6="CD49f", ICAM1="CD54", DPP4="CD26", ANPEP="CD13", CD274="PD-L1")

for (gene in names(markers)) {
    i <- which(raw[["Master Gene Symbol"]] == gene)
    stopifnot(length(i) == 1)
    quantity <- as.numeric(unlist(raw[i, samples], use.names=FALSE))
    keep <- is.finite(quantity) & quantity > 0
    d <- data.frame(passage=passage[keep], log_expression=log1p(quantity[keep]))

    fit <- gam(log_expression ~ s(passage, bs="cs", k=4), data=d, method="REML")
    curve_data <- data.frame(passage=seq(min(d$passage), max(d$passage), length.out=200))
    fitted_y <- predict(fit, newdata=curve_data)

    ragg::agg_png(file.path(out_path, paste0("DP1_", gene, ".png")),
                  width=45, height=38, units="mm", res=1200, pointsize=8, background="white")
    par(family="Arial", mar=c(2.85, 3.6, 1.6, 0.7), mgp=c(2.1, 0.45, 0), tcl=-0.25,
        cex.axis=0.9, cex.lab=1, cex.main=0.9, las=1, bty="l")
    plot(d$passage, d$log_expression, type="n", xlim=c(6, 21),
         ylim=extendrange(c(d$log_expression, fitted_y), f=0.025),
         xaxt="n", xlab="", ylab="Protein abundance", main=markers[[gene]])
    axis(1, at=seq(6, 21, 3))
    title(xlab="Passage", line=1.55)
    lines(curve_data$passage, fitted_y, col="black", lwd=1.5)
    points(d$passage, d$log_expression, pch=21, bg="white", col="black", cex=0.9, lwd=1)
    dev.off()
}

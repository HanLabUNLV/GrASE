#!/usr/bin/env Rscript
## Figures of the outward walk tables written by 93_outward_tables.sh:
##   outward_walk_longread.pdf  percent of called sides with a long-read model end at the boundary the walk
##                              names, by quartile of d_support, walk_stops against walk_continues, one panel
##                              per panel of DICE; 95% Wilson intervals; grey numbers are stops/continues
##   outward_walk_outcome.pdf   the class of every called terminal side as a share of the panel, stacked
##   outward_walk_mh_forest.pdf per-contrast MH odds ratio of long-read support, walk_stops against
##                              walk_continues termini, 5' and 3' ends, with the pooled lineage estimate
## Usage: Rscript plot_outward_tables.R <tables dir> <out dir>
a <- commandArgs(TRUE)
stopifnot(length(a) == 2)
TAB <- a[1]; OUT <- a[2]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

COLW <- c(walk_stops = "#c0392b", walk_continues = "#2c7fb8")
TITLE <- c(lineage = "Lineage (nanopore, 10 contrasts)", activation = "Activation (Iso-Seq, CD4)")
wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  c((p + z^2 / (2 * n) - h) / d, (p + z^2 / (2 * n) + h) / d)
}

pdf(file.path(OUT, "outward_walk_longread.pdf"), width = 8, height = 3.9)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.6, 0.8), oma = c(2.2, 0, 0, 0))
for (pan in names(TITLE)) {
  x <- read.table(file.path(TAB, paste0(pan, ".side_support.tsv")), header = TRUE, sep = "\t")
  x <- x[x$quartile %in% c("Q1", "Q2", "Q3", "Q4"), ]
  plot(NA, xlim = c(0.7, 4.55), ylim = c(0, 80), xaxt = "n", las = 1,
       xlab = "Expression quartile (D reads)", ylab = "Long-read end at boundary (% of sides)",
       main = TITLE[[pan]], cex.main = 0.95)
  axis(1, at = 1:4, labels = c("Q1\nlowest", "Q2", "Q3", "Q4\nhighest"), padj = 0.4, cex.axis = 0.85)
  abline(h = seq(0, 80, 20), col = "grey92")
  pct <- list()
  for (w in names(COLW)) {
    y <- x[x$walk == w, ]; y <- y[order(y$quartile), ]
    p <- 100 * y$supported / y$sides; pct[[w]] <- p
    ci <- 100 * sapply(seq_len(nrow(y)), function(i) wilson(y$supported[i], y$sides[i]))
    arrows(1:4, ci[1, ], 1:4, ci[2, ], angle = 90, code = 3, length = 0.03, col = COLW[[w]])
    lines(1:4, p, col = COLW[[w]], lwd = 2); points(1:4, p, col = COLW[[w]], pch = 19)
    text(4.15, p[4], sprintf("%.0f%%", p[4]), col = COLW[[w]], cex = 0.75, adj = 0)
  }
  text(1:4, 3, sprintf("%.1fx", pct$walk_stops / pct$walk_continues), cex = 0.72, col = "grey30")
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", c("walk_stops: nothing called beyond the boundary      ", "walk_continues: flank also called"),
       col = COLW, lwd = 2, pch = 19, ncol = 2, bty = "n", cex = 0.78)
invisible(dev.off())

t9 <- read.table(file.path(TAB, "outward_walk_outcome.tsv"), header = TRUE, sep = "\t",
                 comment.char = "#", check.names = FALSE)
t9 <- t9[t9$class != "Total", ]
m <- as.matrix(t9[, c("lineage", "activation")]); rownames(m) <- t9$class
f <- sweep(m, 2, colSums(m), "/") * 100
COL9 <- c("#67000d", "#c0392b", "#f1948a", "#2c7fb8", "#bdbdbd", "#e0e0e0")
## narrow, so a table fits beside it on the page: legend in one column under the bars
pdf(file.path(OUT, "outward_walk_outcome.pdf"), width = 4.6, height = 3.1)
layout(matrix(1:2, 2), heights = c(1.35, 1))
par(mar = c(4, 5.6, 1, 0.8))
barplot(f, horiz = TRUE, col = COL9, border = "white", las = 1, xlab = "Called terminal sides (%)",
        names.arg = sprintf("%s\n(n=%s)", colnames(m), trimws(format(colSums(m), big.mark = ","))), cex.names = 0.75,
        cex.axis = 0.8, cex.lab = 0.85)
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", rownames(f), fill = COL9, border = NA, ncol = 1, bty = "n", cex = 0.68)
invisible(dev.off())

d <- read.table(file.path(TAB, "outward_walk_mh_by_contrast.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
LIN <- c("CD4_vs_B", "CD8_vs_B", "NK_vs_B", "MONO.CLASSIC_vs_B", "CD8_vs_CD4", "NK_vs_CD4",
         "MONO.CLASSIC_vs_CD4", "NK_vs_CD8", "MONO.CLASSIC_vs_CD8", "MONO.CLASSIC_vs_NK")
rows <- c(paste0("lineage|", LIN), "lineage|pooled", "activation|CD4_N_STIM_vs_CD4")
lab <- c(sub("MONO.CLASSIC", "Mono", sub("_vs_", " vs ", LIN)), "Lineage, pooled", "CD4 stim vs CD4 (activation)")
y <- rev(seq_along(rows)); n <- length(rows)
y[n] <- y[n] - 0.6; y[n - 1] <- y[n - 1] - 0.3; names(y) <- rows
COLE <- c("5prime" = "#c0392b", "3prime" = "#2c7fb8")
pdf(file.path(OUT, "outward_walk_mh_forest.pdf"), width = 7.5, height = 5.2)
par(mar = c(4.2, 13, 2, 1), oma = c(2, 0, 0, 0))
plot(NA, xlim = c(0.7, 5), ylim = c(min(y) - 0.6, max(y) + 0.6), log = "x", yaxt = "n",
     xlab = "MH odds ratio, walk_stops vs walk_continues", ylab = "", bty = "l")
abline(v = 1, lty = 2, col = "grey50"); abline(v = c(2, 3, 4), col = "grey93")
abline(h = y[["lineage|pooled"]] + 0.6, col = "grey80")
axis(2, at = y, labels = lab, las = 1, tick = FALSE, cex.axis = 0.8,
     font = ifelse(grepl("pooled|activation", rows), 2, 1))
for (e in names(COLE)) {
  x <- d[d$end == e & paste0(d$panel, "|", d$contrast) %in% rows, ]
  yy <- y[paste0(x$panel, "|", x$contrast)] + if (e == "5prime") 0.13 else -0.13
  segments(x$lo, yy, x$hi, yy, col = COLE[[e]], lwd = 1.6)
  big <- x$contrast == "pooled" | x$panel == "activation"
  points(x$or, yy, pch = ifelse(big, 18, 19), col = COLE[[e]], cex = ifelse(big, 1.6, 1.0))
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", c("5' termini (alternative start)      ", "3' termini (alternative end)"), col = COLE,
       pch = 19, lwd = 1.6, ncol = 2, bty = "n", cex = 0.8)
invisible(dev.off())
cat("wrote outward_walk_longread.pdf, outward_walk_outcome.pdf, outward_walk_mh_forest.pdf in", OUT, "\n")

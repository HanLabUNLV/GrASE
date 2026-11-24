## XBP1 limitation figure. a) splicing graph around the IRE1 26-nt intron; b) log2 fold change
## of mean reads, stimulated vs resting, GrASE (from the XBP1 test rows) and rMATS (passed in);
## c) proportions: GrASE share of XBP1u and of XBP1s against the shared parts, rMATS PSI.
## Usage: Rscript plot_xbp1.R <internal annotated results> <outprefix> <rMATS: CD4_IJC,CD4_SJC,CD8_IJC,CD8_SJC> <PSI: CD4r,CD4s,CD8r,CD8s> <XBP1 graphml>
suppressPackageStartupMessages({ library(igraph); library(data.table) })
a <- commandArgs(TRUE); r <- fread(a[1]); out <- a[2]
rm <- as.numeric(strsplit(a[3], ",")[[1]]); psi <- as.numeric(strsplit(a[4], ",")[[1]])
COL <- c(u = "#EE7733", s = "#CC3311", alt = "#AA3377", S = "#4477AA", other = "#999999")

## a) graph
g <- read_graph(a[5], format = "graphml")
vs <- as.character(14:22); x <- setNames(seq_along(vs), vs)
el <- as_edgelist(g); ty <- E(g)$ex_or_in; fr <- E(g)$dexseq_fragment
e <- which(el[, 1] %in% vs & el[, 2] %in% vs)
panel_a <- function() {
  par(mar = c(3.6, 0.5, 2.2, 0.5))
  plot(NA, xlim = c(0.5, length(vs) + 0.5), ylim = c(-3.0, 4.2), axes = FALSE, xlab = "", ylab = "")
  for (i in e[ty[e] == "in"]) {
    a1 <- x[[el[i, 1]]]; b1 <- x[[el[i, 2]]]; k <- paste(el[i, 1], el[i, 2])
    col <- if (k == "18 20") COL[["s"]] else if (k == "17 19") COL[["alt"]] else COL[["other"]]
    h <- 0.7 + 0.45 * (b1 - a1); t <- seq(0, pi, length.out = 60)
    lines((a1 + b1) / 2 + (b1 - a1) / 2 * cos(pi - t), h * sin(t), col = col,
          lwd = if (col == COL[["other"]]) 1 else 2.6, lty = if (col == COL[["other"]]) 3 else 1)
  }
  ## XBP1u keeps the whole exon from 16 to 21: drawn as a bar under the parts
  segments(x[["16"]], -0.55, x[["21"]], -0.55, col = COL[["u"]], lwd = 4)
  for (i in e[ty[e] == "ex_part"]) {
    a1 <- x[[el[i, 1]]]; b1 <- x[[el[i, 2]]]
    pc <- if (fr[i] %in% c("007", "011")) COL[["S"]] else "#228833"
    segments(a1, 0, b1, 0, col = pc, lwd = 4)
    text((a1 + b1) / 2, 0.32, fr[i], col = pc, cex = 0.7)
  }
  symbols(x, rep(0, length(x)), circles = rep(0.18, length(x)), inches = FALSE, add = TRUE, bg = "white")
  text(x, 0, names(x), cex = 0.55)
  text((x[["18"]] + x[["20"]]) / 2, -1.0, "26-nt intron (E008 + E009)", cex = 0.7)
  legend("bottom", ncol = 2, bty = "n", cex = 0.68, inset = c(0, -0.16), xpd = NA,
         lwd = c(4, 2.6, 2.6, 4, 4, 1), lty = c(1, 1, 1, 1, 1, 3),
         col = c(COL[c("u", "s", "alt", "S")], "#228833", COL[["other"]]),
         legend = c("XBP1u: keeps the intron", "XBP1s: 26-nt splice (E008+E009)",
                    "ENST00000611155: splice 2 nt over (E009+E010)", "shared parts S (E007, E011)",
                    "other exonic part", "other intron"))
  mtext("XBP1 splicing graph around the IRE1 site (5' -> 3', minus strand); bubble 16 -> 21", side = 3,
        line = 0.6, adj = 0, cex = 0.85)
}
pdf(paste0(out, "_graph.pdf"), width = 8, height = 3.8); panel_a(); invisible(dev.off())

## b) fold changes
pick <- function(ev, cmp, col) r[event == ev & comparison == cmp, .(ct = sub("_N_STIM_vs_.*", "", contrast), v = get(col))]
x <- rbind(cbind(f = "XBP1u (E009)", pick(2, "diff1_vs_ref", "lfc_diff")),
           cbind(f = "shared parts (E007, E011)", pick(2, "diff1_vs_ref", "lfc_ref")),
           cbind(f = "XBP1s junction", pick(1, "diff2_vs_ref", "lfc_diff")),
           data.table(f = rep(c("rMATS inclusion reads", "rMATS skipping reads (XBP1s junction)"), 2),
                      ct = rep(c("CD4", "CD8"), each = 2), v = rm))
m <- as.matrix(dcast(x, ct ~ f, value.var = "v")[, -1]); rownames(m) <- c("CD4", "CD8")
m <- m[, c("XBP1u (E009)", "shared parts (E007, E011)", "XBP1s junction", "rMATS inclusion reads",
           "rMATS skipping reads (XBP1s junction)")]
colb <- c(COL[["u"]], COL[["S"]], COL[["s"]], "#F6C9AE", "#EBA99F")
pdf(paste0(out, "_lfc.pdf"), width = 6.6, height = 3.5)
par(mar = c(3, 4.2, 2.4, 0.5))
b <- barplot(t(m), beside = TRUE, col = colb, border = NA, ylim = c(-1, 2.3), las = 1, cex.axis = 0.8,
             ylab = "log2 fold change, stimulated vs resting")
abline(h = 0, col = "#555555")
text(b, t(m) + ifelse(t(m) >= 0, 0.08, -0.08), sprintf("%.2f", t(m)), cex = 0.62)
legend("topleft", legend = colnames(m), fill = colb, border = NA, bty = "n", cex = 0.64, ncol = 2)
mtext("Mean reads on each XBP1 feature: GrASE (solid) and rMATS (pale)", side = 3, line = 0.8, adj = 0, cex = 0.85)
invisible(dev.off())

## c) proportions
pr <- rbind(r[event == 2 & comparison == "diff1_vs_ref", .(f = "XBP1u share (GrASE)", ct = sub("_N_STIM_vs_.*", "", contrast), rest = pi_ctrl, stim = pi_trt)],
            r[event == 1 & comparison == "diff2_vs_ref", .(f = "XBP1s share (GrASE)", ct = sub("_N_STIM_vs_.*", "", contrast), rest = pi_ctrl, stim = pi_trt)],
            data.table(f = "rMATS PSI (retention)", ct = c("CD4", "CD8"), rest = psi[c(1, 3)], stim = psi[c(2, 4)]))
colc <- c("XBP1u share (GrASE)" = COL[["u"]], "XBP1s share (GrASE)" = COL[["s"]], "rMATS PSI (retention)" = "#777777")
pdf(paste0(out, "_prop.pdf"), width = 5.4, height = 3.5)
par(mar = c(3, 4.2, 2.4, 0.5))
plot(NA, xlim = c(0.6, 4.4), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "proportion")
axis(2, las = 1, cex.axis = 0.8); axis(1, at = 1:4, labels = c("CD4", "CD4 stim", "CD8", "CD8 stim"), cex.axis = 0.8)
for (i in seq_len(nrow(pr))) {
  xx <- if (pr$ct[i] == "CD4") 1:2 else 3:4
  lines(xx, c(pr$rest[i], pr$stim[i]), col = colc[[pr$f[i]]], lwd = 2, type = "b", pch = 19)
  text(xx, c(pr$rest[i], pr$stim[i]) + 0.045, sprintf("%.3f", c(pr$rest[i], pr$stim[i])), cex = 0.6)
}
legend("right", legend = names(colc), col = colc, lwd = 2, pch = 19, bty = "n", cex = 0.68)
mtext("Shares against the shared parts (GrASE) and PSI (rMATS)", side = 3, line = 0.8, adj = 0, cex = 0.85)
invisible(dev.off())
print(round(m, 2)); print(pr)

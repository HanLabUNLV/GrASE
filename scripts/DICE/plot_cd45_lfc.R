## log2 fold change of mean reads, stimulated against resting, for the CD45 features
## that separate the A-containing isoforms from the A-skipping ones; GrASE values from
## the PTPRC test rows (lfc_diff of each tested side, lfc_ref of its shared set), rMATS
## values from the mean inclusion (IJC) and skipping (SJC) reads of its exon A skipping
## event (SE, JCEC) per sample, passed as CD4_IJC,CD4_SJC,CD8_IJC,CD8_SJC
## Usage: Rscript plot_cd45_lfc.R <PTPRC rows of the internal annotated results> <out.pdf> <CD4_IJC,CD4_SJC,CD8_IJC,CD8_SJC>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); r <- fread(a[1])
pick <- function(ev, cmp, col) r[event == ev & comparison == cmp, .(contrast, v = get(col))]
x <- rbind(
  cbind(feature = "exon A (E019, E020)", pick(2, "diff2_vs_ref", "lfc_diff")),
  cbind(feature = "shared parts (E015, E021)", pick(2, "diff2_vs_ref", "lfc_ref")),
  cbind(feature = "exon 3 -> B junction (skips A)", pick(6, "diff1_vs_ref", "lfc_diff")),
  cbind(feature = "exon 3 -> exon 7 junction (CD45RO)", pick(7, "diff1_vs_ref", "lfc_diff")))
x[, ct := sub("_N_STIM_vs_.*", "", contrast)]
rm <- as.numeric(strsplit(a[3], ",")[[1]])
x <- rbind(x[, .(feature, ct, v)],
  data.table(feature = rep(c("rMATS inclusion reads (exon A)", "rMATS skipping reads (exon 3 -> B)"), 2),
             ct = rep(c("CD4", "CD8"), each = 2), v = rm))
m <- as.matrix(dcast(x, ct ~ feature, value.var = "v")[, -1])
rownames(m) <- c("CD4", "CD8")
m <- m[, c("exon A (E019, E020)", "shared parts (E015, E021)", "exon 3 -> B junction (skips A)",
           "exon 3 -> exon 7 junction (CD45RO)", "rMATS inclusion reads (exon A)",
           "rMATS skipping reads (exon 3 -> B)")]
col <- c("#EE6677", "#4477AA", "#CCBB44", "#88CCEE", "#F7C6CD", "#E8E1AE")
pdf(a[2], width = 7.2, height = 3.6)
par(mar = c(3, 4.2, 2.4, 0.5))
b <- barplot(t(m), beside = TRUE, col = col, border = NA, ylim = c(-0.3, 2.45),
             ylab = "log2 fold change, stimulated vs resting", las = 1, cex.axis = 0.8, cex.names = 0.9)
abline(h = 0, col = "#555555")
text(b, t(m) + ifelse(t(m) >= 0, 0.07, -0.07), sprintf("%.2f", t(m)), cex = 0.62)
legend("topleft", legend = colnames(m), fill = col, border = NA, bty = "n", cex = 0.66, ncol = 2)
mtext("Mean reads on each CD45 feature, T cell activation: GrASE (solid) and rMATS (pale)", side = 3, line = 0.8, adj = 0, cex = 0.85)
invisible(dev.off())
print(round(m, 2))

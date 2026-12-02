#!/usr/bin/env Rscript
#
# scripts/plot_dte_fp_example.R
#
# Three-panel figure of the DTE false-positive reference (denominator) effect
# for one gene, from its fp_breakdown table (make_fp_breakdown_example.R in the
# simulation repo, which applies the current call rule):
#   Panel a: exonic parts of the gene, changed transcript's parts vs the rest, one row
#            of tiles; the distinct set and shared reference of the panel c side marked
#   Panel b: the sides called before the lfc_diff_net filter, coloured TP / FP,
#            with each side's shared reference in grey, faded where the filter
#            removes them; rows labelled bipart<event> D<1|2>, internal and terminal
#            sides in separate blocks
#   Panel c: read counts of one false-positive side, distinct set vs shared
#            reference, mean per group: the reference falls, the distinct set holds.
#            To the right of a and b, half their width. Titles and the filter counts go in the
#            caption; the script prints the counts.
#
# Usage: Rscript scripts/plot_dte_fp_example.R <fp_breakdown.txt> <src:event:comparison> [out.pdf]
#   src is internal or TSSTTS; the side drawn in panel C, e.g. TSSTTS:17:diff2_vs_ref
# Default: the UMPS example, ENSG00000114491.13, side TSSTTS:17:diff2_vs_ref

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })

args <- commandArgs(trailingOnly = TRUE)
SIM <- path.expand("~/GrASE_simulation")
fp_file <- if (length(args) >= 1) args[1] else file.path(SIM, "example/ENSG00000114491.13_fp_breakdown.txt")
side_c  <- strsplit(if (length(args) >= 2) args[2] else "TSSTTS:17:diff2_vs_ref", ":")[[1]]
fp <- read.delim(fp_file, stringsAsFactors = FALSE)
GENE <- fp$gene[1]
out_file <- if (length(args) >= 3) args[3] else paste0("dte_fp_example_", GENE, ".pdf")

# --- ground truth ---------------------------------------------------------
gt <- read.delim(file.path(SIM, "results/sim_exon_info", paste0(GENE, ".exonic_parts_fc.txt")),
                 stringsAsFactors = FALSE)
gt$exon_n <- as.integer(sub("E0*", "", gt$exonic_part))
gt$group  <- ifelse(is.na(gt$fold_change), "negative", "changed")
NX <- max(gt$exon_n)
fc <- unique(na.omit(gt$fold_change))            # "<transcript>:<fold change>"
fcv <- sub(".*:", "", fc[1])                       # "1/4.976" or "4.976"
fcv <- if (startsWith(fcv, "1/")) sprintf("1/%.1f", as.numeric(sub("1/", "", fcv))) else sprintf("%.1f", as.numeric(fcv))
tx_lab <- sprintf("%s, fold change %s", sub(":.*", "", fc[1]), fcv)
xbreaks <- seq(0, NX, by = if (NX > 40) 10 else 5); xbreaks <- xbreaks[xbreaks >= 1]
xscale <- scale_x_continuous(breaks = xbreaks, labels = paste0("E", sprintf("%03d", xbreaks)),
                             limits = c(0.5, NX + 0.5))

# --- calls ----------------------------------------------------------------
call_of <- c(TP = "TP", unrelated_FP = "FP_unrelated", paired_FP = "FP_paired", wrong_side_FP = "FP_wrong_side")
fp$call     <- call_of[fp$fp_type]
fp$event_id <- sprintf("%s bipart%s %s", ifelse(fp$src == "TSSTTS", "terminal", "internal"), fp$event,
                       sub("diff(.)_vs_ref", "D\\1", fp$comparison))
fp$removed  <- fp$status == "removed_by_lfc_filter"
fp <- fp[order(match(fp$call, c("TP", "FP_paired", "FP_wrong_side", "FP_unrelated")), fp$removed), ]
## junction-sourced sides have no exonic distinct set: only their shared reference is drawn
fp$n_setdiff <- vapply(fp$setdiff, function(x) {
  e <- trimws(strsplit(ifelse(is.na(x), "", x), ",")[[1]]); length(e[e != "" & e != "NA"]) }, integer(1))
jd_lab <- c(TP = "TP", FP_unrelated = "unrelated FP", FP_paired = "paired FP", FP_wrong_side = "wrong-side FP")
fp$event_id <- ifelse(fp$n_setdiff == 0, sprintf("%s (junction D, %s)", fp$event_id, jd_lab[fp$call]), fp$event_id)
split_ex <- function(x) { e <- trimws(strsplit(ifelse(is.na(x), "", x), ",")[[1]]); e[e != "" & e != "NA"] }
called_df <- bind_rows(lapply(seq_len(nrow(fp)), function(i) {
  ex <- split_ex(fp$setdiff[i]); rf <- split_ex(fp$ref_ex_part[i])
  data.frame(exon = c(ex, rf), call = c(rep(fp$call[i], length(ex)), rep("ref", length(rf))),
             event_idx = i, removed = fp$removed[i], stringsAsFactors = FALSE)
}))
called_df$exon_n <- as.integer(sub("E0*", "", called_df$exon))
lev <- rev(seq_len(nrow(fp)))

col_changed <- "#D62728"; col_negative <- "#AEC7E8"; col_tp <- "#2CA02C"

# --- the side drawn in panel C (its D and S are marked in panel A) ----------
row_c <- fp[fp$src == side_c[1] & fp$event == as.integer(side_c[2]) & fp$comparison == side_c[3], ]
stopifnot(nrow(row_c) == 1)
short <- function(i) sprintf("bipart%s D%s", fp$event[i], sub("diff(.)_vs_ref", "\\1", fp$comparison[i]))
c_name <- sprintf("bipart%s", row_c$event)

# --- A: one row of tiles, the height of a row in B --------------------------
mark <- data.frame(ex = c(row_c$setdiff, row_c$ref_ex_part), what = c("D", "S"), stringsAsFactors = FALSE)
mark$x0 <- vapply(mark$ex, function(e) min(as.integer(sub("E0*", "", split_ex(e)))), 0)
mark$x1 <- vapply(mark$ex, function(e) max(as.integer(sub("E0*", "", split_ex(e)))), 0)
mark$y  <- c(1.6, 1.6); mark$hj <- c(0, 1); mark$tx <- ifelse(mark$what == "D", mark$x0 - 0.35, mark$x1 + 0.35)
mark$lab <- sprintf("%s: %s of %s", mark$ex, mark$what, c_name)
pA <- ggplot(gt, aes(x = exon_n, y = 0.5)) +
  geom_tile(aes(fill = ifelse(group == "changed", "Positive", "Negative")), colour = "white", height = 0.8, width = 0.9) +
  geom_segment(data = mark, aes(x = x0 - 0.35, xend = x1 + 0.35, y = y - 0.25, yend = y - 0.25), inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = mark, aes(x = x0 - 0.35, xend = x0 - 0.35, y = 0.95, yend = y - 0.25), inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = mark, aes(x = x1 + 0.35, xend = x1 + 0.35, y = 0.95, yend = y - 0.25), inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = mark, aes(x = tx, y = y, label = lab, hjust = hj), inherit.aes = FALSE, size = 2.6, vjust = 0) +
  scale_fill_manual(values = c(Positive = col_changed, Negative = col_negative), breaks = c("Positive", "Negative"),
                    name = "Ground truth") +
  xscale + coord_cartesian(ylim = c(0, 1), clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
        legend.position = "right", legend.key.size = unit(0.35, "cm"), plot.margin = margin(28, 5, 2, 5))

# --- B --------------------------------------------------------------------
call_colours <- c(TP = "green3", FP_paired = "#E377C2", FP_wrong_side = "#8C564B", FP_unrelated = "orange",
                  ref = "grey60")
call_labels  <- c(TP = "True positive", FP_paired = "Paired FP", FP_wrong_side = "Wrong-side FP",
                  FP_unrelated = "Unrelated FP", ref = "Shared reference")
present <- intersect(names(call_colours), unique(called_df$call))
is_fp <- fp$call != "TP"
n_fp <- sum(is_fp); n_fp_rm <- sum(is_fp & fp$removed)
fp_kinds <- c(FP_unrelated = "unrelated", FP_paired = "paired", FP_wrong_side = "wrong-side")
fp_tab <- table(factor(fp$call[is_fp], levels = names(fp_kinds)))
fp_desc <- paste(sprintf("%d %s", fp_tab[fp_tab > 0], fp_kinds[names(fp_tab)[fp_tab > 0]]), collapse = ", ")
n_tp <- sum(fp$call == "TP"); n_tp_kept <- sum(fp$call == "TP" & !fp$removed)
## succinct row labels, "bipart17 D_2"; a junction D (no exonic parts) is marked "(junction)"
ylab <- vapply(lev, function(i) sprintf("bipart%s~D[%s]%s", fp$event[i], sub("diff(.)_vs_ref", "\\1", fp$comparison[i]),
                                         if (fp$n_setdiff[i] == 0) "~'(junction)'" else ""), "")
called_df$event_fac <- factor(called_df$event_idx, levels = lev)
called_df$src <- factor(ifelse(fp$src[called_df$event_idx] == "TSSTTS", "terminal", "internal"), levels = c("internal", "terminal"))
pB <- ggplot(called_df, aes(x = exon_n, y = event_fac, fill = call, alpha = removed)) +
  geom_tile(colour = "white", height = 0.8, width = 0.9) +
  scale_fill_manual(values = call_colours[present], labels = call_labels[present], name = "GrASE call") +
  scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.35),
                     labels = c("FALSE" = "retained", "TRUE" = "removed"), name = "lfc_diff_net filter") +
  scale_y_discrete(labels = setNames(parse(text = ylab), lev)) +
  facet_grid(src ~ ., scales = "free_y", space = "free_y") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey20")), fill = guide_legend(order = 1)) +
  xscale + labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.y = element_text(size = 7), panel.grid = element_blank(), legend.position = "right",
        strip.text.y = element_text(size = 7, angle = 270), panel.spacing.y = unit(0.15, "cm"),
        legend.key.size = unit(0.35, "cm"), plot.margin = margin(2, 5, 2, 5))

# --- C: the chosen side, from the counts the test consumes ------------------
cnt_file <- if (side_c[1] == "TSSTTS")
  file.path(SIM, "bipartition.merged.TSSTTS.stranded.counts", paste0(GENE, ".bipartition.exsj.terminal.cnt.txt")) else
  file.path(SIM, "bipartition.merged.stranded.counts", paste0(GENE, ".bipartition.exsj.internal.cnt.txt"))
cnt <- read.delim(cnt_file, stringsAsFactors = FALSE)
cnt <- cnt[cnt$event == as.integer(side_c[2]), ]
stopifnot(nrow(cnt) > 0)
dcol <- sub("_vs_ref", "", side_c[3])
m <- cnt %>% group_by(groups) %>% summarise(ref = mean(ref), diff = mean(.data[[dcol]]), n = n(), .groups = "drop")
tx <- sub(":.*", "", fc[1])
grp_lab <- c(group1 = sprintf("Group 1\n%s\nreduced", tx), group2 = "Group 2\ncontrol")
mech <- data.frame(component = factor(rep(c("D", "S"), each = nrow(m)), levels = c("S", "D")),
                   group = factor(rep(grp_lab[m$groups], 2), levels = unname(grp_lab)),
                   reads = c(m$diff, m$ref))
rat <- m %>% mutate(group = factor(grp_lab[groups], levels = unname(grp_lab)), tot = ref + diff,
                    label = sprintf("scriptstyle(pi ~~ '=') ~~ textstyle(frac(%.0f, %.0f)) ~~ scriptstyle('=' ~~ '%.2f')", diff, tot, diff / tot))
pC <- ggplot(mech, aes(x = group, y = reads, fill = component)) +
  geom_col(width = 0.35) +
  geom_label(data = rat, aes(x = group, y = tot * 1.04, label = label), inherit.aes = FALSE, size = 3,
             vjust = 0, parse = TRUE, fill = "white", linewidth = 0, label.padding = unit(0.1, "lines")) +
  scale_fill_manual(values = c(D = col_tp, S = col_negative), breaks = c("S", "D"), name = NULL,
                    labels = c(S = parse(text = sprintf("y[S]~'(%s)'", row_c$ref_ex_part))[[1]],
                               D = parse(text = sprintf("y[D]~'(%s)'", row_c$setdiff))[[1]])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = NULL, y = "Mean reads") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.direction = "vertical", panel.grid.major.x = element_blank(),
        legend.key.size = unit(0.35, "cm"), axis.text.x = element_text(size = 7))

## the numbers the caption quotes
cat(sprintf("panel B: padj < 0.01 with the default effect-size gate; the filter removes %d of %d FPs (%s) and keeps %d of %d TPs\n",
            n_fp_rm, n_fp, fp_desc, n_tp_kept, n_tp))
cat(sprintf("panel C: %s, mean over %d samples per group\n", short(which(fp$src == row_c$src & fp$event == row_c$event &
            fp$comparison == row_c$comparison)), m$n[1]))

pdf(out_file, width = 14, height = 0.8 + 0.2 * (nrow(fp) + 2))
print(((pA / pB + plot_layout(heights = c(1, length(lev)))) | pC) +
      plot_layout(widths = c(4.2, 2)) + plot_annotation(tag_levels = "a", tag_suffix = "."))
dev.off()
cat(sprintf("Written: %s\n", out_file))

#!/usr/bin/env Rscript
## Four-panel figure for one GrASE bipartition: gene model, every test at the
## locus, the tested bipartition as graph routes, and the path proportion
## across conditions.
##
## R port of scripts/plot_test_results.py, kept deliberately close to it so the
## two can be diffed: same panel order, same colours, same ordering rules, same
## call rule (the `significant` column exontest.R wrote, never re-derived here).
##
## Usage: Rscript scripts/plot_test_results.R --gene ENSG... --event 11 \
##          --kind terminal --analysis <dir> --graphmldir <dir> --conditions A,B,C --out fig.pdf
##
## Inputs are the exontest.R results under --analysis and the gene's splice graph
## under --graphmldir. Exonic part coordinates and the strand come from the graph's
## ex_part edges; the bipartitions in panels B and C come from the results rows.
##
## TERMINUS MODE (--kind terminal --outward <outward_walk workdir>). A terminal call
## says the side's distinct set D changes; it does not say which annotated start or
## end carries the change. With --outward, a panel E is added beside D: the STRONGEST TERMINUS of
## the tested side: the terminus exonic part against the side's shared
## reference, exactly the unit outward_walk.sh tested, with its unit just outward as
## a dashed line so a stop (or a leak) is visible. "Strongest" is the largest
## |delta_pi| among the side's walk_stops termini (all termini if none stops),
## within --feature_contrast if given; --terminus Exxx picks one explicitly. The
## terminus is raw pi (the outward test is run without per-base lengths). Panels
## A-D still describe the bipartition; panel A brackets the terminus.
##
## --no_stack leaves out panel B, the stack of every bipartition at the locus; the
## panels after it are lettered B, C, D instead of C, D, E.
suppressPackageStartupMessages({ library(igraph); library(optparse) })

CB <- c(S = "#4477AA", D1 = "#CCBB44", D2 = "#EE6677", other = "#DDDDDD")

opt_list <- list(
  make_option("--gene", type = "character"),
  make_option("--event", type = "character"),
  make_option("--analysis", type = "character"),
  make_option("--kind", type = "character", default = "terminal"),
  make_option("--unit", type = "character", default = "exsj"),
  make_option("--model", type = "character", default = "betabinom_EBapprox",
              help = "model in the results file name, as exontest.R --model [default %default]"),
  make_option("--conditions", type = "character"),
  make_option("--comparison", type = "character", default = NULL),
  make_option("--graphmldir", type = "character", default = "~/DICE/graphml"),
  make_option("--sjcounts", type = "character", default = ""),
  make_option("--stack_kinds", type = "character", default = "internal,terminal"),
  make_option("--max_stack", type = "integer", default = 0L),
  make_option("--no_stack", action = "store_true", default = FALSE,
              help = "leave out panel B (every bipartition at the locus); the later panels move up a letter"),
  make_option("--feature_contrast", type = "character", default = NULL),
  make_option("--mark_parts", type = "character", default = ""),
  make_option("--symbol", type = "character", default = NULL),
  make_option("--note", type = "character", default = ""),
  make_option("--desc", type = "character", default = NULL),
  make_option("--ylab", type = "character", default = NULL),
  make_option("--raw", action = "store_true", default = FALSE),
  make_option("--no_sig_brackets", action = "store_false", dest = "sig_brackets", default = TRUE,
              help = "no bracket per called contrast in panel D"),
  make_option("--d_width", type = "double", default = 2.1),
  make_option("--d_height", type = "double", default = 2),
  make_option("--outward", type = "character", default = "",
              help = "outward_walk.sh --workdir; with --kind terminal, adds panel E: the strongest terminus, beside D"),
  make_option("--terminus", type = "character", default = "",
              help = "with --outward: the terminus to plot (e.g. E074) instead of the strongest"),
  make_option("--out", type = "character")
)
a <- parse_args(OptionParser(option_list = opt_list))
for (req in c("gene", "event", "analysis", "conditions", "out"))
  if (is.null(a[[req]])) stop("--", req, " is required")

## ---------------------------------------------------------------- helpers
parts <- function(cell) {
  if (is.null(cell) || is.na(cell) || cell %in% c("", "NA", "NaN")) return(character(0))
  x <- trimws(strsplit(cell, ",")[[1]]); x[nzchar(x) & x != "NA"]
}
pi_perbase <- function(pi, len_d, len_s) {
  den <- pi * len_s + (1 - pi) * len_d
  ifelse(den > 0, pi * len_s / den, NA_real_)
}
split_junctions <- function(cell) {
  if (is.null(cell) || is.na(cell) || !nzchar(trimws(cell)) || trimws(cell) == "NA")
    return(list())
  out <- list()
  for (j in strsplit(cell, ",")[[1]]) {
    f <- strsplit(trimws(j), ":")[[1]]
    if (length(f) < 3) next
    v <- suppressWarnings(as.integer(f[(length(f) - 1):length(f)]))
    if (!any(is.na(v))) out[[length(out) + 1]] <- sort(v)
  }
  out
}
read_tsv <- function(p) read.table(p, header = TRUE, sep = "\t", quote = "",
                                   stringsAsFactors = FALSE, comment.char = "",
                                   colClasses = "character")

## graph: node name -> genomic position, the COARSE edge type per node pair, and
## the exonic parts. An ex_part edge must never overwrite a coarse ex/in/R/L edge,
## because vertex path hops are always coarse. Vertex positions are boundaries, so
## a part runs from the lower endpoint position to the higher one minus 1.
read_graph_attrs <- function(g) {
  nm <- igraph::V(g)$name; ps <- igraph::V(g)$position
  pos <- setNames(as.list(ps), nm)
  el <- igraph::as_edgelist(g, names = TRUE)
  et <- igraph::E(g)$ex_or_in
  keep <- et != "ex_part"
  edge_type <- setNames(as.list(et[keep]), paste(el[keep, 1], el[keep, 2], sep = "\r"))
  k <- which(et == "ex_part")
  p1 <- as.integer(unlist(pos[el[k, 1]])); p2 <- as.integer(unlist(pos[el[k, 2]]))
  coords <- setNames(lapply(seq_along(k), function(i) c(min(p1[i], p2[i]), max(p1[i], p2[i]) - 1L)),
                     paste0("E", igraph::E(g)$dexseq_fragment[k]))
  list(pos = pos, edge_type = edge_type, coords = coords)
}
etype <- function(ET, u, v) { k <- paste(u, v, sep = "\r"); if (!is.null(ET[[k]])) ET[[k]] else NA_character_ }

graphmldir <- path.expand(a$graphmldir); andir <- path.expand(a$analysis)
base_id <- sub("\\..*$", "", a$gene)

hits <- sort(Sys.glob(file.path(graphmldir, paste0(base_id, ".*graphml"))))
if (!length(hits)) stop("no graphml for ", base_id, " in ", graphmldir)
gr <- igraph::read_graph(hits[1], format = "graphml")
gv <- sub("\\.graphml$", "", basename(hits[1]))
G <- read_graph_attrs(gr)
coords <- G$coords
if (!length(coords)) stop("no ex_part edges in ", hits[1])
strand <- igraph::graph_attr(gr, "strand")
names_e <- names(coords)[order(as.integer(sub("^E", "", names(coords))))]
idx <- setNames(seq_along(names_e) - 1L, names_e)
conds <- trimws(strsplit(a$conditions, ",")[[1]])

boundary_x <- new.env(parent = emptyenv())
for (e in names_e) {
  assign(as.character(coords[[e]][1]), idx[[e]], envir = boundary_x)
  assign(as.character(coords[[e]][2]), idx[[e]] + 1, envir = boundary_x)
}
bx_pos <- sort(as.numeric(ls(boundary_x)))
bx_val <- vapply(as.character(bx_pos), function(k) get(k, envir = boundary_x), numeric(1))

node_x <- function(nm) {
  if (identical(nm, "R")) return(if (strand == "-") length(names_e) + 0.4 else -0.4)
  if (identical(nm, "L")) return(if (strand == "-") -0.4 else length(names_e) + 0.4)
  v <- suppressWarnings(as.integer(G$pos[[nm]]))
  if (is.na(v)) return(NA_real_)
  k <- as.character(v); if (exists(k, envir = boundary_x)) get(k, envir = boundary_x) else NA_real_
}
gx <- function(p) {                      # interpolate onto the exonic-part scale
  if (!length(bx_pos)) return(NA_real_)
  if (p <= bx_pos[1]) return(bx_val[1])
  if (p >= bx_pos[length(bx_pos)]) return(bx_val[length(bx_val)])
  i <- findInterval(p, bx_pos)
  g1 <- bx_pos[i]; g2 <- bx_pos[i + 1]; x1 <- bx_val[i]; x2 <- bx_val[i + 1]
  if (g2 == g1) x1 else x1 + (x2 - x1) * (p - g1) / (g2 - g1)
}
route_junctions <- function(nodes) {
  out <- list()
  if (length(nodes) < 2) return(out)
  for (i in seq_len(length(nodes) - 1)) {
    if (!identical(etype(G$edge_type, nodes[i], nodes[i + 1]), "in")) next
    pf <- suppressWarnings(as.integer(G$pos[[nodes[i]]]))
    pt <- suppressWarnings(as.integer(G$pos[[nodes[i + 1]]]))
    if (is.na(pf) || is.na(pt)) next
    out[[length(out) + 1]] <- sort(c(pf, pt))
  }
  out
}
hop_parts <- function(u, v) {
  if (!identical(etype(G$edge_type, u, v), "ex")) return(character(0))
  pf <- suppressWarnings(as.integer(G$pos[[u]])); pt <- suppressWarnings(as.integer(G$pos[[v]]))
  if (is.na(pf) || is.na(pt)) return(character(0))
  lo <- min(pf, pt); hi <- max(pf, pt)
  names_e[vapply(names_e, function(e) coords[[e]][1] >= lo && coords[[e]][2] <= hi, logical(1))]
}

## merged exon+SJ metadata: intron_distinct1/2 and intron_shared per event
sj_meta <- list()
cnt_tb <- NULL    # per-sample counts of the gene, for the spread in panel D
if (nzchar(a$sjcounts)) {
  d <- path.expand(a$sjcounts)
  ## the exsj unit is the one that carries intron_distinct1/2 and intron_shared;
  ## the ex unit has no such columns, so only exsj files are worth reading here
  cand <- c(sort(Sys.glob(file.path(d, paste0(gv, ".bipartition.exsj.*.cnt.txt")))),
            sort(Sys.glob(file.path(d, paste0(base_id, ".*.bipartition.exsj.*.cnt.txt")))))
  for (fp in cand) {
    if (!file.exists(fp)) next
    tb <- read_tsv(fp)
    cnt_tb <- tb
    if (!"intron_distinct1" %in% names(tb)) break
    keep <- !duplicated(tb$event)
    sj_meta <- setNames(lapply(which(keep), function(i)
      as.list(tb[i, c("intron_distinct1", "intron_distinct2", "intron_shared")])),
      tb$event[keep])
    break
  }
}

## result files are named by count unit and event class
## (test_bipartition.<unit>.<class>_...); the unprefixed name is the pre-rename layout
read_gene_rows <- function(kind) {
  fn <- sprintf("test_bipartition.%s_%s.annotated.txt",
                c(if (nzchar(a$unit)) paste(a$unit, kind, sep = "."), kind), a$model)
  for (p in c(file.path(andir, fn), file.path(andir, "exontest_results", fn))) {
    if (!file.exists(p)) next
    tb <- read_tsv(p)
    return(tb[sub("\\..*$", "", tb$gene) == base_id, , drop = FALSE])
  }
  NULL
}
is_sig <- function(v) {
  if (any(is.na(v)) || !length(v)) stop("no `significant` column: re-run exontest.R")
  v == "TRUE"
}

stack_kinds <- trimws(strsplit(a$stack_kinds, ",")[[1]])
all_rows <- setNames(lapply(stack_kinds, read_gene_rows), stack_kinds)
if (!a$kind %in% names(all_rows)) all_rows[[a$kind]] <- read_gene_rows(a$kind)
rows <- all_rows[[a$kind]]
rows <- rows[rows$event == as.character(a$event), , drop = FALSE]
if (!nrow(rows)) stop("no tests for ", base_id, " event ", a$event, " (", a$kind, ")")

num <- function(x) suppressWarnings(as.numeric(x))
if (!is.null(a$comparison)) {
  comp <- a$comparison
} else {
  eff <- ifelse(!is.na(num(rows$padj)) & num(rows$padj) < 0.05, abs(num(rows$delta_pi)), -1)
  eff[is.na(eff)] <- -1
  comp <- if (max(eff) > 0) rows$comparison[which.max(eff)] else {
    pj <- num(rows$padj); pj[is.na(pj)] <- 1
    rows$comparison[which.min(pj)]
  }
}
rows <- rows[rows$comparison == comp, , drop = FALSE]
if (!nrow(rows)) stop("no rows for comparison ", comp)

focal <- rows[1, ]
S <- focal$ref_ex_part; D1 <- focal$setdiff1; D2 <- focal$setdiff2
which_D <- if (grepl("diff1", comp)) "D1" else "D2"
tested_D <- if (which_D == "D1") D1 else D2

pivals <- list(); best <- list()
for (i in seq_len(nrow(rows))) {
  cc <- rows$contrast[i]
  if (!grepl("_vs_", cc)) next
  tt <- sub("_vs_.*$", "", cc); rf <- sub("^.*?_vs_", "", cc)
  pit <- num(rows$pi_trt[i]); pir <- num(rows$pi_ctrl[i]); pa <- num(rows$padj[i])
  if (is.na(pit) || is.na(pir) || is.na(pa)) next
  pivals[[tt]] <- pit; pivals[[rf]] <- pir; best[[cc]] <- pa
}
miss <- setdiff(conds, names(pivals))
if (length(miss)) stop("no pi for conditions: ", paste(miss, collapse = ", "))

perbase <- !isTRUE(a$raw)
pb_used <- FALSE
## per-base pi uses the effective lengths exontest.R wrote for the count type it
## tested (len_D, len_S), so the panel shows the scale the call was made on
if (perbase) {
  if (!all(c("len_D", "len_S") %in% names(focal)))
    stop("results have no len_D/len_S: re-run exontest.R with --gff_dir and --read_length, or pass --raw")
  len_D <- num(focal$len_D); len_S <- num(focal$len_S)
  if (is.na(len_D) || is.na(len_S))
    stop("per-base pi undefined for this side (len_D ", len_D, ", len_S ", len_S, "): ",
         if (is.na(len_D)) "a junction side needs exontest.R --sj_overhang" else "reference set has no length",
         "; or pass --raw")
}
if (perbase) {
  conv <- lapply(pivals, pi_perbase, len_d = len_D, len_s = len_S)
  if (any(vapply(conv, function(v) is.na(v), logical(1)))) {
    message("  per-base pi undefined for some conditions; plotting raw")
  } else {
    pivals <- conv; pb_used <- TRUE
    message(sprintf("  per-base pi: len_D %d bp, len_S %d bp", len_D, len_S))
  }
}

sig_contrasts <- rows$contrast[rows$contrast %in% names(best) & is_sig(rows$significant)]
nsig <- length(sig_contrasts)

## ---- terminus mode: panel E plots the strongest terminus beside D ---------
TM <- NULL
if (nzchar(a$outward) && a$kind != "terminal")
  message("note: --outward applies to --kind terminal only; no panel E")
if (nzchar(a$outward) && a$kind == "terminal") {
  od <- path.expand(a$outward)
  ## the outward tables run to many MB; read only this gene's rows
  rd_gene <- function(p, col = 1) {
    if (is.na(p) || !file.exists(p)) stop("--outward: missing ", p)
    cmd <- sprintf("awk -F'\\t' 'NR == 1 || $%d ~ /^%s(\\.|$)/' %s", col, base_id, shQuote(p))
    read.table(pipe(cmd), header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE,
               comment.char = "", colClasses = "character")
  }
  pad3 <- function(x) sprintf("%03d", as.integer(sub("^E", "", x)))
  side_n <- if (which_D == "D1") "1" else "2"
  st <- rd_gene(file.path(od, "outward_side_table.tsv"))
  st <- st[st$event == as.character(a$event) & st$side == side_n, , drop = FALSE]
  vd <- rd_gene(file.path(od, "outward_walk_verdict.tsv"))
  vd <- vd[vd$event == as.character(a$event) & vd$side == side_n, , drop = FALSE]
  if (!nrow(st) || !nrow(vd)) {
    message("  --outward: no walked termini for event ", a$event, " side ", side_n,
            " (side not called in any contrast?); no panel E")
  } else {
    st$anchor <- pad3(st$anchor); vd$anchor <- pad3(vd$anchor)
    if (nzchar(a$terminus)) {
      ta <- pad3(a$terminus)
      if (!ta %in% st$anchor[st$anchor_kind == "terminus_self"])
        stop("--terminus ", a$terminus, " is not a terminus of event ", a$event, " side ", side_n,
             "; termini: ", paste0("E", unique(st$anchor[st$anchor_kind == "terminus_self"]), collapse = ","))
    } else {
      cand <- vd
      if (!is.null(a$feature_contrast) && a$feature_contrast %in% cand$contrast)
        cand <- cand[cand$contrast == a$feature_contrast, , drop = FALSE]
      if (any(cand$walk == "walk_stops")) cand <- cand[cand$walk == "walk_stops", , drop = FALSE]
      dp <- abs(num(cand$part_dpi)); dp[is.na(dp)] <- -1
      ta <- cand$anchor[which.max(dp)]
    }
    ev_self <- st$synth_event[st$anchor == ta & st$anchor_kind == "terminus_self"][1]
    ev_out  <- st$synth_event[st$anchor == ta & st$anchor_kind == "terminus"][1]
    tf <- Sys.glob(file.path(od, "test", "test_outward.*.annotated.txt"))
    tf <- tf[!grepl("mincomb|fisher", tf)][1]
    tr <- rd_gene(tf, col = 2)      # exontest output: contrast is column 1, gene column 2
    cr <- rd_gene(Sys.glob(file.path(od, "*.cnt.combined.txt"))[1])
    ## group pi from the unit's own test rows; per-sample pi from the counts it was tested on
    unit_pi <- function(ev) {
      if (is.na(ev)) return(NULL)
      r <- tr[tr$event == ev, , drop = FALSE]
      c_ <- cr[cr$event == ev, , drop = FALSE]
      dd <- num(c_$diff1); rr <- num(c_$ref)
      smp <- data.frame(g = match(c_$groups, conds) - 1,
                        pi = ifelse(dd + rr > 0, dd / (dd + rr), NA_real_), n = dd + rr)
      smp <- smp[!is.na(smp$g) & !is.na(smp$pi), , drop = FALSE]
      pv <- list()
      for (i in seq_len(nrow(r))) {
        cc <- r$contrast[i]; if (!grepl("_vs_", cc)) next
        pit <- num(r$pi_trt[i]); pir <- num(r$pi_ctrl[i]); if (is.na(pit) || is.na(pir)) next
        pv[[sub("_vs_.*$", "", cc)]] <- pit; pv[[sub("^.*?_vs_", "", cc)]] <- pir
      }
      ## a group in no tested contrast falls back to its mean per-sample pi
      for (c_n in setdiff(conds, names(pv))) {
        v <- smp$pi[smp$g == match(c_n, conds) - 1]
        pv[[c_n]] <- if (length(v)) mean(v) else NA_real_
      }
      if (!nrow(smp) && !nrow(r)) return(NULL)
      list(pi = pv, ps = if (nrow(smp)) smp else NULL, rows = r)
    }
    self <- unit_pi(ev_self)
    if (is.null(self) || any(is.na(unlist(self$pi[conds])))) {
      message("  --outward: terminus E", ta, " has no test rows or counts; no panel E")
    } else {
      vt <- vd[vd$anchor == ta, , drop = FALSE]
      kind_lbl <- switch(st$kind[st$anchor == ta][1], "5prime" = "TSS", "3prime" = "3' end", "terminus")
      TM <- list(anchor = ta, part = paste0("E", ta), kind = kind_lbl,
                 pi = self$pi, ps = self$ps,
                 rows = self$rows[self$rows$contrast %in% vt$contrast, , drop = FALSE],
                 sig = vt$contrast[vt$part_called == "TRUE"],
                 out = unit_pi(ev_out),
                 out_unit = st$unit_id[st$anchor == ta & st$anchor_kind == "terminus"][1],
                 verdict = vt)
      message(sprintf("  terminus mode: panel E plots E%s (%s), %s; called in %d contrast(s)",
                      ta, kind_lbl, if (nzchar(a$terminus)) "as requested" else "strongest by |delta_pi|",
                      length(TM$sig)))
    }
  }
}

## bipartition stack
bkey <- function(s, d1, d2)
  paste(paste(sort(parts(s)), collapse = "|"), paste(sort(parts(d1)), collapse = "|"),
        paste(sort(parts(d2)), collapse = "|"), sep = "~")
focal_key <- bkey(S, D1, D2)
## the bipartitions are read from the results rows, keeping only those with a
## p-value in at least one contrast: the results also hold rows for sides that
## were not tested (no reads in a group, or under the read floor)
read_bips <- function(kinds) {
  out <- NULL
  for (k in kinds) {
    rs <- all_rows[[k]]
    if (is.null(rs) || !nrow(rs)) next
    keys <- mapply(bkey, rs$ref_ex_part, rs$setdiff1, rs$setdiff2)
    tested <- unique(keys[!is.na(num(rs$p.value))])
    n_all <- length(unique(keys))
    if (n_all > length(tested)) message(sprintf("  panel B: %d of %d %s bipartitions have no p-value in any contrast, not drawn",
                                                n_all - length(tested), n_all, k))
    tb <- rs[!duplicated(keys) & keys %in% tested,
             c("source", "sink", "ref_ex_part", "setdiff1", "setdiff2",
               "transcripts1", "transcripts2", "path1", "path2"), drop = FALSE]
    tb$`_kind` <- k
    out <- if (is.null(out)) tb else rbind(out, tb)
  }
  out
}
bips <- read_bips(stack_kinds)

stack <- list()
if (!is.null(bips)) for (i in seq_len(nrow(bips))) {
  pp <- c(parts(bips$ref_ex_part[i]), parts(bips$setdiff1[i]), parts(bips$setdiff2[i]))
  ii <- idx[pp[pp %in% names(idx)]]
  if (length(ii)) stack[[length(stack) + 1]] <-
    list(lo = min(ii), hi = max(ii), b = bips[i, ])
}
matched <- NULL
if (!is.null(bips)) for (i in seq_len(nrow(bips)))
  if (bkey(bips$ref_ex_part[i], bips$setdiff1[i], bips$setdiff2[i]) == focal_key) {
    matched <- bips[i, ]; break
  }

sig_D <- list()
for (k in names(all_rows)) {
  rs <- all_rows[[k]]
  if (is.null(rs) || !nrow(rs)) next
  sel <- which(rs$significant == "TRUE")
  for (i in sel) {
    kk <- bkey(rs$ref_ex_part[i], rs$setdiff1[i], rs$setdiff2[i])
    wd <- if (grepl("diff1", rs$comparison[i])) "D1" else "D2"
    sig_D[[kk]] <- union(sig_D[[kk]], wd)
  }
}

ord <- order(vapply(stack, `[[`, numeric(1), "lo"),
             -(vapply(stack, `[[`, numeric(1), "hi") - vapply(stack, `[[`, numeric(1), "lo")))
stack <- stack[ord]
n_tested <- length(stack)
n_marked_all <- sum(vapply(stack, function(s_) !is.null(sig_D[[bkey(s_$b$ref_ex_part, s_$b$setdiff1,
                                                                     s_$b$setdiff2)]]), logical(1)))
if (a$max_stack > 0 && length(stack) > a$max_stack) {
  fi <- which(vapply(stack, function(s) bkey(s$b$ref_ex_part, s$b$setdiff1, s$b$setdiff2) ==
                       focal_key, logical(1)))
  cidx <- if (length(fi)) fi[1] else length(stack) %/% 2
  half <- a$max_stack %/% 2
  lo_i <- max(1, cidx - half); hi_i <- min(length(stack), lo_i + a$max_stack - 1)
  n_drop <- length(stack) - (hi_i - lo_i + 1)
  stack <- stack[lo_i:hi_i]
  message(sprintf("note: panel B truncated to %d of %d bipartitions",
                  length(stack), length(stack) + n_drop))
}

## ------------------------------------------------------------------ draw
## Panel E's row pitch is made to match panel B's: both use a 1.0-unit row
## pitch with 0.9 units of margin, so equal inches-per-unit needs
## ratio_E / range_E == ratio_B / range_B.
route_list <- function(cell) lapply(Filter(nzchar, trimws(strsplit(cell, ",")[[1]])),
                                    function(p) strsplit(p, "-")[[1]])
n_tx <- function(cell) length(Filter(nzchar, trimws(strsplit(cell, ",")[[1]])))
e_groups <- list()
if (!is.null(matched)) {
  for (nd in route_list(matched$path1)) e_groups[[length(e_groups) + 1]] <- list("D1", nd)
  for (nd in route_list(matched$path2)) e_groups[[length(e_groups) + 1]] <- list("D2", nd)
}
e_n_rows <- length(e_groups)

adjacent_S <- character(0)
if (!is.null(matched)) {
  src <- matched$source; snk <- matched$sink
  for (k in names(G$edge_type)) {
    if (!identical(G$edge_type[[k]], "ex")) next
    uv <- strsplit(k, "\r")[[1]]
    if (uv[2] == src || uv[1] == snk)
      adjacent_S <- union(adjacent_S, intersect(hop_parts(uv[1], uv[2]), parts(S)))
  }
}

ratio_A <- 0.42; ratio_B <- 2.05; ratio_CD <- 1.15
## panel letters: without the stack (--no_stack) the panels after B move up one
PL <- if (a$no_stack) c(C = "B", D = "C", E = "D") else c(C = "C", D = "D", E = "E")
A_MAI <- c(0.34, 0.55, 0.24, 0.25)   # panel A margins, inches

## panel C needs to know whether a junction caption will be printed before the
## layout is fixed, so resolve the junction-sourced sides here
sj_side <- list()
m_ev <- sj_meta[[as.character(a$event)]]
if (!is.null(m_ev)) for (g3 in list(c("D1", D1, "intron_distinct1"),
                                    c("D2", D2, "intron_distinct2"))) {
  if (length(parts(g3[2]))) next
  jj <- split_junctions(m_ev[[g3[3]]])
  if (length(jj)) sj_side[[g3[1]]] <- jj
}
range_B <- length(stack) + 0.9; range_E <- max(e_n_rows, 1) + 0.9
ratio_E <- ratio_B * range_E / range_B
per_unit_h <- 8.6 / (ratio_A + ratio_B + 1.3 + ratio_CD)
fig_h <- per_unit_h * (ratio_A + ratio_B + ratio_E + ratio_CD)
## Panel A's share must cover its margins AND leave a drawing region the size
## matplotlib gives it, so express it in inches and convert back to a ratio.
## Same for panel C: ratio_E was derived to match panel B's row pitch, which is
## a DRAWING height, so its margins have to be added on top or the routes are
## squeezed to nothing.
C_MAI_B <- if (length(sj_side)) 0.72 else 0.52
ratio_A <- (per_unit_h * ratio_A + A_MAI[1] + A_MAI[3]) / per_unit_h
ratio_E <- (per_unit_h * ratio_E + C_MAI_B + 0.24) / per_unit_h
## --d_height multiplies the height of panel D's plotting area (its margins,
## D_MAI_TB inches, stay fixed); the page grows to fit, the other panels keep their size
D_MAI_TB <- 0.80 + 0.26
ratio_CD <- ((per_unit_h * ratio_CD - D_MAI_TB) * a$d_height + D_MAI_TB) / per_unit_h
fig_h <- per_unit_h * (ratio_A + (if (a$no_stack) 0 else ratio_B) + ratio_E + ratio_CD)
sym <- if (!is.null(a$symbol)) a$symbol else gv

out <- path.expand(a$out)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
ext <- tolower(tools::file_ext(out))
if (ext == "pdf") {
  pdf(out, width = 11.5, height = fig_h)
} else if (ext == "png") {
  png(out, width = 11.5, height = fig_h, units = "in", res = 200)
} else if (ext %in% c("eps", "ps")) {
  setEPS(); postscript(out, width = 11.5, height = fig_h)
} else {
  stop("unsupported output extension: ", ext)
}

## --d_width below 3.1 (the full width beside the text block) narrows panel D and
## leaves the freed width blank at the right, so the text block keeps its size
## rows A, B, C, D; --no_stack drops row B and renumbers the cells after it
panel_layout <- function(m, widths) {
  h <- c(ratio_A, ratio_B, ratio_E, ratio_CD)
  if (a$no_stack) { m <- m[-2, , drop = FALSE]; m[m > 2] <- m[m > 2] - 1; h <- h[-2] }
  layout(m, heights = h, widths = widths)
}
if (!is.null(TM)) {
  ## terminus mode: D | E (terminus) | text block, D and E the same width
  panel_layout(matrix(c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 5, 6), nrow = 4, byrow = TRUE),
               widths = c(a$d_width, a$d_width, 1.3))
} else if (a$d_width < 3.1) {
  panel_layout(matrix(c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 5, 6), nrow = 4, byrow = TRUE),
               widths = c(a$d_width, 1, 3.1 - a$d_width))
} else {
  panel_layout(matrix(c(1, 1, 2, 2, 3, 3, 4, 5), nrow = 4, byrow = TRUE),
               widths = c(a$d_width, 1))
}
par(xaxs = "i", yaxs = "i")
## Margins in inches. matplotlib puts the title and the x-label in the
## gridspec gap; here they come out of the panel, so keep them tight or the
## gene model in panel A is squeezed into a sliver of its allocation.
TOP <- 0.26        # room for one title line
mai_panel <- function(bottom, top = TOP) par(mai = c(bottom, 0.55, top, 0.25))
NX <- length(names_e)
rectp <- function(x, y, w, h, col, border = NA, lwd = 0.4)
  rect(x, y, x + w, y + h, col = col, border = border, lwd = lwd)

## ---- A: gene model -------------------------------------------------------
EH <- 1 / 6
top <- EH + 0.52
mark <- list()
if (nzchar(a$mark_parts)) for (tok in strsplit(a$mark_parts, ",")[[1]]) {
  if (!grepl(":", tok)) next
  kv <- strsplit(tok, ":", fixed = TRUE)[[1]]
  pn <- trimws(kv[1]); lb <- trimws(paste(kv[-1], collapse = ":"))
  if (pn %in% names(idx)) mark[[lb]] <- c(mark[[lb]], pn)
}
if (!is.null(TM) && TM$part %in% names(idx))
  mark[[sprintf("panel %s: %s %s", PL[["E"]], TM$kind, TM$part)]] <- TM$part
if (length(mark)) top <- max(top, EH + 0.66 + 0.30)
par(mai = A_MAI)
plot(NA, xlim = c(-0.6, NX), ylim = c(-0.34, top), axes = FALSE, xlab = "", ylab = "")
segments(0, EH / 2, NX, EH / 2, col = "#888888", lwd = 0.7)
for (e in names_e) {
  col <- CB[["other"]]
  if (e %in% parts(S)) col <- CB[["S"]]
  else if (e %in% parts(D1)) col <- CB[["D1"]]
  else if (e %in% parts(D2)) col <- CB[["D2"]]
  rectp(idx[[e]], 0, 0.86, EH, col, border = "#555555")
}
lbl <- unique(c(head(parts(S), 1), head(parts(D2), 1), head(parts(D1), 1)))
for (j in seq_along(lbl)) {
  e <- lbl[j]; if (!e %in% names(idx)) next
  dy <- if (j %% 2 == 1) EH + 0.30 else EH + 0.13
  text(idx[[e]] + 0.43, dy, e, cex = 0.5)
  segments(idx[[e]] + 0.43, EH + 0.02, idx[[e]] + 0.43, dy - 0.03, col = "#777777", lwd = 0.5)
}
if (length(mark)) {
  y0 <- EH + 0.66
  for (lb in names(mark)) {
    pp <- mark[[lb]]
    lo <- min(idx[pp]); hi <- max(idx[pp]) + 0.86
    segments(lo, y0, hi, y0, col = "#333333", lwd = 1.0, lend = "butt")
    segments(c(lo, hi), y0 - 0.05, c(lo, hi), y0, col = "#333333", lwd = 1.0)
    ## a bracket near either end of the gene would push a centred label off the
    ## panel, so anchor it to the bracket's inner end there
    lx <- (lo + hi) / 2; ladj <- 0.5
    if (lx < 0.12 * NX) { lx <- lo; ladj <- 0 } else if (lx > 0.88 * NX) { lx <- hi; ladj <- 1 }
    text(lx, y0 + 0.03, lb, cex = 0.62, font = 2, col = "#222222", adj = c(ladj, 0))
  }
  mtext("brackets: named annotation regions", side = 1, line = 0.1, adj = 0.012,
        cex = 0.53, col = "#555555")
}
mtext(sprintf("A   %s exonic parts; the tested bipartition (%s strand)", sym, strand),
      side = 3, line = 0.2, adj = 0, cex = 0.78)
setlab <- function(x, cell = NULL) {
  pp <- parts(x)
  if (length(pp)) return(paste(pp, collapse = ","))
  m <- sj_meta[[as.character(a$event)]]
  if (!is.null(cell) && !is.null(m)) {
    nj <- length(split_junctions(m[[cell]]))
    if (nj) return(sprintf("%d junction%s, no exonic part", nj, if (nj > 1) "s" else ""))
  }
  "none"
}
legend(x = -0.6, y = -0.06, horiz = TRUE, bty = "n", cex = 0.85, xpd = NA, x.intersp = 0.5,
       fill = CB[c("S", "D2", "D1", "other")], border = NA,
       legend = c(sprintf("shared S (%s)", setlab(S, "intron_shared")),
                  sprintf("distinct D2 (%s)", setlab(D2, "intron_distinct2")),
                  sprintf("distinct D1 (%s)", setlab(D1, "intron_distinct1")),
                  "not in this test"))

## ---- B: every bipartition at the locus -----------------------------------
if (!a$no_stack) {
mai_panel(0.60)
plot(NA, xlim = c(-0.6, NX), ylim = c(0.2, length(stack) + 1.1), axes = FALSE,
     xlab = "", ylab = "")
n_marked <- 0
for (y in seq_along(stack)) {
  s_ <- stack[[y]]; yy <- length(stack) - y + 1
  kk <- bkey(s_$b$ref_ex_part, s_$b$setdiff1, s_$b$setdiff2)
  if (kk == focal_key) rect(-0.6, yy - 0.46, NX, yy + 0.46, col = "#F2F2F2", border = NA)
  segments(s_$lo, yy, s_$hi + 0.86, yy, col = "#BBBBBB", lwd = 0.8)
  if (!is.null(sig_D[[kk]])) {
    text(-0.38, yy, paste0("*", paste(sort(sig_D[[kk]]), collapse = "/")),
         adj = c(1, 0.5), cex = 0.6, col = "#222222", xpd = NA)
    n_marked <- n_marked + 1
  }
  for (ci in list(c("ref_ex_part", "S"), c("setdiff1", "D1"), c("setdiff2", "D2")))
    for (p in parts(s_$b[[ci[1]]]))
      if (p %in% names(idx)) rectp(idx[[p]], yy - 0.32, 0.86, 0.64, CB[[ci[2]]])
  if (kk == focal_key) {
    arrows(s_$hi + 2.6, yy, s_$hi + 1.0, yy, length = 0.05, lwd = 0.9, col = "#333333", xpd = NA)
    text(s_$hi + 2.8, yy, "tested here", adj = c(0, 0.5), cex = 0.62, xpd = NA)
  }
}
mtext(sprintf("B   %s, ordered by span containment",
              if (length(stack) < n_tested)
                sprintf("%d of the %d bipartitions tested at this locus", length(stack), n_tested)
              else sprintf("All %d bipartitions tested at this locus", n_tested)),
      side = 3, line = 0.2, adj = 0, cex = 0.78)
mtext("exonic parts, genomic order  ->", side = 1, line = 1.1, cex = 0.62)
mtext(sprintf(paste0("each row = one tested bipartition; rows nest where spans are contained | ",
                     "*D1 / *D2 / *D1/D2 = significant (exontest.R call rule) in at least one ",
                     "contrast [%d of %d drawn; %d of %d tested]"), n_marked, length(stack),
                     n_marked_all, n_tested),
      side = 1, line = 2.1, adj = 0, cex = 0.55, col = "#555555")
}

## ---- C (panel 3): the tested bipartition as graph routes -----------------
mai_panel(C_MAI_B)
if (is.null(matched)) {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  text(0.02, 0.5, paste("no matching bipartition row found for panel", PL[["C"]]), adj = 0,
       cex = 0.65, col = "#888888")
} else {
  plot(NA, xlim = c(-0.6, NX), ylim = c(0.2, e_n_rows + 0.9), axes = FALSE,
       xlab = "", ylab = "")
  box_h <- 0.64
  for (y in seq_along(e_groups)) {
    grp <- e_groups[[y]][[1]]; nodes <- e_groups[[y]][[2]]
    yy <- e_n_rows - y + 1
    real_n <- setdiff(nodes, c("R", "L"))
    xs_ok <- vapply(real_n, node_x, numeric(1)); xs_ok <- xs_ok[!is.na(xs_ok)]
    if (!length(xs_ok)) next
    all_xs <- c(xs_ok, if (length(adjacent_S)) idx[adjacent_S] else numeric(0))
    outer_lo <- min(all_xs); outer_hi <- max(all_xs) + 0.86
    segments(outer_lo, yy, outer_hi, yy, col = "#BBBBBB", lwd = 0.8)
    for (e in adjacent_S) rectp(idx[[e]], yy - box_h / 2, 0.86, box_h, CB[["S"]])
    hollow <- grp %in% names(sj_side)
    if (length(nodes) > 1) for (i in seq_len(length(nodes) - 1)) {
      for (e in hop_parts(nodes[i], nodes[i + 1])) {
        if (e %in% parts(S)) rectp(idx[[e]], yy - box_h / 2, 0.86, box_h, CB[["S"]])
        else if (hollow) rect(idx[[e]], yy - box_h / 2, idx[[e]] + 0.86, yy + box_h / 2,
                              col = NA, border = CB[[grp]], lwd = 0.6)
        else if (e %in% parts(if (grp == "D1") D1 else D2))
          rectp(idx[[e]], yy - box_h / 2, 0.86, box_h, CB[[grp]])
        else rect(idx[[e]], yy - box_h / 2, idx[[e]] + 0.86, yy + box_h / 2,
                  col = NA, border = CB[[grp]], lwd = 0.6)
      }
    }
    if (hollow) {
      rjs <- route_junctions(nodes)
      for (jp in sj_side[[grp]]) {
        on_route <- any(vapply(rjs, function(r) identical(as.integer(r), as.integer(jp)),
                               logical(1)))
        if (!on_route) next
        x0 <- gx(jp[1]); x1 <- gx(jp[2])
        if (is.na(x0) || is.na(x1)) next
        if (x1 < x0) { tmp <- x0; x0 <- x1; x1 <- tmp }
        tt <- seq(0, base::pi, length.out = 40)
        lines(x0 + (x1 - x0) * (1 - cos(tt)) / 2, yy + 0.34 * sin(tt),
              col = CB[[grp]], lwd = 1.4)
      }
    }
    start_edge <- if (strand == "-") outer_hi else outer_lo
    end_edge   <- if (strand == "-") outer_lo else outer_hi
    if (nodes[1] == "R") {
      r_x <- node_x("R")
      segments(min(r_x, start_edge), yy, max(r_x, start_edge), yy, col = CB[[grp]],
               lwd = 0.9, lty = 3)
      if (r_x <= start_edge) text(r_x, yy, "R ->", adj = c(1.1, 0.5), cex = 0.45, col = "#555555")
      else text(r_x, yy, "<- R", adj = c(-0.1, 0.5), cex = 0.45, col = "#555555")
    }
    if (nodes[length(nodes)] == "L") {
      l_x <- node_x("L")
      segments(min(end_edge, l_x), yy, max(end_edge, l_x), yy, col = CB[[grp]],
               lwd = 0.9, lty = 3)
      if (l_x >= end_edge) text(l_x, yy, "-> L", adj = c(-0.1, 0.5), cex = 0.45, col = "#555555")
      else text(l_x, yy, "L <-", adj = c(1.1, 0.5), cex = 0.45, col = "#555555")
    }
    text(-0.9, yy, grp, adj = c(1, 0.5), cex = 0.45, col = CB[[grp]], xpd = NA)
  }
  n_d1 <- sum(vapply(e_groups, function(g) g[[1]] == "D1", logical(1)))
  n_d2 <- sum(vapply(e_groups, function(g) g[[1]] == "D2", logical(1)))
  ## routes read 5' -> 3': a source R means separate starts, a sink L separate ends
  from_R <- matched$source == "R"; to_L <- matched$sink == "L"
  route_desc <- if (from_R && to_L) "D1 and D2 routes start and end apart" else
    if (from_R) "D1 and D2 routes start apart and converge at the sink" else
    if (to_L)   "D1 and D2 routes diverge at the source and end apart" else
                "D1 and D2 routes diverge at the source and reconverge at the sink"
  mtext(sprintf(paste0(PL[["C"]], "   Tested bipartition %s-%s as graph routes along the exons: ",
                       "%s; shared parts S in blue"),
                matched$source, matched$sink, route_desc),
        side = 3, line = 0.2, adj = 0, cex = 0.78)
  xlab <- sprintf(paste0("exonic parts, genomic order  ->   (D1: %d route(s), %d transcript(s) ",
                         "total; D2: %d route(s), %d transcript(s) total)"),
                  n_d1, n_tx(matched$transcripts1), n_d2, n_tx(matched$transcripts2))
  mtext(xlab, side = 1, line = 1.1, cex = 0.62)
  if (length(sj_side))
    mtext(paste0(paste(sort(names(sj_side)), collapse = " / "),
                 " has no exonic distinct set: hollow boxes are parts the route TRAVERSES, ",
                 "arcs are the counted junctions, drawn on the routes that carry them"),
          side = 1, line = 2.6, cex = 0.52, col = "#555555")
}

## ---- D (and E): path proportion across conditions -------------------------
## One drawing routine for both panels, so the terminus panel is read exactly like
## D: group pi as the coloured line, samples as grey dots, median reads under each
## group, and brackets from that panel's OWN test (never the other panel's).
draw_pi_panel <- function(vals, ps, rowsP, sigP, out_vals, ylab, title, depth_on, out_unit = NULL) {
  par(mai = c(0.80, 0.78, TOP, 0.15))
  yr <- c(vals, if (!is.null(ps)) ps$pi, out_vals[!is.na(out_vals)])
  span <- max(yr) - min(yr); pad <- max(span, 0.05)
  ## brackets (default; --no_sig_brackets turns them off): one bracket per called contrast, joining its two groups, stacked
  ## so that brackets sharing an x range sit on different levels
  brk <- NULL
  if (isTRUE(a$sig_brackets) && length(sigP)) {
    brk <- data.frame(contrast = sigP,
                      x1 = match(sub("_vs_.*$", "", sigP), conds) - 1,
                      x2 = match(sub("^.*?_vs_", "", sigP), conds) - 1)
    brk <- brk[!is.na(brk$x1) & !is.na(brk$x2), , drop = FALSE]
    brk$lo <- pmin(brk$x1, brk$x2); brk$hi <- pmax(brk$x1, brk$x2)
    brk$padj <- num(rowsP$padj[match(brk$contrast, rowsP$contrast)])
    brk <- brk[order(brk$hi - brk$lo, brk$lo), , drop = FALSE]
    brk$level <- 0L
    for (i in seq_len(nrow(brk))) {
      lv <- 1L
      while (any(brk$level[seq_len(i - 1)] == lv &
                 brk$lo[seq_len(i - 1)] <= brk$hi[i] & brk$hi[seq_len(i - 1)] >= brk$lo[i])) lv <- lv + 1L
      brk$level[i] <- lv
    }
    if (!nrow(brk)) brk <- NULL
  }
  ## each bracket level takes a fixed share of the panel height, so the labels
  ## clear the bracket above whatever the data range
  ylo <- min(yr) - pad * 0.30
  brk_base <- max(yr) + pad * 0.22
  brk_frac <- 0.09
  brk_step <- if (is.null(brk)) 0 else
    brk_frac * (brk_base + pad * 0.05 - ylo) / (1 - brk_frac * max(brk$level))
  ytop <- if (is.null(brk)) max(yr) + pad * 0.30 else brk_base + max(brk$level) * brk_step + pad * 0.05
  plot(seq_along(conds) - 1, vals, type = "n", axes = FALSE, xlab = "", ylab = "",
       xlim = c(-0.4, length(conds) - 0.6), ylim = c(ylo, ytop))
  ## each group's median reads goes under its label: per-sample pi is noisy where
  ## depth is low, and the dots alone do not show which groups those are
  use_depth <- !is.null(ps)
  if (!is.null(ps)) {
    set.seed(1)
    points(ps$g + runif(nrow(ps), -0.04, 0.04), ps$pi, pch = 16, cex = 0.55,
           col = adjustcolor("#555555", 0.55))
  }
  if (!is.null(out_vals) && any(!is.na(out_vals))) {
    ## the unit just outward of the terminus: flat here is what makes the terminus a stop
    lines(seq_along(conds) - 1, out_vals, lwd = 1.2, lty = 2, col = "#888888")
    points(seq_along(conds) - 1, out_vals, pch = 24, bg = "#BBBBBB", col = "white", cex = 0.8)
    li <- max(which(!is.na(out_vals)))
    text(li - 1, out_vals[li], " outward", adj = c(0, 0.5), cex = 0.5, col = "#666666", xpd = NA)
  }
  lines(seq_along(conds) - 1, vals, lwd = 2, col = CB[["D2"]])
  points(seq_along(conds) - 1, vals, pch = 21, bg = CB[["D2"]], col = "white", cex = 1.1, lwd = 1.2)
  text(seq_along(conds) - 1, vals + pad * 0.11, sprintf("%.3f", vals), cex = 0.65)
  if (!is.null(brk)) {
    tick <- brk_step * 0.15
    for (i in seq_len(nrow(brk))) {
      yb <- brk_base + (brk$level[i] - 1) * brk_step
      segments(c(brk$lo[i], brk$lo[i], brk$hi[i]), c(yb - tick, yb, yb - tick),
               c(brk$lo[i], brk$hi[i], brk$hi[i]), c(yb, yb, yb), lwd = 0.9, xpd = NA)
      pl <- if (is.na(brk$padj[i])) "" else if (brk$padj[i] == 0) "padj < 1e-300" else
        sprintf("padj %s", formatC(brk$padj[i], format = "e", digits = 0))
      text((brk$lo[i] + brk$hi[i]) / 2, yb, pl, pos = 3, offset = 0.1, cex = 0.55, xpd = NA)
    }
  }
  axis(1, at = seq_along(conds) - 1, labels = sub("\\.CLASSIC", "", conds),
       cex.axis = 0.72, tick = FALSE, line = -0.4)
  if (use_depth) {
    med_n <- vapply(seq_along(conds) - 1, function(i) {
      v <- ps$n[ps$g == i]; if (length(v)) median(v) else NA_real_ }, numeric(1))
    med_lab <- vapply(med_n, function(m) if (is.na(m)) "0" else
      prettyNum(m, big.mark = ","), character(1))
    mtext(med_lab, side = 1, at = seq_along(conds) - 1, line = 1.3, cex = 0.5, col = "#555555")
    mtext("median reads", side = 1, at = -0.45, adj = 1, line = 1.3, cex = 0.5, col = "#555555")
  }
  axis(2, las = 1, cex.axis = 0.7)
  mtext(ylab, side = 2, line = 2.6, cex = 0.68)
  mtext(title, side = 3, line = 0.2, adj = 0, cex = 0.78)
  if (!is.null(ps))
    mtext(sprintf("grey dots: samples (%s)\ncoloured: group pi%s%s",
                  paste(sprintf("%s n=%d", sub("\\.CLASSIC", "", conds),
                                vapply(seq_along(conds) - 1, function(i) sum(ps$g == i), integer(1))), collapse = ", "),
                  if (use_depth) sprintf("; reads = per-sample reads on %s + S", depth_on) else "",
                  if (!is.null(out_unit)) sprintf("; dashed: outward unit %s", out_unit) else ""),
          side = 1, line = if (use_depth) 3.3 else 2.5, cex = 0.55, col = "#555555",
          at = -0.4, adj = 0, xpd = NA)
}

## D: the tested distinct set, per-sample pi from the same counts the test used
ps_D <- NULL
if (!is.null(cnt_tb)) {
  tb_s <- cnt_tb[cnt_tb$event == as.character(a$event), , drop = FALSE]
  dcol <- if (which_D == "D1") "diff1" else "diff2"
  if (nrow(tb_s) && all(c("ref", dcol, "groups") %in% names(tb_s))) {
    dd <- num(tb_s[[dcol]]); rr <- num(tb_s$ref)
    pi_s <- ifelse(!is.na(dd) & !is.na(rr) & dd + rr > 0, dd / (dd + rr), NA_real_)
    if (pb_used) pi_s <- pi_perbase(pi_s, len_D, len_S)
    ps_D <- data.frame(g = match(tb_s$groups, conds) - 1, pi = pi_s, n = dd + rr)
    ps_D <- ps_D[!is.na(ps_D$g) & !is.na(ps_D$pi), , drop = FALSE]
    if (!nrow(ps_D)) ps_D <- NULL
  }
}
draw_pi_panel(vals = vapply(conds, function(c_) pivals[[c_]], numeric(1)), ps = ps_D,
              rowsP = rows, sigP = sig_contrasts, out_vals = NULL,
              ylab = if (!is.null(a$ylab)) a$ylab else
                sprintf("%s path proportion pi\nof distinct %s", if (perbase) "per-base" else "raw", which_D),
              title = paste0(PL[["D"]], "   Path proportion across conditions"), depth_on = which_D)

## E (terminus mode only): the strongest terminus, from the outward walk's own
## test and counts -- group pi, sample dots and brackets all come from the terminus
if (!is.null(TM)) {
  out_vals <- if (!is.null(TM$out))
    vapply(conds, function(c_) { v <- TM$out$pi[[c_]]; if (is.null(v)) NA_real_ else v }, numeric(1)) else NULL
  draw_pi_panel(vals = vapply(conds, function(c_) TM$pi[[c_]], numeric(1)), ps = TM$ps,
                rowsP = TM$rows, sigP = TM$sig, out_vals = out_vals,
                ylab = sprintf("raw proportion of %s %s\nvs shared S of %s", TM$kind, TM$part, which_D),
                title = sprintf(paste0(PL[["E"]], "   Strongest terminus of %s: %s %s (outward walk)"), which_D, TM$kind, TM$part),
                depth_on = TM$part, out_unit = if (!is.null(out_vals)) TM$out_unit else NULL)
}

## ---- D text block --------------------------------------------------------
par(mai = c(0.45, 0.10, TOP, 0.10))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
text(0, 0.95, paste0(sym, if (nzchar(a$note)) paste0("\n(", a$note, ")") else ""),
     adj = c(0, 1), cex = 0.72)
desc <- if (!is.null(a$desc)) a$desc else
  sprintf("distinct %s %s\nagainst shared S %s", which_D, tested_D, S)
if (!is.null(TM)) {
  ## which terminus panel E shows, and what the walk said about it per contrast
  wv <- TM$verdict[order(-abs(num(TM$verdict$part_dpi))), , drop = FALSE]
  wl <- head(sprintf("%s: %s (dpi %+.2f)", gsub("_vs_", " vs ", wv$contrast), wv$walk,
                     num(wv$part_dpi)), 3)
  desc <- paste0(desc, sprintf("\npanel %s: %s %s (strongest terminus)\n%s", PL[["E"]], TM$kind, TM$part,
                               paste(wl, collapse = "\n")))
}
text(0, 0.64, desc, adj = c(0, 1), cex = 0.65)
if (nsig) {
  shown <- NULL
  if (!is.null(a$feature_contrast) && a$feature_contrast %in% sig_contrasts) {
    shown <- a$feature_contrast
  } else {
    if (!is.null(a$feature_contrast))
      message("note: --feature_contrast ", a$feature_contrast,
              " is not among the called contrasts; using the largest effect")
    dsub <- rows[rows$contrast %in% sig_contrasts, , drop = FALSE]
    shown <- dsub$contrast[which.max(abs(num(dsub$delta_pi)))]
  }
  t_c <- sub("_vs_.*$", "", shown); r_c <- sub("^.*?_vs_", "", shown)
  head_txt <- sprintf("pi %.3f (%s) -> %.3f (%s)   [%s]",
                      pivals[[r_c]], r_c, pivals[[t_c]], t_c, gsub("_vs_", " vs ", shown))
  if (nsig > 1) head_txt <- paste0(head_txt, sprintf("\nand %d other called contrast(s)", nsig - 1))
} else {
  head_txt <- sprintf("pi %.3f (%s) -> %.3f (%s)   [no contrast called; range shown]",
                      pivals[[conds[1]]], conds[1], pivals[[conds[length(conds)]]], conds[length(conds)])
}
text(0, 0.34, sprintf("%s\nsignificant (exontest.R call) in %d of %d contrasts",
                      head_txt, nsig, length(best)), adj = c(0, 1), cex = 0.65)

invisible(dev.off())
message(sprintf("wrote %s   (%d bipartitions, comparison %s, %d sig contrasts)",
                a$out, length(stack), comp, nsig))

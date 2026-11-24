#!/usr/bin/env python3
"""Supplementary workbook: GO enrichment of differentially spliced genes, DE genes
EXCLUDED, expression-controlled. Lineage and activation panels.

Sheets
  Notes            what was run and how (read this first)
  Summary          one row per analysis: genes, DE genes excluded, terms, hits
  Significant      every term with FDR < 0.05, with its genes
  <panel>_<analysis>  the full term table for each analysis (all tested terms)

Inputs are the outputs of 95_enrichment.sh, which runs this script last. Nothing is recomputed here.

Usage: python3 make_enrichment_supp.py --dice <DICE dir> --out <xlsx>
         [--lineage <contrasts>] [--activation <contrasts>]   (comma-separated, <trt>_vs_<ref>)
"""
import argparse, csv, re
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment

COLS = ["ID", "Description", "Count", "BgSize", "GeneRatio", "pvalue", "p.adjust"]


ap = argparse.ArgumentParser()
ap.add_argument("--fdr", type=float, default=0.1,
                help="cutoff for the Significant sheet and the hit counts. Terms below 0.05 are "
                     "flagged separately so both thresholds stay visible")
ap.add_argument("--dice", required=True, help="DICE data directory, holding enrichment_<panel>/")
ap.add_argument("--out", required=True, help="the workbook to write")
ap.add_argument("--lineage", default="CD4_vs_B,CD8_vs_B,NK_vs_B,MONO.CLASSIC_vs_B,CD8_vs_CD4,NK_vs_CD4,"
                "MONO.CLASSIC_vs_CD4,NK_vs_CD8,MONO.CLASSIC_vs_CD8,MONO.CLASSIC_vs_NK")
ap.add_argument("--activation", default="CD4_N_STIM_vs_CD4,CD8_N_STIM_vs_CD8")
args = ap.parse_args()
FDR, BASE = args.fdr, args.dice
STRICT = 0.05
PANELS = {p: dict(dir="enrichment_" + p, contrasts=getattr(args, p).split(","))
          for p in ("lineage", "activation")}


def parse_log(fn):
    """(DE genes excluded, genes tested, genes significant) from one grase_enrichment.R run.log"""
    de = tested = nsig = None
    for ln in open(fn):
        m = re.match(r"Excluded genes: (\d+) in list", ln)
        if m: de = int(m.group(1))
        m = re.match(r"Genes tested: (\d+)\s+\|\s+significant: (\d+)", ln)
        if m and tested is None: tested, nsig = int(m.group(1)), int(m.group(2))
    return [de, tested, nsig]


def load(fn):
    return list(csv.DictReader(open(fn), delimiter="\t"))


wb = Workbook()
notes = wb.active; notes.title = "Notes"
summary = wb.create_sheet("Summary"); sigsheet = wb.create_sheet("Significant")
summary.append(["panel", "analysis", "ontology", "DE genes excluded", "genes tested",
                "genes significant", "terms tested", "terms FDR<%g (reported)" % FDR,
                "of which FDR<0.05", "best term", "best FDR"])
sigsheet.append(["panel", "analysis", "GO ID", "term", "genes in term (called)",
                 "genes in term (background)", "FDR", "tier", "genes"])

for panel, cfg in PANELS.items():
    jobs = [("pooled", "BP", "%s/pooled" % cfg["dir"], "GO_BP"), ("pooled", "MF", "%s/pooled_MF" % cfg["dir"], "GO_MF")]
    jobs += [(c, "BP", "%s/%s" % (cfg["dir"], c), "GO_BP") for c in cfg["contrasts"]]
    for name, ont, d, tag in jobs:
        rel = "%s/enrichment_%s.txt" % (d, tag)
        rows = load("%s/%s" % (BASE, rel))
        rows.sort(key=lambda r: float(r["p.adjust"]))
        sheet = ("%s_%s_%s" % (panel, name, ont))[:31]
        ws = wb.create_sheet(sheet); ws.append(COLS)
        for r in rows:
            ws.append([r["ID"], r["Description"], int(r["Count"]), int(r["BgSize"]),
                       round(float(r["GeneRatio"]), 4), float("%.4g" % float(r["pvalue"])),
                       float("%.4g" % float(r["p.adjust"]))])
        for c in ws[1]: c.font = Font(bold=True)
        ws.freeze_panes = "A2"; ws.column_dimensions["B"].width = 58
        strict = [r for r in rows if float(r["p.adjust"]) < STRICT]
        hits = [r for r in rows if float(r["p.adjust"]) < FDR]
        de, tested, nsig = parse_log("%s/%s/run.log" % (BASE, d))
        summary.append([panel, name, ont, de, tested, nsig, len(rows), len(hits), len(strict),
                        rows[0]["Description"], float("%.3g" % float(rows[0]["p.adjust"]))])
        for r in hits:
            sigsheet.append([panel, "%s %s" % (name, ont), r["ID"], r["Description"],
                             int(r["Count"]), int(r["BgSize"]), float("%.3g" % float(r["p.adjust"])),
                             "FDR<0.05" if float(r["p.adjust"]) < STRICT else "0.05<=FDR<%g" % FDR,
                             r["geneID"].replace("/", ", ")])

for ws in (summary, sigsheet):
    for c in ws[1]: c.font = Font(bold=True)
    ws.freeze_panes = "A2"
sigsheet.column_dimensions["D"].width = 44; sigsheet.column_dimensions["I"].width = 90
summary.column_dimensions["J"].width = 44

text = [
 "GO enrichment of genes with differential isoform usage (GrASE), DE genes EXCLUDED, expression-controlled.",
 "",
 "Input. A gene is 'significant' if any of its internal or TSS/TTS tests meets the GrASE call rule in the",
 "contrast(s) analysed: padj < 0.01 (Benjamini-Hochberg), |effect size| >= 0.4, lfc_diff_net > 0, at least",
 "10 reads on the distinct set and at least one read on the shared set in at least one group (EBapprox).",
 "'pooled' = significant in ANY contrast of the panel; other sheets are single contrasts.",
 "",
 "Excluded genes. Genes called differentially expressed by DESeq2 (gene-level featureCounts, design ~ cell_type,",
 "lfcThreshold = 1 with altHypothesis greaterAbs, padj < 0.05), i.e. fold change significantly above 2, in the",
 "contrast (single-contrast sheets) or in any contrast of the panel (pooled sheets). The count is in Summary.",
 "",
 "Model. goseq (Wallenius) with a probability weighting function fitted by logistic regression:",
 "P(significant) ~ ns(log(number of tests per gene)) + ns(log(expression)). Expression is the per-gene mean",
 "CPM across the panel's samples, from gene-level featureCounts, independent of the GrASE calls.",
 "Gene sets of 10 to 500 genes; GO biological process (BP) and, for the pooled runs, molecular function (MF).",
 "FDR = Benjamini-Hochberg across the terms tested within each analysis. Each sheet lists ALL tested terms.",
 "",
 "Reporting threshold. The Significant sheet and the hit counts use FDR < %g, an exploratory cutoff applied" % FDR,
 "uniformly to every analysis; terms that also pass FDR < 0.05 are flagged in the 'tier' column and counted",
 "separately in Summary. GO terms are nested and share genes (mRNA splicing, RNA splicing and mRNA processing",
 "overlap heavily), so several terms at this threshold may reflect one underlying signal.",
 "",
 "Count / BgSize = genes in the term that are significant / that were tested after exclusion.",
 "Panels. lineage: B, CD4, CD8, NK, classical monocytes (10 pairwise contrasts). activation: CD4 and CD8",
 "resting vs stimulated. Annotation GENCODE v34; reads aligned to the GRCh38 primary assembly.",
 "",
 "Not recomputed in this workbook: it only collects the outputs of scripts/DICE/95_enrichment.sh",
 "(scripts/DICE/make_enrichment_supp.py).",
]
for t in text: notes.append([t])
notes.column_dimensions["A"].width = 120
notes["A1"].font = Font(bold=True)

wb.save(args.out)
print("sheets:", len(wb.sheetnames))
for r in summary.iter_rows(min_row=2, values_only=True):
    print("  %-10s %-20s %-3s  <%g: %-2s (of which <0.05: %-2s)   best %.3g (%s)"
          % (r[0], r[1], r[2], FDR, r[7], r[8], r[10], r[9][:36]))

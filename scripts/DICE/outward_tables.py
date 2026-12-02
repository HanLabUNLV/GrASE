#!/usr/bin/env python3
"""Supplementary tables of the outward walk (stage 80) and its long-read check.

  outward_walk_outcome.tsv     one class per called terminal side, summed over each panel's contrasts:
                               walk_stops split by the evidence beyond the stopping terminus
                               (best_evidence), undecided (walk == no_claim) split by whether any
                               terminus of the side was called (t_ok in outward_walk_verdict.tsv)
  outward_walk_longread.tsv    percent of called sides with a long-read model end within the window of
                               the boundary the walk names, by quartile of d_support; from the
                               QUARTILE_TSV files longread_side_support.py writes

Usage: python3 -I outward_tables.py --dice DIR --lineage_lr lin.tsv --activation_lr act.tsv --out DIR
"""
import argparse, csv, collections, os

ap = argparse.ArgumentParser()
ap.add_argument("--dice", required=True)
ap.add_argument("--lineage_lr", required=True)
ap.add_argument("--activation_lr", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
PANELS = ("activation", "lineage")
key = lambda r: (r["contrast"], r["gene"], r["event"], r["side"])

CLASSES = [("walk_stops: flank tested and not called, or no reads", "walk_stops", "measured"),
           ("walk_stops: flank below the read floor", "walk_stops", "near-empty"),
           ("walk_stops: flank not testable", "walk_stops", "untestable"),
           ("walk_continues", "walk_continues", None),
           ("undecided: no terminus called", "no_claim", False),
           ("undecided: terminus called, flank not judgeable", "no_claim", True)]
count = {}
for p in PANELS:
    d = os.path.join(a.dice, "outer_walk_results", p)
    called = {key(r) for r in csv.DictReader(open(os.path.join(d, "outward_walk_verdict.tsv")), delimiter="\t")
              if r["t_ok"] == "TRUE"}
    c = collections.Counter()
    for r in csv.DictReader(open(os.path.join(d, "outward_walk_verdict.partitions.tsv")), delimiter="\t"):
        w = r["walk"]
        sub = r["best_evidence"] if w == "walk_stops" else (key(r) in called if w == "no_claim" else None)
        if (w, sub) not in {(x[1], x[2]) for x in CLASSES}:
            raise SystemExit("unexpected class %s %s in %s" % (w, sub, p))
        c[(w, sub)] += 1; c["Total"] += 1
    count[p] = c

os.makedirs(a.out, exist_ok=True)
with open(os.path.join(a.out, "outward_walk_outcome.tsv"), "w") as fh:
    fh.write("class\t" + "\t".join(PANELS) + "\n")
    for lab, w, sub in CLASSES:
        fh.write(lab + "\t" + "\t".join(str(count[p][(w, sub)]) for p in PANELS) + "\n")
    fh.write("Total\t" + "\t".join(str(count[p]["Total"]) for p in PANELS) + "\n")
    for p in PANELS:
        j = sum(count[p][(w, s)] for _, w, s in CLASSES if w != "no_claim")
        fh.write("# %s: walk decided %d of %d sides\n" % (p, j, count[p]["Total"]))

lr = {}
for p, f in (("lineage", a.lineage_lr), ("activation", a.activation_lr)):
    for r in csv.DictReader(open(f), delimiter="\t"):
        lr[(p, r["quartile"], r["walk"])] = r
COLS = [("lineage", "walk_stops"), ("lineage", "walk_continues"),
        ("activation", "walk_stops"), ("activation", "walk_continues")]
with open(os.path.join(a.out, "outward_walk_longread.tsv"), "w") as fh:
    fh.write("expression_quartile\t" + "\t".join("%s_%s" % (w, p) for p, w in COLS) + "\t"
             + "\t".join("%s_%s_n" % (w, p) for p, w in COLS) + "\n")
    for q, lab in (("Q1", "Q1 (lowest)"), ("Q2", "Q2"), ("Q3", "Q3"), ("Q4", "Q4 (highest)"), ("all", "Total")):
        fh.write(lab + "\t" + "\t".join(lr[(p, q, w)]["percent"] + "%" for p, w in COLS) + "\t"
                 + "\t".join("%s/%s" % (lr[(p, q, w)]["supported"], lr[(p, q, w)]["sides"]) for p, w in COLS) + "\n")
print("wrote outward_walk_outcome.tsv, outward_walk_longread.tsv in", a.out)

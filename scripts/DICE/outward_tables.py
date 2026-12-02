#!/usr/bin/env python3
"""Supplementary tables of the outward walk (stage 80) and its long-read check.

  outward_walk_outcome.tsv     one class per called terminal side, summed over each panel's contrasts:
                               walk_stops split by the evidence beyond the stopping terminus
                               (best_evidence), undecided (walk == no_claim) split by whether any
                               terminus of the side was called (t_ok in outward_walk_verdict.tsv)
  outward_walk_longread.tsv    percent of called sides with a long-read model end within the window of
                               the boundary the walk names, by quartile of d_support; from the
                               QUARTILE_TSV files longread_side_support.py writes
  outward_walk_mh_by_contrast.tsv
                               per contrast and end (5'/3'), and pooled over the lineage contrasts: the
                               Mantel-Haenszel OR that a walk_stops terminus carries the long-read end
                               (`exists`) against a walk_continues one, stratified by exact rank, with the
                               Robins-Breslow-Greenland 95% interval -- the estimator of
                               outward_walk_longread.py's mh_or(), whose pooled rows it reproduces; from the
                               TERMINI_OUT files of outward_walk_longread.py. Unit is the terminus.

Usage: python3 -I outward_tables.py --dice DIR --lineage_lr lin.tsv --activation_lr act.tsv
         --lineage_termini lin.termini.tsv --activation_termini act.termini.tsv --out DIR
"""
import argparse, csv, collections, math, os

ap = argparse.ArgumentParser()
ap.add_argument("--dice", required=True)
ap.add_argument("--lineage_lr", required=True)
ap.add_argument("--activation_lr", required=True)
ap.add_argument("--lineage_termini", required=True)
ap.add_argument("--activation_termini", required=True)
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

def mh(n, h):
    R = S = vp = vm = vq = 0.0
    for rk in {k[1] for k in n}:
        n1, x1 = n[("walk_stops", rk)], h[("walk_stops", rk)]
        n2, x2 = n[("walk_continues", rk)], h[("walk_continues", rk)]
        if n1 == 0 or n2 == 0: continue
        t = n1 + n2; ad, bc = x1 * (n2 - x2) / t, (n1 - x1) * x2 / t
        R += ad; S += bc
        P, Q = (x1 + n2 - x2) / t, (n1 - x1 + x2) / t
        vp += P * ad; vm += P * bc + Q * ad; vq += Q * bc
    if R <= 0 or S <= 0: return ("NA",) * 3
    OR = R / S; se = math.sqrt(vp / (2 * R * R) + vm / (2 * R * S) + vq / (2 * S * S))
    return tuple("%.3f" % v for v in (OR, OR * math.exp(-1.96 * se), OR * math.exp(1.96 * se)))

with open(os.path.join(a.out, "outward_walk_mh_by_contrast.tsv"), "w") as fh:
    fh.write("panel\tcontrast\tend\tor\tlo\thi\tn_stops\tn_continues\n")
    for pan, f in (("lineage", a.lineage_termini), ("activation", a.activation_termini)):
        N = collections.defaultdict(collections.Counter); H = collections.defaultdict(collections.Counter)
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["walk"] not in ("walk_stops", "walk_continues"): continue
            k2 = (r["walk"], int(r["rank"]))
            for ctr in ([r["contrast"], "pooled"] if pan == "lineage" else [r["contrast"]]):
                N[(ctr, r["end"])][k2] += 1; H[(ctr, r["end"])][k2] += int(r["exists"])
        for k in sorted(N, key=lambda k: (k[0] == "pooled", k)):
            ns = sum(v for (w, _), v in N[k].items() if w == "walk_stops")
            fh.write("\t".join((pan, k[0], k[1]) + mh(N[k], H[k]) + (str(ns), str(sum(N[k].values()) - ns))) + "\n")
print("wrote outward_walk_outcome.tsv, outward_walk_longread.tsv, outward_walk_mh_by_contrast.tsv in", a.out)

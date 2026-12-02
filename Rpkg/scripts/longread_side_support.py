#!/usr/bin/env python3
"""Long-read support per CALLED terminal side, by outward-walk verdict.

outward_walk_longread.py scores termini; this rolls its per-terminus output
(TERMINI_OUT) up to the called sides of outward_walk_verdict.partitions.tsv.

A side is supported when the boundary the walk points to carries a long-read
model end within the window (the `exists` reference, in the lineage the call
claims):
  walk_stops      a terminus that stops (its own walk is walk_stops)
  walk_continues  a called terminus whose flank is also called
  no_claim        the walk names no boundary, so the column reports any
                  terminus of the side instead; read it as an upper bound,
                  since a side with several termini gets several chances
Rates are raw, not matched on rank: the rank-matched comparison is the
Mantel-Haenszel test in outward_walk_longread.py.

Tables: by walk verdict, by start (5') or end (3') side, and by quartile of
d_support (the side's larger group mean of D reads).

Usage: [QUARTILE_TSV=out.tsv] python3 -I longread_side_support.py termini.tsv partitions.tsv [contrast]
  QUARTILE_TSV  also write the quartile table and the all-sides row as TSV
                (quartile, walk, supported, sides, percent)
"""
import csv, collections, sys

term, part = sys.argv[1], sys.argv[2]
only = sys.argv[3] if len(sys.argv) > 3 else None
WALKS = ("walk_stops", "walk_continues", "no_claim")

H = collections.defaultdict(list)
for r in csv.DictReader(open(term), delimiter="\t"):
    H[(r["contrast"], r["gene"], r["event"], r["side"])].append((r["walk"], r["exists"] == "1"))

rows = []; n_missing = 0
for r in csv.DictReader(open(part), delimiter="\t"):
    if only and r["contrast"] != only: continue
    h = H.get((r["contrast"], r["gene"], r["event"], r["side"]))
    if h is None: n_missing += 1; continue
    w = r["walk"]
    sup = any(x[1] for x in h) if w == "no_claim" else any(x[1] for x in h if x[0] == w)
    end = "5prime" if r["source"] == "R" else "3prime"
    rows.append((w, end, float(r["d_support"]), sup))
if not rows: sys.exit("no side of %s matched a scored terminus" % part)

print("called sides %d | with no scored terminus %d%s" %
      (len(rows), n_missing, (" | contrast " + only) if only else ""))

def table(title, keyf, keys):
    n = collections.Counter(); s = collections.Counter()
    for x in rows:
        k = keyf(x); n[k] += 1; s[k] += x[3]
    print("\n### %s" % title)
    print("  %-10s" % "" + "".join(" %24s" % w for w in WALKS) + "   stops/continues")
    for k in keys:
        cells = []
        for w in WALKS:
            nn, ss = n[(w, k)], s[(w, k)]
            cells.append(" %6.1f%% (%6d/%6d)" % (100 * ss / nn, ss, nn) if nn else " %24s" % "-")
        a = s[("walk_stops", k)] / n[("walk_stops", k)] if n[("walk_stops", k)] else float("nan")
        b = s[("walk_continues", k)] / n[("walk_continues", k)] if n[("walk_continues", k)] else float("nan")
        print("  %-10s" % k + "".join(cells) + "   %6.2fx" % (a / b if b else float("nan")))

n_w = collections.Counter(x[0] for x in rows)
print("\n### walk verdicts")
for w in WALKS:
    print("  %-15s %7d  %5.1f%%" % (w, n_w[w], 100 * n_w[w] / len(rows)))
j = n_w["walk_stops"] + n_w["walk_continues"]
print("  walk_stops of the judged sides: %.1f%% (%d/%d)" % (100 * n_w["walk_stops"] / j, n_w["walk_stops"], j))

table("support by walk verdict", lambda x: (x[0], "all"), ["all"])
table("support by end", lambda x: (x[0], x[1]), ["5prime", "3prime"])
ds = sorted(x[2] for x in rows if x[0] != "no_claim")
cut = [ds[int(len(ds) * k / 4)] for k in (1, 2, 3)]
print("\nd_support quartile cuts over judged sides: " + ", ".join("%.1f" % c for c in cut))
qn = lambda v: "Q%d" % (1 + sum(v >= c for c in cut))
table("support by d_support quartile", lambda x: (x[0], qn(x[2])), ["Q1", "Q2", "Q3", "Q4"])

import os
if os.environ.get("QUARTILE_TSV"):
    with open(os.environ["QUARTILE_TSV"], "w") as fh:
        fh.write("quartile\twalk\tsupported\tsides\tpercent\n")
        for q in ("Q1", "Q2", "Q3", "Q4", "all"):
            for w in WALKS:
                sel = [x for x in rows if x[0] == w and (q == "all" or qn(x[2]) == q)]
                k = sum(x[3] for x in sel)
                fh.write("%s\t%s\t%d\t%d\t%s\n" % (q, w, k, len(sel), "%.1f" % (100 * k / len(sel)) if sel else "NA"))

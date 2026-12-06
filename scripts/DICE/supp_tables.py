#!/usr/bin/env python3
"""Supplementary Tables 12, 13, 15 and 16: significant bipartition sides of the DICE primary-assembly run.

  Table 12 terminal (TSS/TTS) sides, lineage       Table 15 terminal sides, activation
  Table 13 internal sides, lineage                 Table 16 internal sides, activation

Each in two layouts, as the earlier tables: COLLAPSED (one row per side; n_contrasts and
contrasts say which contrasts called it, delta_pi and padj from the contrast with the largest
|delta_pi|) and BY CONTRAST (one row per called side per contrast, the row count equals the
called count of Supplementary Table 11). A side is called by the `significant` column of the
stage 70 annotated results (the default call rule, including both read floors).

Terminal tables replace the earlier localization columns (that test was withdrawn) with the
outward walk (stage 80): `walk` per contrast in the by-contrast layout (walk_stops,
walk_continues or no_claim), and in the collapsed layout the walk of the strongest contrast plus
n_walk_stops, the number of contrasts in which the side is walk_stops. `kind` is TSS when the
bubble starts at the graph root (5' end), TTS when it ends at the leaf, TSSTTS when both.

Run by 92_supp_tables.sh.
Usage: python3 supp_tables.py --dice <DICE dir> --model <stage 70 model> --gtf <GENCODE v34 GTF>
                              --out <dir of the .tsv> --shared <dir of the .tsv.gz>
"""
import argparse, csv, gzip, os, re, shutil, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--dice", required=True, help="DICE data directory (stage 70 and 80 results)")
ap.add_argument("--model", required=True, help="exontest.R --model of stage 70, part of the result file names")
ap.add_argument("--gtf", required=True, help="annotation GTF, for the gene symbols")
ap.add_argument("--out", required=True, help="directory of the uncompressed tables")
ap.add_argument("--shared", required=True, help="directory of the gzipped tables")
args = ap.parse_args()
P, OUT, SHARED = args.dice, args.out, args.shared
TABLES = [(12, "lineage", "terminal"), (15, "activation", "terminal"),
          (13, "lineage", "internal"), (16, "activation", "internal")]
csv.field_size_limit(sys.maxsize)

def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None

sym = {}
for ln in open(args.gtf):
    if ln[0] == "#" or "\tgene\t" not in ln: continue
    f = ln.split("\t")
    g = re.search(r'gene_id "([^"]+)"', f[8]); n = re.search(r'gene_name "([^"]+)"', f[8])
    if g and n: sym[g.group(1)] = n.group(1)

def kind_of(src, snk, cls):
    if cls == "internal": return "internal"
    return "TSSTTS" if src == "R" and snk == "L" else ("TSS" if src == "R" else "TTS")

def gz(path):
    with open(path, "rb") as fi, gzip.open(os.path.join(SHARED, os.path.basename(path) + ".gz"), "wb", compresslevel=9) as fo:
        shutil.copyfileobj(fi, fo)

os.makedirs(OUT, exist_ok=True); os.makedirs(SHARED, exist_ok=True)
for no, panel, cls in TABLES:
    src = os.path.join(P, "grase_%s_results" % panel, "test_bipartition.exsj.%s_%s.annotated.txt" % (cls, args.model))
    walk = {}
    if cls == "terminal":
        for r in csv.DictReader(open(os.path.join(P, "outer_walk_results", panel, "outward_walk_verdict.partitions.tsv")), delimiter="\t"):
            walk[(r["contrast"], r["gene"], r["event"], r["side"])] = r["walk"]
    rows, sides = [], {}
    n_missing_walk = 0
    for r in csv.DictReader(open(src), delimiter="\t"):
        if r["significant"] != "TRUE": continue
        side = 1 if r["comparison"].startswith("diff1") else 2
        sd = r["setdiff%d" % side]
        dtype = "junction" if sd in ("NA", "") else "exon"
        D = "" if dtype == "junction" else sd
        k = kind_of(r["source"], r["sink"], cls)
        ctr = r["contrast"].replace("_N_STIM", "_stim")
        d = num(r["delta_pi"]) or 0.0; p = num(r["padj"])
        w = ""
        if cls == "terminal":
            w = walk.get((r["contrast"], r["gene"], r["event"], str(side)))
            if w is None: n_missing_walk += 1; w = "NA"
        rows.append([sym.get(r["gene"], ""), r["gene"], r["event"], side, k, r["source"], r["sink"],
                     r["ref_ex_part"], D, dtype, ctr, "%.3f" % d, "%.2g" % p if p is not None else "NA",
                     "%.3f" % (num(r["effect_size"]) or 0.0), "%.3f" % (num(r["lfc_diff_net"]) or 0.0),
                     "%.3f" % (num(r["pi_ctrl"]) or 0.0), "%.3f" % (num(r["pi_trt"]) or 0.0),
                     "%.1f" % (num(r["d_support"]) or 0.0), "%.1f" % (num(r["s_support"]) or 0.0)]
                    + ([w] if cls == "terminal" else []))
        key = (r["gene"], r["event"], side)
        s = sides.get(key)
        if s is None:
            s = sides[key] = {"id": rows[-1][:10], "ctr": [], "best": -1.0, "dpi": 0.0, "padj": None, "walk": "", "n_stops": 0}
        s["ctr"].append(ctr)
        if w == "walk_stops": s["n_stops"] += 1
        if abs(d) > s["best"]: s["best"], s["dpi"], s["padj"], s["walk"] = abs(d), d, p, w
    if n_missing_walk: sys.exit("table %d: %d called terminal sides have no walk verdict" % (no, n_missing_walk))
    head = ["gene_symbol", "gene_id", "event", "side", "kind", "source", "sink", "S", "D", "D_type"]
    order = lambda x: (x[0] or x[1], int(x[2]), x[3])
    rows.sort(key=lambda x: order(x) + (x[10],))
    base = "Supplementary_Table_%d.%s_%s" % (no, cls, panel)
    f1 = os.path.join(OUT, base + ".by_contrast.tsv")
    with open(f1, "w", newline="") as fh:
        w_ = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w_.writerow(head + ["contrast", "delta_pi", "padj", "effect_size", "lfc_diff_net", "pi_ctrl", "pi_trt",
                            "d_support", "s_support"] + (["walk"] if cls == "terminal" else []))
        w_.writerows(rows)
    gz(f1)
    f2 = os.path.join(OUT, base + ".tsv")
    with open(f2, "w", newline="") as fh:
        w_ = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w_.writerow(head + ["n_contrasts", "contrasts", "delta_pi", "padj"] + (["walk", "n_walk_stops"] if cls == "terminal" else []))
        for key in sorted(sides, key=lambda kk: order(sides[kk]["id"])):
            s = sides[key]
            w_.writerow(s["id"] + [len(s["ctr"]), ";".join(sorted(set(s["ctr"]))), "%.3f" % s["dpi"],
                                   "%.2g" % s["padj"] if s["padj"] is not None else "NA"]
                        + ([s["walk"], s["n_stops"]] if cls == "terminal" else []))
    gz(f2)
    assert sum(len(s["ctr"]) for s in sides.values()) == len(rows)
    print("Table %d (%s %s): %d called rows, %d sides; %s, %s" % (no, cls, panel, len(rows), len(sides),
          os.path.basename(f2), os.path.basename(f1)))

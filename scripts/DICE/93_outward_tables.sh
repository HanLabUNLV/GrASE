#!/bin/bash
# Outward walk tables and their figures: the outcome of the walk for every called terminal side (stage 80), the
# long-read support at the boundary the walk names, by expression quartile, and the per-contrast Mantel-Haenszel
# odds ratio of that support (walk_stops against walk_continues termini). Lineage is scored against the
# IsoQuant nanopore models of sorted immune cells, all ten contrasts; activation against PacBio Iso-Seq of
# resting and stimulated CD4 T cells, CD4 contrast only. Per-terminus long-read rows and logs in
# $DICE/outer_walk_results/tables, the two tables there and in $FIGS_OUT. Rerunning overwrites them.
# Usage: bash 93_outward_tables.sh
set -eu -o pipefail
. "$(dirname "$0")/config.sh"
O=$DICE/outer_walk_results/tables
mkdir -p "$O"
export DICE

TERMINI_OUT=$O/lineage.termini.tsv python3 -I "$R/outward_walk_longread.py" > "$O/lineage.longread.log" 2>&1
PANEL=activation LRSRC=isoseq TERMINI_OUT=$O/activation.termini.tsv \
  python3 -I "$R/outward_walk_longread.py" > "$O/activation.longread.log" 2>&1

QUARTILE_TSV=$O/lineage.side_support.tsv python3 -I "$R/longread_side_support.py" \
  "$O/lineage.termini.tsv" "$DICE/outer_walk_results/lineage/outward_walk_verdict.partitions.tsv" \
  > "$O/lineage.side_support.txt"
QUARTILE_TSV=$O/activation.side_support.tsv python3 -I "$R/longread_side_support.py" \
  "$O/activation.termini.tsv" "$DICE/outer_walk_results/activation/outward_walk_verdict.partitions.tsv" \
  CD4_N_STIM_vs_CD4 > "$O/activation.side_support.txt"

python3 -I "$GRASE/scripts/DICE/outward_tables.py" --dice "$DICE" \
  --lineage_lr "$O/lineage.side_support.tsv" --activation_lr "$O/activation.side_support.tsv" \
  --lineage_termini "$O/lineage.termini.tsv" --activation_termini "$O/activation.termini.tsv" --out "$O"
cp "$O/outward_walk_outcome.tsv" "$O/outward_walk_longread.tsv" "$O/outward_walk_mh_by_contrast.tsv" "$FIGS_OUT/"

# the tables as figures: PDF master, then SVG, PNG and EPS, all in $O and $FIGS_OUT
Rscript "$GRASE/scripts/DICE/plot_outward_tables.R" "$O" "$O"
for b in outward_walk_longread outward_walk_outcome outward_walk_mh_forest; do
  f=$O/$b.pdf; pdftocairo -svg "$f" "$O/$b.svg"; pdftocairo -png -r 600 -singlefile "$f" "$O/$b"; pdftops -eps "$f" "$O/$b.eps"
  cp "$O/$b".{pdf,svg,png,eps} "$FIGS_OUT/"
done
column -t -s $'\t' "$O/outward_walk_outcome.tsv"; echo; column -t -s $'\t' "$O/outward_walk_longread.tsv"

#!/bin/bash
# Volcano plots of the activation-panel GrASE results, one per contrast, on the log odds ratio
# (plot_volcano.R; --measures adds delta_pi or per-base delta_pi panels). Rows are internal and
# terminal sides; colour is the significant call.
# Usage: bash 85_volcano_activation.sh [CD4|CD8]   (default: both)
# Output: $DICE/comparison/volcano/volcano.<celltype>.pdf, copied with an SVG made from it to $FIGS_OUT
set -eu
. "$(dirname "$0")/config.sh"
G=$DICE/grase_activation_results/test_bipartition.exsj
OUT=$DICE/comparison/volcano
mkdir -p "$OUT" "$FIGS_OUT"
for CT in ${1:-CD4 CD8}; do
  Rscript $R/plot_volcano.R --grase "$G.internal_${MODEL}.annotated.txt,$G.terminal_${MODEL}.annotated.txt" \
    --labels internal,terminal --contrast "${CT}_N_STIM_vs_${CT}" --gff_dir "$DEXSEQ_GFF_DIR" --read_length "$READ_LEN" --pval "$PVAL" \
    --out "$OUT/volcano.$CT" &> "$OUT/volcano.$CT.log"
  pdftocairo -svg "$OUT/volcano.$CT.pdf" "$FIGS_OUT/volcano.$CT.svg"
  cp -p "$OUT/volcano.$CT.pdf" "$FIGS_OUT/"
  echo "=== $CT: $FIGS_OUT/volcano.$CT.{pdf,svg}"
done

#!/bin/bash
# Case-study figures on the stage 70 results, into $FIGS_OUT as PDF with EPS, SVG and 600 dpi PNG
# copies; logs and the per-gene result rows in $DICE/figs_work. Events are those of the stage 10 split:
#   AIF1 terminal ev6 (D1 AIF-1 first-exon routes, D2 E009 IRT-1 type), lineage
#   ARHGAP9 terminal ev41 (side 1 holds ARHGAP9-203, side 2 ARHGAP9-204), activation
#   PTPRC internal ev6 (exon 3 -> B junction) and the log2 fold change panel (plot_cd45_lfc.R), with
#     the annotation-only region panel copied from $CD45_REGION_PDF
#   XBP1 graph, fold change and proportion panels, events 1 and 2 (plot_xbp1.R)
#   CD44 terminal ev182 (S E077, D2 E061-E064), activation
#   the stage 90 UpSet plots by class, CD4 and CD8
# rMATS values passed to the panel scripts, from rmats_post_<CT>_<CT>_N_STIM (JCEC, mean per sample):
#   PTPRC exon A skipping (SE): log2 IJC/SJC CD4 -0.037/1.213, CD8 0.127/1.599
#   XBP1 retained intron (RI): log2 IJC/SJC CD4 1.392/-0.230, CD8 1.282/-0.850; PSI CD4 0.727->0.879, CD8 0.797->0.944
# Rerunning overwrites the figures.
# Usage: bash 98_case_figures.sh
set -eu -o pipefail
. "$(dirname "$0")/config.sh"
cd "$DICE"
H=$GRASE/scripts/DICE
PT=$R/plot_test_results.R
CD45_REGION_PDF=${CD45_REGION_PDF:-$DICE/cd45_supp/figs/cd45_region.pdf}
O=$FIGS_OUT; L=$DICE/figs_work; mkdir -p "$O" "$L"
COMMON="--model $MODEL --graphmldir $DICE/$GRAPHML_DIR --max_stack 25"
ACT="CD4,CD4_N_STIM,CD8,CD8_N_STIM"
TERM=$DICE/$COUNT_DIR/bipartition.exsj.terminal.counts
INT=$DICE/$COUNT_DIR/bipartition.exsj.internal.counts
RES_INT=$DICE/grase_activation_results/test_bipartition.exsj.internal_${MODEL}.annotated.txt
gene_rows () {   # gene_rows <gene id prefix> <out>: header plus that gene's rows; the panel scripts pick by event only
  awk -F'\t' -v g="$1" 'NR==1 || index($2, g) == 1' "$RES_INT" > "$2"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="gene") c=i} NR>1 && c!=2 {exit 1}' "$2" || { echo "gene is not column 2" >&2; exit 1; }
}

echo "=== AIF1 ev6 ==="
Rscript $PT --gene ENSG00000204472 --event 6 --kind terminal $COMMON --analysis $DICE/grase_lineage_results \
  --sjcounts $TERM --feature_contrast MONO.CLASSIC_vs_CD8 --conditions B,CD4,CD8,NK,MONO.CLASSIC \
  --symbol "AIF1 (Iba1)" --note "D1 = AIF-1 routes, D2 = E009 IRT-1-type" --out $O/AIF1_ev6.pdf > $L/AIF1_ev6.log 2>&1
echo "=== ARHGAP9 ev41 ==="
Rscript $PT --gene ENSG00000123329 --event 41 --kind terminal $COMMON --analysis $DICE/grase_activation_results \
  --sjcounts $TERM --feature_contrast CD4_N_STIM_vs_CD4 --conditions $ACT --symbol ARHGAP9 \
  --out $O/ARHGAP9_ev41.pdf > $L/ARHGAP9_ev41.log 2>&1
echo "=== PTPRC ==="
Rscript $PT --gene ENSG00000081237 --event 6 --kind internal $COMMON --analysis $DICE/grase_activation_results \
  --sjcounts $INT --stack_kinds internal --comparison diff1_vs_ref --feature_contrast CD8_N_STIM_vs_CD8 \
  --conditions $ACT --symbol "PTPRC (CD45)" --mark_parts "E019:A,E020:A,E021:B,E022:B,E024:C" \
  --note "A=E019+E020 (exon 4), B=E021+E022 (exon 5), C=E024 (exon 6)" --out $O/cd45_ev6.pdf > $L/cd45_ev6.log 2>&1
gene_rows ENSG00000081237. $L/ptprc_rows.tsv
Rscript $H/plot_cd45_lfc.R $L/ptprc_rows.tsv $O/cd45_lfc.pdf "-0.037,1.213,0.127,1.599" > $L/cd45_lfc.log 2>&1
cp "$CD45_REGION_PDF" $O/cd45_region.pdf
echo "=== XBP1 ==="
gene_rows ENSG00000100219. $L/xbp1_rows.tsv
(cd $O && Rscript $H/plot_xbp1.R $L/xbp1_rows.tsv xbp1 "1.392,-0.230,1.282,-0.850" "0.727,0.879,0.797,0.944" \
  $DICE/$GRAPHML_DIR/ENSG00000100219.16.graphml > $L/xbp1.log 2>&1)
echo "=== CD44 ev182 ==="
Rscript $PT --gene ENSG00000026508 --event 182 --kind terminal $COMMON --analysis $DICE/grase_activation_results \
  --sjcounts $TERM --comparison diff2_vs_ref --feature_contrast CD4_N_STIM_vs_CD4 --conditions $ACT --symbol CD44 \
  --out $O/CD44_ev182.pdf > $L/CD44_ev182.log 2>&1
echo "=== UpSet by class ==="
for c in CD4 CD8; do cp $DICE/comparison/$c/upset.graph/upset_exonic_parts.by_class.pdf $O/upset_by_class.$c.pdf; done

FIGS="AIF1_ev6 ARHGAP9_ev41 cd45_ev6 cd45_lfc cd45_region xbp1_graph xbp1_lfc xbp1_prop CD44_ev182 upset_by_class.CD4 upset_by_class.CD8"
for b in $FIGS; do
  f=$O/$b.pdf; pdftocairo -svg "$f" "$O/$b.svg"; pdftocairo -png -r 600 -singlefile "$f" "$O/$b"; pdftops -eps "$f" "$O/$b.eps"
done
for b in $FIGS; do ls -l --time-style=+%T $O/$b.pdf; done

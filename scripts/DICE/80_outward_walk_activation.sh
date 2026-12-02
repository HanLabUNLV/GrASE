#!/bin/bash
# Outward walk on the stage 70 terminal calls, activation panel (outward_walk.sh).
# Inputs match stage 70: the reference counts are the signature counts the sides were
# tested on ($COUNT_DIR), exonic units take the per-part counts dexseq_count_sig.py wrote
# next to each signature file, and intronic units are counted from the same overhang-1
# BAMs. Intronic parts are built and counted for the panel's called genes only
# (--subset_called), so each panel has its own parts and counts.
# Usage: bash 80_outward_walk_activation.sh [cores]
# Output: outer_walk_results/activation/outward_walk_verdict.tsv
set -eu
. "$(dirname "$0")/config.sh"
cd "$DICE"
CORES=${1:-24}
SAMTOOLS=${SAMTOOLS:-/mnt/data1/home/mirahan/miniconda3/envs/cnr_bam/bin/samtools}   # needs view -N (>= 1.12)
W=outer_walk_results/activation
CTR=$ACTIVATION_CTR
RES=grase_activation_results/test_bipartition.exsj.terminal_${MODEL}.annotated.txt
CDIR=$COUNT_DIR/bipartition.exsj.terminal.counts   # the per-gene counts stage 70 tested
PARTS=$COUNT_DIR/parts
[ -s "$RES" ] || { echo "missing $RES -- run 70_exontest_activation.sh" >&2; exit 1; }
[ -d "$CDIR" ] || { echo "missing $CDIR -- run 30_signature_counts.sh" >&2; exit 1; }
[ ! -e "$W" ] || { echo "$W already exists; move it aside or delete it first" >&2; exit 1; }
mkdir -p "$W"

# sample sheet: bam, condition, sample, for the activation cell types, from the BAMs stage 30 counted
awk -F'\t' -v OFS='\t' -v cts="$ACTIVATION_SET" 'BEGIN{split(cts, c, ","); for (i in c) keep[c[i]] = 1}
  { i = index($2, "_SRR"); cond = substr($2, 1, i - 1)
    if (cond in keep) print $1, cond, substr($2, i + 1) }' "$COUNT_DIR/bams.tsv" > "$W/samples.tsv"

# per-part counts in the <condition>/<sample>_counts.txt layout the walk reads
while IFS=$'\t' read -r bam cond smp; do
  mkdir -p "$PARTS/$cond"
  f=$COUNT_DIR/raw/${cond}_${smp}_counts.txt
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
  ln -sfr "$f" "$PARTS/$cond/${smp}_counts.txt"
done < "$W/samples.tsv"

bash $R/outward_walk.sh --workdir "$W" --results "$RES" \
  --count_dir "$CDIR" --count_prefix bipartition.exsj.terminal \
  --split_dir "$SPLIT_DIR" --graphml_dir "$GRAPHML_DIR" \
  --gff_dir "$DEXSEQ_GFF_DIR" --read_length "$READ_LEN" \
  --exon_counts "$PARTS" --samples "$W/samples.tsv" --contrasts "$CTR" \
  --subset_called --samtools "$SAMTOOLS" \
  --python "$PY" --cores "$CORES" --padj "$PVAL" --model "$MODEL"

#!/bin/bash
# GO enrichment of the genes with a called side (stage 70, internal and terminal), both panels, per
# contrast and pooled over the panel (biological process; molecular function for the pooled runs), with
# grase_enrichment.R: genes differentially expressed in the contrast (DESeq2 padj < 0.05) excluded,
# P(called) ~ ns(log(n_events)) + ns(log(total_expr)). Gene-level inputs from $GENE_LEVEL_DIR.
# Then Supplementary Table 15 (make_enrichment_supp.py) in $FIGS_OUT.
# Output: $DICE/enrichment_<panel>/<contrast|pooled|pooled_MF>/. Rerunning overwrites it.
# Usage: bash 95_enrichment.sh
set -euo pipefail
. "$(dirname "$0")/config.sh"
cd "$DICE"
ENRICH=$R/grase_enrichment.R
reduce () {   # reduce <annotated file> <1 = print header>
  awk -F'\t' -v OFS='\t' -v H="$2" '
    NR==1 { for (i=1;i<=NF;i++) col[$i]=i
            n=split("contrast gene event baseMean significant", want, " ")
            for (j=1;j<=n;j++) if (!(want[j] in col)) { print "missing column: " want[j] > "/dev/stderr"; exit 1 }
            if (H==1) print want[1],want[2],want[3],want[4],want[5]; next }
    { print $col["contrast"],$col["gene"],$col["event"],$col["baseMean"],$col["significant"] }' "$1"
}
de_genes () {   # de_genes <deseq2 file>: ids without version, padj < 0.05
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="padj") c=i; next} $c!="NA" && $c<0.05 {sub(/\.[0-9]+$/,"",$1); print $1}' "$1"
}
contrasts () { echo "$1" | tr ',' '\n' | sed 's/:/_vs_/'; }   # trt:ref -> trt_vs_ref
run_panel () {   # run_panel <panel> <contrasts, trt:ref>
  local pan=$1 GR=$DICE/grase_$1_results E=$DICE/enrichment_$1
  local dd=$GENE_LEVEL_DIR/DESeq_$pan ex=$GENE_LEVEL_DIR/expr_${pan}_forgoseq.tsv
  mkdir -p "$E"
  local RED=$E/reduced.tsv
  reduce "$GR/test_bipartition.exsj.internal_${MODEL}.annotated.txt" 1 > "$RED"
  reduce "$GR/test_bipartition.exsj.terminal_${MODEL}.annotated.txt" 0 >> "$RED"
  for C in $(contrasts "$2"); do
    mkdir -p "$E/$C"; de_genes "$dd/deseq2_$C.txt" | sort -u > "$E/$C/DE_genes.txt"
    echo "=== $pan $C: $(wc -l < "$E/$C/DE_genes.txt") DE genes excluded"
    Rscript "$ENRICH" -f "$RED" -o "$E/$C" --contrast "$C" --exclude_genes "$E/$C/DE_genes.txt" \
      --expr_file "$ex" --ont BP --alpha 0.05 --min_geneset 10 --max_geneset 500 --top_n 30 > "$E/$C/run.log" 2>&1
  done
  mkdir -p "$E/pooled"; cat "$E"/*/DE_genes.txt | sort -u > "$E/pooled/DE_genes.txt"
  echo "=== $pan pooled: $(wc -l < "$E/pooled/DE_genes.txt") DE genes excluded"
  for ont in BP MF; do
    local o=$E/pooled; [ $ont = BP ] || o=$E/pooled_$ont
    mkdir -p "$o"
    Rscript "$ENRICH" -f "$RED" -o "$o" --exclude_genes "$E/pooled/DE_genes.txt" \
      --expr_file "$ex" --ont $ont --alpha 0.05 --min_geneset 10 --max_geneset 500 --top_n 30 > "$o/run.log" 2>&1
  done
}
run_panel activation "$ACTIVATION_CTR" & p1=$!
run_panel lineage "$LINEAGE_CTR" & p2=$!
wait $p1; wait $p2
mkdir -p "$FIGS_OUT"
python3 "$GRASE/scripts/DICE/make_enrichment_supp.py" --dice "$DICE" \
  --lineage "$(contrasts "$LINEAGE_CTR" | paste -sd,)" --activation "$(contrasts "$ACTIVATION_CTR" | paste -sd,)" \
  --out "$FIGS_OUT/Supplementary_Table_15.enrichment_DEexcluded.xlsx"

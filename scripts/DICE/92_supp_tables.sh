#!/bin/bash
# Supplementary Tables 12, 13, 15 and 16: the called sides of stage 70 (terminal and internal, lineage and activation),
# each in two layouts, one row per side and one row per side and contrast; the terminal tables carry the
# stage 80 outward walk verdict (supp_tables.py). Uncompressed tables in $DICE/supp_tables, gzipped
# copies in $FIGS_OUT. Rerunning overwrites them.
# Usage: bash 92_supp_tables.sh
set -eu -o pipefail
. "$(dirname "$0")/config.sh"
cd "$DICE"
python3 "$GRASE/scripts/DICE/supp_tables.py" --dice "$DICE" --model "$MODEL" --gtf "$GTF" \
  --out "$DICE/supp_tables" --shared "$FIGS_OUT"

#!/bin/bash
# DTE false-positive example (Figure 5 a-c): UMPS, ENSG00000114491.13, panel c side terminal bipart17 D2.
# Writes the PDF master in ~/GrASE_simulation/plots; scripts/87_figs_export.sh there exports it.
# Usage: bash scripts/run_dte_fp_example.sh
set -eu
cd /mnt/data1/home/mirahan/GrASE_simulation
Rscript /mnt/data1/home/mirahan/GrASE/scripts/plot_dte_fp_example.R example/ENSG00000114491.13_fp_breakdown.txt \
  TSSTTS:17:diff2_vs_ref plots/dte_fp_example_ENSG00000114491.13.pdf

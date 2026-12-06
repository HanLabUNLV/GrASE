# DICE drivers

Drivers for the DICE immune-cell analysis. Each one sources `config.sh`, `cd`s
to the data directory `$DICE` and calls the GrASE scripts in `Rpkg/scripts` of
this clone.

`config.sh` holds the shared settings: `DICE` (default `~/DICE`), the adjusted p
cutoff `PVAL` (0.01, used by `exontest.R`, the outward walk and the
comparisons), the python that imports HTSeq (`PY`), the per-gene DEXSeq GFF
directory, where the STAR pass 2 output is (`STAR_OUT_FMT`, `BAM_SUFFIX`), the
alignment inputs, the cell types of each panel and the lineage and activation
contrasts, and for stages 92-98 the output folder `FIGS_OUT` and the gene-level
inputs `GENE_LEVEL_DIR`.
Any of them can be overridden from the environment, e.g.
`DICE=/path/to/DICE bash 70_exontest_lineage.sh`. Core counts stay with each
driver.

## Stages, in order

Stage 10 writes the bipartitions to `bipartition.v34/` with `bubble_path_split.R`
(`--split=bipartition`, GENCODE v34 graphs). Stage 20 writes the filtered
bipartitions to `$SPLIT_DIR` (default `bipartition.filtered`); later stages
read them there and the splice graphs from `$GRAPHML_DIR` (default `graphml`).
Each stage stops if its output already exists, except stages 92-98, which overwrite.

| Script | What it does |
|---|---|
| `05_star_align.sh` | Two-pass STAR alignment of the 1,255 samples in `samples_all13.tsv` against the primary assembly (`../star_two_pass.sh`; genome from `../primary_assembly.sh`), into `$ALIGN_DIR`. Later stages read it with `STAR_OUT_FMT=$ALIGN_DIR/bam/%s BAM_SUFFIX=.Aligned.sortedByCoord.out.bam` |
| `10_split_bipartition.sh` | Bipartitions of every bubble, separated by exonic parts and intronic edges (`bubble_path_split.R`); resumable |
| `20_filter_terminal.sh` | Splits each gene's bipartitions into internal and terminal (`filterTerminal.R`) |
| `30_signature_counts.sh` | Signature counts of every side, all 13 cell types, into `$COUNT_DIR` (default `counts_sig`): `dexseq_count_sig.py` on every STAR pass 2 BAM, the junction sets of every bipartition (`bipartition_junction_sets.R`), and each side counted once per read (`sigcnt.py`); resumable, and step 1 can run before stage 20 |
| `70_exontest_lineage.sh` | Tests the signature counts, 10 lineage contrasts (`exontest.R --prefix`, reading the per-gene count files) |
| `70_exontest_activation.sh` | Tests the signature counts, CD4 and CD8 against stimulated (`exontest.R --prefix`) |
| `72_called_counts.sh` | Supplementary table to the stage 70 results: per panel, class and contrast, the per-sample counts of every call, two rows per significant result row (tested side D, reference S), in `grase_<panel>_exsj/test_bipartition.exsj.<class>_<model>.called_counts.<contrast>.txt` (`called_counts.py`) |
| `75_rmats_activation.sh` | rMATS on the activation contrasts, on the same alignment, `--libType fr-firststrand`, into `rmats_post_<CT>_<CT>_N_STIM` for stage 90 |
| `80_outward_walk_lineage.sh` | Outward walk on the lineage terminal calls (`outward_walk.sh`); reference counts from the per-gene terminal count files stage 70 tested (`--count_dir`, `--count_prefix`) |
| `76_saturn_activation.sh` | satuRn on exonic parts for the activation contrasts (`saturn_exon.R`), from the per-part counts stage 30 writes, into `saturn_<CT>_<CT>_N_STIM` for stage 90 |
| `77_majiq_activation.sh` | MAJIQ build and deltapsi on the activation contrasts, stranded, into `majiq_activation/` |
| `80_outward_walk_activation.sh` | Outward walk on the activation terminal calls; each panel builds and counts intronic parts for its own called genes (`--subset_called`) |
| `85_volcano_activation.sh` | Activation panel, CD4 and CD8: volcano plots on the log odds ratio (`plot_volcano.R`) |
| `90_comparison_activation.sh` | Activation panel, CD4 and CD8: GrASE against rMATS and satuRn, and the three on exonic parts with UpSet plots (`compare_rmats_grase.R`, `compare_dexseq_grase.R`, `compare_rmats_dexseq.R`, `compare_parts_upset.R`) |
| `92_supp_tables.sh` | Supplementary Tables 12, 13, 15 and 16: the called sides of stage 70 per class and panel, one row per side and one per side and contrast, terminal tables with the stage 80 walk verdict (`supp_tables.py`); `.tsv` in `supp_tables/`, `.tsv.gz` in `$FIGS_OUT` |
| `93_outward_tables.sh` | Outward walk tables: outcome of the walk per called terminal side, and long-read support at the boundary it names by expression quartile (lineage: IsoQuant nanopore, ten contrasts; activation: Iso-Seq, CD4 contrast) via `outward_walk_longread.py`, `longread_side_support.py`, `outward_tables.py`, per-contrast Mantel-Haenszel odds ratios of that support, and all three as figures (`plot_outward_tables.R`, four formats); in `outer_walk_results/tables/` and `$FIGS_OUT` |
| `95_enrichment.sh` | GO enrichment of the genes with a called side, per contrast and pooled, DE genes excluded (`grase_enrichment.R`; DESeq2 results and expression tables from `$GENE_LEVEL_DIR`), into `enrichment_<panel>/`; then Supplementary Table 14 in `$FIGS_OUT` (`make_enrichment_supp.py`) |
| `98_case_figures.sh` | Case-study figures (AIF1, ARHGAP9, PTPRC, XBP1, CD44, the stage 90 UpSet plots by class) as PDF, EPS, SVG and PNG in `$FIGS_OUT` (`plot_test_results.R`, `plot_cd45_lfc.R`, `plot_xbp1.R`) |

Stages 30-60 of the per-part route, superseded by `30_signature_counts.sh` and kept for
the earlier counts:

| Script | What it does |
|---|---|
| `30_exoncnt_all13.sh` | Exonic-part counts for all 13 cell types (`exoncnt.R`) |
| `40_presplit_counts.sh` | Cuts the all-13 counts into the CD4v2, activation and lineage panels |
| `50_bipartition_sjcnt.sh` | Split-read counts on the intronic edges of each bipartition (`bipartition_sjcnt.R`) |
| `60_merge_lineage.sh` | Lineage panel: junction counts where a distinct set is empty (`merge_exon_sj_counts.R`) |

Their counts need `exontest.R --count_per_part`.

## Inputs built once, before the stages

| Script | What it builds |
|---|---|
| `dexseq_count_dice.sh` | DEXSeq counting with the settings that reproduce the stored counts in `count_files/` (`--paired no --stranded reverse --order pos -a 10`); `--verify` rechecks them. Stage 30 runs it with `DEXSEQ_COUNT=dexseq_count_sig.py`, which also writes each sample's read signatures |
| `link_star_sj.sh` | Copies STAR's `SJ.out.tab` for every sample into `sj/<celltype>/`, read by stage 50 of the per-part route |

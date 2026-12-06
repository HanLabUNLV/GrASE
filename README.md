# GrASE
Graph of Alternative Splice junctions and Exonic parts

> **Note:** If you are looking for the source code for the paper [A novel splicing graph allows a direct comparison between exon-based and splice junction-based approaches to alternative splicing detection](https://academic.oup.com/bib/article/26/3/bbaf204/8127326), please check the [`archive/v1-archive` branch](https://github.com/HanLabUNLV/GrASE/tree/archive/v1-archive) or the [`v1.0` tag](https://github.com/HanLabUNLV/GrASE/releases/tag/v1.0).

## About
GrASE (**Gr**aph of **A**lternative **S**plice Junctions and **E**xonic Parts) is a graph-based framework for detecting differential alternative splicing between two conditions from RNA-seq data.

**Core idea.** GrASE represents each gene as a directed acyclic graph (DAG) in which nodes are exonic parts and edges are splice junctions. Within this graph it identifies *bubbles*  -  subgraphs with a shared source and a shared sink  -  each of which corresponds to a region of alternative splicing. This formulation naturally captures events where more than two transcript paths compete inside a single bubble, which simpler binary-focused tools miss.

**What it does that other tools do not.** Instead of classifying splicing into fixed event types (SE, A3SS, etc.), GrASE tests all bubbles it can enumerate in the annotation, examining substantially more events than prior tools while remaining tractable and interpretable. For each bubble it quantifies differential usage as the fraction of reads mapping to the exonic parts that *distinguish* the competing paths (the "distinct" parts) relative to distinct + shared parts.

**Comparison structure.** Each bubble is split by **lower-set bipartition**: the
transcript paths are divided into two groups chosen so that each side has a
well-defined distinct set of exonic parts, analogous to PSI-based tests but
without a fixed event taxonomy. 

**Filtering by event class.** Each graph carries two terminal nodes in transcription order: the root `R`, where transcription starts, and the leaf `L`, where it ends. Bubbles that begin at `R` or end at `L` are classified as terminal events (alternative transcription start or end sites); all others are internal events. Both categories are tested independently.

**Statistical models.** Differential path usage is tested with a beta-binomial model (via glmmTMB), with the per-test overdispersion (phi) regularised by Empirical Bayes shrinkage. Two variants are recommended and differ only in how the moderated phi is obtained: `betabinom_EBapprox` (closed form) and `betabinom_EBmap` (MAP).

**Workflow.** The pipeline goes from per-gene splicing graphs (GraphML) -> bubble enumeration -> event-type filtering -> read counting, each read once per set from per-read signatures, with a side that has no distinct exonic part counted on its distinct introns -> statistical testing. The DEXSeq helper scripts for preparing the annotation and counting reads, and the extended counter that writes the read signatures, are bundled, so the only external input is aligned BAM files. Results can be compared against rMATS or DEXSeq output.

* Container used for running GrASE can be found here: [GrASE Container](https://drive.google.com/drive/folders/10H6NxN0T1cP0O68VwhCh55KVVb08Iqzb)

## Dependencies
Tested on Ubuntu (20.04.6 LTS)

R packages:
* SplicingGraphs (1.40.0)
* txdbmaker (1.0.1)
* igraph (1.5.1)
* GenomicFeatures (1.52.0)
* AnnotationDbi (1.62.2)
* DEXSeq (1.46.0)
* glmmTMB
* optparse
* tidyverse
* MASS and matrixStats (`exontest.R`)
* data.table (the outward-walk scripts)
* UpSetR (1.4.1), patchwork (1.3.2) and systemfonts (the comparison scripts; `compare_parts_upset.R`
  composes its UpSet panels with patchwork, so it fails to start without it)
* ggrastr (1.0.2) and its Cairo dependency (`plot_volcano.R` rasterizes the point layer; Cairo is
  compiled, so it needs the system cairo headers)
* goseq, org.Hs.eg.db and GO.db (`grase_enrichment.R`)

Python packages (only for the bundled DEXSeq helpers):
* python3 (3.11.5)
* htseq   (0.13.5)

Optional:
* STAR  (2.7.10b)  alignment; the per-part alternative to Stage 2 also reads its `SJ.out.tab` files
* rMATS (4.2.0)    only for the rMATS comparison scripts
* samtools        only for the outward walk with `--subset_called`

## Installation

```bash
git clone https://github.com/HanLabUNLV/GrASE.git
cd GrASE
R CMD INSTALL Rpkg
```

Install the R and Python dependencies listed above first.

The pipeline scripts are run from the clone (`Rpkg/scripts/`); the installed
package provides the library that those scripts load, plus the bundled DEXSeq
helpers. The commands below are written to run from the clone root.

## Quick Start

The full workflow is documented in the package vignette (`vignette("grase-workflow", package = "grase")`). This section gives a concise end-to-end example using the recommended bipartition split and `betabinom_EBapprox` model.

### Stage 0. Prepare input files

GrASE starts from **coordinate-sorted BAM files**, one per sample, under
`${WD}/bam/<condition>/`. Align however you prefer; the published results used
two-pass STAR, and the alignment scripts are in the
[GrASE_simulation](https://github.com/HanLabUNLV/GrASE_simulation) repository
(`STAR/`). The per-part alternative to Stage 2 also needs STAR's `SJ.out.tab` files.
Align against the same GENCODE release you will take the annotation files from
in Stage 1.

Every command below writes `${WD}` for the project directory, so set it once:

```bash
WD=/path/to/project
```

### Stage 1. Download the annotation files and count reads

The splicing graphs, per-gene DEXSeq GFFs and filtered bipartitions depend only
on the annotation, not on your samples. For human GENCODE v28 and v34 they are
deposited at
[doi:10.5281/zenodo.24881241](https://doi.org/10.5281/zenodo.24881241). For any
other annotation, build them as described in
[Building the annotation files from scratch](#building-the-annotation-files-from-scratch-optional).

| File | Unpacks to | Contents |
|------|------------|----------|
| `graphml.v{28,34}.tgz` | `graphml/` (v34), `graphml.v28/` (v28) | per-gene splicing graphs |
| `dexseq.gff.v{28,34}.tgz` | `dexseq.gff/` | per-gene DEXSeq GFFs (flattened exonic parts) |
| `bipartition.filtered.v{28,34}.tgz` | `bipartition.filtered/` | bipartitions, one file per gene and event class (`<gene>.bipartition.internal.txt`, `<gene>.bipartition.terminal.txt`) |

```bash
V=34    # or 28
Z=https://zenodo.org/records/24881241/files
mkdir -p ${WD}/ref
for f in graphml.v${V}.tgz dexseq.gff.v${V}.tgz bipartition.filtered.v${V}.tgz; do
    curl -L -o ${WD}/$f "$Z/$f?download=1"
    tar xzf ${WD}/$f -C ${WD}
done
[ -d ${WD}/graphml.v${V} ] && mv ${WD}/graphml.v${V} ${WD}/graphml   # the v28 archive unpacks to graphml.v28/

# Concatenate the per-gene GFFs into the single GFF the counter reads.
cat ${WD}/dexseq.gff/*.dexseq.gff > ${WD}/ref/gencode.dexseq.bygene.gff
```

Count reads **against this GFF**, the one the graphs were built from. Counts
made against a different annotation will not join: the exonic part numbers
(`E001`, `E002`, ...) are assigned by `dexseq_prepare_annotation.py` and are
meaningful only relative to that GFF.

```bash
# Resolve the bundled counter. dexseq_count_sig.py is dexseq_count.py with one
# addition: next to the per-part counts it writes <out>.sig, each read's exonic
# parts and the introns it crosses, from which Stage 2 counts each read once per set.
DEXSEQ_COUNT_SIG=$(Rscript -e 'cat(system.file("python","dexseq_count_sig.py",package="grase"))')

# Count reads on exonic parts, one file per sample, grouped by condition.
# Flags are protocol-specific and fail silently if wrong: --paired no for
# single-end, --stranded reverse for dUTP (TruSeq Stranded). See the vignette.
for cond in group1 group2; do
    mkdir -p ${WD}/DEXSeq/count_files/${cond}
    for bam in ${WD}/bam/${cond}/*.bam; do
        s=$(basename "${bam%.bam}")
        python $DEXSEQ_COUNT_SIG --format bam --order pos \
            --paired yes --stranded reverse -a 10 \
            ${WD}/ref/gencode.dexseq.bygene.gff "$bam" \
            ${WD}/DEXSeq/count_files/${cond}/${s}_counts.txt
    done
done
```

Two checks before Stage 2:

- A count file and the GFF should agree on the number of bins for a gene.
  `grep -c "^ENSG00000000003" <sample>_counts.txt` against the `exonic_part`
  lines for that gene in the GFF. A mismatch means the annotations differ.
- Condition subdirectory names must match what you pass to `--cond1`/`--cond2`
  or `--conditions`; the sample table of Stage 2 takes each sample's group from them.

Expected layout after Stage 1:

```
<project>/
|-- ref/genelist  gene IDs to build graphs for (from-scratch build only)
|-- gtf/          ENSG*.gtf          (one per gene; only for the transcript plots, split from the GENCODE GTF)
|-- dexseq.gff/   ENSG*.dexseq.gff
|-- graphml/      ENSG*.graphml
|-- bipartition.filtered/  ENSG*.bipartition.{internal,terminal}.txt
`-- DEXSeq/count_files/
    |-- group1/   sample*_counts.txt
    `-- group2/   sample*_counts.txt
```

### Stage 2. Count the reads on each side

Each side's distinct set and the shared reference are counted from the read
signatures, each read once per set; summing per-part counts would count a read once
for every part of a set it overlaps. A side with no distinct exonic part is counted on
its distinct introns, the introns every route of the side crosses and no route of the
other side does. A read that overlaps exonic parts of two genes on the same strand is
counted for neither.

```bash
# junction sets of every bipartition, from the splicing graphs
Rscript Rpkg/scripts/bipartition_junction_sets.R --inputdir ${WD}/bipartition.filtered \
    --graphmldir ${WD}/graphml --gff ${WD}/ref/gencode.dexseq.bygene.gff \
    --type internal --output ${WD}/junctions.internal

# samples.tsv: signature file, sample, group
for cond in group1 group2; do
  for f in ${WD}/DEXSeq/count_files/${cond}/*_counts.txt.sig; do
    printf "%s\t%s\t%s\n" "$f" "$(basename "$f" _counts.txt.sig)" "$cond"
  done
done > ${WD}/samples.tsv

python3 Rpkg/scripts/sigcnt.py split --samples ${WD}/samples.tsv --outdir ${WD}/sig_buckets
python3 Rpkg/scripts/sigcnt.py count --buckets ${WD}/sig_buckets --samples ${WD}/samples.tsv \
    --bipartdir ${WD}/bipartition.filtered --junctiondir ${WD}/junctions.internal \
    --type internal --outdir ${WD}/bipartition.exsj.internal.counts
python3 Rpkg/scripts/combine_exoncnt.py ${WD}/bipartition.exsj.internal.counts \
    ${WD}/bipartition.exsj.internal.counts/bipartition.exsj.internal.cnt.combined.txt
```

For terminal events repeat with `--type terminal` and `.terminal` names. The output
directory holds the per-gene counts, the per-gene event annotation and
`measured_junctions.txt` (the junctions each junction-measured side was counted on),
all of which Stage 3 reads.

### Stage 2, per-part alternative: aggregate DEXSeq counts onto split exonic parts

The route used before read signatures, kept for existing count files: per-part counts
summed over each set, with STAR junction counts where a distinct set is empty. Stage 3
then needs `--count_per_part`, so that its effective lengths match these counts.

```bash
Rscript Rpkg/scripts/exoncnt.R \
    -c ${WD}/DEXSeq/count_files \
    -t bipartition \
    --cond1=group1 --cond2=group2 \
    -a internal \
    -i ${WD}/bipartition.filtered \
    -o ${WD}/bipartition.ex.internal.counts
```

This also writes the combined master file `bipartition.ex.internal.cnt.combined.txt` into the output directory, which Stage 3 reads. For terminal events use `-a terminal` (output `bipartition.ex.terminal.cnt.combined.txt`). For more than two groups, pass `--conditions=A,B,C` instead of `--cond1/--cond2`.

#### Per-part alternative, continued: junction counts where a distinct set is empty

Some bipartitions have no exonic part exclusive to one side, so that side cannot
be tested on exonic coverage. For those sides only, the distinct set becomes the
intron edges exclusive to that side, counted from STAR split reads; the shared
reference is never changed. In our benchmark run for the publication, this applied to 28.5% of tests.

```bash
Rscript Rpkg/scripts/bipartition_sjcnt.R \
    --inputdir   ${WD}/bipartition.filtered \
    --graphmldir ${WD}/graphml \
    --gff        ${WD}/ref/gencode.dexseq.bygene.gff \
    --sjdir      ${WD}/STAR \
    --cond1 group1 --cond2 group2 \
    --output     ${WD}/sjcnt \
    --type       internal

Rscript Rpkg/scripts/merge_exon_sj_counts.R \
    --exon_counts ${WD}/bipartition.ex.internal.counts \
    --sj_counts   ${WD}/sjcnt \
    --output      ${WD}/bipartition.exsj.internal.counts
```

`--sjdir` holds STAR `SJ.out.tab` files. Run the counting once per event type;
`--type internal` and `--type terminal` write per-gene files with the same name, so
they need separate `--output` directories. Start each output directory empty:
`bipartition_sjcnt.R` skips genes that already have output, and
`merge_exon_sj_counts.R` does not clear old files.

The merge writes only per-gene files. Before Stage 3, combine them and link the
per-gene bipartition files from the exonic directory, then point Stage 3 at the
merged directory with `--file=bipartition.exsj.internal.cnt.combined.txt`:

```bash
python3 Rpkg/scripts/combine_exoncnt.py ${WD}/bipartition.exsj.internal.counts \
    ${WD}/bipartition.exsj.internal.counts/bipartition.exsj.internal.cnt.combined.txt
for f in ${WD}/bipartition.ex.internal.counts/*.bipartition.txt; do
    ln -sf "$(realpath "$f")" ${WD}/bipartition.exsj.internal.counts/
done
```

`combine_exoncnt.py` matches columns by name, because the per-gene merged files
do not all list their columns in the same order.

### Stage 3. Test for differential exon usage

```bash
Rscript Rpkg/scripts/exontest.R \
    --file=bipartition.exsj.internal.cnt.combined.txt \
    --outdir=${WD}/bipartition.internal.test \
    --countdir=${WD}/bipartition.exsj.internal.counts/ \
    --gff_dir=${WD}/dexseq.gff --read_length=<read length> --sj_overhang=<aligner minimum overhang> \
    --splittype=bipartition \
    --phi=phi.internal.txt \
    --model=betabinom_EBapprox \
    --cond1=group1 --cond2=group2
```

The dispersion is shrunk toward a loess trend of log(phi) on log(baseMean) (`--use_phi_loess`, on by default); `--no_phi_loess` shrinks toward the global median instead, the default before 2026-11-18.

`--phi` names a file inside `--outdir`. If it does not exist, phi is estimated and written there; if it does, it is reused, so use a fresh name (or outdir) whenever the counts or the bipartitions change (`event` is the row number in the per-gene bipartition file, so rebuilt bipartitions renumber events). `--gff_dir` is optional and adds length-normalized (per-base) pi columns to the annotated output, using effective lengths: `--read_length` for exonic sets, and `--sj_overhang`, the minimum overhang the aligner required on annotated junctions, for sides measured on junctions. With counts from the per-part alternative to Stage 2, add `--count_per_part`.

Recommended models:

| Model | Description | Dispersion input |
|---|---|---|
| `betabinom_EBapprox` | closed-form EB shrinkage of log(phi); behind the published results | `--phi` |
| `betabinom_EBmap` | MAP estimate of phi under a normal prior; the package default | `--phi` |

Benchmark-only, not recommended for an analysis: `betabinom_MLE` (no shrinkage,
null false positives inflate several-fold), `wilcoxon` (most conservative on
null genes, no effect-size estimate) and `dirmult_EBplugin` (for the
benchmark-only multinomial split).

Commonly used options (defaults in brackets): `--padj_threshold` [0.05], `--min_effect` [0.4: minimum |effect_size|, the log odds ratio], `--min_dpi` [0: no delta_pi gate], `--dpi_gate` [both: raw and per-base |delta_pi| must both pass; or raw, perbase; which effect size `significant` uses, see the vignette], `--min_reads` [10], `--padj_method` [BH: plain Benjamini-Hochberg over all events of a contrast; `nested_BH` selects genes by BH on each gene's Simes p-value, then BH-adjusts tests within each selected gene and multiplies them by the number of genes tested over the number selected (Benjamini-Bogomolov)], `--mc_cores` [min(detectCores(), 8)], `--contrasts=B:A,C:A` for several pairwise contrasts (or `A+B+C` for an omnibus test, betabinom models only). Independent filtering, DESeq2-style filtering on `baseMean` before correction, is on by default; `--no_independent_filtering` turns it off. Run `Rscript Rpkg/scripts/exontest.R --help` for the full list.

### Reading results

```r
results <- read.table(
    "${WD}/bipartition.internal.test/test_bipartition.exsj.internal_betabinom_EBapprox.annotated.txt",
    header = TRUE, sep = "\t"
)
sig <- results[results$significant %in% TRUE, ]
head(sig[, c("gene", "event", "source", "sink", "p.value", "padj", "delta_pi", "setdiff1", "setdiff2")])
```

Output files are named `test_{prefix}_{model}.txt`, with `.annotated.txt`, `.mincomb.annotated.txt` (one row per event, min-p across sides) and `.fisher_combined.annotated.txt` variants; `{prefix}` is the first three dot-fields of `--file` (e.g. `bipartition.ex.internal`), so name it `<split>.<unit>.<class>.cnt.combined.txt` with unit `ex` or `exsj`, or the output names will not say which counts were tested (`exontest.R` warns).

Key output columns: `gene`, `event` (bubble number within the gene), `source`/`sink` (bubble boundary nodes), `contrast`, `p.value`, `padj`, `delta_pi` (change in path proportion), `significant` (padj below `--padj_threshold`, `|delta_pi|` at least `--min_dpi` by the `--dpi_gate` rule, `lfc_diff_net` above `--delta`, and at least `--min_reads` reads in one group), `dpi_raw_pass`/`dpi_perbase_pass` (the raw and per-base effect-size gates reported separately), `delta_pi_perbase` (with `--gff_dir`), `setdiff1`/`setdiff2` (exonic parts distinguishing each path), `ref_ex_part` (shared reference parts).

### Visualising results

Three entry points, all reading files GrASE already produced.

**One bipartition in detail.** The four-panel case-study figure: the gene model
with each exonic part coloured by its role, every bipartition tested at the
locus ordered by span containment, the tested bipartition as graph routes, and
the path proportion across conditions.

```bash
Rscript Rpkg/scripts/plot_test_results.R \
    --gene ENSG00000198218 --event 4 --kind terminal --unit exsj \
    --analysis ${WD}/grase_covid_exsj \
    --sjcounts ${WD}/bipartition.exsj.terminal.counts \
    --graphmldir ${WD}/graphml \
    --conditions Control,COVID19 \
    --symbol QRICH1 \
    --out figs/QRICH1_ev4.png
```

It applies no thresholds of its own; it reads the `significant` column
`exontest.R` wrote, so the figure and the tables cannot disagree.
For a terminal event, `--outward <outward_walk workdir>` adds a panel E beside D:
the side's strongest terminus (the largest |delta_pi| among its `walk_stops` termini),
with the unit just outward of it dashed, so a start or
end that the change stops at is visible; `--terminus E074` picks one. Pass
`--model` when the results were written by a model other than `betabinom_EBmap`. `--out` picks
the format from the extension, so `.pdf`, `.png` and `.eps` all work. Add
`--sjcounts` when a side is junction-sourced, so its junctions are drawn as
arcs, and `--max_stack N` to cap a dense locus.

![QRICH1 terminal event 4](Rpkg/vignettes/figures/qrich1_bipartition.png)

**A** is the gene model, each exonic part coloured by its role in the tested
bipartition: blue for the shared reference S, yellow and red for the two distinct
sets. **B** is every bipartition tested at this locus, one row each, ordered by
span containment so nesting reads as intervals inside intervals; the grey row is
the one being shown and a star marks each bipartition called in at least one
contrast, labelled by which distinct set drove it. **C** redraws the tested
bipartition as routes through the graph, with R and L marking a route that reaches
the transcript start or end. **D** plots the path proportion across conditions,
length-normalized by default.

**The splicing graph and the transcript structure**, via two exported functions.
The transcript plot reads a per-gene GTF; if you started from the deposited files,
split the GENCODE annotation GTF the graphs were built from (the same release) into
`gtf/` first:

```bash
mkdir -p ${WD}/gtf
awk -v outdir="${WD}/gtf" '{
    if (match($0, /gene_id "[^"]+"/)) {
        id = substr($0, RSTART+9, RLENGTH-10);
        f = outdir "/" id ".gtf"; print >> f; close(f)
    }
}' ${WD}/ref/gencode.v34.annotation.gtf
```

```r
library(grase); library(igraph); library(SplicingGraphs)
gene <- "ENSG00000198218.11"

g <- igraph::read_graph(file.path("graphml", paste0(gene, ".graphml")), format = "graphml")
style_and_plot(g, gene, "figs")                      # writes figs/<gene>.pdf

gr   <- rtracklayer::import(file.path("gtf", paste0(gene, ".gtf")))
gr   <- gr[!(rtracklayer::mcols(gr)$type %in% c("start_codon", "stop_codon"))]
sg   <- SplicingGraphs::SplicingGraphs(txdbmaker::makeTxDbFromGRanges(gr), min.ntx = 1)
plottx(gene, "figs", as.data.frame(SplicingGraphs::sgedges(sg[gene])),
       SplicingGraphs::sgnodes(sg[gene]), g = g)     # writes figs/<gene>.tx.pdf
```

![QRICH1 splicing graph](Rpkg/vignettes/figures/qrich1_graph.png)

![QRICH1 transcript structure](Rpkg/vignettes/figures/qrich1_tx.png)


### Comparing with other tools

Two kinds of comparison, both routed through the splicing graph.

**GrASE against one other tool.** `compare_rmats_grase.R` (per bipartition) and
`compare_dexseq_grase.R` (per exonic part, reading a DEXSeq or a satuRn table)
report concordance and write a discrepancy list. They use no ground truth, so
they run on any dataset.

Every comparison script takes `--pval`, one cutoff applied to each tool's
adjusted p-value (GrASE `padj`, rMATS `FDR`, DEXSeq `padj`, satuRn empirical
FDR); pass the same value to all of them. Each tool's call also needs an effect
size: GrASE is called by `grase::is_significant()` at `--pval` (so `lfc_diff_net`,
the `|delta_pi|` gates `--min_dpi` and `--min_dpi_sj`, and `--min_reads` apply), rMATS
by `--min_dpsi` (0.1, on `|IncLevelDifference|`), after a count and PSI filter
(`--rmats_min_reads` 10: mean IJC+SJC at least 10 in both groups; `--rmats_min_psi` 0.05:
mean PSI within 0.05-0.95 in both groups; an event failing it is kept with FDR 1), and DEXSeq or satuRn by `--min_l2fc`
(0.5, on the log2 fold change or estimate). A GrASE bipartition is called if either
side is, and its exonic parts are those of both distinct sets. A part is tested when
its tool gave it a p-value, and the exonic-part tables keep every part either tool
tested, with `*_tested` flags, so a part one tool did not test is not counted
against the other. When the GrASE results hold several contrasts, `--contrast`
names the one to compare.

`compare_rmats_grase.R` reports both events and exonic parts: coverage lines for the
events each tool tested and called, and `<output>.parts.txt`, a table of the parts
either tool tested.

**All three tools.** `compare_parts_upset.R` puts GrASE, rMATS and DEXSeq on
exonic parts and draws an UpSet plot of which tools call each part, per class,
also restricted to the parts all three tested. Each tool keeps its own call
rule. rMATS parts come from the matched bipartitions (`map_rmats_bipartitions.R`)
or from the event's own parts (`map_rmats_graph.R`, which needs no bipartition
and so maps more events). Its counts agree with the pairwise scripts at the same
cutoffs.

**rMATS against the exon-level tool.** `compare_rmats_dexseq.R` contrasts rMATS directly
with DEXSeq or satuRn rather than each against GrASE. It never reads GrASE results, so
it runs once, on the mapping from `map_rmats_graph.R`, rather than per bipartition class
(it also reads a `map_rmats_bipartitions.R` mapping). This is the capability
introduced in the first GrASE paper ([Aquino et al. 2025](https://doi.org/10.1093/bib/bbaf204)),
carried forward here: neither tool has a unit the other shares, so the graph
supplies the correspondence. Each rMATS event is matched to the bipartition
whose two sides hold the event's two forms (inclusion and skipping, long and
short, retained and spliced), and through it to that bipartition's exonic parts.
rMATS builds an event from junctions that need not lie on one transcript; an
event whose junctions no bipartition separates is left unmatched.

```bash
# Step 1: match each rMATS event to the bipartition holding its two forms,
# then list each exonic part's matched events.
Rscript Rpkg/scripts/map_rmats_bipartitions.R \
    --graphdir ${WD}/graphml \
    --splitdir ${WD}/bipartition.filtered --class internal \
    --rmatsdir ${WD}/rMATS/rmats_post_group1_group2/ \
    --outdir ${WD}/map_rmats/results.bipartition
# Several rMATS runs on the same annotation (e.g. the contrasts of a study):
# --rmatsdir run1/,run2/,... --outdir map1/,map2/,... maps the distinct events
# once and writes each run's own mapping (identical to mapping them one by one).

# Step 2a: GrASE against rMATS
Rscript Rpkg/scripts/compare_rmats_grase.R \
    --grase ${WD}/bipartition.internal.test/test_bipartition.ex.internal_betabinom_EBapprox.annotated.txt \
    --rmats_dir ${WD}/rMATS/rmats_post_group1_group2/ \
    --map_dir ${WD}/map_rmats/results.bipartition/ \
    --pval 0.05 \
    --output ${WD}/bipartition.internal.test/rmats_grase_comparison.txt

# Step 1b: the event's own exonic parts, with no bipartition
Rscript Rpkg/scripts/map_rmats_graph.R \
    ${WD}/graphml ${WD}/rMATS/rmats_post_group1_group2/ ${WD}/map_rmats/graph

# Step 2b: rMATS against DEXSeq or satuRn
Rscript Rpkg/scripts/compare_rmats_dexseq.R \
    --map_dir ${WD}/map_rmats/graph \
    --outdir ${WD}/rmats_vs_exon \
    --rmats_dir ${WD}/rMATS/rmats_post_group1_group2/ \
    --exon_results ${WD}/dexseq/dexseq_results.txt --pval 0.05

# Step 2c: GrASE against DEXSeq or satuRn
Rscript Rpkg/scripts/compare_dexseq_grase.R \
    --grase ${WD}/bipartition.internal.test/test_bipartition.ex.internal_betabinom_EBapprox.annotated.txt \
    --exon_results ${WD}/dexseq/dexseq_results.txt --pval 0.05 \
    --output ${WD}/bipartition.internal.test/dexseq_grase_comparison.txt

# Step 3: all three on exonic parts, UpSet plot
Rscript Rpkg/scripts/compare_parts_upset.R \
    --grase ${WD}/bipartition.internal.test/test_bipartition.ex.internal_betabinom_EBapprox.annotated.txt \
    --map_dirs ${WD}/map_rmats/results.bipartition --class internal \
    --rmats_dir ${WD}/rMATS/rmats_post_group1_group2/ \
    --dexseq ${WD}/dexseq/dexseq_results.txt --pval 0.05 --outdir ${WD}/upset
```

Step 2b writes `ExonParts/` and `SplicingEvents/` cross-tabulations such as
`DexSig__rMATS_TestedExons.txt`: parts one tool called, split by what the other
did. *Tested* is the tool's universe, *detected* means the other tool's unit
mapped onto it at all, and *significant* is a call, so a part that is
DEXSeq-significant but rMATS-tested-and-not-called is a real disagreement,
whereas one that is not rMATS-detected is simply outside its reach.

See the vignette for the full option reference, terminal events, worked figure examples, and comparison with rMATS/Saturn.

## Worked example: COVID-19 brain (GSE188847)

`scripts/GSE188847/` runs every step on a public dataset: post-mortem brain
RNA-seq, 21 COVID19 and 22 Control samples, paired-end 2x150, dUTP, aligned to
Ensembl 107, with the GENCODE v34 annotation used as deposited
([doi:10.5281/zenodo.24881241](https://doi.org/10.5281/zenodo.24881241)). Settings are
in `config.sh`; output goes to `GSE188847_bipartition/` next to the clone.

| Stage | Driver | What it does |
|---|---|---|
| 00 | `00_prepare_annotation.sh` | link the v34 graphs and filtered bipartitions; rename contigs to match the BAMs; build the counter's GFF |
| 10 | `10_dexseq_count.sh` | exonic-part counts per sample |
| 20 | `20_unpack_star_sj.sh` | STAR `SJ.out.tab` per sample (per-part alternative) |
| 30 | `30_exoncnt.sh` | counts aggregated onto the bipartitions (Stage 2, per-part alternative) |
| 40 | `40_bipartition_sjcnt.sh` | split-read counts on the intronic edges (Stage 2, per-part alternative) |
| 50 | `50_merge_exon_sj.sh` | junction counts where a distinct set is empty (Stage 2, per-part alternative) |
| 60 | `60_exontest.sh` | test, internal and terminal (Stage 3) |
| 70 | `70_outward_walk.sh` | locate the terminal calls (vignette Stage 5) |
| 80 | `80_comparison.sh` | GrASE, rMATS and DEXSeq, pairwise and three-way (needs rMATS and DEXSeq run on the same annotation) |

```bash
cd scripts/GSE188847
export PY=/path/to/python-with-HTSeq SAMTOOLS=/path/to/samtools CORES=16
for s in 00 10 20 30 40 50 60 70 80; do bash ${s}_*.sh; done
```

Stages 10 and 20 only need stage 00 and can run in parallel with each other. The
vignette has the full commands, the checks to make first (strandedness and pairing
flags, readable BAMs), and how to compare the calls with rMATS and DEXSeq.

## Building the annotation files from scratch (optional)

Only needed for an annotation other than the deposited GENCODE v28 and v34.
These steps replace the downloads in Stage 1; counting is the same. Use one
annotation GTF throughout, and the one the reads were aligned against.

### A. Per-gene GTFs, DEXSeq GFFs and splicing graphs

`scripts/createfiles.sh` runs every step of this section, and also writes
`ref/overlapping_genes_to_keep.txt` and `ref/overlapping_genes_to_remove.txt`
(genes whose exonic parts overlap another gene's; they are still analysed):

```bash
PY=<python with HTSeq> bash scripts/createfiles.sh ${WD} ${WD}/ref/gencode.annotation.gtf 8
```

The steps it runs:

```bash
mkdir -p ${WD}/{ref,gtf,dexseq.gff,graphml}

# Split full GTF into per-gene files
awk -v outdir="${WD}/gtf" '{
    if (match($0, /gene_id "[^"]+"/)) {
        id = substr($0, RSTART+9, RLENGTH-10);
        print >> outdir "/" id ".gtf"
    }
}' ${WD}/ref/gencode.annotation.gtf

# Gene list: one Ensembl ID per line, read by generate_graphs.R
ls ${WD}/gtf | sed 's/\.gtf$//' > ${WD}/ref/genelist

# The DEXSeq annotation helper ships with grase.
DEXSEQ_PREP=$(Rscript -e 'cat(system.file("python","dexseq_prepare_annotation.py",package="grase"))')

# Build per-gene DEXSeq GFF files
cat ${WD}/ref/genelist | \
    parallel -j 8 -I {} "python $DEXSEQ_PREP \
        ${WD}/gtf/{}.gtf ${WD}/dexseq.gff/{}.dexseq.gff"

# Concatenate them into the single GFF the counter reads. Build it this way,
# NOT by running dexseq_prepare_annotation.py on the whole genome GTF: a
# genome-wide run merges overlapping genes into ENSG1+ENSG2 groups and
# renumbers their parts, so the counts would no longer join to the graphs.
cat ${WD}/dexseq.gff/*.dexseq.gff > ${WD}/ref/gencode.dexseq.bygene.gff

# Build igraph splicing graphs from GTF + DEXSeq GFF
Rscript Rpkg/scripts/generate_graphs.R --indir ${WD}
```

### B. Enumerate alternative path splits

```bash
Rscript Rpkg/scripts/bubble_path_split.R \
    --graphdir=${WD}/graphml \
    --outdir=${WD}/bipartition \
    --split=bipartition
```

`--split` also accepts `multinomial` and `n_choose_2`. Those exist only to reproduce the benchmark for the publication; they are not recommendeded for an analysis. `--mc_cores` sets the number of genes processed in parallel.

Each gene gets two files. `<gene>.bipartition.all.txt` lists every bipartition
enumerated. `<gene>.bipartition.txt`, which later stages read, keeps one
bipartition per pair of distinct sets (`setdiff1`, `setdiff2`): the one whose
reference parts are closest to the distinct parts, then the one with the fewest
reference parts (counting `R` and `L` as reference parts), then an internal
bipartition over one that starts at `R` or ends at `L`. A skipped exon is
therefore tested between its flanking exons rather than inside a larger bubble
anchored at a terminal node.

A gene being processed has a `<gene>.running` file in `--outdir`; a gene with
either output or a `.running` file is skipped, so an interrupted run can be
restarted in the same directory (delete the `.running` files of killed workers
first).

### C. Separate internal events from terminal events

```bash
Rscript Rpkg/scripts/filterTerminal.R \
    --split_dir=${WD}/bipartition \
    --outdir=${WD}/bipartition.filtered \
    --split_type=bipartition
```

## Data and code availability

The data underlying this article are available in zenodo, at https://doi.org/10.5281/zenodo.24881241

The GrASE package is available on github at https://github.com/HanLabUNLV/GrASE.

The version of source code of GrASE used in the manuscript is archived at https://doi.org/10.5281/zenodo.24883046. The version of source codes used for the simulation evaluation and benchmarking in the manuscript is archived at https://doi.org/10.5281/zenodo.24883026.

## References

Aquino,J., Witoslawski,D., Park,S., et al. (2025) A novel splicing graph allows a
direct comparison between exon-based and splice junction-based approaches to
alternative splicing detection. *Briefings in Bioinformatics*, 26, bbaf204.
<https://doi.org/10.1093/bib/bbaf204>

Witoslawski,D., Aquino,J., He,C. and Han,M.V. (2025) Shared and distinct exonic parts
in alternative paths of splicing bubbles. *arXiv*, 2511.05992.
<https://arxiv.org/abs/2511.05992>

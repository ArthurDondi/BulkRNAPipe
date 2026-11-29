# BulkRNAPipe

A Snakemake workflow for gold-standard bulk RNA-seq analysis on SLURM clusters.

## Overview

BulkRNAPipe implements the standard best-practice bulk RNA-seq pipeline used in
projects such as ENCODE and GTEx.  The modular design mirrors the
[MultiomePipe](https://github.com/ArthurDondi/MultiomePipe) single-cell pipeline
architecture: one Snakefile entry point, separate rule files per analysis stage,
per-rule conda environments, and a dedicated SLURM profile.

### Pipeline steps

| Step | Tool | Notes |
|------|------|-------|
| Raw read QC | FastQC + MultiQC | Per-sample + aggregated HTML report |
| Adapter trimming | Trim Galore | Wraps Cutadapt; supports paired-end and single-end |
| Trimmed read QC | FastQC + MultiQC | Optional; recommended |
| Genome indexing | STAR 2.7 | Built once; reused across all samples |
| Alignment | STAR (2-pass mode) | Splice-aware; produces sorted BAM |
| BAM indexing | samtools index | Required by downstream tools |
| Alignment QC | MultiQC | Aggregates STAR `Log.final.out` files |
| Quantification | featureCounts (Subread) | Gene-level counts |
| Differential expression | DESeq2 | Volcano plot + MA plot + results table |
| GSEA | fgsea (fgseaMultilevel) | Per contrast; msigdbr + HOX + custom GMTs |
| GO enrichment | clusterProfiler enrichGO | Per contrast; gene symbols auto-mapped to Entrez |
| Contrast comparison | ΔNES + residual-rank fgsea | For configured contrast pairs |

## Repository structure

```
BulkRNAPipe/
├── config/
│   └── config.yaml                 # Template experiment config
├── data/                           # Place raw FASTQ files here (or symlink)
├── profile/
│   └── slurm/
│       └── config.yaml             # Snakemake SLURM executor profile
├── workflow/
│   ├── Snakefile                   # Pipeline entry point
│   ├── rules/
│   │   ├── common.smk              # Shared variables and helper functions
│   │   ├── qc.smk                  # FastQC + MultiQC
│   │   ├── trim.smk                # Trim Galore
│   │   ├── align.smk               # STAR genome index + alignment
│   │   ├── quantify.smk            # featureCounts
│   │   ├── deseq2.smk              # DESeq2
│   │   ├── gsea.smk                # GSEA (fgsea)
│   │   ├── go.smk                  # GO enrichment (clusterProfiler)
│   │   └── compare_contrasts.smk   # ΔNES + residual-rank contrast comparisons
│   ├── envs/
│   │   ├── fastqc.yaml
│   │   ├── trimgalore.yaml
│   │   ├── star.yaml
│   │   ├── subread.yaml
│   │   ├── deseq2.yaml
│   │   └── gsea.yaml               # fgsea + msigdbr + clusterProfiler
│   └── scripts/
│       ├── deseq2.R                # DESeq2 differential expression
│       ├── pca.R                   # PCA grid (sample sets x gene views)
│       ├── design_qc.R              # Library-level confounder QC
│       ├── substitute_total_feature.R  # Swaps a pooled total in for one gene downstream
│       ├── deseq2_interaction.R     # Difference-of-differences contrasts
│       ├── signature_reversal.R     # Rescue scored as signature reversal
│       ├── generate_hox_gmt.R      # Auto-generates HOX gene-set GMT
│       ├── gsea.R                  # fgsea enrichment per contrast
│       ├── gsea_kegg.R             # KEGG BRITE category panels
│       ├── generate_kegg_gmt.R     # Current KEGG pathways from the KEGG API
│       ├── gsea_go_categories.R    # GO keyword category panels
│       ├── gsea_reactome_categories.R  # Reactome keyword category panels
│       ├── go.R                    # GO enrichment per contrast
│       ├── gsea_compare.R          # ΔNES + residual-rank comparison
│       └── shared_genes.R          # Genes shared by two contrasts + over-representation
├── report/
│   ├── cell_lines_report.Rmd       # Report 1: SK-N-SH ATRX-rescue analysis
│   ├── patients_report.Rmd         # Report 2: patient cohort, ATRX interactors, patient DE
│   └── report_common.R             # Setup and helpers shared by both reports
├── run_BulkRNAPipe.sh              # Local (non-SLURM) run script
└── run_BulkRNAPipe_slurm.sh        # SLURM cluster run script
```

## Install

```bash
# Create a conda environment with Snakemake
conda create -n BulkRNAPipe -c conda-forge -c bioconda snakemake=8 python=3.12 -y
conda activate BulkRNAPipe

# Scope strict channel priority to this environment only (required)
conda config --env --set channel_priority strict

# Install the SLURM executor plugin (required for cluster runs only)
pip install snakemake-executor-plugin-slurm
```

### Pre-create all pipeline conda environments

You can install every pipeline environment before running any jobs.  This is
useful to catch environment-creation errors early without needing real input
files:

```bash
snakemake \
    -s workflow/Snakefile \
    --configfile config/config.yaml \
    --use-conda \
    --conda-frontend conda \
    --conda-create-envs-only \
    --cores 1
```

A minimal `config/config.yaml` that satisfies parse-time config access is
sufficient – input files are not required for environment creation.


## Quick start

### 1. Configure your experiment

Copy and edit the template config:

```bash
cp config/config.yaml config/config_myproject.yaml
```

Key fields to update:

| Field | Description |
|-------|-------------|
| `User.input_dir` | Directory containing raw FASTQ files |
| `User.output_dir` | Directory where pipeline outputs are written |
| `Reference.genome_fasta` | Path to the genome FASTA (e.g. GRCh38.fa) |
| `Reference.gtf` | Path to the gene annotation GTF |
| `Reference.star_index` | Where to build / find the STAR index |
| `Library.paired_end` | `True` for paired-end, `False` for single-end |
| `Library.read_length` | Expected read length (e.g. 150) |
| `Library.strandedness` | 0 = unstranded, 1 = stranded, 2 = reverse-stranded |
| `samples` | Sample names, paths to R1/R2 FASTQs, and conditions |
| `DESeq2.contrasts` | Pairwise comparisons to run |
| `DESeq2.combine_conditions` | *(Optional)* Merge existing conditions into a new label for DESeq2 |
| `DESeq2.sample_sets` | *(Optional)* Fit a contrast on a subset of the samples only |
| `Proteomics` | *(Optional)* Generate a separate proteomics-filtered DESeq2 volcano plot per contrast |

#### Combining conditions for DESeq2

You can pool samples from two or more existing conditions into a single new
condition label — without averaging counts — using `DESeq2.combine_conditions`.
This is useful when you want to use a merged control group as the reference for
multiple contrasts.

```yaml
DESeq2:
  combine_conditions:
    ATRX_VectorControl:   # new combined condition name (must not clash with existing ones)
      - ATRX_NoVector     # existing condition labels to merge
      - ATRX_EmptyVector

  contrasts:
    # Contrast against the combined reference
    - [ATRX_FL_vs_ATRX_VectorControl,  ATRX_FL,  ATRX_VectorControl]
    - [ATRX_IFF_vs_ATRX_VectorControl, ATRX_IFF, ATRX_VectorControl]
```

**How it works**: Snakemake replaces each sample's original condition label with
the combined name before passing the `sample:condition` mapping to DESeq2.
Individual samples (replicates) are **not merged or averaged** — they remain
separate columns in the count matrix and DESeq2 estimates dispersion from all
replicates as usual.

**Validation** (errors at pipeline startup):
- The combined name must not collide with any existing condition label.
- Every listed source condition must exist in at least one sample.
- A source condition may appear in multiple combined groups, as long as those groups are not both used as numerator/denominator in the same contrast (that would make the remapping ambiguous for that contrast).

Omit `combine_conditions` (or set it to `{}`) to use conditions exactly as
defined in `samples`, which is the default behaviour.

#### Fitting a contrast on a subset of the samples

By default every contrast is extracted from one model fitted to all samples.
A contrast with a fourth element names a sample set, and DESeq2 then fits only
the samples whose condition is in it: size factors, dispersions and the
low-count filter no longer see the other groups.

```yaml
DESeq2:
  sample_sets:
    E6only: [E6, EmptyVector, ATRX_FL, ATRX_IFF]
  contrasts:
    - [ATRX_IFF_vs_ATRX_FL, ATRX_IFF, ATRX_FL]                 # all samples
    - [ATRX_IFF_vs_ATRX_FL_E6only, ATRX_IFF, ATRX_FL, E6only]  # E6-derived only
```

Give the subset contrast its own name: everything downstream (GSEA, category
panels, GO, shared genes, proteomics overlay) is keyed on the contrast name,
so both versions are run and kept side by side. Design QC is also re-run on
each sample set, under `design_qc/{set}/`. Startup fails if a set names an
unknown condition, or a contrast's numerator or denominator has no samples in
its set.

### 2. Dry run

Always do a dry run first to check the rule graph:

```bash
snakemake \
    -s workflow/Snakefile \
    --configfile config/config_myproject.yaml \
    --cores 1 \
    --use-conda \
    --conda-frontend conda \
    -n -p
```

### 3a. Local run

```bash
bash run_BulkRNAPipe.sh
# or with your config:
snakemake -s workflow/Snakefile --configfile config/config_myproject.yaml \
    --cores 8 --use-conda --conda-frontend conda -p
```

### 3b. SLURM cluster run

One-time setup in the BulkRNAPipe conda env — install the SLURM executor plugin
and create the controller log directory:

```bash
pip install snakemake-executor-plugin-slurm
mkdir -p logs
```

Edit `profile/slurm/config.yaml` to match your cluster's partitions/QoS, then
submit the controller batch job (it runs Snakemake on `longq` and dispatches
each rule as its own SLURM job):

```bash
sbatch run_BulkRNAPipe_slurm.sh                          # uses config/config_epicode.yaml
sbatch run_BulkRNAPipe_slurm.sh config/config_myproject.yaml
```

Edit the `#SBATCH` log paths / `--mail-user` at the top of that script for your
account. To run interactively instead (Snakemake on the login node, inside a
`screen`/`tmux` session so it survives disconnecting), dry-run first then drop
`-n`:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml \
    --workflow-profile profile/slurm -n
```

## Running on a SLURM cluster

### SLURM profile settings

Edit `profile/slurm/config.yaml`:

| Field | Description | Default |
|-------|-------------|---------|
| `slurm_partition` | Default partition/queue for jobs | `tinyq` (≤ 2 h) |
| `qos` | QoS — must match the partition | `tinyq` |
| `mem_mb` | Default memory per job (MB) | `16000` |
| `runtime` | Default wall-clock limit (minutes) | `120` |
| `cpus_per_task` | Default CPUs per job | `4` |
| `jobs` | Max concurrent Slurm jobs | `50` |

On this cluster the QoS must match the partition, and QoS is set via the
dedicated `qos` resource rather than `slurm_extra`, because the SLURM executor
plugin manages QoS itself and rejects `--qos` passed through `slurm_extra`.
`runtime` is expressed in **minutes**.

Rules that exceed the 2 h `tinyq` limit override the partition/QoS in their own
`resources:` block to route to `mediumq` (e.g. `STARindex` requests 64 GB RAM,
16 CPUs, `mediumq`; `STARalign` requests 32 GB, 8 CPUs, `mediumq`). Per-rule
`mem_mb` / `runtime` declared on the rules take precedence over the profile
defaults.

## Outputs

All outputs are written inside `User.output_dir`:

```
output_dir/
├── QC/
│   ├── raw/multiqc/multiqc_report.html       # Raw-read QC report
│   ├── trimmed/multiqc/multiqc_report.html   # Trimmed-read QC report
│   └── align/multiqc/multiqc_report.html     # Alignment QC report
├── trim/{sample}/                            # Trimmed FASTQs
├── align/{sample}/                           # BAM files + STAR logs
├── quantify/counts.txt                       # Gene × sample count matrix
├── pca/{sample_set}/
│   ├── {view}_pc12.pdf                       # PC1 vs PC2
│   ├── {view}_pc34.pdf                       # PC3 vs PC4
│   ├── {view}_scree.pdf                      # Variance explained per PC
│   ├── {view}_pc12_batch_removed.pdf         # removeBatchEffect panel (visualisation only)
│   ├── {view}_coords.csv                     # PC coordinates
│   └── {view}_excluded_genes.csv             # Features dropped by this view
├── design_qc/
│   ├── library_size.pdf                      # Assigned reads per sample
│   ├── assignment_rates.pdf                  # featureCounts assignment breakdown
│   ├── genes_detected.pdf                    # Genes with >= 1 count
│   ├── marker_expression.pdf                 # Reporter / transgene expression (log10)
│   ├── marker_expression_linear.pdf          # Same panel, linear axis
│   ├── total_feature_counts.txt              # Pooled gene_ids, -M --fraction (optional)
│   ├── counts_substituted.txt                # Derived matrix (optional, see substitute_as)
│   ├── tag_counts.txt                        # Vector tag window, -M --fraction (optional)
│   ├── goi_expression.pdf                    # Endogenous genes of interest
│   ├── sample_correlation.pdf                # Spearman correlation, all samples
│   ├── sample_distance.pdf                   # Euclidean distance, all samples
│   └── design_qc_summary.csv                 # Per-sample summary table
├── deseq2_interaction/{interaction}/
│   ├── results.csv                           # Difference-of-differences results
│   ├── components.csv                        # Interaction next to both component effects
│   ├── volcano.pdf                           # Volcano plot
│   └── ma_plot.pdf                           # MA plot
├── signature_reversal/{comparison}/
│   ├── reversal_scatter.pdf                  # Response log2FC vs signature log2FC
│   ├── recovery_distribution.pdf             # Per-gene recovered fraction
│   ├── reversal_stats.csv                    # Reversal score, rho, % reversed
│   └── reversal_genes.csv                    # Per-gene table
├── deseq2/{contrast}/
│   ├── results.csv                           # DE results table
│   ├── normalized_counts.csv                 # DESeq2-normalized counts
│   ├── volcano.pdf                           # Full RNA volcano plot
│   ├── volcano_proteomic.pdf                 # Optional proteomics-concordance volcano (only when Proteomics.enabled=True)
│   └── ma_plot.pdf                           # MA plot (direction-annotated)
├── resources/generated_gmts/
│   └── hox.gmt                              # Auto-generated HOX gene sets
├── gsea_interaction/{interaction}/
│   ├── {collection}_results.csv             # fgsea on the difference-of-differences
│   └── {collection}_dotplot.pdf             # Dotplot of top enriched pathways
├── gsea/{contrast}/
│   ├── {collection}_results.csv             # fgsea results per collection
│   ├── {collection}_dotplot.pdf             # Dotplot of top enriched pathways
│   ├── {collection}_pathway_audit.csv       # Every set: size, detected, testable
│   ├── kegg/
│   │   ├── {category}_results.csv           # KEGG BRITE category slice
│   │   └── {category}_dotplot.pdf           # Every pathway in that category
│   ├── go/
│   │   ├── {category}_results.csv           # All GO terms matching the category
│   │   └── {category}_dotplot.pdf           # Top terms, keyword-matched
│   └── reactome/
│       ├── {category}_results.csv           # All Reactome pathways matching the category
│       └── {category}_dotplot.pdf           # Top pathways, keyword-matched
├── go/{contrast}/
│   ├── go_{ont}_{dir}_results.csv           # Raw GO enrichment (up/down)
│   ├── go_{ont}_{dir}_results_simplified.csv# Redundancy-reduced GO results
│   ├── go_{ont}_{dir}_dotplot.pdf           # Raw GO dotplot
│   ├── go_{ont}_{dir}_dotplot_simplified.pdf# Simplified GO dotplot
│   ├── go_{ont}_{dir}_unmapped_universe.csv # Input IDs not mapped in universe
│   └── go_{ont}_{dir}_unmapped_sig.csv      # Input IDs not mapped in sig set
├── gsea_compare/{comparison}/
│   ├── delta_nes_{collection}.csv           # Per-collection ΔNES table
│   ├── delta_nes_summary.csv                # ΔNES summary across all collections
│   ├── delta_nes_barplot.pdf                # ΔNES bar plot
│   └── residual_rank/
│       └── residual_rank_{collection}.csv   # Residual-rank fgsea per collection
├── shared_genes/{name}/
│   ├── genes.csv                            # log2FC/padj in both contrasts, up/down group
│   └── ora_{up,down}_{collection}.csv       # Over-representation of the shared genes
├── logs/                                     # Per-rule log files
└── benchmark/                                # Per-rule benchmark files
```

## Confounded designs: PCA views, interactions and signature reversal

These four modules exist for experiments where the groups differ by more than
the intended variable — a different parental clone, an extra transduction step,
a selection round. In that situation the nuisance effect is a deterministic
function of the group label, which means it **cannot be estimated as a
covariate**: the model matrix becomes rank-deficient and DESeq2 refuses to fit
it. There is no group whose mean would pin the effect down, and replicates do
not help — they sharpen the group means without adding a new one.

`docs/design_confounding_plan.md` works through the arithmetic and explains why
RUV, ComBat and friends do not rescue this. The short version: the modules below
avoid the confounding rather than correcting it.

### PCA views and sample subsets

The `PCA` rule runs a grid of (sample set × gene view) into
`pca/{sample_set}/{view}_*`. For each combination you get PC1/PC2, PC3/PC4, a
scree plot, the coordinates as CSV and a supplementary batch-removal panel.

Gene views (all three always run):

| View | Genes used |
| --- | --- |
| `all_genes` | every gene in `counts.txt` |
| `no_vector_genes` | minus `exclude_genes` / `exclude_gene_patterns` / `exclude_contigs` |
| `no_vector_no_transgene` | minus those, and minus `transgene_genes` |

Features are dropped from the raw counts **before** the `DESeqDataSet` is built,
so size factors and the VST are re-estimated on the retained genes. This matters:
a reporter that is absent in one group and highly expressed in another shifts the
library-size normalisation of every other gene, not just its own row.

The third view exists because the transgene is, by construction, the largest
single difference between the groups. A PCA that includes it partly re-plots the
experimental design instead of showing its downstream consequences.

```yaml
PCA:
  exclude_genes: [EGFP, mCherry]          # exact IDs from the Geneid column
  exclude_gene_patterns: []               # regexes, for shared naming prefixes
  exclude_contigs: []                     # genes whose exons all sit here
  transgene_genes: [ATRX, ATRX_FL, ATRX_IFF]
  ntop: 500

  subsets:                                # extra sample sets beyond "all"
    E6_derived: [E6, EmptyVector, ATRX_FL, ATRX_IFF]

  batch:                                  # visualisation-only, see below
    TP53:        untransduced
    EmptyVector: transduced
```

Subsets are how you stop one dominant axis from compressing everything else into
the higher PCs: drop the group that sits on its own clonal branch and the
remaining effects get to use PC1/PC2.

Entries matching nothing are not an error, but `pca.R` prints a `WARNING` to
`logs/PCA/*.log` — check there if two views come out identical unexpectedly.
List the IDs your GTF actually uses with:

```bash
grep -o 'gene_id "[^"]*"' /path/to/genome_plus_vectors.gtf | sort -u
```

**The batch-removal panel is for looking, not for evidence.** When `PCA.batch`
varies within at least one condition, `limma::removeBatchEffect` runs with the
condition means protected. When every condition maps to exactly one batch, the
batch effect is not estimable at all — limma returns `NA` coefficients if the
design is supplied — so the script subtracts the batch means outright, which
produces the tidy figure people expect by deleting the real between-group
difference along with any technical one. In that case a red warning is printed
**onto the figure**, because a PDF outlives its log file.

### Interaction contrasts (difference of differences)

`(A1 − A2) − (B1 − B2)`, estimated from the plain `~ condition` fit. Since it is
a linear combination of group means, it is estimable where a free-standing
nuisance term is not, and any effect shared by both pairs cancels.

```yaml
DESeq2:
  interactions:
    - name: ATRX_FL_rescue_shortfall
      group_A: [ATRX_FL, EmptyVector]     # how far the rescue moved the gene
      group_B: [TP53, E6]                 # how far it had to move (restoration target)
```

`log2FC ≈ 0` means both comparisons move the gene by the same amount — for a
rescue experiment, that the rescue put the gene back where the knockout took it
from. Negative means it fell short, positive that it overshot. `components.csv`
reports the interaction next to both component effects so a large value can be
traced to whichever pair moved.

**Mind the direction of `group_B`.** For a rescue you want the restoration
target (`[wildtype, mutant]`), not the perturbation (`[mutant, wildtype]`).
Flipping it reports the sum of the two effects rather than the residual, and a
complete rescue scores twice the effect size instead of zero.

Note also what this is *not* needed for. When both sides of a comparison share a
nuisance factor it cancels on its own: `ATRX_FL` vs `EmptyVector` is already free
of the vector effect, because subtracting a separately-measured vector effect is
algebraically identical to using `EmptyVector` as the denominator —
`(FL − E6) − (EmptyVector − E6) = FL − EmptyVector`. Interactions are for
crossing a boundary that no shared control spans.

This assumes the nuisance effect is the same size in both pairs. With one group
per condition that is untestable, so state it in the methods.

**GSEA on the interaction.** When `Run.gsea` is on, each interaction also gets
its own enrichment run in `gsea_interaction/{interaction}/`, via a rule separate
from the per-contrast `GSEA` so it cannot disturb results already on disk. This
matters because a plain contrast crossing a confounded boundary is dominated by
whatever separates those groups — typically the proliferation/inflammation axis,
which Hallmark reports through many heavily overlapping sets, making one latent
variable look like a dozen findings. Ranking on the interaction cancels the
nuisance effects instead, so the enrichment answers which pathways the
intervention failed to restore (`NES < 0`) or overshot (`NES > 0`). The dotplot
labels both halves explicitly, e.g. `ATRX_FL/EmptyVector > TP53/E6`.

### Signature reversal

Scores an intervention by how far it reverses a perturbation signature, using
two contrasts that each sit entirely inside one background — so the boundary is
never crossed and there is nothing to correct.

```yaml
SignatureReversal:
  - name: ATRX_FL_reverses_KO_signature
    signature_contrast: E6_vs_TP53              # defines which genes are scored
    response_contrast:  ATRX_FL_vs_EmptyVector  # measured on those genes
    padj_threshold: 0.05
    lfc_threshold: 0.0
    restored_fraction: 0.5
```

`reversal_stats.csv` reports:

| Field | Meaning |
| --- | --- |
| `reversal_score` | −slope of the total-least-squares fit; 1 = complete reversal, 0 = no response |
| `pct_reversed` | % of signature genes moving the opposite way |
| `null_pct_reversed` / `excess_over_null` / `perm_p` | permutation baseline, the excess over it, and its empirical p-value |
| `shares_condition` / `interpretable` | flags a pair whose contrasts share a group, which invalidates the score |
| `pct_restored` | % recovering at least `restored_fraction` of the perturbation |
| `spearman_rho` | rank correlation between the two fold-change vectors — is the reversal *consistent* (rank-based, ignores magnitude) |
| `r_squared` | squared Pearson correlation — how much of the response variance the signature explains |

Total least squares rather than ordinary least squares: both axes are estimated
with comparable noise, and OLS would bias the slope toward zero. The slope
answers "how far back did it go", `spearman_rho` answers "how consistently" —
they are different questions, so both are reported, and both are drawn in a box
inside the plot panel rather than only in the subtitle, which gets clipped once
the figure is embedded or scaled.

**The two contrasts must not share a condition.** If they do, that group's
sampling noise enters one log2FC positively and the other negatively, creating a
negative correlation out of nothing — on pure noise, sharing one group of three
replicates gives ~66% "reversed" and rho ~ -0.5. The script detects this, sets
`interpretable = FALSE`, and stamps the warning onto the figure. It rules out the
obvious-looking negative control (a knockout signature against
`control vs control+empty_vector`), which shares the knockout group.

**Read `excess_over_null`, not `pct_reversed`.** Every comparison builds a
permutation null by shuffling the response log2FCs across genes, which preserves
both sign distributions and gives the baseline this statistic actually has on
this data. The binomial test against 50% is also reported, but it assumes
balanced signs in both contrasts and is optimistic when they are skewed.

**Beware a signature that is too broad.** Selecting on a contrast whose groups
differ by more than the intended variable admits genes no intervention could
reverse, which dilutes the slope toward zero. Raising `lfc_threshold` restricts
the signature to genes with a substantial effect.

### KEGG BRITE category panels

The collection dotplot shows the top 15 pathways in each direction. That is the
wrong shape for a question like *"what happened to replication and repair?"* — a
KEGG category is a small, fixed, pre-specified list, and the pathways that did
**not** move are part of the answer. Listing category slugs writes one extra
panel each under `gsea/{contrast}/kegg/`, drawing every pathway in the category,
with filled points for `padj < kegg_padj_cutoff` and hollow ones for the rest.

```yaml
GSEA:
  collections: [H, C2:CP:REACTOME, C2:CP:KEGG, C5:GO:BP]   # C2:CP:KEGG required
  kegg_categories: [replication_and_repair, chromosome, cell_growth_and_death,
                    nervous_system, development_and_regeneration]
  kegg_padj_cutoff: 0.05
```

These **re-plot** an existing collection's results rather than re-running fgsea,
so they are cheap and cannot disagree with the collection-level figure. The rule
fails fast if `kegg_source_collection` is missing from `collections`.

#### Use current KEGG, not the frozen snapshot

MSigDB's `C2:CP:KEGG` is a **snapshot of KEGG from around 2011** and never gains
new pathways. In practice that means 17 of the 32 pathways in the five categories
above are simply absent — everything KEGG added from 2011 on, including both
pathways in `Chromosome`, all five synapse pathways, `Ferroptosis`,
`Cellular senescence` and `Axon regeneration`.

`KEGG_CURRENT` is a pseudo-collection that fetches the live definitions from the
KEGG REST API instead, via `GenerateKeggGmt` →
`resources/generated_gmts/kegg_current.gmt`:

```yaml
GSEA:
  collections: [H, C2:CP:REACTOME, KEGG_CURRENT, C5:GO:BP]
  kegg_source_collection: KEGG_CURRENT
```

Gene-set names reproduce the MSigDB convention (`DNA replication` →
`KEGG_DNA_REPLICATION`), so a category file written against the legacy names
resolves unchanged. `kegg_current_pathways.tsv` is written alongside the GMT with
`kegg_id`/`kegg_name`/`gs_name`/`n_genes` — use it to check a category file
against real KEGG names.

**Requires outbound HTTPS to `rest.kegg.jp` on whichever node runs the rule.**
The rule is retried twice and only runs when `KEGG_CURRENT` is in `collections`,
so the other collections never pull a network call into their dependency graph.
KEGG is free for academic use; see <https://www.kegg.jp/kegg/legal.html>.

Slugs come from the first column of `workflow/resources/kegg_categories.tsv`,
which maps [KEGG BRITE categories](https://www.genome.jp/kegg/pathway.html) to
MSigDB gene-set names (`DNA replication` → `KEGG_DNA_REPLICATION`). Rows are in
the order KEGG lists them and carry the KEGG pathway number, so the file can be
diffed against the KEGG page directly. Species-specific pathways (`Cell cycle -
yeast`, `Apoptosis - fly`, …) are omitted. Edit the file to add, drop or rename
entries — nothing else needs changing; point `kegg_categories_file` elsewhere to
use your own.

#### When a pathway is missing from a panel

Every gene set listed in the file but absent from the results is reported in
`logs/GSEAKeggCategories/{contrast}.log`, **with the reason**, both inline and as
a summary block at the end of the run:

```
==== KEGG category summary ====
  development_and_regeneration     4/5 plotted
       missing  KEGG_OSTEOCLAST_DIFFERENTIATION: FILTERED BY SIZE - only 6 of
                its 128 genes are detected here, below min_size=9
  chromosome                       0/2 plotted
       missing  KEGG_POLYCOMB_REPRESSIVE_COMPLEX: NOT IN THE COLLECTION - no
                gene set by this name. Check the spelling in the category file,
                or whether this collection version contains it.
===============================
```

The two verdicts need different fixes, which is why they are separated:

- **`FILTERED BY SIZE`** — the collection has it, but `min_size`/`max_size` apply
  to the number of its genes actually **detected in your data**, not its nominal
  size. A pathway whose genes are largely unexpressed in the cell type under
  study drops out even though it exists. Lower `min_size` if you want it tested.
- **`NOT IN THE COLLECTION`** — no gene set by that name. Either the category file
  has a typo, or this collection version lacks it. `C2:CP:KEGG` is the legacy
  MSigDB collection, frozen at an older KEGG release; `C2:CP:KEGG_MEDICUS` tracks
  current KEGG but uses different gene-set names, so the category file would have
  to be rewritten for it.

This works because `gsea.R` writes `{collection}_pathway_audit.csv` next to the
results — every set in the collection with its nominal size, how many of its
genes were detected, and whether it was testable. The results file alone cannot
answer the question, since it only contains sets that were tested. The audit is
written for every collection, so it also explains gaps outside KEGG.

A sparse panel therefore means "not tested", **not** "nothing moved" — the panel
subtitle reports how many of the category's sets were tested, and the log says
why the rest were not.

One thing the log cannot catch: gene-set names are uppercase, so `grep
osteoclast` over the results finds nothing even when the pathway is there. Use
`grep -i`.

### GO keyword category panels

The same five groupings applied to GO, under `gsea/{contrast}/go/`.

```yaml
GSEA:
  collections: [H, C2:CP:REACTOME, KEGG_CURRENT, C5:GO:BP]
  go_categories: [replication_and_repair, chromosome, cell_growth_and_death,
                  nervous_system, development_and_regeneration]
  go_source_collection: C5:GO:BP
  go_categories_top_n: 25
```

**These are not an ontology grouping.** GO has no equivalent of KEGG's BRITE
categories, so each group is a **regular expression matched against the GO term
name** — a text search, not a graph traversal. It pulls in terms that merely
share a word and misses terms that describe the same biology differently. Read a
panel as *"GO terms whose names mention X"*, never as *"everything GO knows about
X"*. The plot subtitle and the log both say so. Categories overlap by design:
`GOBP_NEURON_DIFFERENTIATION` matches `nervous_system` and could equally match
`development_and_regeneration`.

The include/exclude regexes live in `workflow/resources/go_categories.tsv`, one
row per category — that is the file to tune, and tuning it is expected rather
than exceptional.

A keyword can match hundreds of terms, so **the figure is truncated** to
`go_categories_top_n` ranked by `padj`. The truncation is never silent: the
subtitle reads *"top 25 of 143 matched terms by padj"*, the log names how many
were dropped, and `{category}_results.csv` keeps **all** matched terms
untruncated. The log summary reports matched / significant / plotted per
category:

```
==== GO category summary ====
  (keyword matches on GO term names - not an ontology grouping)
  replication_and_repair             87 matched,   31 significant,  25 plotted
  chromosome                        112 matched,   44 significant,  25 plotted
=============================
```

### Reactome keyword category panels

The same five groupings applied to Reactome, under `gsea/{contrast}/reactome/`.

```yaml
GSEA:
  collections: [H, C2:CP:REACTOME, KEGG_CURRENT, C5:GO:BP]
  reactome_categories: [replication_and_repair, chromosome, cell_growth_and_death,
                        nervous_system, development_and_regeneration]
  reactome_source_collection: C2:CP:REACTOME
  reactome_categories_top_n: 25
```

**These are not Reactome's own hierarchy.** Reactome does curate a pathway
tree, but MSigDB's `C2:CP:REACTOME` ships it flattened — one gene set per
pathway, no parent/child links — so like GO there is no ready "category →
member pathways" file to slice. Each group here is instead a **regular
expression matched against the pathway name**, the same mechanism as the GO
panels above (down to the same `workflow/resources/reactome_categories.tsv`
column layout): it pulls in pathways that merely share a word and misses
pathways that describe the same biology differently. Read a panel as
*"Reactome pathways whose names mention X"*, never as *"everything Reactome
knows about X"*. Categories overlap by design.

Same truncation behaviour as the GO panels: the figure is capped at
`reactome_categories_top_n` by `padj`, the subtitle and log say how many
pathways were matched vs. plotted, and `{category}_results.csv` keeps every
matched pathway untruncated.

### Design QC

`design_qc/` plots library size, featureCounts assignment rates, genes detected,
per-gene expression panels, and the sample–sample correlation and distance
structure, with all samples on one figure — a group-linked technical shift is
invisible one sample at a time.

Two gene panels, configured separately because they are normalised differently:

```yaml
DesignQC:
  genes:              [ATRX, ATRX_FL, ATRX_IFF, EGFP, mCherry]   # marker_expression.pdf
  genes_of_interest:  [HOXB2, HOXB4, HOXB6, HOXB7, IGF2BP1]      # goi_expression.pdf
```

`genes` are the reporter and transgene features. They are **excluded from
size-factor estimation**, because a construct present in only some groups would
otherwise shift the normalisation of every other gene. `genes_of_interest` are
ordinary endogenous genes and **stay in** the size factors — dropping real genes
from the normalisation would be wrong. Both panels are drawn from the same
normalised matrix, so the two are directly comparable.

Genes absent from the count matrix are reported as a `WARNING` in
`logs/DesignQC/design_qc.log` and skipped; the panel still renders.

#### Recovering reads the unique-only rule throws away

Both panels above count what the main matrix counts: unique alignments. When the
reference carries cDNA copies of a gene that also exists in the genome — a
transgene next to its endogenous locus — most of that gene's reads align equally
well to two or three places. STAR marks them `NH >= 2` (MAPQ 3), and
`featureCounts` with `-Q 10` and no `-M` discards them. Neither the endogenous
feature nor the construct features then report the gene's real output, and the
bar heights between them are not comparable: each one reflects how wide its
uniquely-mappable window happens to be.

Two optional rows recover it from the **same BAMs, with no re-alignment**. Both
re-count with `-Q 0 -M --fraction`, so every alignment of an ambiguous fragment
lands in the same meta-feature and contributes `1/NH` — the fragment is counted
exactly once, whichever copy it came from.

```yaml
DesignQC:
  total_feature:                    # one row: the gene's output from every source
    name: ATRX_Total
    genes: [ATRX, ATRX_FL, ATRX_IFF]
  tag:                              # one row: a window shared by the vector contigs
    name: Tag
    regions:
      - {contig: ATRX_FL,  start: 1, end: 117, strand: "+"}
      - {contig: ATRX_IFF, start: 1, end: 117, strand: "+"}
    min_overlap: 25
```

They are drawn at the **top** of `marker_expression.pdf`, above the unique-only
rows, and normalised with the same size factors. The same panel is written a
second time on a linear axis as `marker_expression_linear.pdf` — log10 keeps a
feature that is zero in one group and thousands in another legible at all, but it
flattens the differences it does show, so the two views answer different
questions and both are produced. The tag window is sequence that
is absent from the genome, so it measures transgene output regardless of which
construct a sample carries — it deliberately does not distinguish between them.

Leave `genes` / `regions` empty to disable either one. Three caveats:

- **The tag is a coordinate range, not a sequence match.** It is only correct if
  the contigs begin at the construct's first base — check `start`/`end` against
  the reference FASTA.
- **Counts are fractional** and are not valid DESeq2 input on their own. These
  rows never enter `quantify/counts.txt`, so size factors, the VST and the
  correlation heatmaps are untouched — unless `total_feature.substitute_as` is
  set (below), which feeds a rounded copy into a *separate*, derived matrix.
- **The pooled row is not on the same footing as the rows below it**, since it
  includes multimappers and they do not. The panel subtitle says so.

Read it alongside the MultiQC reports in `QC/`, which carry duplication, adapter
and coverage-uniformity metrics that are not recomputed here.

#### Feeding `total_feature` downstream

By default `total_feature` is a QC row only — DESeq2 and everything after it
keep seeing the endogenous locus and each construct as separate genes. Set
`substitute_as` to make the pooled total the gene those analyses actually use:

```yaml
DesignQC:
  total_feature:
    name: ATRX_Total
    genes: [ATRX, ATRX_FL, ATRX_IFF]
    substitute_as: ATRX   # pooled total stands in for this gene id downstream
```

This writes `design_qc/counts_substituted.txt` — `quantify/counts.txt` itself
is **never modified** — where `genes` are dropped and `total_feature`'s pooled
counts, rounded to the nearest integer, stand in for `substitute_as`. `DESeq2`,
`DESeq2Interaction` and `PCA` read that matrix instead of the raw one; GSEA, GO,
signature reversal and the proteomics overlay all key off DESeq2's own results
rather than the count matrix, so they inherit the substitution automatically.
`design_qc` itself is unaffected — it always runs on the untouched matrix and
keeps plotting the endogenous locus and each construct separately, since that
per-source breakdown is the whole point of the QC panel.

Leave `substitute_as` empty (the default) to run every analysis on the raw
matrix.

**Dropping genes downstream with no substitute.** `downstream_exclude_genes`
is the same idea for genes that have nothing to be pooled into — typically
reporter genes:

```yaml
DesignQC:
  downstream_exclude_genes: [EGFP, mCherry]
```

Independent of `total_feature.substitute_as` — either or both may be set, and
both write to the same `design_qc/counts_substituted.txt`. `quantify/counts.txt`
is still never modified, and `design_qc` still plots these genes if they are
also listed in `DesignQC.genes`.

## Analysis reports

Two reports, each a single self-contained HTML (or PDF), summarise a run for
people who will not open the pipeline directory:

- `report/cell_lines_report.Rmd`: the SK-N-SH ATRX-rescue experiment.
- `report/patients_report.Rmd`: the internal neuroblastoma patient cohort.

Both source `report/report_common.R` (setup, palettes, export machinery and the
plotting helpers they share). They read the CSV files the pipeline writes and
**rebuild every figure**, rather than embedding the PDFs, so the styling is
consistent, the HTML needs no external assets, and any plot can be edited in
one place.

```bash
snakemake -s workflow/Snakefile --configfile config/config_epicode.yaml \
    --use-conda --conda-frontend conda --cores 1 \
    report/cell_lines_report.html report/patients_report.html
```

or directly, which is usually easier while editing:

```bash
Rscript -e 'rmarkdown::render("report/cell_lines_report.Rmd",
            params = list(outdir = "/path/to/output_dir"),
            output_file = "cell_lines_report.html")'
```

(the same with `patients_report`). They are **not** part of the default
target. The reports are documents you edit by hand, and rebuilding them on
every run would overwrite that work.

**Cell lines.** Experimental design → QC (library metrics, ATRX and vector
markers, sample correlation) → PCA → how TP53 differs from the E6 lineage →
rescue assessment → the E6 lineage alone → the transduced lines alone → GSEA →
genes and pathways shared by ATRX_FL and ATRX_IFF. Up to the rescue assessment,
everything uses the 15-sample fit. "The E6 lineage alone", GSEA and the shared
genes use the fit on the 12 E6-derived samples (sample set `E6only`, contrasts
`*_E6only`, report param `e6_set`). "The transduced lines alone" repeats that
section without E6, on the fit on EmptyVector, ATRX_FL and ATRX_IFF only
(sample set `transduced`, contrasts `*_transduced`, report param `noe6_set`).

**Patients.** Four sections:

1. *Patient cohort*: the data (layout-corrected matrix for display,
   uncorrected for testing), how samples are grouped and categorised, one
   sample selection for the whole report (samples per group and category,
   step by step, and every sample left out with its reason), the five sample
   sets (all tumour, Tum dx, DTC pooled, DTC dx, DTC rel) used both for the
   boxplots and the differential expression, and an overview PCA. Groups come from the
   `classification` column of `metadata_table_wStage.xlsx`; tissue, patient
   and timepoint from the sample ID.
2. *ATRX interactors, SK-N-SH with E6*: one row per interactor gene (ATRX_FL,
   ATRX_IFF and shared lists). Left: the four E6-derived SK-N-SH lines from the
   12-sample fit (sample set `E6only`), with the DESeq2 adjusted p of the six
   pairwise contrasts. Right: one panel per sample set with the three tumour
   groups (one point per patient), with the limma adjusted p of the three
   pairwise comparisons from section 4, and the control in its own panel.
   Brackets show the adjusted p with stars (* < 0.05, ** < 0.01,
   *** < 0.001). The limma and fgsea fits therefore run at the end of
   section 1.
3. *ATRX interactors, SK-N-SH without E6*: the same, with the SK-N-SH panel
   restricted to the three transduced lines (9-sample fit, sample set
   `transduced`, three pairwise contrasts).
4. *Differential expression*: the patient groups ATRXdel, MYCNamp and
   ATRXwtMYCNwt compared pairwise (limma-trend on the uncorrected normalised
   counts with library layout as a covariate, fgsea on Hallmark, KEGG and
   GO:BP), in five analyses: all tumour samples, primary tumour at diagnosis,
   all bone-marrow DTCs pooled, DTCs at diagnosis and DTCs at relapse. Each
   analysis opens with a pathway-level F-test across the three groups (GSVA
   scores, limma moderated F) and a heatmap of the group means, and each
   comparison with a QC line (group sizes), a raw p-value histogram and a PCA
   of its two groups. The control bone marrow is shown with the interactors
   but not tested.

Its inputs are the `nb_*` params, which point at files that stay on the
cluster; `outdir` is still needed for the SK-N-SH boxplots.

**Exports.** Every plot is also written as a PDF to
`report/figures/<report>/<NN_section>/` and every table as a CSV to
`report/tables/<report>/<NN_section>/`, where `<report>` is `cell_lines` or
`patients`. Each section folder is named after its numbered top-level heading.
A render empties and rewrites its own report's folders only. Set
`params$export: FALSE` to turn this off, or `params$export_dir` (an absolute
path) to write them elsewhere.

Two things worth knowing when you edit it:

- **Every section degrades gracefully.** A missing pipeline output produces a
  visible note and the report still renders, so it can be built before a run
  finishes.
- **Blockquoted text is placeholder interpretation.** Each figure is followed by
  a `>` paragraph saying what to look for — rewrite those; they are prompts, not
  conclusions. The `params` block at the top sets `outdir`, thresholds, the
  condition order and palette, and which contrast leads.

## GSEA / GO enrichment modules

### Enabling GSEA and GO

Set the following toggles in your config YAML:

```yaml
Run:
  gsea: True   # fgsea enrichment per contrast
  go:   True   # GO enrichment per contrast
```

Both modules require `Run.deseq2: True` (they read the DESeq2 results files).

### Configuring gene-set collections

```yaml
GSEA:
  # MSigDB collections via msigdbr — no manual download needed.
  # Format: "CATEGORY" or "CATEGORY:SUBCATEGORY"
  collections:
    - H              # Hallmark
    - C2:CP:REACTOME # Reactome curated pathways
    - C5:GO:BP       # GO Biological Process

  min_size: 15       # Minimum genes in a set (after intersection with data)
  max_size: 500      # Maximum genes in a set
  nperm: 1000        # Permutations (fgseaSimple fallback; fgseaMultilevel is default)

  # Preferred ranking metric: "stat" (DESeq2 Wald statistic, recommended)
  # or "log2FoldChange" (fallback if stat is unavailable)
  rank_metric: stat

  # Optional: add your own .gmt files (paths relative to output_dir or absolute)
  custom_gmt_files: []
```

#### HOX gene sets (generated automatically)

The pipeline automatically creates `resources/generated_gmts/hox.gmt` from the
gene universe in your DESeq2 results.  It contains two gene sets:

| Set | Pattern | Description |
|-----|---------|-------------|
| `HOX_ALL`   | `^HOX[ABCD][0-9]+$` | All HOX cluster genes (A/B/C/D) |
| `HOXB_ONLY` | `^HOXB[0-9]+$`      | HOXB cluster genes only          |

These sets are merged with the msigdbr canonical sets and any custom GMTs before
fgsea runs.

#### Adding custom GMT files

Drop any `.gmt` file into your working directory (or specify an absolute path)
and add it to `GSEA.custom_gmt_files`:

```yaml
GSEA:
  custom_gmt_files:
    - resources/genesets/neuroblastoma_states.gmt
    - /path/to/mycn_targets.gmt
```

Gene sets in custom GMTs are merged with the canonical msigdbr sets.  On name
collision, the custom set takes precedence.

### GO enrichment

```yaml
GO:
  ontology:
    - BP     # Biological Process (recommended)
    # - MF   # Molecular Function (optional)
    # - CC   # Cellular Component (optional)
  padj_cutoff: 0.05
  min_gs_size: 10
  max_gs_size: 500
  gene_id_type: SYMBOL   # SYMBOL, ENSEMBL, or ENTREZID
```

GO enrichment runs separately for up- and down-regulated genes per contrast.
For `SYMBOL` and `ENSEMBL`, IDs are mapped to Entrez via `org.Hs.eg.db`; for
`ENTREZID`, IDs are used as-is. Raw and `simplify()`-reduced result tables are
written, along with mapping diagnostics and unmapped-ID CSVs. If mapping is
very low (<20% mapped universe or <5 mapped significant genes used for
enrichment), GO outputs are written as graceful empty files with warnings.

### Contrast comparisons (ΔNES and residual-rank GSEA)

The `ContrastComparisons` config section lets you "normalise" one contrast
against another.

```yaml
ContrastComparisons:
  - name: IFF_vs_FL_normalised_by_IFF_vs_Ctrl
    contrast_A: ATRX_IFF_vs_ATRX_FL        # numerator contrast
    contrast_B: ATRX_Ctrl_vs_ATRX_IFF      # baseline contrast
    delta_nes: True                          # compute ΔNES
    residual_rank: True                      # run fgsea on residual ranks
```

You can add as many comparison entries as needed.  Outputs appear under
`gsea_compare/{name}/`.

#### Interpreting ΔNES

**ΔNES = NES_A − NES_B** measures how much more (or less) a pathway is enriched
in contrast A relative to contrast B.

- **High positive ΔNES**: pathway is uniquely enriched in contrast A beyond what
  is already present in contrast B. Example: a high ΔNES for `HOXB_ONLY` in
  `ATRX_IFF_vs_ATRX_FL` means the HOXB upregulation is specific to the IFF
  condition and is not simply a general ATRX-depletion effect.
- **High negative ΔNES**: pathway is more enriched in contrast B; the signal in
  contrast A is partially explained by the baseline contrast.
- **Near zero ΔNES**: pathway is equally enriched in both contrasts.

#### Interpreting residual-rank GSEA

Residual ranks are computed as **rank_A − rank_B** (using the same metric,
preferably the DESeq2 Wald `stat`).  fgsea is then run on these residuals.

- Pathways with positive NES in the residual analysis are enriched among genes
  that move *more* in contrast A than in contrast B.
- This is a gene-level "subtraction" that highlights programs unique to the
  numerator contrast.

### Genes shared by two contrasts (Venn centres)

`SharedGenes` takes pairs of contrasts with the same denominator and finds the
genes significant in the same direction in both (DESeq2 `padj_threshold` /
`lfc_threshold`): `up` = higher in both numerators, `down` = higher in the
shared denominator. The genes shared in each direction are the centres of the
report's Venn diagrams; each centre is tested for over-representation
(one-sided hypergeometric, as in clusterProfiler's `enricher()`) against the
configured collections, with all genes tested in both contrasts as the
universe and BH adjustment per direction and collection. A centre is a gene
set, not a ranking, so this is over-representation rather than GSEA.

```yaml
SharedGenes:
  collections: [H, KEGG_CURRENT, C5:GO:BP]   # MSigDB collections, or KEGG_CURRENT
  exclude_genes: [ATRX]                      # left out of the sets and the universe
  min_size: 10                               # gene-set size within the universe
  max_size: 500
  comparisons:
    - name: ATRX_FL_and_ATRX_IFF_vs_EmptyVector
      contrast_A: ATRX_FL_vs_EmptyVector
      contrast_B: ATRX_IFF_vs_EmptyVector
```

Outputs appear under `shared_genes/{name}/`.

---

## Interpreting directionality

### DESeq2 log2FoldChange

Contrasts are defined as `[name, numerator, denominator]` in `DESeq2.contrasts`.
The **log2FoldChange (log2FC)** in every results table is always in the
numerator-over-denominator direction:

| log2FC | Meaning |
|--------|---------|
| **> 0** | Gene is **higher** in the **numerator** condition |
| **< 0** | Gene is **higher** in the **denominator** condition |

Both the volcano plot x-axis label and the MA plot subtitle state this
explicitly (e.g., `log2FC (treatment / control)`).

### Optional proteomics-integrated volcano plots

If `Proteomics.enabled: True`, the separate `DESeq2Proteomic` step writes
`deseq2/{contrast}/volcano_proteomic.pdf` for each contrast **that has an entry
in `Proteomics.deseq2_to_proteomics_comparison`**. Contrasts without a mapped
proteomics comparison are skipped (no overlay is produced for them). The plot is
restricted to genes that are significant in the mapped proteomics comparison
from the limma Excel sheet (`FDR <= Proteomics.fdr_threshold` and
`|log2FC| > Proteomics.lfc_threshold`, default `0.05` and `1.0`). RNA-significant
points are all annotated and colored by RNA/protein direction agreement:

- **green**: RNA and proteomics change in the same direction
- **red**: RNA and proteomics change in opposite directions

### GSEA Normalised Enrichment Score (NES)

GSEA ranks genes by the DESeq2 Wald statistic (preferred) or log2FC,
so the ranked list inherits the same numerator-over-denominator orientation.

| NES | Meaning |
|-----|---------|
| **> 0** | Pathway is **enriched in the numerator** condition |
| **< 0** | Pathway is **enriched in the denominator** condition |

The GSEA dotplots are **faceted into two panels**:

- *Enriched in \<numerator\> (NES > 0)*
- *Enriched in \<denominator\> (NES < 0)*

The plot subtitle states the ranking metric and the contrast direction.
Each results CSV includes `numerator`, `denominator`, `rank_metric`, and
`direction_note` columns for unambiguous downstream interpretation.

### ΔNES (compare-GSEA)

**ΔNES = NES_A − NES_B** where A and B are two contrast-specific GSEA runs.

| ΔNES | Meaning |
|------|---------|
| **> 0** | Pathway more enriched in contrast A than contrast B |
| **< 0** | Pathway more enriched in contrast B than contrast A |
| **≈ 0** | Pathway equally enriched in both contrasts |

The ΔNES barplot subtitle and per-collection CSV files include the full
definition and the numerator/denominator of each contrast so that the
directionality is unambiguous.

### Residual-rank GSEA (compare-GSEA)

**residual_rank = rank_A − rank_B** (gene-level subtraction of ranked
statistics).  fgsea is run on these residuals.

| Residual NES | Meaning |
|--------------|---------|
| **> 0** | Pathway enriched among genes that move *more* in A than B |
| **< 0** | Pathway enriched among genes that move *more* in B than A |

The residual-rank CSV files include `contrast_A`, `contrast_B`, and a
`direction_note` column with the full definition.

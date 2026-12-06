---
title: "Where Does the Brain End?"
subtitle: "Stable molecular borders and gradual transitions in a mouse brain section"
author: "Summer Malik"
output:
  html_document:
    toc: true
    toc_float: true
    toc_depth: 2
    number_sections: false
    css: term_project.css
  md_document:
    variant: gfm
    preserve_yaml: true
---

# Abstract

Brain-region clustering produces discrete groups, but gene activity may
change abruptly or gradually across neighboring areas. This project
tests whether cluster boundaries in a spatial mouse-brain dataset stay
in place across different settings and whether genes withheld from
clustering show sharp or gradual changes across those boundaries. I used
Seurat to cluster 2672 tissue spots. Across 18 runs, the algorithm found
10–18 clusters. I then checked how often neighboring spots were
separated and measured expression changes in the validation genes.

I found 927 edges that stayed separated across most runs. Of the
interfaces I could compare, 8 had sharp changes in expression, 3 changed
more gradually, and 7 had unclear patterns. Cluster pair 5/9 had high
stability (0.960) but a gradual expression profile. The average
expression difference at stable boundaries was 1.182 times that at
stable interiors; after comparing edges with similar quality
measurements, it was 1.033 times.

# Introduction

Here, “Where Does the Brain End?” means where gene activity shifts from
one brain area to another. Brain atlases divide tissue into named
regions, and clustering represents those regions as discrete groups.
Gene activity can cross these divisions: neighboring areas may share
expression patterns, or activity may change gradually across a border.
This matters when researchers compare genes or cell types by region,
because those interpretations depend on how sharply activity changes at
each border. A cluster map can make a gradual change look like a sharp
boundary, so I ask whether the boundaries are reproducible and whether
expression changes abruptly or gradually across them.

My working idea is that a boundary can repeat across runs even when gene
expression changes gradually across it. To check this, I rerun
clustering with different numbers of principal components (summaries of
gene-expression patterns), different resolutions (how finely spots are
divided into clusters), and different random starting points. I then
check whether the same neighboring spots remain in different groups.
Finally, I examine genes kept out of clustering to see whether
expression jumps at a boundary or changes gradually across several
spots. Together, these steps show how well the cluster map reflects
molecular changes in this mouse-brain section.

Spatial transcriptomics measures RNA at known positions in a tissue.
Seurat groups spots with similar expression, and I connect spots that
touch on the tissue grid to measure expression differences between
neighbors. The tissue image provides an anatomical reference for the
resulting cluster map.

## Dataset and scope

The data come from [10x Genomics Mouse Brain Serial Section 1
(Sagittal-Anterior)](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-1-0),
a sagittal section from an adult male C57BL/6 mouse. The download
includes RNA counts for each spot, the spot coordinates, and a tissue
image. Each spot captures RNA from several nearby cells, so its counts
combine their gene activity. I use the image to see where clusters fall.
An atlas or expert annotations could then connect the molecular
boundaries to named brain regions.

# Methods: Analysis workflow in R

I used Seurat to adjust for differences in spot read counts, select
genes with varying activity, summarize those patterns with principal
components (PCs), and group spots with similar expression. In the
spatial graph, each spot is a point and each edge connects two spots
that touch on the tissue grid. The edges between two cluster groups mark
their interface. I count how often the same neighboring spots land in
different clusters and compare their expression.

The main choices I made were:

- Keep spots with at least 200 detected genes and 1,000 UMIs
  (unique-molecule counts), and with no more than 30% mitochondrial
  counts.
- Split eligible genes before clustering. **Discovery genes** are used
  to form the clusters. **Validation genes** are held back and used
  later to measure expression differences across neighboring spots. The
  validation genes stay out of feature selection and clustering; both
  sets share the same total-count adjustment during normalization.
- Compare 15, 25, and 35 PCs. PCs summarize major patterns across genes;
  the number used can change which differences guide clustering. Compare
  resolutions 0.3, 0.6, and 0.9; higher resolution makes more, smaller
  clusters. Use two random seeds (random starting points for
  clustering), for 18 runs total.
- Connect spots that touch on the original Visium grid. If a spot is
  removed during quality control, its connections are removed too.
- Call an edge a stable boundary if its two spots fall in different
  clusters in at least 80% of runs. Call it a stable interior edge if
  they stay in the same cluster in at least 80% of runs.
- For each edge, calculate a combined expression difference across 1,000
  validation genes; larger values mean neighboring spots differ more. I
  use a spatial block bootstrap, which resamples groups of nearby edges,
  to estimate how much the boundary/interior comparison varies across
  the section.

I followed the general Seurat spatial workflow from the [Seurat spatial
analysis
documentation](https://satijalab.org/seurat/articles/spatial_vignette.html).
Everything in this project is implemented in R.

## Reproducibility

To reproduce the figures and tables, I run the R analysis from the
project files and then knit this report:

``` r
Rscript scripts/setup.R
Rscript scripts/download_data.R
Rscript scripts/check.R
Rscript scripts/run_analysis.R
rmarkdown::render("term_project.Rmd")
```

The report reads the tables and figures saved by the analysis. Knitting
the report updates the text and tables from those saved results.

# Results

## Quality control

Of 2695 tissue spots, 2672 were retained and 23 were removed. The
retained graph contains 7709 spatial edges.

<figure>
<img src="outputs/figures/01_qc.png"
alt="Quality-control distributions" />
<figcaption aria-hidden="true">Quality-control
distributions</figcaption>
</figure>

The red tick marks show the spots removed by the filters. They appear
across the distributions because a spot was removed if it failed any one
of the three rules. I kept the filters fairly permissive because low
counts can reflect the tissue as well as poor quality. The individual
keep/remove decisions are in `outputs/tables/spot_qc.csv`.

## How much do clustering settings change the groups?

The number of clusters ranged from 10 to 18. I used the run with 25 PCs,
resolution 0.6, and seed 925 as the reference for comparison.

``` r
run_table <- runs[, c("pcs", "resolution", "seed", "clusters", "ari_to_baseline", "boundary_jaccard_to_baseline")]
names(run_table) <- c("PCs", "Resolution", "Random seed", "Clusters", "ARI vs reference", "Boundary overlap vs reference")
knitr::kable(run_table, digits = 3)
```

| PCs | Resolution | Random seed | Clusters | ARI vs reference | Boundary overlap vs reference |
|---:|---:|---:|---:|---:|---:|
| 15 | 0.3 | 925 | 11 | 0.734 | 0.585 |
| 25 | 0.3 | 925 | 11 | 0.840 | 0.748 |
| 35 | 0.3 | 925 | 10 | 0.770 | 0.595 |
| 15 | 0.6 | 925 | 14 | 0.707 | 0.536 |
| 25 | 0.6 | 925 | 14 | 1.000 | 1.000 |
| 35 | 0.6 | 925 | 13 | 0.859 | 0.750 |
| 15 | 0.9 | 925 | 15 | 0.744 | 0.586 |
| 25 | 0.9 | 925 | 17 | 0.918 | 0.864 |
| 35 | 0.9 | 925 | 18 | 0.798 | 0.686 |
| 15 | 0.3 | 2026 | 10 | 0.698 | 0.527 |
| 25 | 0.3 | 2026 | 11 | 0.840 | 0.748 |
| 35 | 0.3 | 2026 | 10 | 0.770 | 0.595 |
| 15 | 0.6 | 2026 | 14 | 0.707 | 0.555 |
| 25 | 0.6 | 2026 | 13 | 0.901 | 0.815 |
| 35 | 0.6 | 2026 | 13 | 0.859 | 0.750 |
| 15 | 0.9 | 2026 | 15 | 0.752 | 0.604 |
| 25 | 0.9 | 2026 | 17 | 0.918 | 0.864 |
| 35 | 0.9 | 2026 | 18 | 0.795 | 0.685 |

The table shows the number of groups found in each run and how much each
run agrees with the reference run (25 PCs, resolution 0.6, seed 925). An
adjusted Rand index (ARI) of 1 means the runs put every spot in the same
group; lower values mean more spots changed groups. Boundary overlap
ranges from 0 to 1: 1 means both runs have the same boundary edges, and
0 means they have none in common.

<figure>
<img src="outputs/figures/02_clusters.png"
alt="Discovery-gene clusters on histology" />
<figcaption aria-hidden="true">Discovery-gene clusters on
histology</figcaption>
</figure>

<figure>
<img src="outputs/figures/05_clustering_agreement.png"
alt="Agreement between clustering runs" />
<figcaption aria-hidden="true">Agreement between clustering
runs</figcaption>
</figure>

Each row and column in the heatmap is one run. The diagonal cells are 1
because each run is compared with itself. Pale yellow cells show lower
agreement, while greener and bluer cells show higher agreement. Compared
with the reference run, the other runs had ARI values from 0.698 to
0.918 and boundary-overlap values from 0.527 to 0.864. Resolution 0.3
produced 10–11 clusters; resolution 0.9 produced 15–18. The plot and
table show that changing the settings changes some spot assignments,
while several runs still agree closely.

## Which boundaries repeat across runs?

927 of 7709 edges (12.0%) met the stable-boundary threshold, while 5621
met the stable-interior threshold.

<figure>
<img src="outputs/figures/03_boundary_stability.png"
alt="Boundary stability on the tissue graph" />
<figcaption aria-hidden="true">Boundary stability on the tissue
graph</figcaption>
</figure>

Each line connects two neighboring spots. Black lines have stability 0,
meaning the spots stayed in the same cluster in every run. Magenta lines
have stability around 0.5, meaning the spots changed groups in about
half the runs. Pale yellow lines have stability 1, meaning the spots
were separated in every run. The long yellow paths mark the most
repeatable cluster boundaries; magenta sections show where the boundary
shifts when settings change.

## Expression changes in validation genes

Across the 1,000 validation genes, stable boundary edges had 1.182 times
the average expression difference of stable interior edges. A spatial
block bootstrap gave an estimated range of \[1.117, 1.237\] for this
comparison across the section.

<figure>
<img src="outputs/figures/04_validation_change.png"
alt="Expression changes across neighboring spots" />
<figcaption aria-hidden="true">Expression changes across neighboring
spots</figcaption>
</figure>

Pale yellow edges mark the largest 2% of expression-change scores, and
darker edges mark smaller differences. Several of the strongest changes
fall along cluster interfaces, matching the pattern in the
boundary-stability map.

Genes with the largest boundary-to-interior expression differences were:

``` r
gene_table <- head(gene_contrasts, 12)
names(gene_table) <- c("Gene", "Mean change at boundaries", "Mean change inside clusters", "Boundary/interior ratio")
knitr::kable(gene_table, digits = 3)
```

| Gene | Mean change at boundaries | Mean change inside clusters | Boundary/interior ratio |
|:---|---:|---:|---:|
| Calm2 | 0.998 | 0.464 | 2.152 |
| Ndrg4 | 0.958 | 0.498 | 1.923 |
| Snap25 | 0.803 | 0.422 | 1.903 |
| Ppp3ca | 0.853 | 0.457 | 1.866 |
| Bc1 | 0.716 | 0.405 | 1.766 |
| Ccn2 | 0.867 | 0.495 | 1.751 |
| Atp1b1 | 0.925 | 0.529 | 1.748 |
| Ncdn | 1.028 | 0.590 | 1.743 |
| Baiap2 | 1.093 | 0.628 | 1.742 |
| Chn1 | 0.848 | 0.489 | 1.734 |
| Ppp3r1 | 1.024 | 0.592 | 1.729 |
| Snrpn | 1.026 | 0.598 | 1.717 |

This table ranks genes by how much their expression changes across
stable boundaries compared with stable interior edges. Ndrg4 and Snap25
have some of the largest ratios and are good candidates to check in more
sections.

<figure>
<img src="outputs/figures/08_heldout_genes.png"
alt="Spatial expression of the highest-ranked validation genes" />
<figcaption aria-hidden="true">Spatial expression of the highest-ranked
validation genes</figcaption>
</figure>

Snap25 and Ndrg4 have neuronal functions, which makes their patterns
worth checking alongside cell-type markers in a follow-up analysis.

## Do expression changes look sharp or gradual?

For each cluster pair with enough spots, I measured how many
spot-to-spot steps each location was from the interface. The score
combines expression across the validation genes. I compared three
patterns: no change, a sudden step at the interface, and a gradual
straight-line change across it. A pattern was labeled step-like or
gradient-like when it predicted spots at least 5% better than the
alternatives; the rest were marked unclear.

``` r
interface_counts <- data.frame(
  "Expression pattern" = c("Sharp change", "Gradual change", "Unclear"),
  "Interfaces" = as.integer(profile_counts[c("step-like", "gradient-like", "unresolved")]),
  check.names = FALSE
)
knitr::kable(interface_counts)
```

| Expression pattern | Interfaces |
|:-------------------|-----------:|
| Sharp change       |          8 |
| Gradual change     |          3 |
| Unclear            |          7 |

This table counts how many interfaces showed a sharp change, a gradual
change, or an unclear pattern.

``` r
interface_table <- profiles[, c("interface", "mean_stability", "jump_fraction", "cv_flat_mse", "cv_step_mse", "cv_linear_mse", "model_preference")]
names(interface_table) <- c("Cluster pair", "Boundary stability", "Share of change at boundary", "No-change error", "Step error", "Gradual-change error", "Best fit")
interface_table$`Best fit` <- c(
  "step-like" = "Sharp change",
  "gradient-like" = "Gradual change",
  "unresolved" = "Unclear"
)[interface_table$`Best fit`]
knitr::kable(interface_table, digits = 3)
```

| Cluster pair | Boundary stability | Share of change at boundary | No-change error | Step error | Gradual-change error | Best fit |
|:---|---:|---:|---:|---:|---:|:---|
| 0\|1 | 0.935 | 0.592 | 0.184 | 0.042 | 0.069 | Sharp change |
| 0\|12 | 0.900 | 0.271 | 0.174 | 0.038 | 0.061 | Sharp change |
| 0\|2 | 1.000 | 0.428 | 0.279 | 0.019 | 0.033 | Sharp change |
| 0\|3 | 0.647 | 0.224 | 0.244 | 0.068 | 0.071 | Unclear |
| 1\|3 | 0.882 | 0.494 | 0.278 | 0.090 | 0.127 | Sharp change |
| 1\|5 | 0.895 | 0.317 | 0.217 | 0.090 | 0.094 | Unclear |
| 10\|2 | 0.606 | 0.239 | 0.108 | 0.035 | 0.088 | Sharp change |
| 10\|3 | 0.897 | 0.283 | 0.133 | 0.074 | 0.075 | Unclear |
| 10\|5 | 0.821 | 0.376 | 0.177 | 0.041 | 0.059 | Sharp change |
| 2\|3 | 0.965 | 0.329 | NA | NA | NA | Unclear |
| 2\|4 | 0.439 | 0.137 | 0.126 | 0.048 | 0.040 | Gradual change |
| 3\|5 | 0.697 | 0.238 | NA | NA | NA | Unclear |
| 4\|7 | 0.755 | 0.292 | 0.115 | 0.036 | 0.038 | Unclear |
| 5\|6 | 0.995 | 0.448 | 0.165 | 0.025 | 0.051 | Sharp change |
| 5\|8 | 0.865 | 0.335 | 0.126 | 0.130 | 0.162 | Unclear |
| 5\|9 | 0.960 | 0.364 | 0.285 | 0.075 | 0.070 | Gradual change |
| 6\|7 | 0.613 | 0.263 | 0.103 | 0.037 | 0.028 | Gradual change |
| 8\|9 | 0.917 | 0.315 | 0.205 | 0.032 | 0.044 | Sharp change |

In the table, a cluster pair such as 5\|9 means the boundary between
cluster labels 5 and 9. Boundary stability is the fraction of runs that
separated those groups. “Share of change” is the fraction of the profile
change that occurs right at the boundary. Each error column shows how
closely one pattern predicts the observed expression; smaller values are
closer. NA means there were too few spatial blocks to calculate that
error.

<figure>
<img src="outputs/figures/06_interface_profiles.png"
alt="Expression profiles across the largest interfaces" />
<figcaption aria-hidden="true">Expression profiles across the largest
interfaces</figcaption>
</figure>

In these plots, the dashed vertical line marks the cluster interface.
The horizontal axis counts neighboring-spot steps away from it, and the
vertical axis shows the average validation-gene expression score. A
step-like line changes quickly near zero; a gradient-like line changes
over several spots. Cluster pair 5/9 is the clearest example: its mean
separation stability was 0.960, yet its expression score rose gradually
across the interface.

## Are neighboring spots more similar than random spots?

I measured the average expression-profile distance between neighboring
spots using the first 10 validation PCs. A smaller distance means
neighboring spots have more similar expression. For comparison, I
shuffled whole spot profiles across tissue locations 499 times and
recalculated the distance.

<figure>
<img src="outputs/figures/07_spatial_null.png"
alt="Global spatial organization null distribution" />
<figcaption aria-hidden="true">Global spatial organization null
distribution</figcaption>
</figure>

The real tissue’s average distance was 2.463, compared with 6.793 for
the shuffled data. The red line sits far to the left of the shuffled
values. None of the 499 shuffles produced a distance this low (p =
0.0020), showing that neighboring spots have more similar expression
than randomly placed spots.

## Does spot quality affect the result?

Edges with larger differences in sequencing depth tended to have larger
expression changes (rank correlation 0.388). The same pattern was
present for mitochondrial percentage, though it was smaller (correlation
0.206). I then compared boundary and interior edges with similar depth
and mitochondrial measurements. The expression ratio dropped from 1.182
before matching to 1.033 after matching.

# Discussion

The section has broad areas with different expression patterns, and many
of their interfaces recur across clustering settings. Changing the
number of PCs or the resolution changes some cluster assignments and the
number of clusters. The overall pattern is more consistent than the
exact location of every edge.

Cluster pair 5/9 shows how clustering can simplify a gradual change. The
algorithm repeatedly places the two sides in different clusters, while
expression changes across several neighboring spots. Both results fit
together: clustering creates distinct groups, and the validation genes
show that expression can shift gradually between them.

The raw boundary-to-interior expression ratio was 1.182. After comparing
edges with similar depth and mitochondrial measurements, it was 1.033.
That smaller difference, along with the correlations above, suggests
that spot quality contributes to the raw contrast.

This study covers one section from one mouse, and each spot combines
several cells. The results locate candidate expression transitions in
this section. Registering the tissue to a mouse-brain atlas, adding
expert annotations, and analyzing more sections would connect these
transitions to named regions and show how often they appear across
animals.

# Conclusions

- Across 18 clustering runs, the analysis produced 10–18 clusters, with
  agreement to the reference run ranging from 0.698 to 0.918 ARI.
- Of the interfaces compared, 8 had sharp expression changes, 3 had
  gradual changes, and 7 had unclear patterns. Cluster pair 5/9 had high
  stability (0.960) and a gradual expression profile.
- The average expression difference at stable boundaries was 1.182 times
  that at stable interiors; among quality-matched edges, it was 1.033
  times.
- The analysis maps candidate expression transitions in this section.
  Atlas registration and more samples would show how they line up with
  named brain regions and whether they recur across mice.

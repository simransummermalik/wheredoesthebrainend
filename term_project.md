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

For this project, I looked at whether boundaries between brain regions
stay in the same place when I change the clustering settings, and
whether gene expression changes sharply or gradually across them. I used
the 10x Genomics Mouse Brain Serial Section 1 (Sagittal-Anterior)
dataset and Seurat. I ran 18 clustering versions with different numbers
of PCs, resolutions, and random seeds. Then I checked the boundaries
using genes that were not used to make the clusters.

I kept 2672 spots and found 927 edges that were consistently separated
across runs. 8 interfaces looked step-like, 3 looked more gradual, and 7
did not clearly fit either one. Cluster pair 5/9 stood out to me. Its
boundary showed up consistently (0.960 mean stability), but its
expression pattern looked more like a gradient. So the cluster map kept
showing this boundary even though expression changed gradually across
it.

Before I accounted for spot quality, expression changes at stable
boundaries were 1.182 times higher than at stable interiors. After
matching edges with similar depth and mitochondrial percentage, the
ratio was 1.033. The difference got smaller, so spot quality may explain
part of the original result.

# Introduction

For my project, I want to investigate whether the boundaries between
different brain regions are as distinct at the molecular level as they
appear anatomically. Two neighboring regions might look similar under a
microscope but have very different gene expression, or regions we think
of as separate might gradually transition into one another. This matters
because the way we divide biological structures into regions may not
always match what is happening at the molecular level.

I use the 10x mouse brain spatial transcriptomics data and Seurat to
find gene expression patterns and map them to their positions in the
tissue. I also connect neighboring spots in a graph so I can measure how
expression changes across different areas. My main question is: which
boundaries stay in similar places when I change the clustering settings,
and does gene expression change sharply or gradually across them? I
compare the resulting edges with the tissue image, but I do not have
atlas labels or expert annotations to test whether they match named
brain regions.

## Dataset and scope

The dataset is [10x Genomics Mouse Brain Serial Section 1
(Sagittal-Anterior)](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-anterior-1-standard-1-1-0).
It is one sagittal-anterior section from an adult male C57BL/6 mouse,
analyzed with Space Ranger 1.1.0. The download includes gene counts,
spot coordinates, a tissue image, and scale factors. The source dataset
is licensed CC BY 4.0.

The data are spots, not single cells, and each spot can contain several
cells. The cluster numbers are labels from the expression analysis, not
confirmed names for brain regions. Since this is one section from one
mouse, I also cannot make a population-level claim from it.

# Methods: Analysis workflow in R

The full workflow is in `scripts/run_analysis.R`. I used Seurat for
normalization, variable-feature selection, PCA, nearest neighbors, and
Louvain clustering. The functions in `R/boundaries.R` build the Visium
spot graph, calculate how often an edge is a boundary, compare
expression on neighboring spots, and fit the simple step and gradient
models.

The main choices I made were:

- Retain tissue spots with at least 200 detected genes, 1,000 UMIs, and
  at most 30% mitochondrial counts.
- Exclude mitochondrial and ribosomal genes from discovery and
  validation features while retaining their counts for QC.
- Split the eligible genes before feature selection. **Discovery genes**
  are the genes used to choose variable features and make the clusters.
  **Validation genes** are a separate set used to check expression
  changes after clustering. This is not a fully independent check
  because normalization still uses total counts across genes.
- Compare 15, 25, and 35 PCs; resolutions 0.3, 0.6, and 0.9; and seeds
  925 and 2026, for 18 runs.
- Connect immediate neighbors on the original Visium hexagonal lattice.
  Missing or QC-removed spots are not bridged with artificial
  nearest-neighbor edges.
- Define stable boundary edges as separated in at least 80% of runs and
  stable interior edges as separated in at most 20% of runs.
- Score each edge using the root mean squared change across 1,000
  high-variance validation genes.

I followed the general Seurat spatial workflow from the [Seurat spatial
analysis
documentation](https://satijalab.org/seurat/articles/spatial_vignette.html).
Everything in this project is implemented in R.

## Reproducibility

The analysis code is in `scripts/run_analysis.R`, with graph and
boundary functions in `R/boundaries.R`. From the project root, I run the
setup and analysis scripts first, then knit this report:

``` r
Rscript scripts/setup.R
Rscript scripts/download_data.R
Rscript scripts/check.R
Rscript scripts/run_analysis.R
rmarkdown::render("term_project.Rmd")
```

The report reads the saved tables and figures from `outputs/` so
knitting does not rerun all 18 clustering runs.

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

## Clustering sensitivity

The number of clusters ranged from 10 to 18. The baseline was 25 PCs,
resolution 0.6, and seed 925. Adjusted Rand index compares spot
partitions without depending on cluster numbering; boundary Jaccard
compares the physical edges cut by each run with the baseline.

``` r
knitr::kable(runs[, c("pcs", "resolution", "seed", "clusters", "ari_to_baseline", "boundary_jaccard_to_baseline")], digits = 3)
```

| pcs | resolution | seed | clusters | ari_to_baseline | boundary_jaccard_to_baseline |
|----:|-----------:|-----:|---------:|----------------:|-----------------------------:|
|  15 |        0.3 |  925 |       11 |           0.734 |                        0.585 |
|  25 |        0.3 |  925 |       11 |           0.840 |                        0.748 |
|  35 |        0.3 |  925 |       10 |           0.770 |                        0.595 |
|  15 |        0.6 |  925 |       14 |           0.707 |                        0.536 |
|  25 |        0.6 |  925 |       14 |           1.000 |                        1.000 |
|  35 |        0.6 |  925 |       13 |           0.859 |                        0.750 |
|  15 |        0.9 |  925 |       15 |           0.744 |                        0.586 |
|  25 |        0.9 |  925 |       17 |           0.918 |                        0.864 |
|  35 |        0.9 |  925 |       18 |           0.798 |                        0.686 |
|  15 |        0.3 | 2026 |       10 |           0.698 |                        0.527 |
|  25 |        0.3 | 2026 |       11 |           0.840 |                        0.748 |
|  35 |        0.3 | 2026 |       10 |           0.770 |                        0.595 |
|  15 |        0.6 | 2026 |       14 |           0.707 |                        0.555 |
|  25 |        0.6 | 2026 |       13 |           0.901 |                        0.815 |
|  35 |        0.6 | 2026 |       13 |           0.859 |                        0.750 |
|  15 |        0.9 | 2026 |       15 |           0.752 |                        0.604 |
|  25 |        0.9 | 2026 |       17 |           0.918 |                        0.864 |
|  35 |        0.9 | 2026 |       18 |           0.795 |                        0.685 |

The table gives the number of clusters in each run and compares each run
with the baseline (25 PCs, resolution 0.6, seed 925). The adjusted Rand
index (ARI) compares spot assignments; boundary Jaccard compares which
neighboring spots were split into different clusters.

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

In the heatmap, each row and column is one clustering run. The diagonal
is 1 because each run is being compared with itself. Pale yellow cells
mean lower agreement; greener and bluer cells mean higher agreement. The
table shows that, compared with the baseline, the other runs had ARI
values from 0.698 to 0.918 and boundary Jaccard values from 0.527 to
0.864. The number of clusters also rose from 10–11 at resolution 0.3 to
15–18 at resolution 0.9. This tells me that the exact cluster map
depends on the settings, even though some runs produce similar
partitions. The scores measure agreement among these runs; they do not
say whether a boundary is anatomically correct.

## Stable and unstable spatial interfaces

927 of 7709 edges (12.0%) met the stable-boundary threshold, while 5621
met the stable-interior threshold.

<figure>
<img src="outputs/figures/03_boundary_stability.png"
alt="Boundary stability on the tissue graph" />
<figcaption aria-hidden="true">Boundary stability on the tissue
graph</figcaption>
</figure>

Each line in the figure connects two neighboring spots. Black lines have
stability 0: the spots stayed in the same cluster in every run. Magenta
lines are around 0.5 and changed with the settings. Pale yellow lines
have stability 1: the spots were assigned to different clusters in every
run. The yellow lines form some long, continuous paths across the
tissue, while magenta sections mark places where the boundary is less
consistent. These lines show which cluster edges repeat across runs;
they do not confirm anatomical borders.

## Held-out expression changes

Stable boundary edges had 1.182 times the average held-out expression
change of stable interior edges. The spatial block bootstrap interval
was \[1.117, 1.237\]. This only describes uncertainty within this one
section. It is not a confidence interval across mice.

<figure>
<img src="outputs/figures/04_validation_change.png"
alt="Held-out expression changes on the tissue graph" />
<figcaption aria-hidden="true">Held-out expression changes on the tissue
graph</figcaption>
</figure>

The pale yellow edges mark the largest 2% of expression-change scores;
the darker edges mark smaller changes. The strongest changes appear in
some of the same areas as cluster interfaces, but this map alone does
not show that the changes are caused by a biological boundary.

The highest descriptive gene ratios were:

``` r
knitr::kable(head(gene_contrasts, 12), digits = 3)
```

| gene   | mean_abs_change_boundary | mean_abs_change_interior | ratio |
|:-------|-------------------------:|-------------------------:|------:|
| Calm2  |                    0.998 |                    0.464 | 2.152 |
| Ndrg4  |                    0.958 |                    0.498 | 1.923 |
| Snap25 |                    0.803 |                    0.422 | 1.903 |
| Ppp3ca |                    0.853 |                    0.457 | 1.866 |
| Bc1    |                    0.716 |                    0.405 | 1.766 |
| Ccn2   |                    0.867 |                    0.495 | 1.751 |
| Atp1b1 |                    0.925 |                    0.529 | 1.748 |
| Ncdn   |                    1.028 |                    0.590 | 1.743 |
| Baiap2 |                    1.093 |                    0.628 | 1.742 |
| Chn1   |                    0.848 |                    0.489 | 1.734 |
| Ppp3r1 |                    1.024 |                    0.592 | 1.729 |
| Snrpn  |                    1.026 |                    0.598 | 1.717 |

This table ranks genes by their descriptive boundary-to-interior
expression ratios. The ranking is a way to choose genes to inspect; it
is not a significance test.

<figure>
<img src="outputs/figures/08_heldout_genes.png"
alt="Spatial expression of the highest-ranked held-out genes" />
<figcaption aria-hidden="true">Spatial expression of the highest-ranked
held-out genes</figcaption>
</figure>

Snap25 and Ndrg4 stood out as possible follow-up genes because they are
connected to nervous-system or neuronal functions. I would need more
evidence before using them to name a brain region or explain why a
boundary exists.

## Step-like versus gradient-like interfaces

For each cluster pair with enough spots, I measured graph distance
moving away from the interface on both sides. I made an expression score
from the held-out genes and compared three simple models: no change, a
step, and a straight-line trend. I called a profile step-like or
gradient-like only when its prediction error was at least 5% lower than
the other two models. Otherwise I left it unresolved.

``` r
knitr::kable(as.data.frame(profile_counts), col.names = c("profile", "interfaces"))
```

| profile       | interfaces |
|:--------------|-----------:|
| gradient-like |          3 |
| step-like     |          8 |
| unresolved    |          7 |

This table counts how many interfaces were classified as step-like,
gradient-like, or unresolved by the model comparison.

``` r
knitr::kable(profiles[, c("interface", "mean_stability", "jump_fraction", "cv_flat_mse", "cv_step_mse", "cv_linear_mse", "model_preference")], digits = 3)
```

| interface | mean_stability | jump_fraction | cv_flat_mse | cv_step_mse | cv_linear_mse | model_preference |
|:---|---:|---:|---:|---:|---:|:---|
| 0\|1 | 0.935 | 0.592 | 0.184 | 0.042 | 0.069 | step-like |
| 0\|12 | 0.900 | 0.271 | 0.174 | 0.038 | 0.061 | step-like |
| 0\|2 | 1.000 | 0.428 | 0.279 | 0.019 | 0.033 | step-like |
| 0\|3 | 0.647 | 0.224 | 0.244 | 0.068 | 0.071 | unresolved |
| 1\|3 | 0.882 | 0.494 | 0.278 | 0.090 | 0.127 | step-like |
| 1\|5 | 0.895 | 0.317 | 0.217 | 0.090 | 0.094 | unresolved |
| 10\|2 | 0.606 | 0.239 | 0.108 | 0.035 | 0.088 | step-like |
| 10\|3 | 0.897 | 0.283 | 0.133 | 0.074 | 0.075 | unresolved |
| 10\|5 | 0.821 | 0.376 | 0.177 | 0.041 | 0.059 | step-like |
| 2\|3 | 0.965 | 0.329 | NA | NA | NA | unresolved |
| 2\|4 | 0.439 | 0.137 | 0.126 | 0.048 | 0.040 | gradient-like |
| 3\|5 | 0.697 | 0.238 | NA | NA | NA | unresolved |
| 4\|7 | 0.755 | 0.292 | 0.115 | 0.036 | 0.038 | unresolved |
| 5\|6 | 0.995 | 0.448 | 0.165 | 0.025 | 0.051 | step-like |
| 5\|8 | 0.865 | 0.335 | 0.126 | 0.130 | 0.162 | unresolved |
| 5\|9 | 0.960 | 0.364 | 0.285 | 0.075 | 0.070 | gradient-like |
| 6\|7 | 0.613 | 0.263 | 0.103 | 0.037 | 0.028 | gradient-like |
| 8\|9 | 0.917 | 0.315 | 0.205 | 0.032 | 0.044 | step-like |

This table shows the separation stability and cross-validation errors
for each interface. Lower prediction error means a better fit for that
profile, subject to the 5% rule described above.

<figure>
<img src="outputs/figures/06_interface_profiles.png"
alt="Expression profiles across the largest interfaces" />
<figcaption aria-hidden="true">Expression profiles across the largest
interfaces</figcaption>
</figure>

Cluster pair 5/9 is the clearest example of what I was looking for. Its
mean separation stability was 0.960, but the profile favored a gradient.
So this boundary keeps appearing in the cluster results, even though the
expression change across it is not an obvious jump.

This does not prove that cells change continuously. Some profiles can
combine separate pieces of the same cluster boundary. Mixed-cell spots,
curved boundaries, and nearby domains can also affect the fits. The
graph hops are not exact micrometer distances.

## Overall spatial organization

The observed mean neighboring distance in the first 10 held-out PCs was
2.463, compared with a position-shuffled null mean of 6.793. The
lower-tail Monte Carlo p-value was 0.0020 using 499 permutations.

<figure>
<img src="outputs/figures/07_spatial_null.png"
alt="Global spatial organization null distribution" />
<figcaption aria-hidden="true">Global spatial organization null
distribution</figcaption>
</figure>

The observed distance is far below the position-shuffled values (2.463
versus a null mean of 6.793, 499 permutations, p = 0.0020). Neighboring
spots therefore have more similar held-out expression profiles than
expected after shuffling spots across the tissue. This is evidence of
overall spatial organization, not a test of any one boundary or a match
to anatomical labels.

## Quality-matched sensitivity analysis

Held-out expression change was related to absolute log-depth change
(0.388) and absolute mitochondrial-percentage change (0.206). Because of
that, I did an extra comparison that grouped edges with similar depth
and mitochondrial values before comparing boundaries and interiors.

The matched ratio was 1.033, compared with 1.182 before matching. This
made the original contrast look weaker. The matching is rough and
descriptive, so it does not remove every technical effect or prove
causality.

# Discussion

The results suggest that the brain section has spatially organized
expression patterns, and that many cluster interfaces recur across the
settings I tried. But the cluster map is not completely fixed: the
number and placement of clusters shift when I change PCs and resolution.
I would treat edges repeated across runs as stronger candidates for
follow-up, not as confirmed anatomy.

The step-versus-gradient results also show why a cluster boundary can be
misleading. Cluster pair 5/9 was separated in nearly all runs, but its
held-out expression profile fit a gradual change better than a step. So
a stable edge in the cluster map does not necessarily mean expression
jumps sharply at that spot. These profiles are at Visium spot
resolution; they cannot establish that individual cells transition
continuously.

The raw boundary-to-interior expression contrast was larger than the
quality-matched contrast. Since expression changes were also related to
depth and mitochondrial-percentage differences, part of the raw contrast
may reflect spot quality. The matching was added after those
associations appeared, and it is only a descriptive sensitivity check.

This analysis uses one section from one mouse, and each spot can contain
several cells. I also do not have atlas labels or expert histology
annotations, so I have not formally tested whether the molecular edges
match named brain regions. To answer that part more directly, I would
register the section to a mouse-brain atlas or add blinded histology
annotations, then repeat the analysis on additional sections and
animals.

# Conclusions

- Across 18 clustering runs, the analysis produced 10–18 clusters.
  Agreement with the baseline varied (0.698–0.918 ARI), so the exact
  partition depends on the settings.
- Of the interfaces with enough spots for profile comparison, 8 were
  step-like, 3 were gradient-like, and 7 were unresolved. Cluster pair
  5/9 was highly stable (0.960) but had a gradient-like profile.
- The boundary/interior expression ratio fell from 1.182 before matching
  to 1.033 in the quality-matched comparison.
- This one-section analysis identifies candidate molecular interfaces.
  It does not establish where named anatomical regions begin or end.

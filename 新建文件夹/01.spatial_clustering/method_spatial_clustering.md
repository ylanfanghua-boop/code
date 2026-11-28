# Methods

## 1. Spatial transcriptome data and binning

Spatial transcriptome (ST) libraries were generated from longitudinal sections of
the maize stem with the Stereo-seq platform (BGI) and processed with the SAW
pipeline (v8.0.1). Sequenced reads were filtered, aligned to the *Zea mays*
B73 reference genome and assigned to square bins of 80 × 80 DNB (bin80) units,
which correspond to the multi-cell resolution used throughout this study.
For each tissue section, a bin × gene count matrix was exported together with
the physical coordinates of the bin centres, and all four sections
(`V6_internode`, `V6_node`, `V8_internode_down`, `V8_internode_up`) were
analysed with the same parameter set.

*[Insert the number of bins and genes retained per section; both values are
printed in the run log of the per-sample step.]*

## 2. Quality control

For every section, three per-bin quality metrics were computed: the total number
of unique molecular identifiers (UMIs), the number of detected genes and the
mitochondrial fraction, defined as the sum of the counts assigned to
mitochondrial genes divided by the total counts of that bin. Bins were retained
when they met all of the following criteria: 200 ≤ UMI counts ≤ 20,000,
100 ≤ detected genes ≤ 6,000 and mitochondrial fraction ≤ 20 %. Genes detected
in fewer than 10 bins were discarded. When a gene-set score was configured
(e.g. a chloroplast score, computed as the summed counts of the gene set divided
by the total counts of the bin), bins above the configured score threshold were
removed in the same step. Quality metrics were inspected before and after
filtering with violin plots and with scatter plots of total counts against the
number of detected genes and against the mitochondrial fraction, annotated with
the corresponding Pearson correlation coefficient.

## 3. Normalisation and feature selection

Count matrices were normalised with the Scanpy implementation of library-size
normalisation and then log-transformed with `log1p` (natural logarithm). In the
per-sample step, no fixed target sum was imposed and each bin was scaled to the
median number of counts per bin without excluding highly expressed genes; in the
integration step, the raw count layer was re-normalised to 10,000 counts per bin
so that all sections were placed on the same scale before merging. Non-finite
values generated during normalisation (e.g. bins with zero counts) were replaced
by zero (integration step: 0.0001).

Highly variable genes (HVGs) were selected on the raw counts with the
`seurat_v3` flavour of Scanpy, retaining the 3,000 most variable genes.
Mitochondrial, ribosomal and chloroplast genes were then removed from the HVG
list (the genes remained in the matrix and were kept for marker detection), and
the expression matrix was Z-score scaled gene-wise with the maximum value
clipped at 10 to limit the influence of extreme values.

## 4. Dimensionality reduction and clustering

Principal component analysis (PCA) was performed on the scaled HVG matrix using
the ARPACK solver and the first 30 principal components (PCs) were retained.
A k-nearest-neighbour (kNN) graph was built on the first 30 PCs with
*k* = 30 neighbours, and the neighbourhood graph was embedded with t-distributed
stochastic neighbour embedding (t-SNE; perplexity = 30) and with uniform
manifold approximation and projection (UMAP; `min_dist` = 0.3). Bins were
clustered with the Leiden algorithm at resolution 0.15, and the resulting
clusters were inspected jointly in the transcriptome embedding and in the
original spatial coordinates.

## 5. Multi-sample integration

The four single-sample objects were merged gene-wise (outer join), with the
section of origin stored as a `batch` column and cell (bin) identifiers suffixed
with the sample name to avoid collisions. After the common normalisation and
HVG selection described above, PCA was recomputed on the merged object (30 PCs)
and batch effects between sections were corrected with Harmony (diversity
penalty θ = 2, maximum of 20 iterations), using the sample label as the batch
variable. The neighbourhood graph, t-SNE, UMAP and Leiden clustering
(resolution 0.15) of the integrated object were all recomputed on the Harmony
embedding.

The efficiency of the correction was evaluated at the level of the local
neighbourhood structure. For every bin, its *k* = 30 nearest neighbours were
identified in the PCA space before and after Harmony, and the mixing score was
defined as the fraction of neighbours belonging to a different section,

$$
m = 1 - \frac{1}{n}\sum_{i=1}^{n}\frac{1}{k}\sum_{j \in N_k(i)} \mathbf{1}\left[b_j = b_i\right],
$$

where $b_i$ is the section label of bin *i* and $N_k(i)$ its *k* nearest
neighbours; *m* approaches 1 when the sections are perfectly intermixed and 0
when they remain separated. The score was reported together with the
corresponding PCA and UMAP projections coloured by section, both before and
after correction, and was used to verify that batches were mixed without
collapsing the biological structure.

## 6. Cluster markers

Cluster markers were identified with the Wilcoxon rank-sum test implemented in
Scanpy (`rank_genes_groups`, one cluster versus all remaining clusters, two-sided
with tie correction) on the log-normalised expression layer, recording for each
gene the log2 fold change, the (adjusted) *P* value and the fraction of
expressing bins in the cluster and in the remaining bins. Genes were retained as
markers when they satisfied all of the following conditions:
log2 fold change ≥ log2(1.2) (i.e. ≥ 0.263), *P* ≤ 0.05 (Benjamini–Hochberg
adjusted *P* when the adjusted value was configured), fraction of expressing bins
in the cluster ≥ 0.2 and an excess detection fraction (difference between the
expression fractions inside and outside the cluster) ≥ 0.01. The five top-ranked
markers per cluster were used for dot plots, heatmaps, violin plots and spatial
expression maps, and the complete marker tables were exported for all clusters.

## 7. Differential expression between sections

Within the integrated object, differentially expressed genes between the
experimental and the control sections were tested separately in every cluster.
For each cluster, the log-normalised expression matrix was subset to the bins of
that cluster, a two-level grouping variable (case versus control) was created and
the comparison was performed with the Wilcoxon rank-sum test (two-sided, tie
correction). Clusters containing two or fewer bins in either group were not
tested. Up-regulated genes required log2 fold change ≥ log2(1.2) and *P* ≤ 0.05,
and down-regulated genes log2 fold change ≤ −log2(1.2) with *P* ≤ 0.05; the
detection-fraction filter applied to cluster markers was deliberately omitted for
this between-group comparison so that lowly but specifically expressed genes were
not discarded. Results were summarised per cluster (top five genes per direction)
and visualised as dot plots, violin plots and spatial maps of the lead genes.

## 8. Cluster annotation

Clusters were annotated by combining the ranked marker genes of each cluster with
the spatial distribution of these markers, so that clusters were assigned to
anatomical regions of the stem (ground tissue, xylem-associated region,
phloem-associated region, epidermis-associated region and tiller bud / ear
primordium) only when both the transcriptional signature and
the anatomical position were consistent. The final annotation was fixed as
cluster 0 = GT (ground tissue), 1 = Xyl (xylem-associated region), 2 = Phl
(phloem-associated region), 3 = Epi (epidermis-associated region) and 4 = TB_EP
(TB/EP, tiller bud / ear primordium), and this mapping is used unchanged in
every downstream analysis. Automatic annotation (SingleR or CellTypist, as
configured) was used as an independent reference for the marker based
assignment.

## 9. Implementation, parameters and software

All analyses were carried out in Python 3 with Scanpy (vX.X.X) and AnnData
(vX.X.X) on the bin × gene matrices; batch correction used Harmony (harmonypy
vX.X.X), clustering used the Leiden algorithm (leidenalg vX.X.X), and numerical
operations relied on SciPy (vX.X.X) and NumPy (vX.X.X). Figures were generated
with Matplotlib (vX.X.X). The complete parameter set is given in
Supplementary Table S1 and the analysis scripts are provided in the code
repository.

| Step | Parameter | Value |
| --- | --- | --- |
| Binning | bin size | 80 × 80 DNB (bin80) |
| QC | UMI counts per bin | 200 – 20,000 |
| QC | detected genes per bin | 100 – 6,000 |
| QC | mitochondrial fraction | ≤ 20 % |
| QC | minimum bins per gene | 10 |
| Normalisation | method | library size, `log1p` |
| Normalisation | target sum (per-sample / integration) | median counts / 10,000 |
| HVG | number of genes | 3,000 (`seurat_v3`, raw counts) |
| HVG | excluded gene sets | mitochondrial, ribosomal, chloroplast |
| Scaling | method | Z-score, clipped at 10 |
| PCA | components | 30 (ARPACK) |
| Graph | neighbours (*k*) / PCs | 30 / 30 |
| Embedding | t-SNE perplexity / UMAP `min_dist` | 30 / 0.3 |
| Clustering | Leiden resolution | 0.15 |
| Integration | method | Harmony, θ = 2, 20 iterations |
| Integration | batch variable | tissue section (`batch`) |
| Integration | mixing metric | kNN (*k* = 30), fraction of cross-section neighbours |
| Cluster markers | test | Wilcoxon rank-sum, cluster vs rest |
| Cluster markers | thresholds | log2FC ≥ 0.263, *P* ≤ 0.05, expression fraction ≥ 0.2, Δfraction ≥ 0.01 |
| Between-section DE | test | Wilcoxon rank-sum, case vs control per cluster |
| Between-section DE | thresholds | \|log2FC\| ≥ 0.263, *P* ≤ 0.05, > 2 bins per group |
| Markers shown | per cluster / per direction | 5 / 5 |

## References

1. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene
   expression data analysis. *Genome Biology* 2018;19:15.
2. Stuart T, Butler A, Hoffman P, et al. Comprehensive integration of
   single-cell data. *Cell* 2019;177:1888–1902. (HVG selection, `seurat_v3`)
3. Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate
   integration of single-cell data with Harmony. *Nature Methods*
   2019;16:1289–1296.
4. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing
   well-connected communities. *Scientific Reports* 2019;9:5233.
5. van der Maaten L, Hinton G. Visualizing data using t-SNE. *Journal of
   Machine Learning Research* 2008;9:2579–2605.
6. McInnes L, Healy J, Melville J. UMAP: uniform manifold approximation and
   projection for dimension reduction. *arXiv* 2018;1802.03426.
7. Aran D, Looney AP, Liu L, et al. Reference-based analysis of lung
   single-cell sequencing reveals a transitional profibrotic macrophage.
   *Nature Immunology* 2019;20:163–172. (SingleR)
8. Ianevski A, Giri AK, Aittokallio T. Fully-automated and ultra-fast cell-type
   identification using specific marker combinations from single-cell
   transcriptomic data. *Nature Communications* 2022;13:1246. (CellTypist)

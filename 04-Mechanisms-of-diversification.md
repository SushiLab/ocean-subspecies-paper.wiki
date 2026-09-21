On this wiki, we provide a detailed explanation and walk through of the main analysis employed to elucidate the mechanisms of diversification of subspecies.

The code to run this complete analysis and reproduce the findings presented in the manuscript can be found under the scripts directory of this repository: 

R - jupyter notebook version: [mechanisms_of_diversification.ipynb](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/mechanisms_of_diversification.ipynb)

R - markdown version: [mechanisms_of_diversification.Rmd](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/mechanisms_of_diversification.Rmd)

In this wiki, we describe the "mechanisms of diversification" analysis: the core downstream analysis of the manuscript, addressing how subspecies within a species differ in gene content and in nucleotide-level selective pressure, and whether these two axes of divergence are coupled to one another and to genome-wide (SNV) divergence.

This analysis operates on the final, filtered species/subspecies/sample table (explained on [03 Filtering species](https://github.com/SushiLab/ocean-subspecies-paper/wiki/03-Filtering-species), together with the filtered, annotated gene catalog. It is implemented across two notebooks (provided as paired `.Rmd`/`.ipynb` files):

- **Defining the subspecies core genome:** [define_core_genomes.Rmd](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/define_core_genomes.Rmd) / [define_core_genomes.ipynb](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/define_core_genomes.ipynb)
- **The main analysis:** [mechanisms_of_diversification.Rmd](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/mechanisms_of_diversification.Rmd) / [mechanisms_of_diversification.ipynb](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/mechanisms_of_diversification.ipynb)

# Defining the subspecies core genome

Before any comparison between subspecies is meaningful, each subspecies' own core genome must be defined independently of the genome-based core genome used earlier for coverage filtering ([Species selection and core genome definition](https://github.com/SushiLab/ocean-subspecies-paper/wiki/01-Species-selection-and-core-genome-definition). Here, "core" is defined empirically from detection **prevalence across a subspecies' own samples**, at the gene cluster, Pfam family, and KEGG ortholog level.

For each subspecies, the prevalence of every gene cluster (and, separately, every Pfam family and KEGG ortholog) across its assigned samples is calculated and binned at 1% intervals. The first and second inflection points in this distribution - the largest shifts in counts between adjacent bins - are identified, consistently falling between the 98-99% prevalence bins. The subspecies core genome is defined as gene clusters (and, separately, Pfam families and KEGG orthologs) detected in **≥99% of a subspecies' samples**. This same procedure is applied at the species level, independently, to define each species' own gene cluster core genome (used, for example, to identify genes that are core to every subspecies of a species - "Universal" genes - for the nucleotide-selection analysis below).

# Variance partitioning of pN/pS

To establish at what biological level pN/pS variation is primarily structured, non-synonymous to synonymous polymorphism ratios (pN/pS) are calculated for every gene cluster, in every sample, restricted to gene clusters that are core across every subspecies of a species (i.e. conserved at the species level). A generalized linear mixed-effects model with a Tweedie error distribution and log link (`glmmTMB`) is fitted to these pN/pS values, with random intercepts for species, subspecies nested within species, and gene identity. A Tweedie distribution is used specifically because pN/pS values combine a substantial point mass at exactly zero (genes with no observed non-synonymous polymorphisms) with a continuous distribution of positive values - a compound structure that a Gaussian model on log-transformed values cannot represent without introducing an artificial discontinuity via an arbitrary pseudocount. The variance attributable to each random-effect term is read directly from the fitted model's conditional-model variance components.

# Testing for subspecies-level structure in pN/pS

Independent of the variance-partitioning model, mean pN/pS values are calculated per gene cluster at both the species and the subspecies level, and compared using a Kruskal-Wallis rank-sum test (per species, across its subspecies), with effect size quantified as epsilon-squared. This provides a simple, per-species answer to whether pN/pS is significantly structured by subspecies at all, independent of any particular gene.

# Identifying genes under diversifying or subspecies-specific selection

Working from the species-level "Universal" core gene clusters (present in every subspecies), two complementary signals of adaptive selection are extracted for each gene cluster (and, separately, summarised to the Pfam family and KEGG ortholog level):

**Diversifying selection:** a gene cluster shows evidence of diversifying selection if its mean pN/pS exceeds 1 in at least one subspecies.

**Significant subspecies-specific fold-change:** restricted to gene clusters detected in at least 3 samples in at least 2 subspecies of the same species, fold-change is calculated as the ratio between the highest and lowest mean pN/pS across a species' subspecies. Significance is assessed via a permutation test: sample-to-subspecies assignments are randomly shuffled within each gene cluster (500 permutations), the fold-change is recomputed under each permutation to build a null distribution, and an empirical p-value is calculated as the proportion of permutations whose null fold-change equals or exceeds the observed value. P-values are corrected for multiple testing across all gene clusters tested within a species using the Benjamini-Hochberg procedure.

# KEGG pathway and metabolism enrichment

The KEGG ortholog annotations of gene clusters identified above - separately for the diversifying-selection set and the significant-fold-change set - are used to retrieve KEGG pathway and metabolism category annotations via the `KEGGREST` package. To test whether either gene set is enriched for particular pathways or metabolism categories, a species-stratified permutation test is used: for each of 500 permutations, gene category labels (none / subspecies-specific / species-wide for the diversifying-selection analysis, or significant / non-significant for the fold-change analysis) are randomly shuffled among a species' own core genes, preserving the number of genes in each category, and the number of genes falling within a given pathway or metabolism category under this randomisation is recorded to build a null distribution. Empirical p-values are calculated as the proportion of permutations whose null count equals or exceeds the observed count, followed by Benjamini-Hochberg correction.

# Gene-content divergence and its coupling to SNV distance

Variation in core genomic content between subspecies of the same species is quantified using Jaccard distances, calculated independently for gene cluster and Pfam family content, both at the subspecies level (one distance per subspecies pair) and at the sample-pairwise level (one distance per sample pair, categorised as within- or between-subspecies).

To determine whether gene-content divergence is coupled to nucleotide-level (SNV) divergence, sample-pairwise Jaccard distances are compared against sample-pairwise SNV distances. Because both distance types combine within-species signal with between-species differences in baseline divergence rate, this relationship is modelled with a random intercept for species throughout. Three functional forms are compared - linear and quadratic mixed-effects models (`lme4`) and a generalised additive model with a thin-plate spline on SNV distance and a species-level random-effect smooth (`mgcv::gam`, k = 5) - and the best fit is selected by AIC (with a likelihood-ratio test for the nested linear-vs-quadratic comparison). The additive model is consistently favoured, capturing a non-linear increase in Jaccard distance that plateaus at higher SNV divergence; the top 1% of SNV-distance values are excluded prior to the final fit, since this sparsely-sampled tail disproportionately influences the fitted smooth. Marginal (SNV-distance smooth alone) and conditional (smooth + species identity) R² values are calculated following Nakagawa & Schielzeth.

# Bringing it together

A final integrated figure combines the gene/Pfam core-genome size distributions, the subspecies Jaccard-distance summary, the SNV-vs-Jaccard-distance relationship, and the species-level pN/pS distribution and selection-signature summary into a single composite panel, assembled with `patchwork`.
In this wiki, we outline how species x sample coverage is calculated and used to select, from the already-computed SNV-based subspecies delineation output, the final set of species, samples, and subspecies assignments that underpin all downstream analyses.

**Note on ordering:** the [subspecies identification framework](https://github.com/SushiLab/ocean-subspecies-paper/wiki/01-Subspecies-identification-framework) (SNV calling, phaseability, UMAP embedding, HDBSCAN clustering) has already been run at the point this stage begins, for every species with more than 10 recovered MAGs. The coverage calculation and filtering described here is therefore a **post-hoc selection step**, not a pre-condition for SNV calling itself: it determines which of those already-computed species/sample/subspecies results are of sufficient quality to carry forward into downstream analysis, rather than gating which species enter the identification framework in the first place.

This stage comprises two parts:

1. **Coverage calculation** - horizontal coverage (breadth: what fraction of a species' core genome is detected in a sample) and vertical coverage (depth: how abundant a species is in a sample) are each computed independently, from different underlying data sources.
2. **Post-pipeline filtering** - a three-stage funnel that uses these coverage values, together with the phaseability and subspecies-clustering outputs already produced by the identification framework, to select the final set of species, samples, and subspecies assignments.

# Coverage calculation

## Preparing the detection dataset

To filter samples and species based on their horizontal coverage we first need to know, for every species' core gene, whether it was detected in each sample - but the raw gene catalog quantification profiles are wide tables (one column per sample, one row per gene, spanning the *entire* gene catalog) that are impractical to query directly at this scale. A separate conversion step reshapes these into a sparse, queryable detection dataset first.

**Script:** [compute-gene-catalog-detection.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/compute-gene-catalog-detection.py)

Each raw profile file is processed through a fully lazy scan -> rename -> unpivot -> filter -> write pipeline: the wide table is unpivoted to long (`Gene_catalog_rep`, `Sample`, `Abundance`), and only detected pairs (`Abundance > 0`) are retained. Because this uses a streaming engine throughout, the full wide or unpivoted table is never materialised in memory at any point, even though the underlying dataset spans billions of gene x sample combinations.

**Output:** `GENE-CATALOG-FULL-DETECTION.parquet`, a directory of one Parquet part-file per input profile file, read back as a single logical dataset by `compute-horizontal-coverage.py` via `pl.scan_parquet(.../*.parquet")`.

## Horizontal coverage

Horizontal coverage is assessed against each species' **genome-derived** core genome: the set of gene catalog representatives found in ≥75% of that species' recovered MAGs, using a precomputed pangenome assignment built from all of a species' MAGs.

**Script:** [compute-horizontal-coverage.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/compute-horizontal-coverage.py)

For each species, this script produces a table indicating the fraction of that species' core genes detected in each of its samples. The species' core gene catalog representatives are extracted from the precomputed pangenome table described above, and detection is checked against a precomputed, per-sample gene detection dataset. Because this detection dataset spans the full gene catalog across every sample (on the order of billions of rows), it is never loaded into memory in full: it is scanned lazily and filtered to only the core gene IDs of interest before being read, using Parquet's per-file statistics to skip chunks that cannot contain a match. The resulting table is consumed directly by `filter_species_samples.py` (below).

Species/samples with zero detected core genes are explicitly represented as `frac_core_detected = 0` in the output (by first expanding to the full Species x Sample grid) rather than being excluded from the table.

**Output:** `horizontal-coverage-per-sample-per-species.tsv` (`Species`, `Sample`, `n_detected`, `n_core`, `frac_core_detected`)

## Vertical coverage

Vertical coverage is assessed from precomputed mOTUs profiles, which estimate species abundance from universal single-copy marker genes, independent of the gene catalog used for horizontal coverage.

**Script:** [compute-vertical-coverage.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/compute-vertical-coverage.py)

Each species is matched to one or more mOTUs. For those that match more than one mOTU, we take the maximum coverage across their candidate matches per sample, rather than summing, to avoid double-counting). 

Separately, genomes reconstructed as MAGs are cross-referenced by species and sample, producing an `is_mag_reconstructed` flag per (Species, Sample) pair alongside the coverage value itself.

**Output:** `vertical-coverage-per-sample-per-species.tsv` (`Species`, `Sample`, `vertical_coverage`, `is_mag_reconstructed`)

# Post-pipeline filtering

Once coverage, phaseability, and subspecies-clustering outputs are all available, a single script applies the full chain of retention criteria and produces the final species/subspecies/sample table used in downstream analysis.

Note that the tables required to run this, and included in the example command below, are provided on our [Zenodo repository](https://zenodo.org/records/22705862).

**Script:** [filter_species_samples.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/filter_species_samples.py)

**Code:**
```
python filter_species_samples.py \
    --coverage MERGED-COVERAGE-PER-SAMPLE-PER-SPECIES.tsv \
    --phaseability PHASEABILITY-MERGED-SUMMARY.tsv \
    --subspecies_summary SUBSPECIES-SUMMARY.tsv \
    -o "SPECIES-SUBSPECIES-SAMPLE.tsv"
```

Filtering proceeds in three stages, each narrowing the set of species and/or samples carried forward:

**1. Coverage filter.** Species/sample pairs are retained only if vertical coverage is ≥5x and horizontal coverage (fraction of core genome detected) is ≥90%. A species is carried forward only if at least 20 of its samples pass this joint threshold - these are the coverage criteria that would conceptually justify SNV calling for a species/sample, applied here retrospectively to the already-computed results.

**2. Phaseability filter.** Of the samples retained by the coverage filter, those for which SNV calling actually produced a phaseability score are flagged, and those with phaseability ≥0.8 are flagged as phaseable. A species is carried forward only if it has at least 15 phaseable samples (i.e. 75% of the minimum number of samples have sufficient coverage and allele frequencies to be phased).

**3. Subspecies quality filter.** Cluster assignments, UMAP trustworthiness, and DBCV scores from the subspecies delineation step are merged in, and species are retained only if their UMAP trustworthiness is ≥0.6 and DBCV is ≥0.4. Within the retained species, the number of genuine subspecies (HDBSCAN clusters excluding noise) is counted, and a species is kept only if it has at least 2.

**Output:** a single `Species`, `Subspecies`, `Sample` table - one row per sample assigned to a subspecies (including noise, labelled `Subspecies_-1`, for samples HDBSCAN did not assign to any cluster) within a species that passed every stage above. 

This is the table consumed directly by [filter_gene_catalog.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/filter_gene_catalog.py) and every subsequent analysis script; its noise-label exclusion logic (`Subspecies_-1`) exists specifically because this output still contains those rows unfiltered, by design, so that downstream steps can decide independently whether to include or exclude them.
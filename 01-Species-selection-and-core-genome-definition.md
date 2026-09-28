In this wiki, we outline how the set of species analysed throughout this project is selected, and how each species' genome-derived core genome and pangenome (core/shell/cloud) categories are defined. This is a foundational step: species selection here determines which species have a representative genome and gene catalog built at all, and is therefore a prerequisite for the [subspecies identification framework](https://github.com/SushiLab/ocean-subspecies-paper/wiki/02-Subspecies-identification-framework/_edit) and everything downstream of it.

**Script:** [compute-pangenome-tables.R](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/compute-pangenome-tables.R)

# Species selection

Starting from a genome summary spanning all recovered genomes, species are retained only if their species cluster comprises at least 10 genomes **and** has an associated mOTUs species-cluster assignment. All downstream steps - here and in every later stage of the pipeline - operate only on genomes and genes belonging to this retained species set.

# Genome-derived pangenome classification

For each species, gene catalog representatives are classified into **core**, **shell**, or **cloud** pangenome categories based on how frequently they are found across that species' genomes - the same genome-based core genome definition referenced in the [filter species based on coverage](https://github.com/SushiLab/ocean-subspecies-paper/wiki/03-Filtering-species-based-on-coverage), and distinct from the later sample-prevalence-based core genome used in the mechanisms-of-diversification analysis.

## Accounting for genome incompleteness

A gene's raw presence/absence frequency across a species' genomes would underestimate true pangenome frequency, since a genome missing a gene may simply have failed to assemble or bin that region rather than genuinely lacking it. To correct for this, each genome not carrying a given representative gene contributes partial credit toward that gene's frequency, proportional to that genome's estimated incompleteness:

```
gc_frequency = (n_genomes_present + sum(incompleteness of genomes NOT carrying the gene)) / n_genomes
```

where incompleteness is `(100 - Mean Completeness) / 100` for a genome, summed only across the genomes lacking the gene in question.

## Classification thresholds

Genes are classified per species based on their corrected frequency:

- **Core**: `gc_frequency >= 0.75`
- **Shell**: `gc_frequency >= 1.15 * min_frequency` (and `< 0.75`)
- **Cloud**: `gc_frequency < 1.15 * min_frequency`

where `min_frequency` is the lowest non-zero `gc_frequency` observed within that species. This is the genome-based core genome definition described in the Methods: gene clusters present in more than 75% of a species' genomes, correcting for incompleteness.

# Outputs

- `PANGENOME-GC-FREQUENCY-FULL.tsv.gz` - per (Species, representative) corrected frequency and pangenome classification
- `PANGENOMES-FULL-SUMMARY.tsv` - per-species counts of core/shell/cloud gene clusters
- `PANGENOME-GENE-CATEGORY-FULL.tsv.gz` - per (Species, gene, representative) pangenome category, at the level of individual gene instances rather than just representatives

The above files are provided on the accompanying [Zenodo repository](https://zenodo.org/records/22705862)
In this wiki, we outline the framework used to identify subspecies from metagenomic single-nucleotide variant (SNV) data.

The framework takes metagenomic reads and a set of representative genomes as input, and proceeds through two main stages:

1. **Metagenomic profiling** - reads from every sample are competitively mapped against a combined set of representative genomes, and per-species nucleotide and codon variability profiles are generated with [Anvi'o](https://anvio.org/).
2. **Subspecies delineation** - per-species SNV frequency profiles are embedded with UMAP and clustered with HDBSCAN to identify discrete subspecies, with samples being assigned to clusters based on their "phaseability" (described later). 

Both stages are implemented as a single Snakemake workflow, along with two standalone Python scripts that perform the subspecies delineation itself and an associated neutral-distance calculation. All code and scripts used to reproduce this analysis are described below.

# Metagenomic profiling

## Read mapping to a combined reference

To enable competitive mapping across species, all representative genomes are first combined into a single reference (`COMBINED_REF_GENOMES_FOR_POPGEN.fa`) and indexed with `bwa index`. Each sample's reads (merged, paired, and single-end) are then mapped against this combined reference with `bwa mem`, filtered, sorted, and merged into a single BAM file per sample.

**Code:**
```
bwa mem -a -t "THREADS" "COMBINED_REF_GENOMES_FOR_POPGEN.fa" "MERGED_READS" \
    | samtools view -F 4 -h - \
    | sushicounter filter -u -i 0.95 -c 0.8 -a 45 - - \
    | samtools view -bh - \
    | samtools sort -O bam -@ 4 -m 4G - > "OUTPUT_BAM"

# repeated for paired and single-end reads, then merged:
samtools merge "OUTPUT_MERGED_BAM" "MERGED_BAM" "SINGLE_BAM" "PAIRED_BAM"
samtools index "OUTPUT_MERGED_BAM"
```

Key parameters explained:
- `-i 0.95`: minimum 95% identity
- `-c 0.8`: minimum 80% coverage of the read
- `-a 45`: minimum alignment length of 45 bp

**Script (Snakemake rules):** [popgen-rules-combinedref.smk](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/pipeline/popgen-rules-combinedref.smk)

## Anvi'o profiling

For each species, a contigs database is generated from its representative genome (`anvi-gen-contigs-database`), and the filtered BAM file for every sample belonging to that species is profiled against it with `anvi-profile`, restricted to that species' own contigs via `--contigs-of-interest`.

**Code:**
```
anvi-profile --input-file "SAMPLE_BAM" \
    --contigs-db "CONTIGS_DB" \
    --contigs-of-interest "SPECIES_CONTIGS_LIST" \
    --output-dir "OUTPUT_DIR" \
    --sample-name "SAMPLE_NAME" \
    --min-coverage-for-variability 3 \
    --profile-SCVs \
    --num-threads "THREADS"
```

Per-sample profiles for a species are then merged into a single profile database with `anvi-merge`, and a default collection spanning all of that species' contigs is added with `anvi-script-add-default-collection`.

## Generating variability profiles

From the merged profile, two variability profiles are generated with `anvi-gen-variability-profile`: a nucleotide-level (NT) profile using `--quince-mode` (which reports a value for every position in every sample, rather than only positions passing Anvi'o's default coverage threshold) and a codon-level (CDN) profile using `--kiefl-mode`. The NT profile is the direct input to subspecies delineation (below); the CDN profile is used to compute non-synonymous to synonymous polymorphism ratios (pN/pS) per gene, per sample, with `anvi-get-pn-ps-ratio`.

**Code:**
```
anvi-gen-variability-profile \
    -c "CONTIGS_DB" \
    -p "MERGED_PROFILE_DB" \
    -C "DEFAULT" \
    -b "REFERENCE_GENOME" \
    -o "OUTPUT-NT.tsv" \
    --engine NT \
    --quince-mode \
    --include-contig-names

anvi-gen-variability-profile \
    -c "CONTIGS_DB" \
    -p "MERGED_PROFILE_DB" \
    -C "DEFAULT" \
    -b "REFERENCE_GENOME" \
    -o "OUTPUT-CDN.tsv" \
    --engine CDN \
    --kiefl-mode \
    --include-contig-names

anvi-get-pn-ps-ratio \
    -V "OUTPUT-CDN.tsv" \
    -c "CONTIGS_DB" \
    -o "OUTPUT_DIR"
```

# Subspecies delineation

Subspecies are delineated from the per-species NT variability profile using a two-step, non-linear approach: samples are first embedded with UMAP, then clustered with HDBSCAN. Both steps explore their respective hyperparameter spaces automatically rather than relying on a single fixed configuration, since the appropriate settings depend on how many samples and how much SNV signal is available for a given species.

**Script:** [cluster_populations_from_nt.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/pipeline/cluster_populations_from_nt.py)

**Code:**
```
python cluster_populations_from_nt.py \
    -i "SPECIES-ANVIO_VARIABILITY-NT.tsv" \
    -t "THREADS"
```

## Preparing the SNV frequency matrix and assessing phaseability

Before embedding, the NT profile is filtered and converted into a per-sample allele-frequency matrix:

1. **Sample coverage filter**: samples are retained only if their median position coverage is ≥3x (`min_cov`).
2. **Core position filter**: a position is retained only if it is covered at ≥3x (`pos_cov`) in at least 90% of the coverage-passing samples (`pos_freq`).
3. **Allele frequencies**: for each retained position/sample, raw A/C/G/T counts are converted to frequencies (proportion of total coverage).
4. **Sample-pairwise distances**: Euclidean distances between samples are computed from these frequency vectors and normalised by the number of core positions retained, giving a between-sample SNV distance matrix.

Each sample is additionally classified as **phaseable** or **non-phaseable**: a sample is phaseable if at least 80% of its core positions (`samples_phase`) carry an allele at a frequency above 90% (`pos_phase`) - i.e. the sample's population signal is dominated by a single, near-fixed genotype rather than a mixture. Species with fewer than 15 phaseable samples (`min_phaseable_samples`) are not carried forward to embedding/clustering.

## UMAP embedding

The embedding and clustering models are fitted on phaseable samples only, since allele frequencies in non-phaseable samples reflect a mixture of genotypes that would blur the structure being resolved.

Because the appropriate UMAP hyperparameters depend on the number of samples available for a given species, the hyperparameter space (`n_neighbors`, `min_dist`) is explored across 30 random draws. Each candidate embedding is scored by its trustworthiness (how well it preserves the original high-dimensional distances) computed over k = 30% of the available samples, and the embedding with the highest trustworthiness is retained. A warning (not an error) is raised if the best trustworthiness falls below 0.9.

The optimal embedding, its trustworthiness score, and its hyperparameters are saved (`*-UMAP.pickle`, `*-UMAP.trustworthiness`, `*-UMAP-PHASEABLE.tsv`) so the fitted model can be reused to classify new samples later.

## HDBSCAN clustering

The optimal UMAP embedding is then clustered with HDBSCAN, a density-based algorithm that does not require the number of clusters to be specified in advance and explicitly labels samples that don't belong to any dense region as noise rather than forcing them into a cluster.

The hyperparameter space (`min_samples`, `min_cluster_size`) is explored across 50 random draws, with the optimal clusterer selected by the highest DBCV (density-based clustering validation) score. A warning is raised if the best DBCV falls below 0.75.

The fitted clusterer, its DBCV score, and the resulting cluster (subspecies) labels and assignment probabilities are saved (`*-HDBSCAN.pickle`, `*-HDBSCAN.dbcv`, `*-HDBSCAN-PHASEABLE.tsv`).

## Classifying non-phaseable samples

Samples excluded from delineation (non-phaseable) are subsequently projected into the fitted UMAP embedding and assigned to a subspecies (or to noise) using HDBSCAN's `approximate_predict`, so that they contribute to downstream analyses without having influenced the delineation itself.

**Output:** `*-UMAP-UNPHASEABLE.tsv`, `*-HDBSCAN-UNPHASEABLE.tsv`

# Neutral position distances

As a complementary distance metric, `neutral_from_nt.py` applies the same coverage and position filtering as above, but restricts the resulting distance calculation to two subsets of "neutral" positions: intergenic positions, and the first/last 10% of codons within a gene (`gene_fraction`). Sample-pairwise Euclidean distances are computed separately for each subset, following the same normalisation approach as the main SNV distance matrix.

**Script:** [neutral_from_nt.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/pipeline/neutral_from_nt.py)

**Code:**
```
python neutral_from_nt.py -i "SPECIES-ANVIO_VARIABILITY-NT.tsv"
```

**Output:** `*-INTERG-DIST.tsv`, `*-STARTEND-DIST.tsv`

# Running the full workflow

The full profiling and delineation workflow is orchestrated with Snakemake. The driver script reads a per-species input table (species, representative genome, mOTU, sample list) and sets up each species' working directory before dispatching the relevant rules.

**Script:** [popgen-snake-combinedref.py](INSERT_LINK)

**Code:**
```
snakemake -s popgen-snake-combinedref.py --use-conda --cores "N" --cluster "CLUSTER_SUBMIT_COMMAND"
```

The targets requested by the driver script determine how far through the pipeline a given run proceeds - e.g. as far as gene-consensus generation for phylogenetic reconstruction (covered in a separate wiki page), or through to subspecies delineation (`*-POPULATIONS.done`) and neutral distance calculation (`*-NEUTRAL.done`) as described above.

# Output

The primary outputs that are extracted from this pipeline and used in downstream analysis, include:

- `SUBSPECIES-EMBEDDINGS.tsv` - UMAP embeddings for each sample x species observation derived from the subspecies identification framework. 
- `PHASEABILITY-MERGED-SUMMARY.tsv` - Phaseability score for each sample and species derived from the detection of dominant alleles
- `SUBSPECIES-DIST-SUMMARY.tsv.gz` - Distance between samples within each species based on Single-Nucleotide Variant compositions
- `SUBSPECIES-CONSENSUS-GENES.tar.gz` - One fasta file per species containing the consensus sequence (i.e. dominant variant) of each gene cluster in each metagenome sample.

The above files are provided on the accompanying [Zenodo repository](https://zenodo.org/records/22705862)


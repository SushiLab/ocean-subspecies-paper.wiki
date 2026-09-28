The main analysis conducted thus far has been on the full dataset level. In the manuscript, we present two species as case studies that exemplify different diversification stages coupled with different environmental drivers.

To facilitate focal analysis on single species, we provide a script: [subset_species_tables.py](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/scripts/subset_species_tables.py) that takes the large primary analysis tables and produces subsets for an individual species. This script simply requires the paths to the large primary analysis output tables and a species identifier (see the help menu).

To prepare the case studies presented in the manuscript, we ran the above script to extract the information for two distinct species `2269_1` and `1600_1`.

Once this has been done, we provide two scripts that can be run to recreate the species-specific analysis and the associated case study figures presented:

Case study 1 - Arctic96AD-7 sp002082305 (SAR324), species 2269_1: [case_study_1.Rmd](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/downstream_analysis_and_figures/case_study_1.Rmd) / [case_study_1.ipynb](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/downstream_analysis_and_figures/case_study_1.ipynb)

Case study 2 - AAA300-D14 sp002715065 (Gammaproteobacteria), species 1600_1: [case_study_2.Rmd](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/downstream_analysis_and_figures/case_study_2.Rmd) / [case_study_2.ipynb](https://github.com/SushiLab/ocean-subspecies-paper/blob/main/downstream_analysis_and_figures/case_study_2.ipynb)

Both scripts follow the same structure, applied to their respective species: 

* subspecies structure in SNV distance space (UMAP)
* biogeographic and environmental distribution
* subspecies core genome size and gene-content Jaccard distances, 
* pN/pS variation across subspecies at the gene cluster, Pfam family, and KEGG ortholog level - including the permutation-based test for a significant subspecies-specific fold-change in pN/pS (the same test used in the [04 Mechanisms of diversification](https://github.com/SushiLab/ocean-subspecies-paper/wiki/04-Mechanisms-of-diversification) analysis). 

Each script produces the individual panels and the full composite case study figure presented in the manuscript, alongside the underlying per-gene, per-Pfam, and per-KO tables.

Before running either script, set `input_dir_case_study` to the output directory you passed to `subset_species_tables.py` for that species, and `output_dir` to wherever you'd like the resulting tables and figures written.
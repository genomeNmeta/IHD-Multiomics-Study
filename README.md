# Gut microbiome and serum metabolome across the ischemic heart disease spectrum

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)

## 📌 Project Overview

This repository contains the analysis code for a cross-sectional study of 169 Korean adults with stable angina (SA), acute coronary syndrome (ACS) or ischemic heart failure with reduced ejection fraction (HFrEF). Stool shotgun metagenomics and targeted serum metabolomics were profiled in the same patients and analyzed with pre-specified linear and quadratic ordinal contrasts across the SA–ACS–HFrEF ordering. The pipeline then links microbial and serum features through cross-compartment correlation analysis and evaluates polygenic, microbial and serum metabolite scores for discriminating the three presentations with nested cross-validation.

The SA–ACS–HFrEF ordering is used as a clinically motivated analytical framework, not as an observed disease trajectory or a validated severity scale.

> [!NOTE]
> This code accompanies the manuscript *"Gut microbiome and serum metabolome across the ischemic heart disease spectrum"* (under review).
>
> Chihoon Park and Hyun-Woo Yang contributed equally as co-first authors. Si-Hyuck Kang and Han-Na Kim contributed equally as corresponding authors.

## 🔎 Key Findings

* Of 465 serum metabolites, 36 showed FDR-significant linear associations across the SA–ACS–HFrEF ordering, including choline, trimethylamine N-oxide (TMAO), amino acids, lipids and uremic solutes.
* Overall gut microbial diversity did not differ among groups. Species-level associations were nominal, including higher prevalence of the oral-associated *Streptococcus anginosus* and *Ligilactobacillus salivarius*, and functional analyses pointed to carbohydrate fermentation and choline metabolism, with higher *cutC* abundance in HFrEF than SA.
* After removal of the linear group trend, *Anaerobutyricum hallii* was inversely correlated with serum TMAO and creatinine.
* In nested cross-validation, adding the serum metabolite score (MetRS) to conventional risk factors and PRS improved discrimination of HFrEF from SA and ACS (ΔAUC +0.108), whereas microbial and polygenic scores did not.

## 📂 Repository Structure & Workflow

Scripts in each folder are numbered in the order they should be run.

### Part 1. Gut Microbiome Analysis (Authored by Chihoon Park)

Stool shotgun metagenomic reads are quality-filtered, depleted of human reads and profiled at the species, MetaCyc pathway and gut-specific metabolic module (GMM) levels. Downstream analyses cover microbial diversity and taxonomic and functional comparisons, together with calculation of the polygenic risk score (PRS).

**`01_Microbiome/`**

| Script | Description |
|---|---|
| `01_quality_filtering.sh` | Adapter trimming and quality filtering with **Trimmomatic** |
| `02_removal_of_human_reads.sh` | Removal of human reads with **Bowtie2** and **SAMtools** |
| `03_taxonomic_and_functional_profiling.sh`<br>`03_GMM_table.R` | Taxonomic and functional profiling with **MetaPhlAn4** and **HUMAnN3**, and GMMs with `omixerRpm` |
| `04_statistical_analysis.R` | Alpha and beta diversity (`vegan`) and taxonomic and functional pathway analysis |
| `05_calculation_of_PRS.sh` | CVD polygenic risk score (PGS002361) with **PLINK** |

### Part 2. Serum Metabolomics, Multi-Omics Integration & Classification (Authored by Hyun-Woo Yang)

This part covers targeted serum metabolomics and ordinal association analysis, integration of microbial and serum features, and the nested cross-validation framework for classifying the three presentations, including construction of the microbial scores (aMRS, paMRS) and the metabolite score (MetRS).

**`02_Metabolomics/`**

| Script | Description |
|---|---|
| `01_metabolomics_QC.ipynb` | Quality control of targeted serum metabolomics data |
| `02_run_maaslin3.R` | Ordinal association analysis with **MaAsLin3** using linear and quadratic contrasts, adjusted for clinical covariates |

**`03_Circular_heatmap/`**

| Script | Description |
|---|---|
| `01_data_for_circular_heatmap.ipynb` | Collects ordering-associated features across serum metabolites, microbial taxa, MetaCyc pathways and GMMs, and computes standardized group mean abundances |
| `02_circular_heatmap.R` | Multi-track circular heatmap built with `circlize` and `ComplexHeatmap` |

**`04_Correlation/`**

| Script | Description |
|---|---|
| `01_raw_and_residual_correlation.R` | Spearman correlations between stool taxa and serum metabolites, unadjusted and after removing the linear group trend |

**`05_nested_CV_ordinal_model/`**

Exploratory classification of the three presentations with a cumulative-logit ordinal model, evaluated by nested cross-validation (stratified outer 5-fold, inner 4-fold). Feature selection, score construction and model selection are all carried out within training folds, so held-out participants contribute to none of them.

| Script | Description |
|---|---|
| `01_metadata_fold_separation.ipynb` | Prepares conventional risk factors (CRFs) and assigns stratified outer and inner folds |
| `02_maaslin3_species_inner.R` | **MaAsLin3** on species in each inner training set to select aMRS and paMRS features |
| `03_inner_MRS_selection.ipynb` | Calculates aMRS and paMRS and selects the MRS configuration for each outer fold by inner validation AUC |
| `04_maaslin3_metabolomics_outer.R` | **MaAsLin3** on serum metabolites in each outer training set to select MetRS features |
| `05_calc_MetRS_outer.ipynb` | Calculates MetRS from the selected metabolites |
| `06_maaslin3_species_outer.R` | **MaAsLin3** on species in each outer training set to select aMRS and paMRS features |
| `07_nested_CV_ordinal_model.ipynb` | Calculates outer aMRS and paMRS, fits all models in the outer training sets and evaluates them on the held-out outer folds |

Models compared in `07_nested_CV_ordinal_model.ipynb`

1. CRFs
2. CRFs + PRS
3. CRFs + PRS + MRS
4. CRFs + PRS + MetRS
5. CRFs + PRS + MRS + MetRS

Score-only models (PRS, aMRS, paMRS, aMRS + paMRS, MetRS) are fitted as supplementary analyses. Models are compared by pooled out-of-fold AUC for SA vs ACS + HFrEF and SA + ACS vs HFrEF, with bootstrap 95% CIs and paired ΔAUC.

## 🛠 Prerequisites & Dependencies

### Software & Bioinformatics Tools
* Trimmomatic v0.39, Bowtie2 v2.5.4, SAMtools v1.20
* MetaPhlAn4 v4.0.6 (mpa_vJun23_CHOCOPhlAnSGB_202403), HUMAnN3 v3.6
* PLINK v1.9

### R (v4.4.1 / v4.4.2)
* `maaslin3` (v1.1.2), `circlize`, `ComplexHeatmap`, `vegan` (v2.7.1), `omixerRpm` (v0.3.3), `dplyr`, `tidyr`, `tibble`, `readr`, `stringr`

### Python (v3.13.3)
* `pandas`, `numpy`, `statsmodels` (v0.14.6), `scikit-learn` (v1.6.1), `matplotlib`, `seaborn`, `openpyxl`

## 📊 Data Availability

* Metagenomic sequence data are deposited in the NCBI Sequence Read Archive under accession PRJNA1481408.
* Processed microbial and serum abundance profiles and association results are provided in the Supplemental data of the manuscript.
* The PRS definition is available from the [PGS Catalog](https://www.pgscatalog.org) (PGS002361).

## 🚀 How to Use

1. Clone the repository.
   ```bash
   git clone https://github.com/genomeNmeta/IHD-Multiomics-Study.git
   cd IHD-Multiomics-Study
   ```
2. Replace the placeholder paths in each script (e.g. `/path/to/input/`, `/path/to/output/`) with your local directories. Raw inputs are read from `/path/to/input/`, and files generated by earlier steps are read back from `/path/to/output/`.
3. Run the scripts in each folder in numeric order. In `05_nested_CV_ordinal_model/`, `01` must be run first, and `07` requires the outputs of `02` to `06`.

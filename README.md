# Interplay_Top-Down_Bottom-up_Biodiversity

Analysis code for the paper: **"Composition over richness: contrasting top-down and bottom-up effects on lake eukaryotic communities"**

## Overview

This repository contains the R code used to test the effects of top-predator presence and nutrient addition on the composition, heterogeneity and richness of lake eukaryotic communities monitored by eDNA metabarcoding.

**Experimental design**
- 12 experimental lakes (artificial lake platform, Nemours, France)
- 2 × 2 factorial design: top-predator (perch, *Perca fluviatilis*) present/absent × nutrient addition yes/no, 3 lakes per treatment combination
- Monthly sampling from April 2022 to April 2023
- eDNA metabarcoding with two broad-range eukaryotic 18S markers (EUKA01, EUKA03)

Sequence processing (OBITools4 and metabaR) is in a separate repository (see *Related repositories*).

## Repository structure

```
.
├── R_codes/
│   └── 10.26_beta_alpha_GENUS.R        # all analyses, figures and tables
├── input_files/
│   ├── pres_abs_prob_mergedrep_euka_DNA.csv
│   ├── sample_mapping_names.csv
│   ├── sample_names.csv
│   ├── Samples_info_Planaqua.csv
│   ├── FINALaffected_genera_treat.csv
│   └── Graph_settings.RData
├── figures/                             # created by the script
└── table/                               # created by the script
```

## Input files

| File | Content |
|---|---|
| `pres_abs_prob_mergedrep_euka_DNA.csv` | Presence/absence matrix of MOTUs × samples (both markers, PCR replicates merged), with taxonomy from kingdom to species. Aquatic taxa only. |
| `sample_mapping_names.csv` | Correspondence between sequencing sample IDs and simplified sample names |
| `sample_names.csv` | Correspondence between sequencing sample IDs and field sample names |
| `Samples_info_Planaqua.csv` | Sample metadata: lake ID, treatment, collection month, sampling type (monthly or daily) |
| `FINALaffected_genera_treat.csv` | Trophic group of each genus shown in Fig. 3, assigned by hand from the literature |
| `Graph_settings.RData` | Plot themes and colour palettes used in the figures |

## Analyses

All analyses use the monthly samples from the 12 months in which all 12 lakes were sampled (144 samples). Treatments are coded as top-predator absence (Pred−) and nutrient addition (Nutr+), with lakes with top-predators and without nutrient addition as the reference.

### 1. Community composition (β-diversity, turnover)
- Genus-level presence/absence matrix; genera present in ≤ 5% of samples removed (142 genera). Thresholds of 0, 1 and 10% tested as a sensitivity check (Fig. S9).
- Canonical correspondence analysis (CCA, `vegan`) with top-predator absence, nutrient addition and their interaction as constraints, conditioned on collection month.
- Permutation tests (999 permutations of whole lakes, keeping each lake's time series intact, `permute`). Main effects tested by marginal tests in the additive model, the interaction in the full model.
- Genera most associated with each treatment combination: genus scores projected onto the treatment centroids on the three constrained axes; top 3 and bottom 3 per combination (Fig. 3, Table S8).

### 2. Community heterogeneity (β-diversity, within treatments)
- Pairwise Sørensen dissimilarity between lakes sharing a treatment combination, each month.
- Beta GLMM (`glmmTMB`) with a random intercept for month and a first-order autoregressive (AR1) structure per lake pair.

### 3. Taxonomic richness (α-diversity)
- Richness at phylum, class, order, family, genus and MOTU level.
- Poisson GLMMs (`glmmTMB`) with a random intercept for month and an AR1 structure per lake. Models including all 13 months are fitted as a sensitivity analysis.

Model fit was checked with `DHARMa`, and treatment effects were tested with Type II Wald χ² tests (`car`).

## Outputs

| Section of the script | Figures | Tables |
|---|---|---|
| CCA threshold check | Fig. S9 | |
| CCA and permutation tests | Fig. 2, Fig. S10 | Tables S5–S7 |
| Genera associated with treatments | Fig. 3 | Table S8 |
| Community heterogeneity | Fig. 4 | Tables S9–S10 |
| Taxonomic richness | Fig. 5, Fig. S11, Fig. S12 | Tables S11–S12 |

## Usage

1. Clone or download the repository and open it as an RStudio project, or set the working directory to the repository root.
2. Check that the input files are in `input_files/` and that the `figures/` and `table/` folders exist.
3. Run:

```r
source("R_codes/10.26_beta_alpha_GENUS.R")
```

## Requirements

R ≥ 4.3.3 and the following packages:

```r
# Data handling
library(tidyverse)
# Models and tests
library(glmmTMB); library(DHARMa); library(car); library(emmeans)
library(performance); library(effects); library(MuMIn); library(broom.mixed)
# Community ecology
library(vegan); library(permute)
# Figures
library(patchwork); library(cowplot); library(ggrepel); library(gridExtra)
# Tables
library(flextable); library(officer)
```

## Related repositories

- Sequence processing pipeline (OBITools4, metabaR, taxonomic verification): [link]

## Data availability

- Raw sequencing data: Zenodo, [DOI]
- Processed data: this repository (`input_files/`)
- Archived version of this code: Zenodo, [DOI]

## Use of AI tools

Part of the code was developed with the assistance of Claude (Anthropic). All code was checked by the authors.

## Citation

[Citation to be added upon publication]

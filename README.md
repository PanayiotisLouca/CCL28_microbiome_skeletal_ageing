# CCL28 links gut microbiome composition to skeletal ageing

## Authors 

*Panayiotis Louca, Francisco Silva-Olivares, Afroditi Kouraki, Yu Lin, Ruth C. E. Bowyer, Tony Kelly, Waheed Ashraf, Niccolò Rossi, Alessia Visconti, Marc Österdahl, Aitor Blanco-Miguez, Divide Bazzani, Mattia Bolzan, Jessica Nightingale, Amy Zheng, Adeel Ikram, Mario Falchi, Frances M. K. Williams, Benjamin J. Ollivere, Pamela J. Urrutia, Claire J. Steves, Ana M. Valdes, Gonzalo Jorquera, Cristina Menni

---

Analysis scripts used in the study:

**“CCL28 links gut microbiome composition to skeletal ageing”**

This repository contains the R scripts used for analyses integrating population-based cohort data, acute trauma profiling, and experimental faecal microbiota transplantation (FMT) models to investigate associations between circulating CCL28, skeletal ageing, frailty, and gut microbiome composition.

**DOI:** *To be updated upon publication*

---


## 📂 Repository Structure

```text
├── 1.TwinsUK
│   ├── 1.1.CCL28_BMD_SCRIPT.R
│   ├── 1.2.CCL28_frailty_SCRIPT.R
│   └── 1.3.CCL28_metagenome_species_DESeq2_SCRIPT.R
├── 2.Acute_trauma_cohort
│   ├── 2.1.CCL28_Acute_trauma_groups_SCRIPT.R
│   └── 2.2.Acute_trauma_groups_CCL28_SCFAs_SCRIPT.R
└── 3.Animal_experiment
    └── 3.1.Chilean_Mice_CCL28_SCRIPT.R
```

## ℹ️ Repository Information

  ### TwinsUK

- `1.1.CCL28_BMD_SCRIPT.R`  
  Tests associations between circulating CCL28 concentrations and bone mineral density (BMD) T-scores across skeletal sites using linear mixed-effects models adjusted for age, BMI, technical covariates, and family relatedness.

- `1.2.CCL28_frailty_SCRIPT.R`  
  Evaluates associations between circulating CCL28 and frailty status using the Rockwood Frailty Index (RFI), including both continuous and categorical frailty analyses.

- `1.3.CCL28_metagenome_species_DESeq2_SCRIPT.R`  
  Performs differential abundance analysis between circulating CCL28 levels and gut microbial species abundances using shotgun metagenomic sequencing data and DESeq2.

---

  ### Acute trauma cohort

- `2.1.CCL28_Acute_trauma_groups_SCRIPT.R`  
  Compares circulating CCL28 concentrations between:
  - frail hip fracture patients,
  - non-frail rib fracture patients,
  - and non-trauma controls.

  Includes Kruskal-Wallis testing, post-hoc Dunn tests, and age-adjusted sensitivity analyses.

- `2.2.Acute_trauma_groups_CCL28_SCFAs_SCRIPT.R`  
  Assesses associations between circulating CCL28 concentrations and serum short-chain fatty acids (SCFAs), including acetate, butyrate, and propionate, stratified by clinical group.

---

  ### Animal experiment

- `3.1.Chilean_Mice_CCL28_SCRIPT.R`  
  Analysis pipeline for the faecal microbiota transplantation (FMT) mouse experiment. Includes analyses of:
  - post-fracture circulating CCL28 concentrations,
  - microbiome alpha and beta diversity,
  - donor-group microbial composition differences,
  - and microbial species associations with circulating CCL28.

  Statistical approaches include ANOVA, PERMANOVA (`adonis2`), and MaAsLin2 compositional modelling.

---
          
  ## 📄 Citation
  If you use this code, please cite:
  Louca, P. et al. (2026). *CCL28 links gut microbiome composition to skeletal ageing*. DOI: To be updated. 

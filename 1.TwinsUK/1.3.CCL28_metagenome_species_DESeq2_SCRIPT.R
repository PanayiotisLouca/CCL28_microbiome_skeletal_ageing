## Author: 
    # Panayiotis Louca 

## Clear environment 
    rm(list = ls()) 

## Set seed 
    set.seed(1234)

## load up packages: 

    ### core 
    library(tidyverse)
    library(readxl)
    
    # mixed effect modelling 
    library(glmmTMB)
    library(lmerTest)
    library(broom.mixed)
    
    # DESeq 
    library(DESeq2)

# -------------------------------------------------------------------------- # 
  
# ----------------- # 
#   Import data  ---- 
# ----------------- # 
    
  path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/dataset/olink_metagenome_frailty_DATA_COUNTS.rds")
  df <- read_rds(path)
    
  ######   Vectorise columns ---- 
  species_cols <- grep("species_", names(df), value = TRUE)
  olink_cols <- "olink_CCL28"
    
  df <- df %>%
    filter(!is.na(gm_BMI))
    
  covar_cols <- c("gm_age", "gm_sex", "gm_BMI", "olink_batch", "gm_batch")
    
  # scale age and BMI 
  scale_vars <- c("gm_age", "gm_BMI")
    
  df <- df %>%
    mutate(across(all_of(scale_vars), ~ as.numeric(scale(.)), .names = "{.col}"))
    
# -------------------------------------------------------------------------- #  
    
# ---------------------------------------- # 
#   Asses OLINK - species associations  ---- 
# ---------------------------------------- # 
    
######   Construct species count matrix  ---- 
  count_mat <- df %>%
    select(all_of(species_cols)) %>%
    as.matrix()
    
  # transpose so samples as columns 
  count_mat <- t(count_mat)
    
  colnames(count_mat) <- df$unique_sample_ID 
    
  # ensure counts are integers 
  storage.mode(count_mat) <- "integer"
    
  ######   Construct metadata  ---- 
  coldata <- df %>%
    select(
      unique_sample_ID,
      olink_CCL28,
      gm_age,
      gm_BMI,
      gm_sex,
      olink_batch,
      gm_batch
      ) %>%
      as.data.frame()
    
    rownames(coldata) <- coldata$unique_sample_ID 
    stopifnot(colnames(count_mat) == rownames(coldata))
    
    ######   Build DESeq2 object  ---- 
    dds <- DESeqDataSetFromMatrix(
      countData = count_mat,
      colData   = coldata,
      design    = ~ gm_age + gm_BMI + olink_batch + gm_batch + olink_CCL28
    )
    
    # Filter very low abundant species (retain species that contribute at least 0.1% of total reads across the dataset) 
    dds <- dds[rowSums(counts(dds)) > 0.001 * sum(colSums(counts(dds))), ]
    
    ######   Run DESeq2  ---- 
    dds <- DESeq(dds)
    
    ######   Extract results  ---- 
    res_CCL28 <- results(dds, name = "olink_CCL28")
    
    res_df <- as.data.frame(res_CCL28) %>%
      rownames_to_column("species_id") %>%
      arrange(padj)
    
    table(res_df$padj < 0.05)
    summary(res_df$log2FoldChange)
    
    # -------------------------------------------------------------------------- #  
    
              ######   Add in taxonomic annotation  ---- 
    taxa_path <- file.path(
      "/Users/panayiotislouca/Documents/KCL_files/Data/TwinsUK/Microbiome/Metagenome/GenomeScan/GenomeScan_taxa_annotation_PL.csv"
    )
    
    taxa_annotation <- read_csv(taxa_path) %>%
      filter(grepl("^species_", annotation))
    
    res_annot <- res_df %>%
      left_join(
        taxa_annotation,
        by = c("species_id" = "annotation")
      )
    
    
    sig_res <- res_annot %>% 
      filter(padj < 0.05)
    
# -------------------------------------------------------------------------- #  
    
# ----------------------------------------------------- # 
#   Run sensitivity analyses exclude family members  ---- 
# ----------------------------------------------------- # 
    
    set.seed(1234)
    
    df_sens <- df %>%
      group_by(fid) %>%
      slice_sample(n = 1) %>%
      ungroup()
    
    ######   Construct species count matrix  ---- 
    count_mat <- df_sens %>%
      select(all_of(species_cols)) %>%
      as.matrix()
    
    # transpose so samples as columns 
    count_mat <- t(count_mat)
    
    colnames(count_mat) <- df_sens$unique_sample_ID 
    
    # ensure counts are integers 
    storage.mode(count_mat) <- "integer"
    
    ######   Construct metadata  ---- 
    coldata <- df_sens %>%
      select(
        unique_sample_ID,
        olink_CCL28,
        gm_age,
        gm_BMI,
        gm_sex,
        olink_batch,
        gm_batch
      ) %>%
      as.data.frame()
    
    
    rownames(coldata) <- coldata$unique_sample_ID 
    stopifnot(colnames(count_mat) == rownames(coldata))
    
    
    ######   Build DESeq2 object  ---- 
    dds <- DESeqDataSetFromMatrix(
      countData = count_mat,
      colData   = coldata,
      design    = ~ gm_age + gm_BMI + olink_batch + olink_CCL28
    )
    
    
    # Filter very low abundant species (retain species that contribute at least 0.1% of total reads across the dataset) 
    dds <- dds[rowSums(counts(dds)) > 0.001 * sum(colSums(counts(dds))), ]
    
    ######   Run DESeq2  ---- 
    dds <- DESeq(dds)
    
    ######   Extract results  ---- 
    res_CCL28 <- results(dds, name = "olink_CCL28")
    
    res_df <- as.data.frame(res_CCL28) %>%
      rownames_to_column("species_id") %>%
      arrange(padj)
    
    table(res_df$padj < 0.05)
    summary(res_annot$log2FoldChange)
    
# -------------------------------------------------------------------------- #  
    
######   Add in taxonomic annotation  ---- 
    sensitivity_res_annot <- res_df %>%
      left_join(
        taxa_annotation,
        by = c("species_id" = "annotation")
      )
    
# -------------------------------------------------------------------------- #  
    
    
# ------------------ # 
#   Save results  ---- 
# ------------------ # 

    path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/CCL28_species/CCL28_metagenome_species_DESeq2_RESULTS.xlsx")
    writexl::write_xlsx(list(overall_results = res_annot,
                             sensitivity_results = sensitivity_res_annot),
                        path)
   

    
    
    
    
    
    
    
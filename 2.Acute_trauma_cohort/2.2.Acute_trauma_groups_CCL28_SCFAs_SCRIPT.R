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
  
# -------------------------------------------------------------------------- # 
  
  
# ----------------- # 
#   Import data  ---- 
# ----------------- # 
  
  # Import OPERA data 
  df_opera <- read_xlsx("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/Acute_trauma_cohort_DATA.xlsx",
                        sheet = "non frail fractures")
  
  # select variables of interest 
  df_opera <- df_opera %>%
    select(`Client Sample ID`,
           `Group Name`,
           CCL28,
           `Acetic acid (ng/mL)`,
           `Butyric acid (ng/mL)`,
           `Isobutyric acid (ng/mL)`,
           `Isovaleric acid (ng/mL)`,
           `Propionic acid (ng/mL)`,
           `Valeric acid (ng/mL)`) %>%
    rename(iid = `Client Sample ID`,
           cohort = `Group Name`) %>%
    mutate(cohort = "Non-frail fracture")
  
  
# -------------------------------------------------------------------------- # 
  
  # Import FEMUR data 
  df_femur <- read_xlsx("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/Acute_trauma_cohort_DATA.xlsx",
                        sheet = "frail fractures")
  
  # select variables of interest 
  df_femur <- df_femur %>%
    select(`Client Sample ID`,
           `Group Name`,
           CCL28,
           `Acetic acid (ng/mL)`,
           `Butyric acid (ng/mL)`,
           `Isobutyric acid (ng/mL)`,
           `Isovaleric acid (ng/mL)`,
           `Propionic acid (ng/mL)`,
           `Valeric acid (ng/mL)`) %>%
    rename(iid = `Client Sample ID`,
           cohort = `Group Name`) %>%
    mutate(cohort = "Frail fracture")
  
# -------------------------------------------------------------------------- # 
  
  # Import controls data 
  df_controls <- read_xlsx("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/Acute_trauma_cohort_DATA.xlsx",
                           sheet = "panther")
  
  # select variables of interest 
  df_controls <- df_controls %>%
    select(`Client Sample ID`,
           `Group Name`,
           CCL28,
           `Acetic acid (ng/mL)`,
           `Butyric acid (ng/mL)`,
           `Isobutyric acid (ng/mL)`,
           `Isovaleric acid (ng/mL)`,
           `Propionic acid (ng/mL)`,
           `Valeric acid (ng/mL)`) %>%
    rename(iid = `Client Sample ID`,
           cohort = `Group Name`) %>%
    mutate(cohort = "Non-trauma controls")
  
# -------------------------------------------------------------------------- # 
  
  # Bind all datasets 
  df <- bind_rows(df_opera,
                  df_femur,
                  df_controls) %>%
    mutate(cohort = factor(cohort,
                           levels = c("Non-trauma controls", 
                                      "Non-frail fracture",
                                      "Frail fracture")))
  
# -------------------------------------------------------------------------- # 
  
  # Stratified correlations for all SCFAs across all cohorts 
  scfa_vars_clean <- c("Acetic acid (ng/mL)",
                       "Butyric acid (ng/mL)",
                       "Propionic acid (ng/mL)")
  
  
  stratified_results <- df %>%
    pivot_longer(cols = all_of(scfa_vars_clean),
                 names_to = "scfa",
                 values_to = "concentration") %>%
    mutate(scfa = gsub(" \\(ng/mL\\)", "", scfa)) %>%
    group_by(cohort, scfa) %>%
    summarise(
      r       = cor(CCL28, concentration, use = "complete.obs"),
      p.value = cor.test(CCL28, concentration, method = "pearson")$p.value,
      n       = n(),
      .groups = "drop"
    ) %>%
    group_by(cohort) %>%
    mutate(p.adj = p.adjust(p.value, method = "fdr")) %>%
    ungroup() %>%
    mutate(
      sig = case_when(
        p.adj < 0.001 ~ "***",
        p.adj < 0.01  ~ "**",
        p.adj < 0.05  ~ "*",
        TRUE          ~ "ns"
      )
    ) %>%
    arrange(cohort, p.adj)
  
  stratified_results
  
  
  # rename SCFAs to more conventional names 
  stratified_results <- stratified_results %>%
    mutate(scfa = recode(scfa,
                         "Acetic acid"    = "Acetate",
                         "Butyric acid"   = "Butyrate",
                         "Propionic acid" = "Propionate"
    ))

# -------------------------------------------------------------------------- # 

  # save results dataset 
  write.csv(stratified_results,
            "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/CCL28_SCFAs/CCL28_SCFAs_RESULTS.csv",
            row.names = FALSE)
  

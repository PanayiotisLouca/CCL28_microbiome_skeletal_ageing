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
  
  # for analysis 
  library(rstatix)
  library(ggpubr)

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

# Import non-trauma controls data 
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

# Descriptive statistics  
df %>%
  group_by(cohort) %>%
  get_summary_stats(CCL28, type = "median_iqr")

# Check normality per cohort  
df %>%
  group_by(cohort) %>%
  shapiro_test(CCL28)

# Kruskal-Wallis test (non-parametric, small groups 
kruskal_result <- kruskal.test(CCL28 ~ cohort, data = df)
kruskal_result

# Post-hoc pairwise comparisons (Dunn's test, FDR-adjusted) 
dunn_result <- df %>%
  dunn_test(CCL28 ~ cohort, p.adjust.method = "fdr")
dunn_result

df %>%
  kruskal_effsize(CCL28 ~ cohort)


# -------------------------------------------------------------------------- # 

# save dunn_results dataset 
saveRDS(dunn_result,
        "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/CCL28_in_Frail_non_frail_non_trauma_controls/CCL28_Acute_trauma_dunn_result.rds")


# -------------------------------------------------------------------------- # 


      ######   Check association independence of age  ---- 

# Spearman correlation: is CCL28 associated with age in Femur + Opera? 
df_clinical <- df %>% filter(cohort != "Non-trauma controls") %>%
  mutate(
    iid = gsub(" \\(T1\\)", "", iid) 
    )

# Import age 
df_age <- read_xlsx(
  file.path("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Acute_trauma_cohort/OPERAandFEMUR olink for CCL28 paper.xlsx")
  )

df_age <- df_age %>% 
  select(Sample.origil.ID...2, time, cohort, age) %>%
  rename(iid = Sample.origil.ID...2) %>%
  mutate(iid = gsub("QMC ", "", iid),
         cohort = case_when(cohort == "FEMUR" ~ "Frail fracture",
                            cohort == "OPERA" ~ "Non-frail fracture")) %>%
  filter(!is.na(iid)) %>%
  select(iid, cohort, age)


table(df_clinical$iid %in% df_age$iid)

df_clinical <- merge(df_age, df_clinical,
                     by = c('iid', 'cohort'),
                     all.y = TRUE)


# test correlation between CCl28 and age 
cor.test(df_clinical$CCL28, df_clinical$age, method = "spearman")

tidy(lm(CCL28 ~ cohort + age, data = df_clinical))


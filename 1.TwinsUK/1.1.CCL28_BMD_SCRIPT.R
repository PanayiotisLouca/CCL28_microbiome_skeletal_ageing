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
    
    #library(caret)

# -------------------------------------------------------------------------- # 
  
# ----------------- # 
#   Import data  ---- 
# ----------------- # 
    
  path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/dataset/olink_metagenome_frailty_DATA.rds")
  df <- read_rds(path)
    
######   Vectorise columns ---- 
  BMD_cols <- grep("femoral_neck_t_score|total_hip_t_score|total_spine_t_score|whole_body_t_score", names(df), value = TRUE)
  olink_cols <- "olink_CCL28"
    
  covar_cols <- c("gm_age", "gm_sex", "gm_BMI", "olink_batch", "gm_batch")
    
# -------------------------------------------------------------------------- #  
    
  # log transform frailty 
  df <- df %>%
    mutate(FI.ong_log = log(FI.ong + 0.01)) %>%
    mutate(FI.ong_log_scaled = as.numeric(scale(FI.ong_log)))
  
  # scale age and BMI 
  scale_vars <- c("gm_age", "gm_BMI")
    
  df <- df %>%
    mutate(across(all_of(scale_vars), ~ as.numeric(scale(.)), .names = "{.col}_zscored"))
    
# -------------------------------------------------------------------------- #  
    
# ------------------------------------ # 
#   Asses CCL28 - BMD associations  ---- 
# ------------------------------------ # 
    
  results <- data.frame()
    
  for(bmd in BMD_cols) {
    for (prot in olink_cols) {
      
      # Unadjusted model 
      unadj_formula = as.formula(paste(bmd, "~", prot))
      unadj_model <- lm(unadj_formula, data = df)
      unadj_res <- tidy(unadj_model, conf.int = TRUE) %>%
        filter(term == prot) %>%
        mutate(
          bmd_metric = bmd,
          protein = prot,
          model = "unadjusted",
          formula = deparse1(unadj_formula)
        )
      
      # Adjusted model 
      adj_formula = as.formula(paste(
        bmd,
        "~",
        prot,
        "+ gm_age_zscored + gm_BMI_zscored + olink_batch + (1|fid)"
      ))
      adj_model <- lmer(adj_formula, data = df)
      adj_res <- tidy(adj_model, conf.int = TRUE) %>%
        filter(term == prot) %>%
        mutate(
          bmd_metric = bmd,
          protein = prot,
          model = "adjusted",
          formula = deparse1(adj_formula)
        )
      
      # Adjusted model (including frailty) 
      adj_formula_with_frailty = as.formula(
        paste(
          bmd,
          "~",
          prot,
          "+ FI.ong_log_scaled + gm_age_zscored + gm_BMI_zscored + olink_batch + (1|fid)"
        )
      )
      adj_model <- lmer(adj_formula_with_frailty, data = df)
      adj_res_with_frailty <- tidy(adj_model, conf.int = TRUE) %>%
        filter(term == prot) %>%
        mutate(
          bmd_metric = bmd,
          protein = prot,
          model = "adjusted_with_frailty",
          formula = deparse1(adj_formula_with_frailty)
        )
      
      # Combine 
      results <-
        bind_rows(results, unadj_res, adj_res, adj_res_with_frailty)
    }
  }
  
  
  # Clean and order results 
  CCL28_BMD_results <- results %>%
    select(protein,
           bmd_metric,
           model,
           estimate,
           conf.low,
           conf.high,
           std.error,
           p.value,
           formula) %>%
    group_by(model) %>%
    mutate(fdr = p.adjust(p.value)) %>%
    ungroup() %>%
    arrange(p.value, fdr)
  
  
  # save results 
  write.csv(
    CCL28_BMD_results,
    "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/CCL28_BMD/CCL28_BMD_RESULTS.csv",
    row.names = FALSE
    
  )
    
# -------------------------------------------------------------------------- #  
    
# -------------------------------- # 
#   Test menopause confounding  ---- 
# -------------------------------- # 
    
######   Rerun CCL28 - BMD association adjusting for menopausal status ---- 
    
    results <- data.frame()
    
    for(bmd in BMD_cols){
      for(prot in olink_cols){
        
        # Unadjusted model 
        unadj_formula = as.formula(paste(bmd, "~", prot))
        unadj_model <- lm(unadj_formula, data = df)
        unadj_res <- tidy(unadj_model, conf.int = TRUE) %>%
          filter(term == prot) %>%
          mutate(bmd_metric = bmd,
                 protein = prot,
                 model = "unadjusted",
                 formula = deparse1(unadj_formula))
        
        # Adjusted model 
        adj_formula = as.formula(paste(bmd, "~", prot, "+ gm_age_zscored + gm_BMI_zscored + meno_status_selected + olink_batch + (1|fid)"))
        adj_model <- lmer(adj_formula, data = df)
        adj_res <- tidy(adj_model, conf.int = TRUE) %>%
          filter(term == prot) %>%
          mutate(bmd_metric = bmd,
                 protein = prot,
                 model = "adjusted",
                 formula = deparse1(adj_formula))
        
        # Adjusted model (including frailty) 
        adj_formula_with_frailty = as.formula(paste(bmd, "~", prot, "+ FI.ong_log_scaled + gm_age_zscored + gm_BMI_zscored + meno_status_selected + olink_batch + (1|fid)"))
        adj_model <- lmer(adj_formula_with_frailty, data = df)
        adj_res_with_frailty <- tidy(adj_model, conf.int = TRUE) %>%
          filter(term == prot) %>%
          mutate(bmd_metric = bmd,
                 protein = prot,
                 model = "adjusted_with_frailty",
                 formula = deparse1(adj_formula_with_frailty))
        
        # Combine 
        results <- bind_rows(results, unadj_res, adj_res, adj_res_with_frailty)
      }
    }
    
    
    # Clean and order results 
    CCL28_BMD_results_meno_adjusted <- results %>%
      select(protein, bmd_metric, model, estimate, conf.low, conf.high, std.error, p.value, formula) %>%
      group_by(model) %>%
      mutate(
        fdr = p.adjust(p.value)
      ) %>%
      ungroup() %>%
      arrange(p.value, fdr) 
    
    
    # save results 
    write.csv(
      CCL28_BMD_results_meno_adjusted,
      "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/CCL28_BMD/CCL28_BMD_Meno_adjusted_RESULTS.csv",
      row.names = FALSE
      
    )
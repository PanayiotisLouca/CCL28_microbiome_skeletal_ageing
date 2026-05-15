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
    mutate(across(all_of(scale_vars), ~ as.numeric(scale(.)), .names = "{.col}"))
    
# -------------------------------------------------------------------------- #  

# ---------------------------------------- # 
#   Asses CCL28 - frailty associations  ---- 
# ---------------------------------------- # 
    
              ######   Unadjusted model  ---- 
    unadj_formula = as.formula("olink_CCL28 ~ FI.ong_log_scaled")
    unadj_model <- lm(unadj_formula, data = df)
    unadj_res <- tidy(unadj_model, conf.int = TRUE) %>%
      filter(term == "FI.ong_log_scaled") %>%
      select(-statistic) %>%
      mutate(model = "unadjusted",
             formula = deparse1(unadj_formula))
    
    unadj_res
    
    
    ######   Adjusted model  ---- 
    adj_formula = as.formula("olink_CCL28 ~ FI.ong_log_scaled + gm_age + gm_BMI + olink_batch + (1|fid)")
    adj_model <- lmer(adj_formula, data = df)
    adj_res <- tidy(adj_model, conf.int = TRUE) %>%
      filter(term == "FI.ong_log_scaled") %>%
      select(-effect, -group, -statistic, -df) %>%
      mutate(model = "adjusted",
             formula = deparse1(adj_formula))
    
    adj_res
    
    
    ######   Adjusted model (with adjustment for BMD) ---- 
    adj_formula = as.formula("olink_CCL28 ~ FI.ong_log_scaled + femoral_neck_t_score + whole_body_t_score +total_hip_t_score + total_spine_t_score + gm_age + gm_BMI + olink_batch + (1|fid)")
    adj_model <- lmer(adj_formula, data = df)
    adj_res_withbmd <- tidy(adj_model, conf.int = TRUE) %>%
      filter(term == "FI.ong_log_scaled") %>%
      select(-effect, -group, -statistic, -df) %>%
      mutate(model = "adjusted_with_bmd",
             formula = deparse1(adj_formula))
    
    adj_res_withbmd
    
    
    ######   Adjusted model (categorical frailty)  ---- 
    adj_formula = as.formula("olink_CCL28 ~ FI_category + gm_age + gm_BMI + olink_batch + (1|fid)")
    adj_model <- lmer(adj_formula, data = df)
    adj_res_categorical <- tidy(adj_model, conf.int = TRUE) %>%
      filter(term == "FI_categorypre-frail" |
             term == "FI_categoryfrail") %>%
      select(-effect, -group, -statistic, -df) %>%
      mutate(model = "adjusted_categorical",
             formula = deparse1(adj_formula))
    
    adj_res_categorical
    
    
    ######   Adjusted model (categorical frailty) adjusted for BMD  ---- 
    adj_formula_with_frailty = as.formula("olink_CCL28 ~ FI_category + femoral_neck_t_score + whole_body_t_score +total_hip_t_score + total_spine_t_score + gm_age + gm_BMI + olink_batch + (1|fid)")
    adj_model <- lmer(adj_formula_with_frailty, data = df)
    adj_res_categorical_with_frailty <- tidy(adj_model, conf.int = TRUE) %>%
      filter(term == "FI_categorypre-frail" |
               term == "FI_categoryfrail") %>%
      select(-effect, -group, -statistic, -df) %>%
      mutate(model = "adjusted_categorical",
             formula = deparse1(adj_formula))
    
    adj_res_categorical_with_frailty
    
    # combine results 
    results <- data.frame()
    
    results <- bind_rows(unadj_res, adj_res, adj_res_withbmd, adj_res_categorical)
     
    
    # write results 
    path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/TwinsUK_frailty/CCL28_Frailty/CCL28_Frailty_RESULTS.csv")
    write.csv(results,
              path,
              row.names = FALSE)
    
      # -------------------------------------------------------------------------- #  
    

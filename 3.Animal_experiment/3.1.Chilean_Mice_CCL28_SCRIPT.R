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
    
    # for beta diversity 
    library(vegan)
    
    # for compositional models 
    library(Maaslin2)
    library(emmeans)

# -------------------------------------------------------------------------- # 

# ------------------------------------------------------ # 
#   Analyse differences in CCL28 between donor group  ---- 
# ------------------------------------------------------ # 
  
    # ----------------------------------- # 
    ###   Import Mice Metagenome Data  ---- 
    # ----------------------------------- # 
    
    path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Data/Other/Chile_mice/Metagenomics/Chile_mice_full_metagenome_data_with_alpha_div.csv")
    df_metagenome <- read.csv(path)

    df_metagenome <- df_metagenome %>%
      select(ID.animal, Group, Observed, Shannon, Simpson, 
             all_of(starts_with("species_"))) %>%
      # filter to post fracture groups present in CCL28 file 
      filter(Group %in% c("OS-Tr-FX",
                          "YS-Tr-FX",
                          "YT-Tr-FX"))
    
# -------------------------------------------------------------------------- # 
    
    
    # ------------------------------ # 
    ###   Import Mice CCL28 Data  ---- 
    # ------------------------------ # 
    
    path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Data/Other/Chile_mice/CCL28_FX_Mice_long_format.csv")
    df_ccl28 <- read.csv(path)  
    
# -------------------------------------------------------------------------- #  
    
    # merge 
    table(df_ccl28$animal_id %in% df_metagenome$ID.animal)
    
    df <- merge(df_ccl28, df_metagenome,
                by.x = 'animal_id', by.y = 'ID.animal',
                all.x = TRUE)
    
# -------------------------------------------------------------------------- #  
    
    # clean var types 
    df <- df %>%
      mutate(
        group = factor(group, levels = rev(c("YT-Fx", "YS-Fx", "OS-Fx"))),
        sex   = factor(sex)
      ) %>%
      rename(CCL28_pgml = Serum.CCL28..pg.ml.)

# -------------------------------------------------------------------------- #  
    
    # exploratory plot 
    ggplot(df, aes(x = group, y = CCL28_pgml, fill = group)) +
      geom_boxplot(alpha = 0.6) +
      geom_jitter(width = 0.1, alpha = 0.7) +
      labs(x = "FMT / fracture group", y = "Serum CCL28 (pg/ml)")
    
# -------------------------------------------------------------------------- #  
    
    # simple ANOVA 
    m_aov <- aov(CCL28_pgml ~ group, data = df)
    summary(m_aov)
    
    # ANOVA adjusting for sex 
    m_aov <- aov(CCL28_pgml ~ group + sex, data = df)
    summary(m_aov)
    
    # ANOVA adjusting for sex and shannon 
    m_aov <- aov(CCL28_pgml ~ group + sex + Shannon, data = df)
    summary(m_aov)
    
    # linear model equivalent 
    m_lm <- lm(CCL28_pgml ~ group, data = df)
    summary(m_lm)
    
    # pairwise group comparisons (Tukey) 
    emmeans::emmeans(m_lm, pairwise ~ group, adjust = "tukey")
    
# -------------------------------------------------------------------------- # 

# ------------------------------------------------------- # 
#   Re-run to explore effect of FMT on gut microbiome  ---- 
# ------------------------------------------------------- # 
    
    # ----------------------------------- # 
    ###   Import Mice Metagenome Data  ---- 
    # ----------------------------------- # 
    
    path <- file.path("/Users/panayiotislouca/Documents/KCL_files/Data/Other/Chile_mice/Metagenomics/Chile_mice_full_metagenome_data_with_alpha_div.csv")
    df_metagenome <- read.csv(path)
    
    table(df$animal_id %in% df_metagenome$ID.animal)
    
    df_metagenome <- df_metagenome %>%
      filter(ID.animal %in% df$animal_id)
    
    table(df_metagenome$Group)
    
    df_metagenome <- df_metagenome %>%
      mutate(
        donor_group = case_when(
          str_detect(Group, "OS") ~ "OS",
          str_detect(Group, "YS") ~ "YS",
          str_detect(Group, "YT") ~ "YT"
        ),
        
        timepoint = case_when(
          str_detect(Group, "CtrlFX") ~ "sham_fracture",
          str_detect(Group, "FX") ~ "post_fracture",
          TRUE ~ "post_fmt"
        ),
        
        
        donor_group = factor(donor_group, levels=c("OS","YS","YT")),
        timepoint = factor(timepoint)
      )
    
# -------------------------------------------------------------------------- # 
    
    # --------------------- # 
    #   Alpha diversity  ---- 
    # --------------------- # 

    ####   Shannon diversity  (post fmt)  ---- 
    
    # ANOVA 
    m_aov <- aov(Shannon ~ donor_group, data = df_metagenome %>% filter(timepoint == "post_fmt"))
    summary(m_aov)
    
    # ANOVA adjusting for sex 
    m_aov <- aov(Shannon ~ donor_group + Sex, data = df_metagenome %>% filter(timepoint == "post_fmt"))
    summary(m_aov)
    
    
    ####   Shannon diversity  (post fracture)  ---- 
    
    # ANOVA 
    m_aov <- aov(Shannon ~ donor_group, data = df_metagenome %>% filter(timepoint == "post_fracture"))
    summary(m_aov)
    
    # ANOVA adjusting for sex 
    m_aov <- aov(Shannon ~ donor_group + Sex, data = df_metagenome %>% filter(timepoint == "post_fracture"))
    summary(m_aov)
    
# -------------------------------------------------------------------------- # 
    
# ---------------------------------------------------------- # 
#   Beta-diversity (Aitchison) both timepoints combined   ---- 
# ---------------------------------------------------------- # 
    
  species_cols <- grep("^species_", names(df_metagenome), value=TRUE)
  
  # check min value across all species 
  min_val <- min(df_metagenome[, species_cols], na.rm = TRUE) 
  
  aitchison <- vegdist(
    df_metagenome %>% select(all_of(species_cols)),
    method = "aitchison",
    pseudocount = 0.5  # add 0.5% pseudocount to zeroes 
    )
    
    
    model <- adonis2(
      aitchison ~ donor_group * timepoint + Sex,
      data = df_metagenome
    )
    
    model
    
    
    ######    Dispersion testing 
    
    # Test dispersion by donor_group (collapsing across timepoints) 
    disp_donor <- betadisper(aitchison, df_metagenome$donor_group)
    disp_donor_test <- permutest(disp_donor, permutations = 999)
    disp_donor_test
    
    # Test dispersion by timepoint (collapsing across donor groups) 
    disp_time <- betadisper(aitchison, df_metagenome$timepoint)
    disp_time_test <- permutest(disp_time, permutations = 999)
    disp_time_test
    
    # Test dispersion by the interaction group × timepoint 
    interaction_group <- interaction(df_metagenome$donor_group, df_metagenome$timepoint)
    disp_interaction <- betadisper(aitchison, interaction_group)
    disp_interaction_test <- permutest(disp_interaction, permutations = 999)
    disp_interaction_test
    
    # pairwise post-hoc dispersion comparisons 
    TukeyHSD(disp_interaction)
    
    # visualise dispersion  
    plot(disp_donor, main = "Dispersion by donor group")
    boxplot(disp_donor, main = "Distance to centroid by donor group")
    
# -------------------------------------------------------------------------- # 

# ------------------------------------------ # 
#   Beta-diversity (Aitchison) post FMT ---- 
# ------------------------------------------ # 
    
    aitchison <- vegdist(df_metagenome %>%
                      filter(timepoint=="post_fmt") %>%
                      select(all_of(species_cols)),
                    method="aitchison",
                    pseudocount = 0.5
                    )
    
    
    
    model <- adonis2(
      aitchison ~ donor_group + Sex,
      data = df_metagenome %>% filter(timepoint=="post_fmt")
    )
    
    model
    
# -------------------------------------------------------------------------- # 
    
# ----------------------------------------- # 
#   Beta-diversity (Aitchison) post FX ---- 
# ----------------------------------------- # 
    
    aitchison <- vegdist(df_metagenome %>%
                      filter(timepoint=="post_fracture") %>%
                      select(all_of(species_cols)),
                    method="aitchison",
                    pseudocount = 0.5)
    
    model <- adonis2(
      aitchison ~ donor_group + Sex,
      data = df_metagenome %>% filter(timepoint=="post_fracture")
    )
    
    model 
    
# -------------------------------------------------------------------------- # 
    
    
# ------------------------- # 
#   Compositional model  ---- 
# ------------------------- # 
    
          
      # -------------------- # 
      ##   Post-FMT only  ---- 
      # -------------------- # 
    

    # gut microbiome data only 
    dat_microb <- df_metagenome %>% 
      filter(
        timepoint == "post_fmt"
      ) %>%
      select(ID.animal,
             all_of(species_cols)
             )
    
    # convert microbe data to decimal proportions 
    dat_microb[ ,-1] <- sapply(dat_microb[ ,-1], function(x) (x/100))
    
    dat_microb <- # move id to rownames 
      dat_microb %>%
      tibble::column_to_rownames('ID.animal')
    
    # set prevalence threshold (5%) 
    prevalence_threshold <- 0.05
    
    # filter microbes present in at least prevalence_threshold of samples 
    microb_prevalence <- colMeans(dat_microb > 0)  # proportion of samples with non-zero abundance per microbe 
    
    cat("n taxa passing prevalence filter:", sum(microb_prevalence > 0.05))
    
    dat_microb <- dat_microb[ , microb_prevalence >= prevalence_threshold]  # keep microbes above threshold 
    
    # filter to metadata and outcomes 
    dat_meta <- df_metagenome %>%
      filter(
        timepoint == "post_fmt"
      ) %>%
      select(ID.animal, donor_group, timepoint, Sex) %>%
      mutate(
        donor_group = relevel(factor(donor_group), ref = "OS"),
        timepoint   = relevel(factor(timepoint),   ref = "post_fmt"),
        # manually create interaction column 
        group_x_time = factor(paste0(donor_group, "_", timepoint),
                              levels = c("OS_post_fmt",       # reference level 
                                         "OS_post_fracture",
                                         "YS_post_fmt",
                                         "YS_post_fracture",
                                         "YT_post_fmt",
                                         "YT_post_fracture"))
      )
    
    dat_meta <-  # move iid to rownames 
      dat_meta %>%
      tibble::column_to_rownames('ID.animal')
    
    
    # Run model 
    fit <- Maaslin2(
      input_data  = dat_microb,
      input_metadata = dat_meta,
      output = "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/post_FMT",
      fixed_effects = c("donor_group", "Sex"),
      normalization = "CLR",
      transform = "none",
      min_abundance = 0,
      max_significance = 0.2,
      min_prevalence = 0,
      cores = parallel::detectCores()-1,
      plot_scatter = FALSE,
      plot_heatmap = FALSE
      )
    
    
    # import metagenome annotation 
    metagenome_annot <- read.csv("/Users/panayiotislouca/Documents/KCL_files/Data/Other/Chile_mice/Metagenomics/Chile_mice_full_metagenome_annotation.csv") %>%
      filter(grepl("species", taxa_id))
    
    metagenome_annot <- metagenome_annot %>%
      mutate(
        # Extract phylum from full_clade_name 
        phylum = str_extract(full_clade_name, "(?<=p__)[^|]+"),
        
        # Create plot_label: if unknown/uncultured, append phylum in brackets 
        deepest_taxon = case_when(
          grepl("^GGB|uncultured|unclassified", deepest_taxon, ignore.case = TRUE) ~
            paste0(deepest_taxon, " (", phylum, ")"),
          TRUE ~ deepest_taxon
        )
      ) %>%
      select(-phylum)  # drop helper column 
        
    
    # -------------------------------------------------------------------------- # 
    
    sig_maaslin2_species_post_FMT <- fit$results %>% 
      # keep significant taxa 
      filter(qval < 0.2 & metadata != "Sex"
             ) %>%
      
      left_join(metagenome_annot %>% 
                  select(taxa_id, deepest_taxon),
                by = c("feature" = "taxa_id")
      ) %>%
      # move deepest_taxon to the front left of the dataset 
      select(deepest_taxon, everything())
    
    
    # save cleaned results file 
    write.csv(
      sig_maaslin2_species_post_FMT,
      "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/post_FMT/Sig_post_FMT_species_output.csv",
      row.names = FALSE)
    
          ######   Create figure for compositional model  ---- 
    
    # Clean up species names for plotting 
    sig_maaslin2_species_post_FMT <- sig_maaslin2_species_post_FMT %>%
      mutate(
        # shorten species name - extract genus + species only
        label = str_extract(deepest_taxon, "[A-Z][a-z]+_[a-z]+$"),
        label = coalesce(label, deepest_taxon),  # fallback if regex fails
        label = str_replace_all(label, "_", " "),
        # direction of effect
        direction = ifelse(coef > 0, "Enriched", "Depleted")
      )
    
    sig_maaslin2_species_post_FMT
    
    # Plot 
    p_maaslin_post_FMT <- ggplot(sig_maaslin2_species_post_FMT, 
                        aes(x = coef, 
                            y = reorder(label, coef),
                            colour = value)) +
      
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
      
      geom_segment(aes(x = 0, xend = coef,
                       y = reorder(label, coef),
                       yend = reorder(label, coef)),
                   linewidth = 0.4, alpha = 0.6) +
      
      geom_point(size = 3, alpha = 0.85) +
      
      scale_colour_manual(
        values = c("YS" = "#0072B2", "YT" = "#009E73"),
        labels = c("YS" = "Young Sedentary", "YT" = "Young Trained"),
        name = "FMT donor (vs Old Sedentary)"
      ) +
      
      
      facet_wrap(~ value, 
                 scales = "free_y",
                 labeller = labeller(value = c("YS" = "Young sedentary",
                                               "YT" = "Young trained"))) +   
      
      labs(
        title = "Significant species differences pre fracture\n(vs. Old Sedentary donor adj. for sex)",
        x = "CLR coefficient (log-fold change)",
        y = NULL
      ) +
      
      theme_pubr(base_size = 13) +
      theme(
        legend.position  = "none",
        plot.title       = element_text(face = "bold", hjust = 0.5),
        strip.text       = element_text(face = "bold"),
        strip.placement = "outside",  # Place facet labels outside the plot 
        strip.background = element_blank(),
        axis.text.y      = element_text(face = "italic", size = 9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3)
      )
    
    p_maaslin_post_FMT
  
    ######   Save plot  ---- 
    png("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Write_up/figures/For_presentation/significant_species_Maaslin2_post_FMT_n=39.png", width = 16, height = 8, units = 'in', res = 600)
    p_maaslin_post_FMT
    
    dev.off()
    
# -------------------------------------------------------------------------- # 
    
    
    # ------------------------- # 
    ##   Post-fracture only  ---- 
    # ------------------------- # 
    
    # gut microbiome data only 
    dat_microb <- df_metagenome %>% 
      filter(
        timepoint == "post_fracture"
      ) %>%
      select(ID.animal,
             all_of(species_cols)
      )
    
    # convert microbe data to decimal proportions 
    dat_microb[ ,-1] <- sapply(dat_microb[ ,-1], function(x) (x/100))
    
    dat_microb <- # move id to rownames 
      dat_microb %>%
      tibble::column_to_rownames('ID.animal')
    
    # set prevalence threshold (5%) 
    prevalence_threshold <- 0.05
    
    # filter microbes present in at least prevalence_threshold of samples 
    microb_prevalence <- colMeans(dat_microb > 0)  # proportion of samples with non-zero abundance per microbe 
    
    cat("n taxa passing prevalence filter:", sum(microb_prevalence > 0.05))
    
    dat_microb <- dat_microb[ , microb_prevalence >= prevalence_threshold]  # keep microbes above threshold 
    
    
    # filter to metadata and outcomes 
    dat_meta <- df_metagenome %>%
      filter(
        timepoint == "post_fracture"
      ) %>%
      select(ID.animal, donor_group, timepoint, Sex) %>%
      mutate(
        donor_group = relevel(factor(donor_group), ref = "OS"),
        timepoint   = relevel(factor(timepoint),   ref = "post_fracture"),
        # manually create interaction column 
        group_x_time = factor(paste0(donor_group, "_", timepoint),
                              levels = c("OS_post_fmt",       # reference level 
                                         "OS_post_fracture",
                                         "YS_post_fmt",
                                         "YS_post_fracture",
                                         "YT_post_fmt",
                                         "YT_post_fracture"))
      )
    
    dat_meta <-  # move iid to rownames 
      dat_meta %>%
      tibble::column_to_rownames('ID.animal')
    
    
    # Run model 
    fit <- Maaslin2(
      input_data  = dat_microb,
      input_metadata = dat_meta,
      output = "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/post_fracture",
      fixed_effects = c("donor_group", "Sex"),
      normalization = "CLR",
      transform = "none",
      min_abundance = 0,
      max_significance = 0.2,
      min_prevalence = 0,
      cores = parallel::detectCores()-1,
      plot_scatter = FALSE,
      plot_heatmap = FALSE
    )
    
    table(fit$results$metadata)
    table(fit$results$value)
    table(fit$results$name)
    
    # merge in annotation 
    sig_maaslin2_species_post_fracture <- fit$results %>% 
      # keep significant taxa 
      filter(qval < 0.2 & metadata != "Sex"
      ) %>%
      
      left_join(metagenome_annot %>% 
                  select(taxa_id, deepest_taxon),
                by = c("feature" = "taxa_id")
      ) %>%
      # move deepest_taxon to the front left of the dataset 
      select(deepest_taxon, everything())
    
    sig_maaslin2_species_post_fracture %>% count(name)
    sig_maaslin2_species_post_fracture %>% count(metadata)
    sig_maaslin2_species_post_fracture %>% count(value)
    
    # save cleaned results file 
    write.csv(
      sig_maaslin2_species_post_fracture,
      "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/post_fracture/Sig_post_fracture_species_output.csv",
      row.names = FALSE)
    
    ######   Create figure for compositional model  ---- 
    
    # Clean up species names for plotting 
    sig_maaslin2_species_post_fracture <- sig_maaslin2_species_post_fracture %>%
      mutate(
        # shorten species name - extract genus + species only
        label = str_extract(deepest_taxon, "[A-Z][a-z]+_[a-z]+$"),
        label = coalesce(label, deepest_taxon),  # fallback if regex fails
        label = str_replace_all(label, "_", " "),
        # direction of effect
        direction = ifelse(coef > 0, "Enriched", "Depleted")
      )
    
    sig_maaslin2_species_post_fracture
    
    # Plot 
    p_maaslin_post_fracture <- ggplot(sig_maaslin2_species_post_fracture, 
                                 aes(x = coef, 
                                     y = reorder(label, coef),
                                     colour = value)) +
      
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
      
      geom_segment(aes(x = 0, xend = coef,
                       y = reorder(label, coef),
                       yend = reorder(label, coef)),
                   linewidth = 0.4, alpha = 0.6) +
      
      geom_point(size = 3, alpha = 0.85) +
      
      scale_colour_manual(
        values = c("YS" = "#0072B2", "YT" = "#009E73"),
        labels = c("YS" = "Young Sedentary", "YT" = "Young Trained"),
        name = "FMT donor (vs Old Sedentary)"
      ) +
      
      
      facet_wrap(~ value, 
                 scales = "free_y",
                 labeller = labeller(value = c("YS" = "Young sedentary",
                                               "YT" = "Young trained"))) +   
      
      labs(
        title = "Significant species differences post fracture\n(vs. Old Sedentary donor adj. for sex)",
        x = "CLR coefficient (log-fold change)",
        y = NULL
      ) +
      
      theme_pubr(base_size = 13) +
      theme(
        legend.position  = "none",
        plot.title       = element_text(face = "bold", hjust = 0.5),
        strip.text       = element_text(face = "bold"),
        strip.placement = "outside",  # Place facet labels outside the plot 
        strip.background = element_blank(),
        axis.text.y      = element_text(face = "italic", size = 9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3)
      )
    
    p_maaslin_post_fracture
    
    ######   Save plot  ---- 
    png("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Write_up/figures/For_presentation/significant_species_Maaslin2_post_fracture_n=39.png", width = 16, height = 8, units = 'in', res = 600)
    p_maaslin_post_fracture
    
    dev.off()
    
# -------------------------------------------------------------------------- # 
    
    
    # -------------------------------------------- # 
    ##   Longitudinal model (donor * timepoint) ---- 
    # -------------------------------------------- # 
    
    # gut microbiome data only 
    dat_microb <- df_metagenome %>% 
      mutate(
        animalID_group = paste0(ID.animal, "_", Group)
      ) %>%
      select(animalID_group,
             all_of(species_cols)
      )
    
    # convert microbe data to decimal proportions 
    dat_microb[ ,-1] <- sapply(dat_microb[ ,-1], function(x) (x/100))
    
    dat_microb <- # move id to rownames 
      dat_microb %>%
      tibble::column_to_rownames('animalID_group')
    
    # set prevalence threshold (5%) 
    prevalence_threshold <- 0.05
    
    # filter microbes present in at least prevalence_threshold of samples 
    microb_prevalence <- colMeans(dat_microb > 0)  # proportion of samples with non-zero abundance per microbe 
    
    cat("n taxa passing prevalence filter:", sum(microb_prevalence > 0.05))
    
    dat_microb <- dat_microb[ , microb_prevalence >= prevalence_threshold]  # keep microbes above threshold 
    
    
    # filter to metadata and outcomes 
    dat_meta <- df_metagenome %>%
      mutate(
        animalID_group = paste0(ID.animal, "_", Group)
      ) %>%
      select(animalID_group, ID.animal, donor_group, timepoint, Sex) %>%
      mutate(
        donor_group = relevel(factor(donor_group), ref = "OS"),
        timepoint   = relevel(factor(timepoint),   ref = "post_fmt"),
        # manually create interaction column 
        group_x_time = factor(paste0(donor_group, "_", timepoint),
                              levels = c("OS_post_fmt",       # reference level 
                                         "OS_post_fracture",
                                         "YS_post_fmt",
                                         "YS_post_fracture",
                                         "YT_post_fmt",
                                         "YT_post_fracture"))
      )
    
    dat_meta <-  # move iid to rownames 
      dat_meta %>%
      tibble::column_to_rownames('animalID_group')
    
    
    # Run model 
    fit <- Maaslin2(
      input_data  = dat_microb,
      input_metadata = dat_meta,
      output = "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/longitudinal_model",
      fixed_effects = c("group_x_time", "Sex"),
      random_effects = "ID.animal",
      normalization = "CLR",
      transform = "none",
      min_abundance = 0,
      max_significance = 0.2,
      min_prevalence = 0,
      cores = parallel::detectCores()-1,
      plot_scatter = FALSE,
      plot_heatmap = FALSE
    )
    
    table(fit$results$metadata)
    table(fit$results$value)
    table(fit$results$name)
    
    
    sig_maaslin2_species_longitudinal_model <- fit$results %>% 
      # keep significant taxa 
      filter(qval < 0.2 & metadata != "Sex"
      ) %>%
      
      left_join(metagenome_annot %>% 
                  select(taxa_id, deepest_taxon),
                by = c("feature" = "taxa_id")
      ) %>%
      # move deepest_taxon to the front left of the dataset 
      select(deepest_taxon, everything())
    
    sig_maaslin2_species_longitudinal_model %>% count(name)
    sig_maaslin2_species_longitudinal_model %>% count(metadata)
    sig_maaslin2_species_longitudinal_model %>% count(value)
    
    # save cleaned results file 
    write.csv(
      sig_maaslin2_species_longitudinal_model,
      "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/longitudinal_model/Sig_longitudinal_model_species_output.csv",
      row.names = FALSE)
    
    ######   Create figure for compositional model  ---- 
    
    # Clean up species names for plotting 
    sig_maaslin2_species_longitudinal_model <- sig_maaslin2_species_longitudinal_model %>%
      mutate(
        # shorten species name - extract genus + species only
        label = str_extract(deepest_taxon, "[A-Z][a-z]+_[a-z]+$"),
        label = coalesce(label, deepest_taxon),  # fallback if regex fails
        label = str_replace_all(label, "_", " "),
        # direction of effect
        direction = ifelse(coef > 0, "Enriched", "Depleted")
      )
    
    sig_maaslin2_species_longitudinal_model
    
    # Plot 
    p_maaslin_longitudinal <- ggplot(sig_maaslin2_species_longitudinal_model, 
                        aes(x = coef, 
                            y = reorder(label, coef),
                            colour = value)) +
      
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
      
      geom_segment(aes(x = 0, xend = coef,
                       y = reorder(label, coef),
                       yend = reorder(label, coef)),
                   linewidth = 0.4, alpha = 0.6) +
      
      geom_point(size = 3, alpha = 0.85) +
      
      scale_colour_manual(
        values = c(
          "OS_post_fracture"   = "#D55E00",          # your old sedentary orange
          "YS_post_fmt"        = "#0072B2",
          "YS_post_fracture"   = "#56B4E9",          # lighter blue for contrast
          "YT_post_fmt"        = "#009E73",
          "YT_post_fracture"   = "#66C2A5"           # lighter green
        ),
        labels = c(
          "OS_post_fracture"   = "Old Sedentary post fracture",
          "YS_post_fmt"        = "Young Sedentary pre fracture",
          "YS_post_fracture"   = "Young Sedentary post fracture",
          "YT_post_fmt"        = "Young Trained pre fracture",
          "YT_post_fracture"   = "Young Trained post fracture"
        ),
        name = "Group & Timepoint\n(coef vs OS pre fracture)"
      ) +
      
      
      labs(
        title = "Significant species differences\n(Interaction of donor group + timepoint adj. for sex)",
        x = "CLR coefficient (log-fold change)",
        y = NULL
      ) +
      
      facet_wrap(~ value, 
                 scales = "free_y",
                 labeller = labeller(value = c("OS_post_fracture" = "Old sedentary post fracture",
                                               "YS_post_fmt" = "Young sedentary pre fracture",
                                               "YS_post_fracture" = "Young sedentary post fracture",
                                               "YT_post_fmt" = "Young trained pre fracture",
                                               "YT_post_fracture" = "Young trained post fracture"))) +
      
      theme_pubr(base_size = 13) +
      theme(
        legend.position  = "none",
        plot.title       = element_text(face = "bold", hjust = 0.5),
        strip.text       = element_text(face = "bold"),
        strip.placement = "outside",  # Place facet labels outside the plot 
        strip.background = element_blank(),
        axis.text.y      = element_text(face = "italic", size = 9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3)
      )
    
    p_maaslin_longitudinal
    
    ######   Save plot  ---- 
    png("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Write_up/figures/For_presentation/significant_species_Maaslin2_longitudinal_model_n=39.png", width = 16, height = 8, units = 'in', res = 600)
    p_maaslin_longitudinal
    
    dev.off()

# -------------------------------------------------------------------------- # 
    
# ----------------------------------------------- # 
#   Correlation between taxa and CCL28 levels  ---- 
# ----------------------------------------------- # 
    
    # gut microbiome data only 
    dat_microb <- df %>% 
      select(animal_id,
             all_of(species_cols)
      )
    
    # convert microbe data to decimal proportions 
    dat_microb[ ,-1] <- sapply(dat_microb[ ,-1], function(x) (x/100))
    
    dat_microb <- # move id to rownames 
      dat_microb %>%
      tibble::column_to_rownames('animal_id')
    
    # set prevalence threshold (5%) 
    prevalence_threshold <- 0.05
    
    # filter microbes present in at least prevalence_threshold of samples 
    microb_prevalence <- colMeans(dat_microb > 0)  # proportion of samples with non-zero abundance per microbe 
    
    cat("n taxa passing prevalence filter:", sum(microb_prevalence > 0.05))
    
    dat_microb <- dat_microb[ , microb_prevalence >= prevalence_threshold]  # keep microbes above threshold 
    
    
    # filter to metadata and outcomes 
    dat_meta <- df %>%
      select(animal_id, CCL28_pgml, Group, sex) %>%
      mutate(
        Group = relevel(factor(Group), ref = "OS-Tr-FX"),
        sex = factor(sex),
        
        # create interaction groups
        CCL28_YS = ifelse(Group == "YS-Tr-FX", CCL28_pgml, 0),
        CCL28_YT = ifelse(Group == "YT-Tr-FX", CCL28_pgml, 0)
      )
    
    dat_meta <-  # move iid to rownames 
      dat_meta %>%
      tibble::column_to_rownames('animal_id')
    
    
    # Run model 
    fit <- Maaslin2(
      input_data  = dat_microb,
      input_metadata = dat_meta,
      output = "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/CCL28",
      fixed_effects = c("CCL28_pgml", "CCL28_YS", "CCL28_YT", "Group", "sex"),
      normalization = "CLR",
      transform = "none",
      min_abundance = 0,
      max_significance = 0.2,
      min_prevalence = 0,
      cores = parallel::detectCores()-1,
      plot_scatter = FALSE,
      plot_heatmap = FALSE
    )
    
    table(fit$results$metadata)
    table(fit$results$value)
    table(fit$results$name)
    
    
    sig_maaslin2_species_CCL28_model <- fit$results %>% 
      # keep significant taxa 
      filter(qval < 0.2 &
               metadata %in% c("CCL28_YS", "CCL28_YT")
      ) %>%
      
      left_join(metagenome_annot %>% 
                  select(taxa_id, deepest_taxon),
                by = c("feature" = "taxa_id")
      ) %>%
      # move deepest_taxon to the front left of the dataset 
      select(deepest_taxon, everything())
    
    sig_maaslin2_species_CCL28_model %>% count(name)
    sig_maaslin2_species_CCL28_model %>% count(metadata)
    sig_maaslin2_species_CCL28_model %>% count(value)
    
    # save cleaned results file 
    write.csv(
      sig_maaslin2_species_CCL28_model,
      "/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Analysis/Chile_Mice/Maaslin2_results/CCL28/Sig_CCL28_model_species_output.csv",
      row.names = FALSE)
    
    ######   Create figure for CCL28 model  ---- 
    
    # Clean up species names for plotting 
    sig_maaslin2_species_CCL28_model <- sig_maaslin2_species_CCL28_model %>%
      mutate(
        # shorten species name - extract genus + species only
        label = str_extract(deepest_taxon, "[A-Z][a-z]+_[a-z]+$"),
        label = coalesce(label, deepest_taxon),  # fallback if regex fails
        label = str_replace_all(label, "_", " "),
        # direction of effect
        direction = ifelse(coef > 0, "Enriched", "Depleted"),
        effect = case_when(
          metadata == "CCL28_YS" ~ "YS",
          metadata == "CCL28_YT" ~ "YT"
          ))
    
    sig_maaslin2_species_CCL28_model
    
    # Plot 
    p_maaslin_CCL28_taxa <- ggplot(sig_maaslin2_species_CCL28_model, 
                                   aes(x = coef, 
                                       y = reorder(label, coef),
                                       colour = effect)) +
      
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
      
      geom_segment(aes(x = 0, xend = coef,
                       y = reorder(label, coef),
                       yend = reorder(label, coef)),
                   linewidth = 0.4, alpha = 0.6) +
      
      geom_point(size = 3, alpha = 0.85) +
      
      scale_colour_manual(
        values = c("YS" = "#0072B2", "YT" = "#009E73"),
        labels = c("YS" = "Young Sedentary", "YT" = "Young Trained"),
        name = "Effect vs OS"
      ) +
      
      labs(
        title = "Significant species differences\n(Interaction of donor group + timepoint adj. for sex)",
        x = "CLR coefficient (log-fold change)",
        y = NULL
      ) +
      
      facet_wrap(~ effect,
                 scales = "free_y",
                 labeller = labeller(effect = c(
                   "YS" = "Young sedentary",
                   "YT" = "Young trained"
                 ))) +
      
      theme_pubr(base_size = 13) +
      theme(
        legend.position  = "none",
        plot.title       = element_text(face = "bold", hjust = 0.5),
        strip.text       = element_text(face = "bold"),
        strip.placement = "outside",  # Place facet labels outside the plot 
        strip.background = element_blank(),
        axis.text.y      = element_text(face = "italic", size = 9),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3)
      )
    
    p_maaslin_CCL28_taxa
    
    
    ######   Save plot  ---- 
    png("/Users/panayiotislouca/Documents/KCL_files/Chemokines_fractures_frailty/Write_up/figures/For_presentation/significant_species_Maaslin2_CCL28_model_n=39.png", width = 16, height = 8, units = 'in', res = 600)
    p_maaslin_CCL28_taxa
    
    dev.off()
    
    

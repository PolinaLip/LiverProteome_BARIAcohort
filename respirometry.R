library(ggplot2)
library(tidyverse)
library(ggtext)
library(rstatix)
library(ggpubr)

### Functions ####
{
  plot_chosen_trait_with_stat <- function(data, 
                                          trait,
                                          trait_with_unit = trait,
                                          formula4stat,
                                          what_pval = 'p.adj.signif',
                                          sample_label=T,
                                          plot_test=T,
                                          test = 'ttest',
                                          step_incr = 0.008){
    res.aov <- aov(formula4stat, data = data)  
    cat(crayon::bold('ANOVA results:\n\n'))
    print(summary(res.aov))
    
    if (test == 'ttest') {
      
      stat.test <- data %>% t_test(formula4stat)
      cat(crayon::bold('\nt-test results:\n\n'))
      print(stat.test)
      stat.test <- stat.test %>% add_xy_position(x = "status_name")
      
    } else if (test == 'tukey') {
      
      TUKEY <- TukeyHSD(x=res.aov, "status_name", conf.level=0.95)
      cat(crayon::bold('\nTukey results:\n\n'))
      print(TUKEY)
      stat.test <- as.data.frame(TUKEY$status_name)
      stat.test$group1 <- str_split_i(rownames(stat.test), '-', i = 1)
      stat.test$group2 <- str_split_i(rownames(stat.test), '-', i = 2)
      stat.test$p.adj <- round(stat.test$`p adj`, digits = 3)
      stat.test$p.adj.signif <- ifelse(stat.test$`p adj` <= 0.001, '***',
                                       ifelse(stat.test$`p adj` <= 0.01, '**',
                                              ifelse(stat.test$`p adj` <= 0.05, '*', 
                                                     ifelse(stat.test$`p adj` <= 0.1, '#', NA))))
    }
    
    if (plot_test) {
      (bxp <- ggboxplot(data, 
                        x = "status_name", 
                        y = trait, 
                        color = "status_name",
                        add = "jitter", 
                        add.params = list(size = 3, alpha = 0.5))
      ) +
        stat_pvalue_manual(stat.test, 
                           label = what_pval, 
                           hide.ns = T,
                           size = 5,
                           tip.length = 0.01,
                           y.position = max(data[trait], na.rm = T) + 
                             max(data[trait], na.rm = T) * 0.01, 
                           step.increase = max(data[trait], na.rm = T) * step_incr) +
        ylab(trait_with_unit) +
        scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
        (if (sample_label) {
          list(geom_text_repel(label = data$Proteomic_ID))
        } else {
          list()
        }) +
        
        #stat_compare_means(label.y = 80, method = 'anova') +
        theme(axis.title.x = element_blank(),
              legend.text = element_text(size = 8))
      
    } else {
      ggplot(data, aes_string("status_name", trait, color = "status_name")) +
        geom_boxplot(outlier.color = NA) +
        geom_jitter(size = 3, alpha = 0.5) +
        scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
        ylab(trait_with_unit) +
        theme_light() +
        theme(axis.title.x = element_blank())
    }
  }
}

### Upload the data ####
{
  clin_updated <- read.delim('initial_data/Clinical_updated_20251125.csv', sep = ',')
  
  mito_data_init <- clin_updated |>
    dplyr::filter(Event == 'OP  ') |>
    dplyr::filter(ID_upd != '') |>
    column_to_rownames('ID_upd') |>
    dplyr::select(colnames(clin_updated)[grepl('OP.Liver.NS.|OP.Liver.FNS', colnames(clin_updated))])
  colnames(mito_data_init) <- c('NL', 'Np', 'NSp', 'NSe', 
                                'FL', 'Fp', 'FNp', 'FNSp', 'FNSe')
  
  mef <- read.delim('MEF_per_sample.csv', sep = ',', row.names = 1)
  
  mito_data_init <- mito_data_init |>
    dplyr::filter(rownames(mito_data_init) %in% mef$sample)
  mito_data_init <- mito_data_init[match(mef$sample,
                                         rownames(mito_data_init)),]
  
  mito_data_mefnorm <- sweep(mito_data_init, 1, mef$mef, "/")
  # write.csv(mito_data_mefnorm, 'respData_MEFnorm.csv')
  mito_data_init_toplot <- mito_data_init |>
    rownames_to_column('sample') |>
    mutate(status_name = meta_proteome$status[match(sample, meta_proteome$Sample)],
           obese = factor(case_when(status_name != 'Lean' ~ 1,
                                    T ~ 0)))
  
  mito_data_mefnorm_toplot <- mito_data_mefnorm |>
    rownames_to_column('sample') |>
    mutate(status_name = meta_proteome$status[match(sample, meta_proteome$Sample)],
           obese = factor(case_when(status_name != 'Lean' ~ 1,
                                    T ~ 0)))
  
  mito_data_mefnorm_toplot_wo_lean <- mito_data_mefnorm_toplot |>
    dplyr::filter(status_name != 'Lean')
  mito_data_mefnorm_toplot_wo_lean <- droplevels(mito_data_mefnorm_toplot_wo_lean)
}

### CSA ####

{
  csa_act <- clin_updated |>
    dplyr::filter(Event == 'OP  ') |>
    dplyr::select(c(ID_upd, Status, 
                    OP.Liver.CSA..nmol.min.mg.protein., 
                    OP.Liver.CSA..µmol.ml.min.)) |>
    dplyr::filter(ID_upd != '')
  csa_act$MASLD_status <- meta_proteome$status[match(csa_act$ID_upd, 
                                                     meta_proteome$Sample)]
  csa_act |>
    dplyr::filter(!is.na(OP.Liver.CSA..nmol.min.mg.protein.)) |>
    ggplot(aes(MASLD_status, OP.Liver.CSA..nmol.min.mg.protein.)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    theme_light()
  csa_act |>
    dplyr::filter(!is.na(OP.Liver.CSA..µmol.ml.min.)) |>
    ggplot(aes(MASLD_status, OP.Liver.CSA..µmol.ml.min.)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    theme_light()
  
  csa_act <- csa_act |>
    dplyr::filter(!is.na(OP.Liver.CSA..nmol.min.mg.protein.))
  mito_data_CSAnorm <- mito_data_init |>
    dplyr::filter(rownames(mito_data_init) %in% csa_act$ID_upd)
  mito_data_CSAnorm <- mito_data_CSAnorm[match(csa_act$ID_upd, 
                                               rownames(mito_data_CSAnorm)),]
  mito_data_CSAnorm <- sweep(mito_data_CSAnorm, 1, csa_act$OP.Liver.CSA..nmol.min.mg.protein., "/")
  mito_data_CSAnorm_toplot <- mito_data_CSAnorm |>
    rownames_to_column('sample') |>
    mutate(status_name = meta_proteome$status[match(sample, meta_proteome$Sample)],
           obese = factor(case_when(status_name != 'Lean' ~ 1,
                                    T ~ 0)))
  
}
### Plot the data ####
{
  clinical_trait = 'NSe'
  nice_name = 'NS~E~'
  
  current_formula = as.formula(sprintf("%s ~ status_name", clinical_trait))
  plot_chosen_trait_with_stat(mito_data_init_toplot, 
                              trait = clinical_trait, 
                              formula4stat = current_formula, 
                              what_pval = 'p.adj', # 'p.adj.signif', 'p.adj', 'p'
                              sample_label = F, 
                              plot_test = T, 
                              test = 'ttest',
                              step_incr = 0.003) +
    labs(y = nice_name) +
    theme(legend.position = 'none', axis.title.y = element_markdown())
  
  ggsave(paste0('resp/',
                clinical_trait, '_[WelchTtest].png'),
         height = 2.8, width = 2.5, scale = 1.1)
  
  plot_chosen_trait_with_stat(mito_data_init_toplot, 
                              trait = clinical_trait, 
                              formula4stat = current_formula, 
                              what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj', 'p'
                              sample_label = F, 
                              plot_test = T, 
                              test = 'tukey',
                              step_incr = 0.003) +
    labs(y = nice_name) +
    theme(legend.position = 'none', axis.title.y = element_markdown())
  
  ggsave(paste0('resp/',
                clinical_trait, '_[ANOVA-Tukey].png'),
         height = 2.8, width = 2.5, scale = 1.1)
  
  plot_chosen_trait_with_stat(mito_data_mefnorm_toplot, 
                              trait = clinical_trait, 
                              formula4stat = current_formula, 
                              what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj', 'p'
                              sample_label = F, 
                              plot_test = T, 
                              test = 'ttest',
                              step_incr = 0.03) +
    labs(y = nice_name) +
    theme(legend.position = 'none', axis.title.y = element_markdown())
  
  ggsave(paste0('resp/',
                clinical_trait, '_[WelchTtest]_afterMEFnorm.png'),
         height = 2.8, width = 2.5, scale = 1.1)
  
  plot_chosen_trait_with_stat(mito_data_mefnorm_toplot, 
                              trait = clinical_trait, 
                              formula4stat = current_formula, 
                              what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj', 'p'
                              sample_label = F, 
                              plot_test = T, 
                              test = 'tukey',
                              step_incr = 0.01) +
    labs(y = nice_name) +
    scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
    theme(legend.position = 'none', 
          # axis.title.y = element_markdown(),
          text = element_text(family = 'Roboto'), 
          axis.text.x = element_text(size = 9),
          axis.title.y = element_blank())
  
  ggsave(paste0('resp/',
                clinical_trait, '_[ANOVA-Tukey]_afterMEFnorm2.png'),
         height = 2.6, width = 2.6, scale = 0.85)
  ggsave(paste0('resp/',
                clinical_trait, '_[ANOVA-Tukey]_afterMEFnorm.svg'),
         height = 2.65, width = 2.65, scale = 0.85)
  
  plot_chosen_trait_with_stat(mito_data_mefnorm_toplot_wo_lean, 
                              trait = clinical_trait, 
                              formula4stat = current_formula, 
                              what_pval = 'p', # 'p.adj.signif', 'p.adj', 'p'
                              sample_label = F, 
                              plot_test = T, 
                              test = 'tukey',
                              step_incr = 0.01) +
    labs(y = nice_name) +
    theme(legend.position = 'none', axis.title.y = element_markdown()) +
    scale_color_manual('Status:', values = c("#7570b3", "#d95f02"))
  ggsave(paste0('resp/',
                clinical_trait, '_[WelchTtest]_AfterMEFNorm_woLean2.png'),
         height = 2.8, width = 2, scale = 1.1)
}


{
  clinical_trait = 'NSe'
  nice_name = 'NS~E~'
  current_formula = as.formula(sprintf("%s ~ status_name", clinical_trait))
  
  res.aov <- aov(current_formula, data = mito_data_CSAnorm_toplot)  
  cat(crayon::bold('ANOVA results:\n\n'))
  print(summary(res.aov))
  
  TUKEY <- TukeyHSD(x=res.aov, "status_name", conf.level=0.95)
  cat(crayon::bold('\nTukey results:\n\n'))
  print(TUKEY)
  stat.test <- as.data.frame(TUKEY$status_name)
  stat.test$group1 <- str_split_i(rownames(stat.test), '-', i = 1)
  stat.test$group2 <- str_split_i(rownames(stat.test), '-', i = 2)
  stat.test$p.adj <- round(stat.test$`p adj`, digits = 3)
  stat.test$p.adj.signif <- ifelse(stat.test$`p adj` <= 0.001, '***',
                                   ifelse(stat.test$`p adj` <= 0.01, '**',
                                          ifelse(stat.test$`p adj` <= 0.05, '*', 
                                                 ifelse(stat.test$`p adj` <= 0.1, '#', NA))))
  stat.test
  (bxp <- ggboxplot(mito_data_CSAnorm_toplot, 
                    x = "status_name", 
                    y = clinical_trait, 
                    color = "status_name",
                    add = "jitter", 
                    add.params = list(size = 3, alpha = 0.5))
  ) +
    scale_color_manual('Status:', values = c("#7570b3", "#d95f02")) +
    scale_x_discrete(labels = c('OBE\nMASLD–','OBE\nMASLD+')) +
    guides(color = 'none') +
    theme(axis.title = element_blank())
  
  ggsave(paste0('resp/',
                clinical_trait, '_[ANOVA-Tukey]_CSAnorm.png'),
         height = 2.6, width = 2.6, scale = 0.85)
  ggsave(paste0('resp/',
                clinical_trait, '_[ANOVA-Tukey]_CSAnorm.svg'),
         height = 2.65, width = 2.65, scale = 0.85)    
}

library(tidyverse)
### Functions ####

{
  plotProteinsByProtNames <- function(proteome, 
                                      meta_proteome, 
                                      uniprot_db, 
                                      pattern2search,
                                      ncol=6) {
    
    proteome_long <- proteome %>%
      rownames_to_column(var = "protein") %>%
      pivot_longer(cols = -protein,
                   names_to = "sample")
    
    proteome_long$status <- 
      meta_proteome[match(proteome_long$sample, meta_proteome$Sample),]$status
    
    if (!grepl('_HUMAN', pattern2search[1])) {
      chosen_proteins <-  sub('$', '_HUMAN', pattern2search)
    } else {
      chosen_proteins <- pattern2search
    }
    
    toplot_bunch <- dplyr::filter(proteome_long, protein %in% chosen_proteins) %>%
      dplyr::rename(protein_value = value)
    toplot_bunch$protein_name <- 
      uniprot_db[match(toplot_bunch$protein, uniprot_db$Entry.Name),]$Gene.Names
    toplot_bunch$protein_name <- sub('([^ ]*) .*$', '\\1', toplot_bunch$protein_name)
    
    ggplot(toplot_bunch, aes(status, protein_value, color = status)) +
      facet_wrap(~ protein_name, ncol = ncol, 
                 #scales = 'free_y'
      ) +
      geom_boxplot(outlier.colour = NA) +
      geom_jitter(alpha = 0.6, size = 1) +
      scale_y_continuous('Scaled intensities') +
      scale_x_discrete(NULL) +
      scale_color_manual('Status', values = c('#1b9e77','#7570b3','#d95f02')) +
      theme_bw() +
      theme(axis.text.x = element_text(size = 5.8),
            legend.text = element_text(margin = margin(t=3, b=3)))
  }
  
  anova_tukey_table <- function(proteome, 
                                meta_proteome,
                                chosen_proteins){
    
    data <- t(proteome) %>% as.data.frame()
    
    if (!grepl('_HUMAN', chosen_proteins[1])) {
      chosen_proteins <-  sub('$', '_HUMAN', chosen_proteins)
    } else {
      chosen_proteins <- chosen_proteins
    }
    
    data <- data[colnames(data) %in% chosen_proteins]
    data$status <- meta_proteome$status[match(rownames(data), meta_proteome$Sample)]
    
    pval_table <- NULL
    for (prot in 1:(ncol(data) - 1)){
      current_formula = as.formula(sprintf("%s ~ status", colnames(data)[prot]))
      res.aov <- aov(current_formula, data = data)
      anova_pval <- summary(res.aov)[[1]][["Pr(>F)"]][1]
      
      TUKEY <- TukeyHSD(x=res.aov, "status", conf.level=0.95)
      all_pvals <- c(anova_pval, as.numeric(TUKEY$status[,4]))
      pval_table <- rbind(pval_table, all_pvals)
    }
    pval_table <- as.data.frame(pval_table)
    rownames(pval_table) <- colnames(data)[1:(ncol(data) - 1)]
    colnames(pval_table) <- c('ANOVA_pval', 
                              'Lean_vs_Obese, padj',
                              'Lean_vs_MASL, padj',
                              'Obese_vs_MASL, padj')
    
    pval_table$ANOVA_padj <- p.adjust(pval_table$ANOVA_pval, method = 'fdr')
    return(pval_table)
  }
  
  ttest_table <- function(proteome, 
                          meta_proteome,
                          chosen_proteins){
    
    data <- t(proteome) %>% as.data.frame()
    
    if (!grepl('_HUMAN', chosen_proteins[1])) {
      chosen_proteins <-  sub('$', '_HUMAN', chosen_proteins)
    } else {
      chosen_proteins <- chosen_proteins
    }
    
    data <- data[colnames(data) %in% chosen_proteins]
    data$status <- meta_proteome$status[match(rownames(data), meta_proteome$Sample)]
    
    pval_table <- NULL
    for (prot in 1:(ncol(data) - 1)){
      current_formula = as.formula(sprintf("%s ~ status", 
                                           colnames(data)[prot]))
      
      stat.test <- rstatix::t_test(formula = current_formula, data = data)
      stat.test <- stat.test |> rstatix::add_xy_position(x = "status")
      
      pval_table <- rbind(pval_table, t(dplyr::select(stat.test, c(p.adj))))
    }
    pval_table <- as.data.frame(pval_table)
    rownames(pval_table) <- colnames(data)[1:(ncol(data) - 1)]
    colnames(pval_table) <- c('Lean_vs_Obese, padj',
                              'Lean_vs_MASL, padj',
                              'Obese_vs_MASL, padj')
    
    return(pval_table)
  }
  
  plot_prot_with_stat <- function(proteome, 
                                  meta_proteome,
                                  chosen_proteins,
                                  test_type,
                                  hide_ns = T,
                                  pval_choice = 'p.signif', #p
                                  step_increase = 0.16,
                                  y.pos_add = 0.4,
                                  ylim_add = 1.6)  
  {
    
    data <- t(proteome) |> as.data.frame()
    
    if (!grepl('_HUMAN', chosen_proteins[1])) {
      chosen_proteins <-  sub('$', '_HUMAN', chosen_proteins)
    } else {
      chosen_proteins <- chosen_proteins
    }
    
    data <- data[colnames(data) %in% chosen_proteins]
    data$status <- meta_proteome$status[match(rownames(data), meta_proteome$Sample)]
    
    if (test_type == 'ttest') {
      pval_table <- NULL
      for (prot in 1:(ncol(data) - 1)){
        current_formula = as.formula(sprintf("%s ~ status", 
                                             colnames(data)[prot]))
        
        stat.test <- rstatix::t_test(formula = current_formula, data = data)
        stat.test <- stat.test |> rstatix::add_xy_position(x = "status")
        
        pval_table <- rbind(pval_table, t(dplyr::select(stat.test, c(p.adj))))
      }
      pval_table <- as.data.frame(pval_table)
      rownames(pval_table) <- colnames(data)[1:(ncol(data) - 1)]
      colnames(pval_table) <- c('Lean_vs_Obese, padj',
                                'Lean_vs_MASL, padj',
                                'Obese_vs_MASL, padj')
      
    } else if (test_type == 'tukey') {
      
      pval_table <- NULL
      for (prot in 1:(ncol(data) - 1)){
        current_formula = as.formula(sprintf("%s ~ status", colnames(data)[prot]))
        res.aov <- aov(current_formula, data = data)
        anova_pval <- summary(res.aov)[[1]][["Pr(>F)"]][1]
        
        TUKEY <- TukeyHSD(x=res.aov, "status", conf.level=0.95)
        all_pvals <- c(as.numeric(TUKEY$status[,4]))
        pval_table <- rbind(pval_table, all_pvals)
      }
      pval_table <- as.data.frame(pval_table)
      rownames(pval_table) <- colnames(data)[1:(ncol(data) - 1)]
      colnames(pval_table) <- c('Lean_vs_Obese, padj',
                                'Lean_vs_MASL, padj',
                                'Obese_vs_MASL, padj')
    }
    
    test_long <- pval_table |>
      rownames_to_column('protein') |>
      pivot_longer(cols = -protein, names_to = 'group', values_to = 'pval')
    
    test_long$padj <- p.adjust(test_long$pval, method = 'fdr')
    
    test_long$group1 <- sub('([a-zA-Z]+)_vs_.*', '\\1', test_long$group)
    test_long$group2 <- sub('.*_vs_([a-zA-Z]+), padj', '\\1', test_long$group)
    test_long[test_long$group1 == 'Obese',]$group1 <- 'Obese\nwithout\nMASL'
    test_long[test_long$group2 == 'Obese',]$group2 <- 'Obese\nwithout\nMASL'
    test_long[test_long$group2 == 'MASL',]$group2 <- 'Obese\nwith\nMASL'
    
    data_long <- data %>%
      rownames_to_column(var = 'sample') |>
      pivot_longer(-c(sample,status), names_to = 'protein', values_to = 'intensities')
    
    test_long$p <- round(test_long$pval, digits = 4)
    test_long$uniprot_name <- 
      uniprot_db[match(test_long$protein, uniprot_db$Entry.Name),]$Gene.Names
    test_long$uniprot_name <- sub('([^ ]*) .*$', '\\1', test_long$uniprot_name)
    
    test_long$p.signif <- ifelse(test_long$pval <= 0.005, '**', 
                                 ifelse(test_long$pval <= 0.05, '*', 
                                        ifelse(test_long$pval < 0.1, '#', 'ns')))
    
    data_long$uniprot_name <- 
      uniprot_db[match(data_long$protein, uniprot_db$Entry.Name),]$Gene.Names
    data_long$uniprot_name <- sub('([^ ]*) .*$', '\\1', data_long$uniprot_name)
    
    ggpubr::ggboxplot(data_long, 
                      x = "status", y = "intensities", color = 'status', outlier.colour = NA,
                      ylim = c(min(data_long$intensities), max(data_long$intensities) + ylim_add),
                      facet.by = "uniprot_name", scales = 'free_y', ncol = 4) +
      geom_jitter(aes(color = status), alpha = 0.5) +
      ggpubr::stat_pvalue_manual(test_long, 
                                 y.position = max(data_long$intensities) + y.pos_add, 
                                 step.increase = step_increase,
                                 tip.length = 0.01,
                                 step.group.by = 'uniprot_name',
                                 label = pval_choice,
                                 size = 4, 
                                 hide.ns = hide_ns) +
      scale_color_manual('Status:', values = c('#1b9e77','#7570b3','#d95f02')) +
      ylab('Scaled intensities') +
      theme_bw() +
      theme(axis.title.x = element_blank(),
            axis.text.x = element_text(size = 10),
            axis.title.y = element_text(size = 15),
            panel.grid.major = element_line(linetype = 3, colour = 'grey85'),
            panel.grid.minor = element_line(linetype = 3, colour = 'grey85'), 
            legend.position = 'top')
  }
}

### Upload data ####
{
  message('Upload proteome after Mito normalization (see mitoproteome.R)')
  
  filename <- 'intensities_proteome_[NormMitoProteins_and_NormSepNonMito].csv'
  
  proteome_norm <- 
    read.delim(filename, sep = ',', row.names = 1) |> 
    update_protein_names() 
  
  # MitoCarta3.0 database
  message('Upload MitoCarta3.0 database')
  mitocarta <- read.delim('initial_data/MitoCarta3.0.csv', sep = '\t')
  message(sprintf('There are %i proteins in the MitoCarta3.0 database', nrow(mitocarta)))
}

### Find MT-DNA proteins ####

{
  mtdna_proteins <- mitocarta$Symbol[mitocarta$hg19_Chromosome == 'chrM']
  mtdna_proteins <- as.character(na.omit(mtdna_proteins))
  mtdna_prot <- proteome_norm[uniprot_db_filtered$Entry.Name[uniprot_db_filtered$Gene.Names_first %in% mtdna_proteins],] |>
    na.omit()
  message(sprintf('%i MT-DNA proteins found in the liver proteome', 
                  nrow(mtdna_prot)))
  
  print(plotProteinsByProtNames(proteome = proteome_BeforeMitonorm,
                                meta_proteome = meta_proteome, 
                                uniprot_db = uniprot_db_filtered, 
                                pattern2search = rownames(mtdna_prot), 
                                ncol = 4) +
          ggtitle('mtDNA proteins before Normalisation'))
  print(plotProteinsByProtNames(proteome = proteome_norm,
                                meta_proteome = meta_proteome, 
                                uniprot_db = uniprot_db_filtered, 
                                pattern2search = rownames(mtdna_prot), 
                                ncol = 4) +
          ggtitle('mtDNA proteins after Normalisation'))
  
  anova_tukey_res <- anova_tukey_table(proteome = proteome_norm,
                                       meta_proteome = meta_proteome, 
                                       chosen_proteins = rownames(mtdna_prot))
  
  ttest_res <- ttest_table(proteome = proteome_norm,
                           meta_proteome = meta_proteome, 
                           chosen_proteins = rownames(mtdna_prot))
  ttest_res <- ttest_table(proteome = proteome_BeforeMitonorm,
                           meta_proteome = meta_proteome, 
                           chosen_proteins = rownames(mtdna_prot))
  
  print(plot_prot_with_stat(proteome = proteome_BeforeMitonorm,
                            meta_proteome = meta_proteome,
                            chosen_proteins = rownames(mtdna_prot),
                            test_type = 'ttest') +
          ggtitle('mtDNA proteins before Normalisation, T-test'))
  
  # ggsave('mtDNAproteins[beforeMitoNorm]_[ttest].png',
  #        width = 7, height = 6)
  print(plot_prot_with_stat(proteome = proteome_BeforeMitonorm,
                            meta_proteome = meta_proteome,
                            chosen_proteins = rownames(mtdna_prot),
                            test_type = 'tukey', 
                            ylim_add = 1) +
          ggtitle('mtDNA proteins before Normalisation, ANOVA with post-hoc Tukey'))
  # ggsave('mtDNAproteins[beforeMitoNorm]_[tukey].png',
  #        width = 7, height = 5.8)
  print(plot_prot_with_stat(proteome = proteome_BeforeMitonorm,
                            meta_proteome = meta_proteome,
                            chosen_proteins = rownames(mtdna_prot),
                            test_type = 'tukey') +
          ggtitle('mtDNA proteins before Normalisation, Tukey'))
  
  # ggsave('mtDNAproteins[beforeMitoNorm]_[tukey].png',
  #        width = 7, height = 6)
  
  print(plot_prot_with_stat(proteome = proteome_norm,
                            meta_proteome = meta_proteome,
                            chosen_proteins = rownames(mtdna_prot),
                            test_type = 'ttest') +
          ggtitle('mtDNA proteins after Normalisation, T-test'))
  
  # ggsave('mtDNAproteins[afterMitoNorm]_[ttest].png',
  #        width = 7, height = 6)
  
  print(plot_prot_with_stat(proteome = proteome_norm,
                            meta_proteome = meta_proteome,
                            chosen_proteins = rownames(mtdna_prot),
                            test_type = 'tukey',
                            ylim_add = 0.8, y.pos_add = 0) +
          ggtitle('mtDNA proteins after Normalisation, Tukey'))
  
  # ggsave('mtDNAproteins[AfterMitoNorm]_[tukey].png',
  #        width = 7, height = 6)
  
}

plot_prot_with_stat(proteome = proteome_norm,
                    meta_proteome = meta_proteome,
                    chosen_proteins = 'CISY_HUMAN',
                    test_type = 'ttest') +
  ggtitle('After Normalisation')
# ggsave('CS[afterMitoNorm]_[ttest].png',
#        width = 2.5, height = 4)
# plot_prot_with_stat(proteome = proteome_norm,
#                     meta_proteome = meta_proteome,
#                     chosen_proteins = 'CISY_HUMAN',
#                     test_type = 'tukey', pval_choice = 'pval_round')+
#   ggtitle('After Normalisation')
plot_prot_with_stat(proteome = proteome_BeforeMitonorm,
                    meta_proteome = meta_proteome,
                    chosen_proteins = 'CISY_HUMAN',
                    test_type = 'ttest'
) +
  ggtitle('Before Normalisation')
# plot_prot_with_stat(proteome = proteome_BeforeMitonorm,
#                     meta_proteome = meta_proteome,
#                     chosen_proteins = 'CISY_HUMAN',
#                     test_type = 'tukey', pval_choice = 'p')+
#   ggtitle('Before Normalisation')
# ggsave('CS[beforeMitoNorm]_[ttest].png',
#        width = 2.5, height = 4)
anova_tukey_res <- anova_tukey_table(proteome = proteome_BeforeMitonorm,
                                     meta_proteome = meta_proteome, 
                                     chosen_proteins = 'CISY_HUMAN')
anova_tukey_res
anova_tukey_res <- anova_tukey_table(proteome = proteome_norm,
                                     meta_proteome = meta_proteome, 
                                     chosen_proteins = 'CISY_HUMAN')
anova_tukey_res

### CSA activity ####
{
  clin_updated <- read.delim('Clinical_updated_20251125.csv', sep = ',')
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
  
  mito_sumabund_4CSA <- mito_sumabund |>
    dplyr::filter(sample %in% csa_act$ID_upd)
  mito_sumabund_4CSA <- mito_sumabund_4CSA[match(csa_act$ID_upd, 
                                                 mito_sumabund_4CSA$sample),]
  
  
  cor(mito_sumabund_4CSA$mef, csa_act$OP.Liver.CSA..nmol.min.mg.protein., 
      use = 'pairwise.complete.obs',method = 'spearman')
  cor(mito_sumabund_4CSA$mef, csa_act$OP.Liver.CSA..µmol.ml.min., 
      use = 'pairwise.complete.obs',method = 'spearman')
  
  csa_act$MEF <- mito_sumabund_4CSA$mef
  
  ggplot(csa_act, aes(OP.Liver.CSA..nmol.min.mg.protein., MEF)) +
    geom_point(aes(color = MASLD_status)) +
    theme_light()
  
  ggplot(csa_act, aes(OP.Liver.CSA..µmol.ml.min., MEF)) +
    geom_point(aes(color = MASLD_status)) +
    theme_light()
  
}

### mtDNA ####
{
  clin_updated <- read.delim('Clinical_updated_20251125.csv', sep = ',')
  mtDNA <- clin_updated |>
    dplyr::filter(Event == 'OP  ') |>
    dplyr::select(c(ID_upd, Status, mtDNA_log_NDtoLPL)) |>
    dplyr::filter(ID_upd != '')
  mtDNA$MASLD_status <- meta_proteome$status[match(mtDNA$ID_upd, 
                                                   meta_proteome$Sample)]
  mtDNA |>
    dplyr::filter(!is.na(mtDNA_log_NDtoLPL)) |>
    ggplot(aes(MASLD_status, mtDNA_log_NDtoLPL)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    ylab('mtDNA, log(ND/PL)') +
    theme_light() +
    theme(axis.title.x = element_blank())
  # ggsave('mtDNA.png', width = 3, height = 2)
  
  mtDNA |>
    dplyr::filter(MASLD_status != 'Lean') |>
    ggplot(aes(MASLD_status, MEF)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    ylab('MEF') +
    theme_light() +
    theme(axis.title.x = element_blank())
  # ggsave('MEF_woLean.png', width = 3, height = 2)
  
  mito_sumabund_4mtDMA <- mito_sumabund |>
    dplyr::filter(sample %in% mtDNA$ID_upd)
  mito_sumabund_4mtDMA <- mito_sumabund_4mtDMA[match(mtDNA$ID_upd, 
                                                     mito_sumabund_4mtDMA$sample),]
  
  cor(mito_sumabund_4mtDMA$mef, mtDNA$mtDNA_log_NDtoLPL, 
      use = 'pairwise.complete.obs',method = 'spearman')
  cor.test(mito_sumabund_4mtDMA$mef, mtDNA$mtDNA_log_NDtoLPL, 
           use = 'pairwise.complete.obs', method = 'spearman')
  mtDNA$MEF <- mito_sumabund_4mtDMA$mef
  
  mtDNA |>
    dplyr::filter(MASLD_status != 'Lean') |>
    ggplot(aes(MEF,mtDNA_log_NDtoLPL))+
    geom_point(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    geom_smooth(method = 'lm', alpha = 0.1, color = 'grey68') +
    ylab('mtDNA, log(ND/PL)') +
    theme_light()
  # ggsave('cor_mtDNA_MEF[SPEARMANcor_0.3].png', width = 3, height = 2)
  
  all(csa_act$ID_upd == mtDNA$ID_upd)
  mtDNA$CSAnmol.min.mg.protein <- csa_act$OP.Liver.CSA..nmol.min.mg.protein.
  mtDNA$CSAµmol.ml.min <- csa_act$OP.Liver.CSA..µmol.ml.min.
  
  ggplot(mtDNA, aes(mtDNA_log_NDtoLPL, CSAnmol.min.mg.protein)) +
    geom_point(aes(color = MASLD_status)) +
    theme_light()
  ggplot(mtDNA, aes(mtDNA_log_NDtoLPL, CSAµmol.ml.min)) +
    geom_point(aes(color = MASLD_status)) +
    theme_light()
  
  mtDNA |>
    dplyr::filter(!is.na(CSAnmol.min.mg.protein)) |>
    ggplot(aes(MASLD_status, CSAnmol.min.mg.protein)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    ylab('CSA, nmol/min/mg protein') +
    theme_light() +
    theme(axis.title.x = element_blank())
  # ggsave('CSA_nmol_min_mgProtein).png', width = 3.3, height = 2.5)
  cor.test(mito_sumabund_4mtDMA$mef, mtDNA$CSAnmol.min.mg.protein, 
           use = 'pairwise.complete.obs', method = 'spearman')
  mtDNA |>
    dplyr::filter(MASLD_status != 'Lean') |>
    ggplot(aes(MEF, CSAnmol.min.mg.protein)) +
    geom_point(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    geom_smooth(method = 'lm', alpha = 0.1, color = 'grey68') +
    ylab('CSA, nmol/min/mg protein') +
    theme_light()
  # ggsave('cor_CSAnmol.min.mg.protein_MEF[SPEARMANcor_0.18].png', 
  #        width = 3.3, height = 2.4)
  mtDNA |>
    dplyr::filter(!is.na(CSAµmol.ml.min)) |>
    ggplot(aes(MASLD_status, CSAµmol.ml.min)) +
    geom_boxplot(aes(color = MASLD_status), outlier.colour = NA) +
    geom_jitter(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    ylab('CSA, µmol/ml/min') +
    theme_light() +
    theme(axis.title.x = element_blank())
  # ggsave('CSA_µmol_ml_min.png', width = 3.3, height = 2.5)
  cor.test(mito_sumabund_4mtDMA$mef, mtDNA$CSAµmol.ml.min, 
           use = 'pairwise.complete.obs', method = 'spearman')
  mtDNA |>
    dplyr::filter(MASLD_status != 'Lean') |>
    ggplot(aes(MEF, CSAµmol.ml.min)) +
    geom_point(aes(color = MASLD_status)) +
    scale_color_manual('Status:', values = c('#7570b3','#d95f02')) +
    geom_smooth(method = 'lm', alpha = 0.1, color = 'grey68') +
    ylab('CSA, µmol/ml/min') +
    theme_light()
  # ggsave('cor_CSAµmol.ml.min_MEF[SPEARMANcor_0.37].png',
  #        width = 3.3, height = 2.4)
  mtDNA_woLean <- mtDNA |>
    dplyr::filter(MASLD_status!='Lean')
  mtDNA_woLean$MASLD_status <- factor(mtDNA_woLean$MASLD_status)
  rstatix::t_test(formula=as.formula('mtDNA_log_NDtoLPL ~ MASLD_status'), 
                  data = mtDNA_woLean)
  rstatix::t_test(formula=as.formula('CSAnmol.min.mg.protein ~ MASLD_status'), 
                  data = mtDNA_woLean)
  rstatix::t_test(formula=as.formula('CSAµmol.ml.min ~ MASLD_status'), 
                  data = mtDNA_woLean)
  rstatix::t_test(formula=as.formula('MEF ~ MASLD_status'), 
                  data = mtDNA_woLean)
}


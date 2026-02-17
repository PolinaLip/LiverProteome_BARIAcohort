library(tidyverse)

### Functions ####

{
  update_protein_names <- function(proteome) {
    rownames(proteome)[rownames(proteome) == 'CCD58_HUMAN'] <- 'MIX23_HUMAN'
    rownames(proteome)[rownames(proteome) == 'TSSC1_HUMAN'] <- 'EIPR1_HUMAN'
    rownames(proteome)[rownames(proteome) == '1B08_HUMAN'] <- 'HLAB_HUMAN'
    rownames(proteome)[rownames(proteome) == 'TMM56_HUMAN'] <- 'TLCD4_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CECR5_HUMAN'] <- 'HDHD5_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CN166_HUMAN'] <- 'RTRAF_HUMAN'
    rownames(proteome)[rownames(proteome) == 'ILVBL_HUMAN'] <- 'HACL2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'ES1_HUMAN'] <- 'GAL3A_HUMAN'
    rownames(proteome)[rownames(proteome) == 'SPA5L_HUMAN'] <- 'AFG2B_HUMAN'
    rownames(proteome)[rownames(proteome) == 'PQLC1_HUMAN'] <- 'S66A2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'F192A_HUMAN'] <- 'PIP30_HUMAN'
    rownames(proteome)[rownames(proteome) == '2B13_HUMAN'] <- 'DRB1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'MPCP_HUMAN'] <- 'S25A3_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CQ062_HUMAN'] <- 'CYBC1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'BZW1_HUMAN'] <- '5MP2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'TMM97_HUMAN'] <- 'SGMR2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CI078_HUMAN'] <- 'TLS1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'T120A_HUMAN'] <- 'TACAN_HUMAN'
    rownames(proteome)[rownames(proteome) == 'ARHL2_HUMAN'] <- 'ADPRS_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CU059_HUMAN'] <- 'CF298_HUMAN'
    rownames(proteome)[rownames(proteome) ==  '1C06_HUMAN'] <- 'HLAC_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'ERG7_HUMAN'] <- 'LSS_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'PHB_HUMAN'] <- 'PHB1_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'SMI20_HUMAN'] <- 'SIM20_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'BZW2_HUMAN'] <- '5MP1_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'TLDC1_HUMAN'] <- 'MEAK7_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'TTC37_HUMAN'] <- 'SKI3_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'CF203_HUMAN'] <- 'MRES1_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'CN159_HUMAN'] <- 'GLUCM_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'CECR1_HUMAN'] <- 'ADA2_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'PSA7L_HUMAN'] <- 'PSMA8_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'NO66_HUMAN'] <- 'RIOX1_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'XPR1_HUMAN'] <- 'S53A1_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'SDPR_HUMAN'] <- 'CAVN2_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'CP062_HUMAN'] <- 'VP35L_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'F16B1_HUMAN'] <- 'FHI1B_HUMAN'
    rownames(proteome)[rownames(proteome) ==  'PTRF_HUMAN'] <- 'CAVN1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'SPAT5_HUMAN'] <- 'AFG2A_HUMAN'
    rownames(proteome)[rownames(proteome) == 'FA45A_HUMAN'] <- 'DEN10_HUMAN'
    #rownames(proteome)[rownames(proteome) == '1C01_HUMAN'] <- 'HLAC_HUMAN'
    rownames(proteome)[rownames(proteome) == 'USMG5_HUMAN'] <- 'ATPMK_HUMAN'
    rownames(proteome)[rownames(proteome) == 'NARFL_HUMAN'] <- 'CIAO3_HUMAN'
    rownames(proteome)[rownames(proteome) == 'G6PC_HUMAN'] <- 'G6PC1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'MET7A_HUMAN'] <- 'TMT1A_HUMAN'
    rownames(proteome)[rownames(proteome) == 'SPYA_HUMAN'] <- 'AGT1_HUMAN'
    rownames(proteome)[rownames(proteome) == '68MP_HUMAN'] <- 'ATP68_HUMAN'
    rownames(proteome)[rownames(proteome) == 'TMEM2_HUMAN'] <- 'CEIP2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'WBS22_HUMAN'] <-'BUD23_HUMAN'
    rownames(proteome)[rownames(proteome) == 'UTRO_HUMAN'] <- 'UTRN_HUMAN'
    rownames(proteome)[rownames(proteome) == 'SQRD_HUMAN'] <- 'SQOR_HUMAN'
    rownames(proteome)[rownames(proteome) == 'FYB_HUMAN'] <- 'FYB1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'PGFS_HUMAN'] <- 'PXL2B_HUMAN'
    rownames(proteome)[rownames(proteome) == 'MIMIT_HUMAN'] <- 'NDUF2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'F134C_HUMAN'] <- 'RETR3_HUMAN'
    rownames(proteome)[rownames(proteome) == 'F134A_HUMAN'] <- 'RETR2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'NOG1_HUMAN'] <- 'GTPB4_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CMC2_HUMAN'] <- 'S2513_HUMAN'
    rownames(proteome)[rownames(proteome) == 'ABCB8_HUMAN'] <- 'MITOS_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CCD51_HUMAN'] <- 'MITOK_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CMC1_HUMAN'] <- 'S2512_HUMAN'
    rownames(proteome)[rownames(proteome) == 'MIA3_HUMAN'] <- 'TGO1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'SDCG3_HUMAN'] <- 'ENTR1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'CALM_HUMAN'] <- 'CALM1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'PDDC1_HUMAN'] <- 'GALD1_HUMAN'
    rownames(proteome)[rownames(proteome) == '1A02_HUMAN'] <- 'HLAA_HUMAN'
    rownames(proteome)[rownames(proteome) == 'K1211_HUMAN'] <- 'CRACD_HUMAN'
    rownames(proteome)[rownames(proteome) == 'NIBL1_HUMAN'] <- 'NIBA2_HUMAN'
    rownames(proteome)[rownames(proteome) == 'FA49B_HUMAN'] <- 'CYRIB_HUMAN'
    rownames(proteome)[rownames(proteome) == 'FA96A_HUMAN'] <- 'CIA2A_HUMAN'
    rownames(proteome)[rownames(proteome) == 'EMSA1_HUMAN'] <- 'MDEAS_HUMAN'
    rownames(proteome)[rownames(proteome) == 'MIA3_HUMAN'] <- 'TGO1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'PCTL_HUMAN'] <- 'STA10_HUMAN'
    rownames(proteome)[rownames(proteome) == 'PDDC1_HUMAN'] <- 'GALD1_HUMAN'
    rownames(proteome)[rownames(proteome) == 'DSCR3_HUMAN'] <- 'VP26C_HUMAN'
    rownames(proteome)[rownames(proteome) == 'RT36_HUMAN'] <- 'KGD4_HUMAN'
    #rownames(proteome)[rownames(proteome) == ''] <- ''
    return(proteome)
  }
  
  robust_scalar <- function(x, p = c(0.25, 0.5, 0.75)) {
    r <- quantile(x, p, names = F, na.rm = T)
    (x - r[2]) / (r[3] - r[1])
  }
  
  sample_boxplots <- function(dataset) {
    dataset_long <- dataset %>%
      rownames_to_column(var = "protein") %>%
      pivot_longer(cols = -protein,
                   names_to = "sample")
    
    dataset_long$sample <- factor(dataset_long$sample, levels = colnames(dataset))
    
    ggplot(dataset_long, aes(sample, value)) +
      geom_boxplot() +
      theme_light() + 
      ylab('intensities') +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
  sample_densities <- function(dataset) {
    dataset_long <- dataset %>%
      rownames_to_column(var = "protein") %>%
      pivot_longer(cols = -protein,
                   names_to = "sample")
    
    dataset_long$sample <- factor(dataset_long$sample, levels = colnames(dataset))
    ggplot(dataset_long, aes(value, color = sample)) +
      geom_density(n = 2^12) +
      geom_density(data = filter(dataset_long, sample == 'T22'),
                   linetype = 'dashed', color = 'black', n = 2^12) +
      xlab('intensities') +
      ylab('Density') +
      theme_light()
  }
}

### Upload data ####
{
  message('Upload proteome')
  
  filaname <- 'proteome_rs-boxcox-rs-IRS-cs.csv'
  
  proteome_BeforeMitonorm <- 
    read.delim(filaname, sep = ',', row.names = 1) |> 
    update_protein_names() |>
    dplyr::select(!'RR44.y') # take only one technical replicate for RR44 (RR44.x), for which 2 replicates were available
  
  # MitoCarta3.0 database
  message('Upload MitoCarta3.0 database')
  mitocarta <- read.delim('initial_data/MitoCarta3.0.csv', sep = '\t')
  message(sprintf('There are %i proteins in the MitoCarta3.0 database', nrow(mitocarta)))
}

### Preprocess MitoCarta database and proteome ####
{
  message('Leave only proteins with the highest confidence of mitochondrial localization:\n(1.) FDR ≤ 0.001,\n(2.) 0.05 ≥ FDR > 0.001 & a tag of “Mitochondria” (Approved, Enchanted or Supported) from Human Proteome Atlas,\n(3.) all proteins from ChrM\n')
  
  mitocarta$filtout <- ifelse(mitocarta$hg19_Chromosome == 'chrM', 1, 
                              ifelse(mitocarta$MitoCarta2.0_FDR > 0.001 &
                                       mitocarta$MitoCarta2.0_FDR <= 0.05 & 
                                       grepl('^Mitochondria \\(Enhanced\\)|^Mitochondria \\(Approved\\)|^Mitochondria \\(Supported\\)', mitocarta$HPA_Main_Location_2020..Reliability.), 1, 
                                     ifelse(mitocarta$MitoCarta2.0_FDR <= 0.001, 1, 0)))
  mitocarta <- dplyr::filter(mitocarta, filtout == 1)
  
  {
    mitocarta$Symbol[mitocarta$Symbol == 'GATD3A'] <- 'GATD3'
    mitocarta$Symbol[mitocarta$Symbol == 'CCDC58'] <- 'MIX23'
    mitocarta$Symbol[mitocarta$Symbol == 'ZADH2'] <- 'PTGR3'
    mitocarta$Symbol[mitocarta$Symbol == 'C16orf91'] <- 'UQCC4'
    mitocarta$Symbol[mitocarta$Symbol == 'ATP5MPL'] <- 'ATP5MJ'
  }
  
  mitocarta$uniprot_entryname <- uniprot_db$Entry.Name[match(mitocarta$Symbol, 
                                                             uniprot_db$Gene.Names_first)]
  
  mitocarta$uniprot_entryname[mitocarta$Symbol == 'MRPS36'] <- 'KGD4_HUMAN'
  
  message(sprintf('%i proteins left in the MitoCarta3.0 with high confidence of mitochondrial localization\n', nrow(mitocarta)))
  
  mito_proteins <- 
    proteome_BeforeMitonorm[rownames(proteome_BeforeMitonorm) %in% mitocarta$uniprot_entryname,]
  
  message(sprintf('%i mitoproteins identified in the proteome\n', nrow(mito_proteins)))
  
  ## Prepare proteome
  proteome_long <- proteome_BeforeMitonorm %>%
    rownames_to_column(var = "protein") %>%
    pivot_longer(cols = -protein,
                 names_to = "sample")
  
  proteome_long$status <- 
    meta_proteome[match(proteome_long$sample, meta_proteome$Sample),]$status
  
  proteome_long$mito <- ifelse(proteome_long$protein %in% rownames(mito_proteins),
                               'mitochondrial', 'non-mitochondrial')
  
  proteome_long_med <- proteome_long |>
    group_by(protein, status) |>
    summarise(median = median(value)) |>
    ungroup()
  
  proteome_long_med$mito <- ifelse(proteome_long_med$protein %in% rownames(mito_proteins),
                                   'mitochondrial', 'non-mitochondrial')
  
  proteome_mito_med <- proteome_long %>%
    group_by(mito, status) %>%
    summarize(median = median(value))
  
  proteome_long_med$mito <- factor(proteome_long_med$mito, 
                                   levels = c('non-mitochondrial', 'mitochondrial'))
  
  ggplot(proteome_long_med, aes(status, median)) +
    geom_point(aes(color = mito, alpha = mito), 
               position = position_jitterdodge(jitter.width = 0.5), 
               size = 0.005) +
    geom_boxplot(aes(color = mito), fill = NA, outlier.colour = NA) +
    scale_color_manual('Proteins:', values = c('grey45', '#e7298a')) +
    scale_alpha_manual('Proteins:', values = c(0.05, 0.2)) +
    scale_y_continuous(limits = c(-1.66, 1.66), expand = c(0, 0)) +
    scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
    theme_light() +
    ylab('Median of intensities\nfor each group') +
    theme(text = element_text(family = 'Roboto'),
          axis.title.x = element_blank(),
          axis.text.x = element_text(colour = 'grey10'), 
          legend.position = 'top',
          legend.direction = 'vertical',
          legend.title = element_blank(),
          legend.box.margin = margin(b = -10),
          panel.grid.major = element_line(linetype = 3),
          panel.grid.minor = element_line(linetype = 3), 
          panel.border = element_blank(),
    )
  
  ggsave('all_proteins_MITOandNON_medianIntensForGroups_forPublication.png',
         height = 2.6, width = 3, scale = 1, dpi = 500)
  ggsave('all_proteins_MITOandNON_medianIntensForGroups_forPublication.svg',
         height = 4.4, width = 5.4, scale = 0.57)
  
  ggplot(proteome_long_med, aes(status, median)) +
    geom_violin(aes(color = mito), adjust = 0.5,
                position = position_dodge(width = 1)) +
    geom_boxplot(aes(color = mito), fill = NA, outlier.colour = NA, 
                 width = 0.1, whisker.color = NA,
                 position = position_dodge(width = 1)) +
    scale_color_manual('Proteins:', values = c('grey45', '#e7298a')) +
    scale_alpha_manual('Proteins:', values = c(0.05, 0.2)) +
    scale_y_continuous(limits = c(-1.66, 1.66), expand = c(0, 0)) +
    scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
    theme_light() +
    ylab('Median of intensities\nfor each group') +
    theme(text = element_text(family = 'Roboto'),
          axis.title.x = element_blank(),
          axis.text.x = element_text(colour = 'grey10'), 
          legend.position = 'top',
          legend.title = element_blank(),
          legend.box.margin = margin(b = -10),
          panel.grid.major = element_line(linetype = 3),
          panel.grid.minor = element_line(linetype = 3), 
          panel.border = element_blank(),
    )
  
  ggsave('all_proteins_MITOandNON_medianIntensForGroups_forPublication_Violin.png',
         height = 4.3, width = 5.6, scale = 0.6)
} 

### Mitoproteome Normalization ####
{
  message('Normalise Mito- and NonMito- proteomes separately (robust_scalar)')
  proteome_long_NonMito <- proteome_long |>
    dplyr::filter(mito == 'non-mitochondrial')
  
  proteome_wide_NonMito <- proteome_long_NonMito |>
    dplyr::select(c(protein, sample, value)) |>
    pivot_wider(names_from = sample, values_from = value) |>
    column_to_rownames('protein')
  
  proteome_long_Mito <- proteome_long |>
    dplyr::filter(mito == 'mitochondrial')
  
  proteome_wide_Mito <- proteome_long_Mito |>
    dplyr::select(c(protein, sample, value)) |>
    pivot_wider(names_from = sample, values_from = value) |>
    column_to_rownames('protein')
  
  proteome_wide_NonMito_rs <- proteome_wide_NonMito  |>
    apply(2, function(x) robust_scalar(x)) |>
    as.data.frame()
  proteome_wide_Mito_rs <- proteome_wide_Mito  |>
    apply(2, function(x) robust_scalar(x)) |>
    as.data.frame()
  
  sample_boxplots(dataset = proteome_wide_Mito) |> print()
  print(sample_densities(dataset = proteome_wide_Mito) +
          coord_cartesian(xlim = c(-7, 7)) )
  
  sample_boxplots(dataset = proteome_wide_Mito_rs) |> print()
  print(sample_densities(dataset = proteome_wide_Mito_rs) +
          coord_cartesian(xlim = c(-7, 7)))
  
  sample_boxplots(dataset = proteome_wide_NonMito)|> print()
  print(sample_densities(dataset = proteome_wide_NonMito) +
          coord_cartesian(xlim = c(-7, 7)))
  
  sample_boxplots(dataset = proteome_wide_NonMito_rs)|> print()
  print(sample_densities(dataset = proteome_wide_NonMito_rs) +
          coord_cartesian(xlim = c(-7, 7)))
  
  proteome_RsNorm_Mito <- proteome_wide_Mito_rs |>
    rownames_to_column(var = "protein") |>
    pivot_longer(cols = -protein,
                 names_to = "sample")
  proteome_RsNorm_Mito$status <- 
    meta_proteome[match(proteome_RsNorm_Mito$sample, 
                        meta_proteome$Sample),]$status
  
  proteome_RsNorm_Mito_Medians <- proteome_RsNorm_Mito |>
    group_by(protein, status) |>
    summarize(median = median(value)) |>
    ungroup()
  
  print(ggplot(proteome_RsNorm_Mito_Medians, aes(status, median)) +
          geom_boxplot(color = '#de425b', fill = NA, outlier.colour = NA) +
          geom_jitter(color = '#de425b', alpha = 0.02) +
          theme_light() +
          ylab('Median of intensities\nfor each group') +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3)))
  
  # ggsave('onlyMITO_boxplt_afterSampleMitoNorm[RobustScale].png',
  #        width = 3.1, height = 2.5)
  
  {
    # stat.test <- rstatix::t_test(proteome_RsNorm_Mito_Medians, median ~ status)
    # stat.test <- stat.test %>% rstatix::add_xy_position(x = "status")
    # stat.test
    
    stat.test <- rstatix::wilcox_test(proteome_RsNorm_Mito_Medians,
                                      median ~ status)
    stat.test <- stat.test %>% rstatix::add_xy_position(x = "status")
    stat.test
    
    ggplot(proteome_RsNorm_Mito_Medians, aes(status, median)) +
      geom_boxplot(outlier.colour = NA, color = '#de425b') +
      ggpubr::stat_pvalue_manual(stat.test, label = 'p.adj.signif',
                                 tip.length = 0.01,
                                 y.position = 1.4,
                                 step.increase = 0.09) +
      geom_jitter(color = '#de425b', alpha = 0.2, width = 0.35) +
      # scale_y_continuous(limits = c(NA, 2)) +
      theme_light() +
      #  scale_x_discrete(expand = expansion(add = 0.2)) +
      ylab('Median of intensities\nfor each group') +
      theme(axis.title.x = element_blank(), 
            panel.grid.major = element_line(linetype = 3),
            panel.grid.minor = element_line(linetype = 3),
            panel.border = element_blank())  
  }
  
  { # to replace mito proteins in whole proteome with normalized mito proteins
    proteome_AfterMitonorm <- proteome_wide_NonMito_rs
    all(colnames(proteome_AfterMitonorm) == colnames(proteome_wide_Mito_rs))
    proteome_AfterMitonorm <- rbind(proteome_AfterMitonorm, proteome_wide_Mito_rs)
  }
  # write.csv(proteome_AfterMitonorm,
  #           'intensities_proteome_[NormMitoProteins_and_NormSepNonMito].csv')
  # proteome_AfterMitonorm <- read.delim('intensities_proteome_[NormMitoProteins_and_NormSepNonMito].csv', sep = ',', row.names = 1)
  # write.csv(proteome_wide_Mito_rs,
  #           'intensities_MITOproteome_[NormMitoProteins].csv')
  # write.csv(proteome_wide_Mito,
  #           'intensities_MITOproteome_[NonMitoNormalised].csv')
  
}

### Calculate MEF ####

{
  message('Calculating MEF...')
  abund_max <- max(abs(proteome_long$value))
  proteome_long$value_pos <- proteome_long$value + abund_max
  
  mito_sumabund <- proteome_long %>%
    filter(mito == 'mitochondrial') %>%
    group_by(sample) %>%
    summarize(sum_abund = sum(value_pos)) %>%
    ungroup()
  
  all_sumabund <- proteome_long %>%
    group_by(sample) %>%
    summarize(sum_abund = sum(value_pos))
  
  mito_sumabund$mef <- mito_sumabund$sum_abund / all_sumabund$sum_abund * 100
  mito_sumabund$status <- meta_proteome$status[match(mito_sumabund$sample,
                                                     meta_proteome$Sample)]
  
  print(ggplot(mito_sumabund, aes(status, mef)) +
          geom_boxplot(aes(color = status, fill = status), 
                       outlier.colour = NA, alpha = 0.1) +
          geom_jitter(aes(color = status), alpha = 0.6, size = 2) +
          scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
          scale_fill_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
          ylab('MEF, %') +
          theme_light() +
          theme(axis.title.x = element_blank(),
                panel.grid.major = element_line(linetype = 3, linewidth=0.3, color = 'grey78'),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank(),
                legend.margin = margin(l = -3)))
  
  ## Test for differences in MEF between groups
  
  aov_results <- aov(mef ~ status, mito_sumabund)
  summary(aov_results)
  stat.test_mef <- rstatix::t_test(mito_sumabund, mef ~ status)
  stat.test_mef <- stat.test_mef |> rstatix::add_xy_position(x = "status")
  tukey_res <- TukeyHSD(aov_results, "status", conf.level=0.95)
  stat.test_mef$tukey <- tukey_res$status[,4]
  stat.test_mef$tukey_round <- round(stat.test_mef$tukey, 3)
  stat.test_mef$tukey_sign <- ifelse(stat.test_mef$tukey <= 0.001, '***',
                                     ifelse(stat.test_mef$tukey <= 0.01, '**',
                                            ifelse(stat.test_mef$tukey <= 0.05, '*',
                                                   ifelse(stat.test_mef$tukey <= 0.1, '#', NA))))
  stat.test_mef$p <- ifelse(stat.test_mef$tukey <= 0.001, '***',
                            ifelse(stat.test_mef$tukey <= 0.01, '**',
                                   ifelse(stat.test_mef$tukey <= 0.05, '*',
                                          ifelse(stat.test_mef$tukey <= 0.1, '#', NA))))
  mito_sumabund$status <- factor(mito_sumabund$status,
                                 levels = c('Lean', 'Obese\nwithout\nMASL', 'Obese\nwith\nMASL'))
  print(
    ggplot(mito_sumabund, aes(status, mef)) +
      geom_boxplot(aes(color = status, fill = status), 
                   outlier.colour = NA, alpha = 0.1) +
      ggpubr::stat_pvalue_manual(stat.test_mef, 
                                 # label = 'tukey_round', 
                                 # label = 'tukey_sign',
                                 label = 'p',
                                 hide.ns = T,
                                 tip.length = 0.01, 
                                 # y.position = 1.2,
                                 step.increase = 0.001, 
                                 size = 2.8) +
      geom_jitter(aes(color = status), alpha = 0.6, size = 2.3) +
      scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02"), labels = c('LEAN/CON', 'OBE/MASLD –','OBE/MASLD +')) +
      scale_fill_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02"), labels = c('LEAN/CON', 'OBE/MASLD –','OBE/MASLD +')) +
      scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
      ylab('MEF, %') +
      scale_y_continuous(limits = c(NA, 11.5)) +
      theme_light() +
      theme(
        text = element_text(family = 'Roboto'),
        axis.title.x = element_blank(), 
        panel.grid.major = element_line(linetype = 3),
        panel.grid.minor = element_line(linetype = 3),
        panel.border = element_blank())  
  )
  # ggsave('MEF_inSamples_Ttest_Padj_woNonSign.png',
  #        width = 3.2, height = 2.8)
  # ggsave('MEF_inSamples_Tukey_Padj_woNonSign.png',
  #        width = 3.2, height = 2.8)
  ggsave('MEF_inSamples_Tukey_Padj_woNonSign_ForPublication.svg',
         width = 4.4, height = 2.8, scale = 0.85)
  
  mito_sumabund$status_obese <- ifelse(mito_sumabund$status == 'Lean', 
                                       'Lean', 'Obese')
  mito_sumabund$status_obese <- factor(mito_sumabund$status_obese,
                                       levels = c('Lean', 'Obese'))
  
  aov_results <- aov(mef ~ status_obese, mito_sumabund)
  summary(aov_results)
  stat.test_mef <- rstatix::t_test(mito_sumabund, mef ~ status_obese)
  stat.test_mef <- stat.test_mef |> rstatix::add_xy_position(x = "status_obese")
  tukey_res <- TukeyHSD(aov_results, "status_obese", conf.level=0.95)
  stat.test_mef$tukey <- tukey_res$status_obese[,4]
  stat.test_mef$tukey_round <- round(stat.test_mef$tukey, 3)
  
  (bxp <- ggpubr::ggboxplot(mito_sumabund, 
                            x = "status_obese", y = "mef", 
                            color = "status_obese",
                            fill = "status_obese",
                            alpha = 0.2,
                            add = "jitter",
                            add.params = list(size = 3),
                            scales = 'free_y') +
      ylab('MEF, %') +
      scale_color_manual('Status', values = c("#1b9e77", "#a7685a")) +
      scale_fill_manual('Status', values = c("#1b9e77", "#a7685a")) +
      ggpubr::stat_pvalue_manual(stat.test_mef,label = "p", tip.length = 0.03, 
                                 y.position = 10.9) +
      theme(axis.title.x = element_blank(),
            panel.grid.major = element_line(color = 'grey95'))
  )
  
  # ggsave('mef_leanVSobese.png', width = 2.5, height = 4)
}

# write.csv(mito_sumabund, 'MEF_per_sample.csv')

### Calculate MTEF (calculated as abundance of All MitoTranslational proteins / All NonMitoProteins) ####
{
  message('Calculating MTEF (abundance of All MitoTranslational proteins / All NonMitoProteins)...')
  proteome_afterMitoNorm_long <- proteome_AfterMitonorm %>%
    rownames_to_column(var = "protein") %>%
    pivot_longer(cols = -protein,
                 names_to = "sample")
  proteome_afterMitoNorm_long$status <- 
    meta_proteome[match(proteome_afterMitoNorm_long$sample,
                        meta_proteome$Sample),]$status
  
  mito_pathways <- read.delim('initial_data/MitoPathways.csv', sep = '\t')
  
  translation_prot_mitocarta <- 
    str_split(mito_pathways$Genes[mito_pathways$MitoPathway == 'Translation'], 
              pattern = ', ')[[1]]
  mitocarta_translation <- dplyr::filter(mitocarta, Symbol %in% translation_prot_mitocarta)
  translation_proteins <- 
    uniprot_db_filtered[uniprot_db_filtered$Entry.Name %in% mitocarta_translation$uniprot_entryname,]
  
  proteome_afterMitoNorm_long$mito_transl <- 
    ifelse(proteome_afterMitoNorm_long$protein %in% translation_proteins$Entry.Name,
           'mito_transl', 'others')
  
  abund_max <- max(abs(proteome_afterMitoNorm_long$value))
  proteome_afterMitoNorm_long$value_pos <- proteome_afterMitoNorm_long$value + abund_max
  
  mito_transl_sumabund <- proteome_afterMitoNorm_long |>
    dplyr::filter(mito_transl == 'mito_transl') |>
    group_by(sample) |>
    summarize(sum_abund = sum(value_pos)) |>
    ungroup()
  
  all_sumabund_afterMitoNorm <- proteome_afterMitoNorm_long |>
    group_by(sample) |>
    summarize(sum_abund = sum(value_pos))
  
  mito_transl_sumabund$mtef <- 
    mito_transl_sumabund$sum_abund / all_sumabund_afterMitoNorm$sum_abund * 100
  mito_transl_sumabund$status <- meta_proteome$status[match(mito_transl_sumabund$sample, 
                                                            meta_proteome$Sample)]
  aov_results <- aov(mtef ~ status, mito_transl_sumabund)
  summary(aov_results)
  stat.test_mtef <- rstatix::t_test(mito_transl_sumabund, mtef ~ status)
  stat.test_mtef <- stat.test_mtef |> rstatix::add_xy_position(x = "status")
  tukey_res <- TukeyHSD(aov_results, "status", conf.level=0.95)
  stat.test_mtef$tukey <- tukey_res$status[,4]
  stat.test_mtef$tukey_round <- round(stat.test_mtef$tukey, 3)
  stat.test_mtef$p.adj.signif <- ifelse(stat.test_mtef$tukey <= 0.001, '***',
                                        ifelse(stat.test_mtef$tukey <= 0.01, '**',
                                               ifelse(stat.test_mtef$tukey <= 0.05, '*', 'ns')))
  
  print(ggplot(mito_transl_sumabund, aes(status, mtef)) +
          geom_boxplot(aes(color = status), outlier.colour = NA) +
          ggpubr::stat_pvalue_manual(stat.test_mtef, 
                                     label = 'p.adj.signif',#'p.adj', 
                                     tip.length = 0.01, 
                                     hide.ns = T,
                                     # y.position = 1.2, 
                                     step.increase = 0.01, size = 5) +
          geom_jitter(aes(color = status), alpha = 0.6) +
          scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
          ylab('MTEF, %') +
          scale_y_continuous(limits = c(NA, 2.1)) +
          scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
          theme_light() +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank(),
                axis.text.x = element_text(size = 9),
                axis.title.y = element_text(size = 12))  
  )
  # ggsave('MTEF_inSamples_TukeyPadjVal_After[RobustScale_MitoAndNonMitoSep]_woNonSign.png',
  #        width = 3.7, height = 2.8, scale = 0.9)
  # ggsave('MTEF_inSamples_TukeyPadjVal_After[RobustScale_MitoAndNonMitoSep]_woNonSign.svg',
  #        width = 3.7, height = 2.8, scale = 0.9)
  
  mito_transl_sumabund$status_obese <- ifelse(mito_transl_sumabund$status == 'Lean', 
                                              'Lean', 'Obese')
  mito_transl_sumabund$status_obese <- factor(mito_transl_sumabund$status_obese,
                                              levels = c('Lean', 'Obese'))
  
  aov_results <- aov(mtef ~ status_obese, mito_transl_sumabund)
  summary(aov_results)
  stat.test_mtef <- rstatix::t_test(mito_transl_sumabund, mtef ~ status_obese)
  stat.test_mtef <- stat.test_mtef |> rstatix::add_xy_position(x = "status_obese")
  tukey_res <- TukeyHSD(aov_results, "status_obese", conf.level=0.95)
  stat.test_mtef$tukey <- tukey_res$status_obese[,4]
  stat.test_mtef$tukey_round <- round(stat.test_mtef$tukey, 3)
  
  print(bxp <- ggpubr::ggboxplot(mito_transl_sumabund, 
                                 x = "status_obese", 
                                 y = "mtef", 
                                 color = "status_obese",
                                 fill = "status_obese",
                                 alpha = 0.2,
                                 add = "jitter",
                                 add.params = list(size = 3),
                                 scales = 'free_y') +
          ylab('MTEF, %') +
          scale_color_manual('Status', values = c("#1b9e77", "#a7685a")) +
          scale_fill_manual('Status', values = c("#1b9e77", "#a7685a")) +
          ggpubr::stat_pvalue_manual(stat.test_mtef,
                                     label = "p", 
                                     tip.length = 0.03, 
                                     y.position = 2) +
          theme(axis.title.x = element_blank(),
                panel.grid.major = element_line(color = 'grey95'))
  )
  
  # ggsave('mtef_leanVSobese_tukey.png', width = 2.5, height = 4)
  # ggsave('mtef_leanVSobese_ttest_[RobustScale_MitoAndNonMitoSep].png', width = 2.5, height = 4)
  
  mito_transl_proteins <- 
    proteome_AfterMitonorm[rownames(proteome_AfterMitonorm) %in% mitocarta_translation$uniprot_entryname,]
  
  proteome_long_mitoTransl_norm <- mito_transl_proteins |>
    rownames_to_column(var = "protein") |>
    pivot_longer(cols = -protein,
                 names_to = "sample")
  proteome_long_mitoTransl_norm$status <- 
    meta_proteome[match(proteome_long_mitoTransl_norm$sample, 
                        meta_proteome$Sample),]$status
  
  proteome_mitoTransl_norm_med <- proteome_long_mitoTransl_norm |>
    group_by(protein, status) |>
    summarize(median = median(value))
  
  mito_transl_long_med <- proteome_long_mitoTransl_norm %>%
    group_by(protein, status) %>%
    summarise(median = median(value)) %>%
    ungroup()
  
  stat.test <- rstatix::t_test(mito_transl_long_med, median ~ status)
  stat.test <- stat.test %>% rstatix::add_xy_position(x = "status")
  stat.test
  
  print(ggplot(mito_transl_long_med, aes(status, median)) +
          geom_boxplot(outlier.colour = NA, color = 'black') +
          # ggpubr::stat_pvalue_manual(stat.test, label = 'p.adj.signif',
          #                    tip.length = 0.01,
          #                    y.position = 1.4,
          #                    step.increase = 0.09) +
          geom_jitter(color = 'black', alpha = 0.2, width = 0.35) +
          # scale_y_continuous(limits = c(NA, 2)) +
          theme_light() +
          scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD –','OBE\nMASLD +')) +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          ylab('Median of intensities\nfor each group') +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank())  
  )
  # ggsave('bxplts_mitoTranslationProteins_AfterMitoNorm[RobustScale]2.png',
  #        width = 3.1, height = 3.2)
  # ggsave('bxplts_mitoTranslationProteins_AfterMitoNorm[RobustScale].svg',
  #        width = 3.1, height = 3, scale = 0.85)
  
  print(ggplot(mito_transl_long_med, aes(status, median)) +
          geom_boxplot(outlier.colour = NA, color = '#de425b') +
          ggpubr::stat_pvalue_manual(stat.test, label = 'p.adj.signif',
                                     tip.length = 0.01,
                                     y.position = 1.4,
                                     step.increase = 0.09) +
          geom_jitter(color = '#de425b', alpha = 0.2, width = 0.35) +
          # scale_y_continuous(limits = c(NA, 2)) +
          theme_light() +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          ylab('Median of intensities\nfor each group') +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank()))
  
  # ggsave('bxplts_mitoTranslationProteins_AfterMitoNorm_TtestPadj.png',
  #        width = 3.1, height = 3.2)
  
}

# write.csv(mito_transl_sumabund, 'MTEF_per_sample.csv')

### Calculate MTEF (calculated as abundance of All MitoTranslational proteins / All MitoProteins) ####
{
  message('Calculating MTEF (abundance of All MitoTranslational proteins / All MitoProteins)...')
  MITOproteome_afterMitoNorm_long <- proteome_wide_Mito_rs %>%
    rownames_to_column(var = "protein") %>%
    pivot_longer(cols = -protein,
                 names_to = "sample")
  MITOproteome_afterMitoNorm_long$status <- 
    meta_proteome[match(MITOproteome_afterMitoNorm_long$sample,
                        meta_proteome$Sample),]$status
  
  mito_pathways <- read.delim('initial_data/MitoPathways.csv', sep = '\t')
  
  translation_prot_mitocarta <- 
    str_split(mito_pathways$Genes[mito_pathways$MitoPathway == 'Translation'], 
              pattern = ', ')[[1]]
  mitocarta_translation <- dplyr::filter(mitocarta, Symbol %in% translation_prot_mitocarta)
  translation_proteins <- 
    uniprot_db_filtered[uniprot_db_filtered$Entry.Name %in% mitocarta_translation$uniprot_entryname,]
  
  MITOproteome_afterMitoNorm_long$mito_transl <- 
    ifelse(MITOproteome_afterMitoNorm_long$protein %in% translation_proteins$Entry.Name,
           'mito_transl', 'others')
  
  abund_max <- max(abs(MITOproteome_afterMitoNorm_long$value))
  MITOproteome_afterMitoNorm_long$value_pos <- MITOproteome_afterMitoNorm_long$value + abund_max
  
  mito_transl_sumabund <- MITOproteome_afterMitoNorm_long |>
    dplyr::filter(mito_transl == 'mito_transl') |>
    group_by(sample) |>
    summarize(sum_abund = sum(value_pos)) |>
    ungroup()
  
  all_sumabund_afterMitoNorm <- MITOproteome_afterMitoNorm_long |>
    group_by(sample) |>
    summarize(sum_abund = sum(value_pos))
  
  mito_transl_sumabund$mtef <- 
    mito_transl_sumabund$sum_abund / all_sumabund_afterMitoNorm$sum_abund * 100
  mito_transl_sumabund$status <- meta_proteome$status[match(mito_transl_sumabund$sample, 
                                                            meta_proteome$Sample)]
  aov_results <- aov(mtef ~ status, mito_transl_sumabund)
  summary(aov_results)
  stat.test_mtef <- rstatix::t_test(mito_transl_sumabund, mtef ~ status)
  stat.test_mtef <- stat.test_mtef |> rstatix::add_xy_position(x = "status")
  tukey_res <- TukeyHSD(aov_results, "status", conf.level=0.95)
  stat.test_mtef$tukey <- tukey_res$status[,4]
  stat.test_mtef$tukey_round <- round(stat.test_mtef$tukey, 3)
  
  print(ggplot(mito_transl_sumabund, aes(status, mtef)) +
          geom_boxplot(aes(color = status), outlier.colour = NA) +
          ggpubr::stat_pvalue_manual(stat.test_mtef, label = 'p.adj', 
                                     tip.length = 0.01, 
                                     # y.position = 1.2,
                                     step.increase = 0.06, size = 2.8) +
          geom_jitter(aes(color = status), alpha = 0.6) +
          scale_color_manual('Status:', values = c("#1b9e77", "#7570b3", "#d95f02")) +
          ylab('MTEF, %') +
          # scale_y_continuous(limits = c(NA, 2.25)) +
          theme_light() +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank())  
  )
  # ggsave('MTEF_inSamples_TtesrPadjVal.png', width = 3.5, height = 3)
  
  mito_transl_sumabund$status_obese <- ifelse(mito_transl_sumabund$status == 'Lean', 
                                              'Lean', 'Obese')
  mito_transl_sumabund$status_obese <- factor(mito_transl_sumabund$status_obese,
                                              levels = c('Lean', 'Obese'))
  
  aov_results <- aov(mtef ~ status_obese, mito_transl_sumabund)
  summary(aov_results)
  stat.test_mtef <- rstatix::t_test(mito_transl_sumabund, mtef ~ status_obese)
  stat.test_mtef <- stat.test_mtef |> rstatix::add_xy_position(x = "status_obese")
  tukey_res <- TukeyHSD(aov_results, "status_obese", conf.level=0.95)
  stat.test_mtef$tukey <- tukey_res$status_obese[,4]
  stat.test_mtef$tukey_round <- round(stat.test_mtef$tukey, 3)
  
  print(bxp <- ggpubr::ggboxplot(mito_transl_sumabund, 
                                 x = "status_obese", 
                                 y = "mtef", 
                                 color = "status_obese",
                                 fill = "status_obese",
                                 alpha = 0.2,
                                 add = "jitter",
                                 add.params = list(size = 3),
                                 scales = 'free_y') +
          ylab('MTEF, %') +
          scale_color_manual('Status', values = c("#1b9e77", "#a7685a")) +
          scale_fill_manual('Status', values = c("#1b9e77", "#a7685a")) +
          ggpubr::stat_pvalue_manual(stat.test_mtef,
                                     label = "p", 
                                     tip.length = 0.03, 
                                     y.position = 25) +
          theme(axis.title.x = element_blank(),
                panel.grid.major = element_line(color = 'grey95'))
  )
  
  # ggsave('mtef_leanVSobese_tukey.png', width = 2.5, height = 4)
  # ggsave('mtef_leanVSobese_ttest.png', width = 2.5, height = 4)
  
  mito_transl_proteins <- 
    proteome_AfterMitonorm[rownames(proteome_AfterMitonorm) %in% mitocarta_translation$uniprot_entryname,]
  
  proteome_long_mitoTransl_norm <- mito_transl_proteins |>
    rownames_to_column(var = "protein") |>
    pivot_longer(cols = -protein,
                 names_to = "sample")
  proteome_long_mitoTransl_norm$status <- 
    meta_proteome[match(proteome_long_mitoTransl_norm$sample, 
                        meta_proteome$Sample),]$status
  
  proteome_mitoTransl_norm_med <- proteome_long_mitoTransl_norm |>
    group_by(protein, status) |>
    summarize(median = median(value))
  
  mito_transl_long_med <- proteome_long_mitoTransl_norm %>%
    group_by(protein, status) %>%
    summarise(median = median(value)) %>%
    ungroup()
  
  stat.test <- rstatix::t_test(mito_transl_long_med, median ~ status)
  stat.test <- stat.test %>% rstatix::add_xy_position(x = "status")
  stat.test
  
  print(ggplot(mito_transl_long_med, aes(status, median)) +
          geom_boxplot(outlier.colour = NA, color = '#de425b') +
          # ggpubr::stat_pvalue_manual(stat.test, label = 'p.adj.signif',
          #                    tip.length = 0.01,
          #                    y.position = 1.4,
          #                    step.increase = 0.09) +
          geom_jitter(color = '#de425b', alpha = 0.2, width = 0.35) +
          # scale_y_continuous(limits = c(NA, 2)) +
          theme_light() +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          ylab('Median of intensities\nfor each group') +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank())  
  )
  # ggsave('bxplts_mitoTranslationProteins_AfterMitoNorm.png',
  #        width = 3.1, height = 3.2)
  # 
  print(ggplot(mito_transl_long_med, aes(status, median)) +
          geom_boxplot(outlier.colour = NA, color = '#de425b') +
          ggpubr::stat_pvalue_manual(stat.test, label = 'p.adj.signif',
                                     tip.length = 0.01,
                                     y.position = 1.4,
                                     step.increase = 0.09) +
          geom_jitter(color = '#de425b', alpha = 0.2, width = 0.35) +
          # scale_y_continuous(limits = c(NA, 2)) +
          theme_light() +
          #  scale_x_discrete(expand = expansion(add = 0.2)) +
          ylab('Median of intensities\nfor each group') +
          theme(axis.title.x = element_blank(), 
                panel.grid.major = element_line(linetype = 3),
                panel.grid.minor = element_line(linetype = 3),
                panel.border = element_blank()))
  
  # ggsave('bxplts_mitoTranslationProteins_AfterMitoNorm_TtestPadj.png',
  #        width = 3.1, height = 3.2)
  
}

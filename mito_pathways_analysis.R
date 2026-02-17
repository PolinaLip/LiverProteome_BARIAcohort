library(ggpubr)

{prot2plot <- c('CISY','IDH3B','ODO1','ODO2','DLDH','SUCB1','SUCA','DHSD','FUMH','MDHM') # TCA cycle
  pathway_name <- 'TCAcycle'}

{prot2plot <- c('S27A1', 'S27A2', 'S27A3', 'S27A4', 'S27A5', 'S27A6') # long chain fatty acids transport proteins
  pathway_name <- 'SLC27'}

{prot2plot <- c('COX41','COX5A','COX5B','CX6A1','CX6B1','COX6C','CX7A2',
                'COX7R', 'COX7B','COX7C', 'NDUA4',
                'COX8A','COX1','COX2') # cytochrome c oxidases
  pathway_name <- 'CytoCoxidase'
}

{prot2plot <- c('COA3', 'COA4', 'COA5', 'COA6', 'SCO1', 'SCO2', 'TACO1',
                'COX11','COX14','COX15','COX16','COX17','COX19', 'COX20') # cytochrome c oxidases
  pathway_name <- 'CytoCoxidaseAssembly'
}

{
  prot2plot <- c('ACADS', 'ACDSB', 'ACADM', 'ACADL', 'ACADV',
                 'ECHM',
                 'HCDH', 'ECHA',
                 'ECHB', 'THIM')
  pathway_name <- 'BetaOxid'
}

{
  prot2plot <- c('AT5G1', 'ATPB', 'ATP5J', 'AT5F1', 'ATPA', 'ATPD', 'ATPG', 'ATPO', 'AT5G3',
                 'ATPK', 'ATP5E', 'AT5G2', 'ATPMK', 'ATP5S', 'ATP5H', 'ATP5L', 'ATP68', 'ATP5I',
                 'AT5EL', 'AT5L2', 'ATP6', 'ATP8')
  pathway_name <- 'ATPsynthase'
}

{
  prot2plot <- c('QCR8', 'CYB', 'QCR6', 'CY1', 'QCR7', 'QCR2', 'QCR1', 'UCRI', 'QCR9',
                 'QCR10', 'QCR6L', 'UCRIL', 'B7Z2R2', 'E5RHG9')
  pathway_name <- 'CytB1C'
}

{
  prot2plot <- c('ETFA', 'ETFB')
  pathway_name <- 'CETF'
}

{
  prot2plot <- c('ETFD')
  pathway_name <- 'ETFD'
}

{
  prot2plot <- c('NDUV1', 'NDUV2', 'NDUV3',
                 'NDUFS8', 'NDUFA1', 'NDUS4', 'NDUB5', 'NDUB3',
                 'NDUA2', 'NDUS5', 'NDUS7', 'NDUS2', 'NDUB1',
                 'NDUS3', 'NDUB6', 'NDUA3', 'NDUB4', 'NDUB8', 
                 'NDUA7', 'NDUC2', 'NDUAA', 'NDUBA',
                 'NU1M', 'NU2M', 'NU3M', 'NU4M', 'NU5M', 'NU6M',
                 'NDUB7', 'NDUV2', 'NDUV1', 'NDUA8', 'NDUV3', 'NDUA6',
                 'NDUA5', 'NDUA9', 'NDUAB', 'NDUBB', 'NDUAD', 'NDUAC', 
                 'NDUB9', 'NDUC1', 'NDUS6', 'NDUB2', 'NU4LM') # NADH dehydrogenase (Complex I)
  pathway_name <- 'Complex I'
}
{
  prot2plot <- c('DHSD', 'SDHB', 'SDHA', 'C560', 'D6RFM5') # complex II
  pathway_name <- 'Complex II'
}
{
  prot2plot <- c('CPT1A', 'CPT2', 'MCAT') # carnitine shuttle system
  pathway_name <- 'CarnitineShuttle'
}
{
  prot2plot <- c('HXK1', 'HXK2', 'HXK3', 'HXK4', 'G6PI', 'PFKAL', 'PFKAM',
                 'F8WEU2', 'ALDOB', 'ALDOA', 'G3PT', 'PGK1', 'PGK2', 
                 'PGAM2', 'PGAM1', 'PGAM5', 'PGAM4', 'ENOA', 'ENOG', 'ENOB', 'ENOF1', 'ENO4',
                 'KPYM', 'KPYR')
  pathway_name <- 'Glycolysis'
}
{
  prot2plot <- c('HMCS2', 'HMGCL', 'BDH', 'MOT7') # ketogenesis
  pathway_name <- 'Ketogenesis'
}

{prot2plot <- c('PCKGC','YAP1','G6PC1','F16P1') # 
  pathway_name <- 'Gluconeogenesis'}

# oxphos_1 <- 
#   str_split(mito_pathways$Genes[mito_pathways$MitoPathway == 'CI subunits'], pattern = ', ')[[1]]
# oxphos_1 <- oxphos_1[1:7] # NU1M_HUMAN, NU3M_HUMAN only in dataset2, NU4LM_HUMAN was not detected at all 
# oxphos_2 <- c("MT-CO1", "MT-CO2",  "MT-CO3") # COX3 only in dataset1
# oxphos_3 <- 'MT-CYB' # was detected only in dataset2, that's why it is not here
# oxphos_4 <- c('MT-ATP8', 'MT-ATP6')
# mitogenes_oxphos <- c(oxphos_1, oxphos_2, oxphos_3, oxphos_4)
# 
# mitocarta_oxphos <- filter(mitocarta, Symbol %in% mitogenes_oxphos)
# oxphos_proteins <- uniprot_db_filtered[uniprot_db_filtered$Gene.Names_first %in% mitogenes_oxphos,]
# {
#   prot2plot <- oxphos_proteins$Entry.Name
#   pathway_name <- 'mitoOXPHOS'
# }
# proteins2cumulate <- c()
pathway_name <- 'TCA cycle'
pathway_name <- 'TCA-associated'
pathway_name <- 'Fatty acid oxidation'
pathway_name <- 'OXPHOS'
pathway_name <- 'OXPHOS subunits'
pathway_name <- 'Type II fatty acid synthesis'
pathway_name <- 'Cholesterol, bile acid, steroid synthesis'
pathway_name <- 'Ketone metabolism'
# pathway_name <- 'Amino acid metabolism'
# pathway_name <- 'Lysine metabolism'
pathway_name <- 'Coenzyme Q metabolism'

{
  pathway_prot_mitocarta <- str_split(mito_pathways$Genes[mito_pathways$MitoPathway == pathway_name], pattern = ', ')[[1]]
  mitocarta_protFromPathway <- filter(mitocarta, Symbol %in% pathway_prot_mitocarta)
  pathway_proteins <- uniprot_db_filtered[uniprot_db_filtered$Entry.Name %in% mitocarta_protFromPathway$uniprot_entryname,]
  prot2plot <- pathway_proteins$Entry.Name
}

# prot2plot <- c('TEX2')

plotProteinsByProtNames(proteome = proteome_BeforeMitonorm,
                        meta_proteome = meta_proteome,
                        uniprot_db = uniprot_db,
                        pattern2search = prot2plot,
                        ncol = 4)

# ggsave(paste0('current_results/mito_norm/proteins', 
#               paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
#               '_ALL_afterMITOnormMitoCarta3.0.png'),
#        width = 5.5, height = 3.5)
# ggsave(paste0('current_results/mito_norm/proteins', 
#               paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
#               '.png'),
#        width = 5, height = 2)

# anova_res <- anova_ttest_table(proteome = proteome2check,
#                                meta_proteome = metaprot2check,
#                                chosen_proteins = prot2plot)

proteome2check <- proteome_BeforeMitonorm
# proteome2check <- proteome_AfterMitonorm

anova_tukey_res <- anova_tukey_table(proteome = proteome2check[rownames(proteome2check)!='3HIDH_HUMAN',],
                                     meta_proteome = meta_proteome,
                                     chosen_proteins = prot2plot)

anova_pval <- 0.05
anova_sign <- subset(anova_tukey_res, ANOVA_pval < anova_pval)
anova_sign <- subset(anova_tukey_res, ANOVA_padj < anova_pval)

proteins2cumulate <- c(proteins2cumulate, rownames(anova_sign))
proteins2cumulate <- proteins2cumulate[!duplicated(proteins2cumulate)]

# anova_sign <- anova_tukey_res
# test_sign <- dplyr::select(anova_sign, !c(ANOVA_pval, ANOVA_padj,
#                                            `Lean_vs_Obese, padj`,
#                                            `Lean_vs_NAFL, padj`,
#                                            `Obese_vs_NAFL, padj`))
test_sign <- anova_sign %>%
  dplyr::select(!c(ANOVA_pval, ANOVA_padj))

test_sign_long <- test_sign %>%
  rownames_to_column('protein') %>%
  pivot_longer(cols = -protein, names_to = 'group', values_to = 'pval')
test_sign_long$padj <- p.adjust(test_sign_long$pval, method = 'fdr')
# ttest_sign_wide <- pivot_wider(test_sign_long[colnames(test_sign_long) != 'pval'], 
#                                names_from = group, values_from = 'padj')
# colnames(ttest_sign_wide) <- sub(', pval', ', glob_padj', colnames(ttest_sign_wide))
# anova_res$`Lean_vs_Obese, glob_padj` <- 
#   ttest_sign_wide$`Lean_vs_Obese, glob_padj`[match(rownames(anova_res), ttest_sign_wide$protein)]
# anova_res$`Lean_vs_NAFL, glob_padj` <- 
#   ttest_sign_wide$`Lean_vs_NAFL, glob_padj`[match(rownames(anova_res), ttest_sign_wide$protein)]
# anova_res$`Obese_vs_NAFL, glob_padj` <- 
#   ttest_sign_wide$`Obese_vs_NAFL, glob_padj`[match(rownames(anova_res), ttest_sign_wide$protein)]
# colnames(anova_res) <- sub(', padj', ', local_padj', colnames(anova_res))
#
anova_tukey_res <- anova_tukey_res[order(anova_tukey_res$ANOVA_pval),]
# write.csv(anova_tukey_res, paste0('current_results/mito_norm/Proteins[',
#                                   paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
#                             ']_anovaANDtukey_filteredByANOVApval', anova_pval,
#                             '_afterMITOnorm_MitoCarta3.0_cFDR0.05LocationFilt.csv'))

proteome2plot <- proteome2check[rownames(test_sign),]
# proteome2plot <- proteome2check[proteins2cumulate,]

proteome2plot_long <- proteome2plot %>%
  rownames_to_column(var = 'protein') %>%
  pivot_longer(-protein, names_to = 'sample', values_to = 'intensities')
proteome2plot_long$status <- 
  meta_proteome$status[match(proteome2plot_long$sample, meta_proteome$Sample)]

test_sign_long$group1 <- sub('([a-zA-Z]+)_vs_.*', '\\1', test_sign_long$group)
# test_sign_long$group2 <- sub('.*_vs_([a-zA-Z]+), pval', '\\1', test_sign_long$group)
test_sign_long$group2 <- sub('.*_vs_([a-zA-Z]+), padj', '\\1', test_sign_long$group)
test_sign_long[test_sign_long$group1 == 'Obese',]$group1 <- 'Obese\nwithout\nMASL'
test_sign_long[test_sign_long$group2 == 'Obese',]$group2 <- 'Obese\nwithout\nMASL'
test_sign_long[test_sign_long$group2 == 'MASL',]$group2 <- 'Obese\nwith\nMASL'

test_sign_long$padj_round <- round(test_sign_long$padj, digits = 4)
test_sign_long$pval_round <- round(test_sign_long$pval, digits = 4)
test_sign_long$uniprot_name <- 
  uniprot_db[match(test_sign_long$protein, uniprot_db$Entry.Name),]$Gene.Names
test_sign_long$uniprot_name <- sub('([^ ]*) .*$', '\\1', test_sign_long$uniprot_name)

test_sign_long$p.adj.signif <- ifelse(test_sign_long$pval <= 0.005, '**', 
                                      ifelse(test_sign_long$pval <= 0.05, '*', 
                                             ifelse(test_sign_long$pval < 0.1, '#', 'ns')))

proteome2plot_long$uniprot_name <- 
  uniprot_db[match(proteome2plot_long$protein, uniprot_db$Entry.Name),]$Gene.Names
proteome2plot_long$uniprot_name <- sub('([^ ]*) .*$', '\\1', proteome2plot_long$uniprot_name)

pval_choice <- 'p.adj.signif'
# pval_choice <- 'pval_round'
ggboxplot(proteome2plot_long, 
          x = "status", y = "intensities", color = 'status', outlier.colour = NA,
          ylim = c(min(proteome2plot_long$intensities), max(proteome2plot_long$intensities) + 1.6),
          facet.by = "uniprot_name", scales = 'free_y', ncol = 4) +
  geom_jitter(aes(color = status), alpha = 0.5) +
  stat_pvalue_manual(test_sign_long, 
                     y.position = max(proteome2plot_long$intensities) + 0.2, 
                     step.increase = 0.16,
                     tip.length = 0.01,
                     step.group.by = 'uniprot_name',
                     label = pval_choice, size = 3, hide.ns = T) +
  scale_color_manual('Status:', values = c('#1b9e77','#7570b3','#d95f02')) +
  ylab('Scaled intensities') +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(size = 10),
        axis.title.y = element_text(size = 15),
        panel.grid.major = element_line(linetype = 3, colour = 'grey85'),
        panel.grid.minor = element_line(linetype = 3, colour = 'grey85'), 
        legend.position = 'top')

# ggsave(paste0('current_results/mito_norm/proteins[', 
#               paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
#               ']_ANOVApval', anova_pval,'_with_[',
#               pval_choice, '_Tukey]_afterMITOnormMitoCarta3.0_cFDR0.05LocationFilt.png'),
#        width = 5.2, height = 3.3)

ggsave(paste0('proteins[',
              paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
              ']_ANOVApadj', anova_pval,'_with_[',
              pval_choice, '_Tukey].png'),
       width = 6.8, height = 7.3)
ggsave(paste0('MitoNormProteins[',
              paste(str_split(pathway_name,pattern = ' ')[[1]], collapse = '_'),
              ']_ANOVApval', anova_pval,'_with_[',
              pval_choice, '_Tukey].png'),
       width = 6.8, height = 6.5)

# ggsave(paste0('current_results/mito_norm/proteins[',
#               paste(prot2plot, collapse = '-'),
#               ']_ANOVApval', anova_pval,'_with_[',
#               pval_choice, '_Tukey]_afterMITOnormMitoCarta3.0_cFDR0.05LocationFilt.png'),
#        width = 2.5, height = 3.5)

# 3.6 - 2 col
# 4.7 - 2 row
# plot_protein(proteome2check,
#              chosen_protein = prot2plot[1],
#              meta = meta4wgcna,
#              uniprot_db = uniprot_db,
#              sample_label = F)
# ggsave(paste0('current_results/mito_norm/protein_', prot2plot[1], '.png'),
#        height = 2.2, width = 2.8)

proteome2plot_long_median <- proteome2plot_long %>%
  group_by(protein, status) %>%
  summarise(average = mean(intensities)) %>%
  ungroup()
proteome2plot_long_median$protein_name <- 
  uniprot_db_filtered$Gene.Names_first[match(proteome2plot_long_median$protein, uniprot_db_filtered$Entry.Name)]

ggplot(proteome2plot_long_median, aes(status, protein_name)) +
  geom_tile(aes(fill = average), color = 'black') +
  scale_fill_distiller('Mean of\nintensities', 
                       # palette = "BrBG",
                       # palette = 'RdGy',
                       palette = 'RdBu',
                       limits = c(-max(abs(proteome2plot_long_median$average)), 
                                  max(abs(proteome2plot_long_median$average)))) +
  scale_x_discrete(labels = c('LEAN\nCON', 'OBE\nMASLD–','OBE\nMASLD+')) +
  theme_light() +
  theme(
    panel.border = element_blank(),
    axis.text.x = element_text(size = 7),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.key.height= unit(0.4, 'cm'),
    legend.key.width= unit(0.3, 'cm'),
    legend.title = element_text(size=8),
    legend.text = element_text(size=7)
  )
ggsave(paste0('for_ms/',
              'pathway_[', paste0(str_split_1(pathway_name, ' '), collapse = '_'),
              ']_anovaPadj[', anova_pval,'].png'),
       width = 3, height = 1.3, scale = 0.88)
ggsave(paste0('for_ms/',
              'pathway_[', paste0(str_split_1(pathway_name, ' '), collapse = '_'),
              ']_anovaPadj[', anova_pval,'].svg'),
       width = 3.2, height = 1.1, scale = 0.87)
ggsave(paste0('for_ms/',
              'pathway_[', paste0(str_split_1(pathway_name, ' '), collapse = '_'),
              ']_anovaPadj[', anova_pval,'].png'),
       width = 3.2, height = 1.1, scale = 0.87)

# ggsave(paste0('for_ms/',
#               'pathway_[', paste0(str_split_1(pathway_name, ' '), collapse = '_'),
#               ']_anovaPval[', anova_pval,'].png'),
#        width = 3, height = 4, scale = 0.88)
# ggsave(paste0('for_ms/',
#               'ALLpathways_',
#               'anovaPval[', anova_pval,']_[AfterMitoNorm].png'),
#        width = 3, height = 4.3, scale = 0.85)

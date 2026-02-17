library(ggplot2)
library(ggrepel)
library(WGCNA)
library(tidyverse)
library(multiGSEA)
library(ComplexHeatmap)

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
    rownames(proteome)[rownames(proteome) == 'GRP75_HUMAN'] <- 'HSPA9_HUMAN'
    rownames(proteome)[rownames(proteome) == 'ASPD_HUMAN'] <- 'ASPDH_HUMAN'
    # rownames(proteome)[rownames(proteome) == ''] <- ''
    # rownames(proteome)[rownames(proteome) == ''] <- ''
    return(proteome)
  }
  soft_threshold <- function(df_t, cor_func = 'cor'){
    powers = c(c(1:10), seq(from = 12, to=30, by=2))
    print("WARNING: Soft Threshold will be picked based on the assumption that the desired network is signed (parameter networkType set to 'signed hybrid')")
    if (cor_func == 'cor'){
      sft = pickSoftThreshold(df_t, powerVector = powers, verbose = 7,
                              networkType = 'signed hybrid', corFnc = cor_func)
    } else if (cor_func == 'bicor') {
      sft = pickSoftThreshold(df_t, powerVector = powers, verbose = 7,
                              networkType = 'signed hybrid',
                              corFnc = 'bicor',
                              corOptions = list(use = 'p', robustY = FALSE, maxPOutliers = 0.1))
    } else if (cor_func == 'spearman'){
      sft = pickSoftThreshold(df_t, powerVector = powers, verbose = 7,
                              networkType = 'signed hybrid', corFnc = cor,
                              corOptions = list(method = 'spearman'))
      
    }
    #save(sft, file = 'results_soft_thresh_WGCNA.RData')
    sizeGrWindow(9, 5)
    par(mfrow = c(1,2))
    cex1 = 1.3
    plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
         xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
         main = paste("Scale independence"), cex.axis=1.5, cex.lab=1.3, cex.main=1.5)
    text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
         labels=powers,cex=cex1,col="red")
    abline(h=0.90, col="red")
    
    plot(sft$fitIndices[,1], sft$fitIndices[,5],
         xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
         main = paste("Mean connectivity"), cex.axis=1.5, cex.lab=1.3, cex.main=1.5)
    text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1, col="red")
  }
  dendrogram <- function(net_to_draw){
    sizeGrWindow(12, 9)
    mergedColors <- labels2colors(net_to_draw$colors)
    plotDendroAndColors(net_to_draw$dendrograms[[1]],
                        mergedColors[net_to_draw$blockGenes[[1]]],
                        "Module colors",
                        dendroLabels = FALSE, hang = 0.03,
                        addGuide = TRUE, guideHang = 0.05)
  }
  
  moduleTraitCor_calc <- function(data_to_analyse, net, meta_onehot, me_code = 'number'){
    if (me_code == 'number') {
      MEs <- net$MEs
    } else if (me_code == 'color' | me_code == 'colour') { 
      moduleColors <- labels2colors(net$colors)
      MEs <- moduleEigengenes(data_to_analyse, moduleColors)$eigengenes %>% # Recalculate MEs with color labels
        orderMEs() 
    }
    moduleTraitCor <- bicor(MEs, meta_onehot, use = "p", robustY = FALSE, 
                            maxPOutliers = 0.1)
    return(moduleTraitCor)
  }
  
  wgcna_heatmap <- function(moduleTraitCor_df,
                            moduleTraitPvalue_df,
                            meta_df,
                            significance = 1,
                            col_sort = c('by_significance', 'hclust', 'max_correlation', 'none')){
    if (col_sort[1] == 'hclust') {
      hc <- hclust(dist(t(moduleTraitCor_df)), method = 'complete')
      moduleTraitCor_df <- moduleTraitCor_df[hc$order]
      moduleTraitPvalue_df <- moduleTraitPvalue_df[hc$order]
    }
    
    if (col_sort[1] == 'by_significance') {
      pvalues_products <- sort(apply(moduleTraitPvalue_df, 2, prod))
      moduleTraitPvalue_df <- moduleTraitPvalue_df[names(pvalues_products)]
      moduleTraitCor_df <- moduleTraitCor_df[names(pvalues_products)]
    }
    
    if (col_sort[1] == 'max_correlation') {
      sorted_colnames <- names(sort(apply(moduleTraitCor_df, 2, function(x) max(abs(x))),
                                    decreasing = TRUE))
      moduleTraitCor_df <- moduleTraitCor_df[sorted_colnames]
      moduleTraitPvalue_df <- moduleTraitPvalue_df[sorted_colnames]
    }
    
    mtc_long <- moduleTraitCor_df %>%
      rownames_to_column(var = 'Module') %>%
      pivot_longer(-Module, values_to = 'Correlation', names_to = 'Condition')
    
    mtp_long <- moduleTraitPvalue_df %>%
      rownames_to_column(var = 'Module') %>%
      pivot_longer(-Module, values_to = 'p-value', names_to = 'Condition')
    
    mtc_long$pvalue <- mtp_long$`p-value`
    
    mtc_long$Condition <-
      factor(mtc_long$Condition,
             levels = unique(mtc_long$Condition))
    
    mtc_long$Module <- sub('ME', '', mtc_long$Module)
    mtc_long$Module <- factor(mtc_long$Module, levels = rev(unique(mtc_long$Module)))
    
    mtc_long$pvalue_ast <- ifelse(mtc_long$pvalue <= 0.05 & mtc_long$pvalue > 0.01, '*',
                                  ifelse(mtc_long$pvalue <= 0.01 & mtc_long$pvalue > 0.001, '**',
                                         ifelse(mtc_long$pvalue <= 0.001, '***', '')))
    mtc_long$text_label <- ifelse(mtc_long$pvalue_ast != '',
                                  paste0(round(mtc_long$Correlation, digits = 2),
                                         '\n',
                                         mtc_long$pvalue_ast),
                                  #paste0(round(mtc_long$Correlation, digits = 2), '\n'),
                                  '')
    
    mtc_long <- subset(mtc_long, Module != 'grey')
    
    sign_mtc_logical <- mtc_long %>%
      group_by(Module) %>%
      summarise(has_sign = any(grepl(paste0('\\*{', significance, '}'), pvalue_ast))) %>%
      filter(has_sign)
    
    sign_mtc <- mtc_long[mtc_long$Module %in% sign_mtc_logical$Module,]
    
    ggplot(sign_mtc, aes(Condition, Module, fill = Correlation)) +
      geom_tile() +
      #geom_tile(color = 'grey10') +
      geom_text(aes(label = text_label), size = 3.7) +
      #geom_vline(xintercept = 17.5) +
      scale_fill_gradientn('Correlation:  ', colors = blueWhiteRed(50), limits = c(-1, 1)) +
      # scale_fill_gradientn(colors = blueWhiteRed(4)[c(1, 1, 2, 4, 4)], limits = c(-1, 1)) +
      scale_x_discrete(NULL, expand = expansion(add=0.51)) +
      scale_y_discrete('Module ID') +
      # theme_tufte(base_family="Helvetica") +
      theme(axis.ticks=element_blank(),
            axis.text=element_text(size=15),
            axis.title = element_text(size=16),
            legend.title = element_text(size=13),
            legend.text = element_text(size=9),
            legend.position = 'top',
            legend.justification = 'left',
            text = element_text(family = 'Helvetica'),
            axis.text.x = element_text(angle = 45, hjust = 1)) +
      guides(fill = guide_colourbar(barwidth = 4.5,
                                    barheight = 0.8))
  }
  
  wgcna_results <- function(data_to_analyse,
                            meta_df,
                            trait,
                            net, 
                            me_code = 'number'){
    nSamples <- nrow(data_to_analyse)
    
    if (me_code == 'number') {
      moduleColors <- net$colors
      MEs <- net$MEs
    } else if (me_code == 'color' | me_code == 'colour') { 
      moduleColors <- labels2colors(net$colors)
      MEs <- moduleEigengenes(data_to_analyse, moduleColors)$eigengenes %>% # Recalculate MEs with color labels
        orderMEs() 
    }
    
    trait_data <- as.data.frame(meta_df[trait]) # take the trait of interest
    names(trait_data) <- trait
    modNames <- substring(names(MEs), 3) # take module names without 'ME'-preposition
    # calculate correlations between the protein intensities and values of module eigengenes
    geneModuleMembership <- as.data.frame(cor(data_to_analyse, MEs, use = "p"))
    # calculate asymptotic p-value for the given correlations of protein intensities and
    # values of module eigengenes (after cor function above)
    MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
    names(geneModuleMembership) <- paste("MM", modNames, sep="")
    names(MMPvalue) <- paste("p.MM", modNames, sep="")
    
    # calculate correlation between the protein intensities and the trait
    geneTraitSignificance <- as.data.frame(cor(data_to_analyse, trait_data, use = "p"))
    # calculate asymptotic p-values for the given correlation of protein intensities and traits
    GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
    names(geneTraitSignificance) <- paste("GS.", names(trait_data), sep="")
    names(GSPvalue) <-paste("p.GS.", names(trait_data), sep="")
    
    proteins <- names(data_to_analyse)
    
    proteinInfo <- data.frame(protein = proteins,
                              moduleColor = moduleColors,
                              geneTraitSignificance,
                              GSPvalue)
    
    modOrder <- order(-abs(cor(MEs, trait_data, use = "p"))) # order modules by significance to a trait
    
    for (mod in 1:ncol(geneModuleMembership)){
      oldNames = names(proteinInfo)
      proteinInfo = data.frame(proteinInfo, geneModuleMembership[, modOrder[mod]],
                               MMPvalue[, modOrder[mod]]);
      names(proteinInfo) = c(oldNames, paste("MM.", modNames[modOrder[mod]], sep=""),
                             paste("p.MM.", modNames[modOrder[mod]], sep=""))
    }
    
    return(proteinInfo)
  }
  
  c24 <- c(
    "dodgerblue2", "#E31A1C", # red
    "green4",
    "#6A3D9A", # purple
    "#FF7F00", # orange
    "black", "gold1",
    "skyblue2", "#FB9A99", # lt pink
    "palegreen2",
    "#FDBF6F", # lt orange
    "khaki2",
    "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
    "darkturquoise", "green1", "yellow4", "yellow3",
    "darkorange4", "brown",
    "#CAB2D6"#, # lt purple,
    # "pink", "orange", "magenta"
  )
  
  TraitProtein_heatmap <- function(wgcna_trait_mod,
                                   proteome,
                                   clinical,
                                   chosen_trait,
                                   gs_threshold,
                                   mm_threshold,
                                   uniprot_db,
                                   meta, 
                                   pallete = viridis::viridis(ncolors),
                                   ...){
    # wgcna_trait_mod <- 
    #   wgcna_trait_mod[order(wgcna_trait_mod[,paste0('GS.', chosen_trait)], 
    #                         decreasing = F),]
    chosen_proteins <- choose_proteins(wgcna_trait_mod, 
                                       gs_threshold,
                                       mm_threshold,
                                       chosen_trait)
    
    forheatmap <- proteome[rownames(proteome) %in% chosen_proteins,]
    
    col <- list(Status = c('Lean' = '#1b9e77',
                           'Obese\nwithout\nMASL' = '#7570b3',
                           'Obese\nwith\nMASL' = '#d95f02'))
    # col[[chosen_trait]] <- circlize::colorRamp2(
    #   range(clinical[[chosen_trait]], na.rm = T),
    #   c('white', 'dodgerblue1'))
    if (! chosen_trait %in% c('MASL', 'Lean', 'Obese', 'Obese_wo_MASLL', 'Status')) {
      col[[chosen_trait]] <- circlize::colorRamp2(
        seq(min(clinical[[chosen_trait]], na.rm = T),
            max(clinical[[chosen_trait]], na.rm = T),
            length.out = 20),
        rev(colorspace::sequential_hcl(20, palette = 'Magenta')))
    }
    
    args <- data.frame(matrix(nrow = ncol(forheatmap), ncol = 0))
    samples <- colnames(forheatmap)
    clinical <- 
      clinical[match(colnames(forheatmap), rownames(clinical)),]
    args$Status <- meta[match(samples, meta$Sample),]$status
    if (! chosen_trait %in% c('MASL', 'Lean', 'Obese', 'Obese_wo_MASL', 'Status')) {
      args[[chosen_trait]] <- clinical[,chosen_trait]
    }
    ha <- HeatmapAnnotation(df = args, col = col)
    ncolors <- 100
    # pallete <- plasma(ncolors)
    # pallete <- viridis::viridis(ncolors)
    # pallete <- colorspace::diverging_hcl(ncolors, palette = 'Green-Orange')
    #pallete <- colorspace::sequential_hcl(ncolors, palette = 'Purples 3')
    
    protein_names <- uniprot_db[match(rownames(forheatmap), uniprot_db$Entry.Name),]$Gene.Names
    if (any(is.na(protein_names))) {
      stop(sprintf('No gene names for %s',
                   paste(rownames(forheatmap)[is.na(protein_names)], collapse = ', ')))
    }
    protein_names <- sub('([^ ]*) .*$', '\\1', protein_names)
    rownames(forheatmap) <- protein_names
    
    Heatmap(as.matrix(forheatmap), 
            name = "Scaled\nintensities", 
            top_annotation = ha, 
            show_row_names = T, 
            show_column_names = F,
            col = pallete, 
            row_names_gp = grid::gpar(fontsize = 9),
            ...
            #,
            #heatmap_legend_param = list(at = seq(-4, 4, 2))
    )
  }
  
  choose_proteins <- function(wgcna_trait_mod, 
                              gs_threshold=NULL, 
                              mm_threshold=NULL, 
                              chosen_trait) {
    
    MM_matrix <- select(wgcna_trait_mod, starts_with('MM')) %>% as.matrix()
    indices <- cbind(
      rownames(wgcna_trait_mod),
      paste0('MM.', wgcna_trait_mod$moduleColor))
    wgcna_trait_mod$MM <- MM_matrix[indices]
    
    if (length(gs_threshold) == 2 & is.null(mm_threshold)) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] >= gs_threshold[2] | 
                                 wgcna_trait_mod[,paste0('GS.', chosen_trait)] <= gs_threshold[1],])
    } else if (length(gs_threshold) == 2 & length(mm_threshold) == 1) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] >= gs_threshold[2] & wgcna_trait_mod$MM >= mm_threshold | 
                                 wgcna_trait_mod[,paste0('GS.', chosen_trait)] <= gs_threshold[1] & wgcna_trait_mod$MM >= mm_threshold,])
    } else if (length(gs_threshold) == 1 & gs_threshold > 0 & length(mm_threshold) == 1) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] >= gs_threshold & wgcna_trait_mod$MM >= mm_threshold,])
    } else if (length(gs_threshold) == 1 & gs_threshold < 0 & length(mm_threshold) == 1) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] <= gs_threshold & wgcna_trait_mod$MM >= mm_threshold,])
    } else if (length(gs_threshold) == 1 & gs_threshold > 0 & is.null(mm_threshold)) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] >= gs_threshold,])
    } else if (length(gs_threshold) == 1 & gs_threshold < 0 & is.null(mm_threshold)) {
      rownames(wgcna_trait_mod[wgcna_trait_mod[,paste0('GS.', chosen_trait)] <= gs_threshold,])
    } else if (is.null(gs_threshold) & length(mm_threshold) == 1 & mm_threshold > 0) {
      rownames(wgcna_trait_mod[wgcna_trait_mod$MM >= mm_threshold,])  
    } else if (is.null(gs_threshold) & length(mm_threshold) == 1 & mm_threshold < 0) {
      rownames(wgcna_trait_mod[wgcna_trait_mod$MM < mm_threshold,])  
    } else if (is.null(gs_threshold) & length(mm_threshold) == 2) {
      rownames(wgcna_trait_mod[wgcna_trait_mod$MM < mm_threshold[1] | 
                                 wgcna_trait_mod$MM >= mm_threshold[2],])  
    }
  }
  save_heatmap <- function(
    ht,
    wgcna_trait_mod,
    gs_threshold,
    mm_threshold,
    chosen_trait,
    proteins_or_metabolites = 'unknown',
    width = 6,
    height = NULL,
    scale = 1,
    extension = 'png',
    dir_path) {
    
    if (is.null(height)) {
      n <- length(unique(choose_proteins(wgcna_trait_mod, gs_threshold, mm_threshold, chosen_trait)))
      height <- width * pmax(0.25, sqrt(n / 30))
      
    }
    
    filename <- paste0(dir_path, '/Heatmap_', proteins_or_metabolites,'_with_[', 
                       chosen_trait, ']_GS[', paste(gs_threshold, collapse = '_'), 
                       ']_MM[', mm_threshold,'].', extension)
    if (extension == 'png') {
      png(file=filename, width=width, height=height, units="in", res=900)
    } else {
      svglite(file=filename, width=width, height=height,
              system_fonts = list(sans = 'Roboto'))
    }
    draw(ht)
    dev.off()
  }
}

### Upload data ####
{
  rownames(meta_proteome) <- meta_proteome$Sample
  meta_proteome <- meta_proteome |>
    dplyr::filter(rownames(meta_proteome) != 'RR44.y')
  
  message('Upload proteome after Mito normalization (see mitoproteome.R)')
  
  filename <- 'intensities_proteome_[NormMitoProteins_and_NormSepNonMito].csv'
  
  proteome_norm <- 
    read.delim(filename, sep = ',', row.names = 1) |> 
    update_protein_names() 
  
  message('Upload proteome before Mito normalization')
  
  filaname <- 'proteome_rs-boxcox-rs-IRS-cs.csv'
  
  proteome_BeforeMitonorm <- 
    read.delim(filaname, sep = ',', row.names = 1) |> 
    update_protein_names() |>
    dplyr::select(!'RR44.y')
  
  message('Upload MITO proteome before Mito normalization')
  filename <- 'intensities_MITOproteome_[NonMitoNormalised].csv'
  mitoProteome_notNorm <- 
    read.delim(filename, sep = ',', row.names = 1) |> 
    update_protein_names()
  
  message('Upload MITO proteome after Mito normalization')
  
  filename <- 'intensities_MITOproteome_[NormMitoProteins].csv'
  
  mitoProteome <- 
    read.delim(filename, sep = ',', row.names = 1) |> 
    update_protein_names()
  
  message('Upload updated clinical data')
  
  clin_updated <- read.delim('initial_data/Clinical_updated_20251125.csv', sep = ',')
  
  mito_data_init <- clin_updated |>
    dplyr::filter(Event == 'OP  ') |>
    dplyr::filter(ID_upd != '') |>
    column_to_rownames('ID_upd') |>
    dplyr::select(colnames(clin_updated)[grepl('OP.Liver.NS.|OP.Liver.FNS', colnames(clin_updated))])
  colnames(mito_data_init) <- c('NL', 'Np', 'NSp', 'NSe', 
                                'FL', 'Fp', 'FNp', 'FNSp', 'FNSe')
  mito_data_init <- mito_data_init[match(rownames(meta_proteome),
                                         rownames(mito_data_init)),]
  
  message('Upload MEF-normalised respiratory data')
  mito_data_mefnorm <- read.delim('respData_MEFnorm.csv', sep = ',', row.names = 1)
  mito_data_mefnorm <- mito_data_mefnorm[match(rownames(meta_proteome),
                                               rownames(mito_data_mefnorm)),]
}
### Prepare metadata for WGCNA ####

{
  meta4wgcna <- meta_proteome
  meta4wgcna <- meta4wgcna |>
    remove_rownames() |>
    column_to_rownames('Sample') |>
    dplyr::select(-Obese) |>
    mutate(Lean = ifelse(status == 'Lean', 1, 0),
           Obese_wo_MASL = ifelse(status == 'Obese\nwithout\nMASL', 1, 0),
           MASL = ifelse(status == 'Obese\nwith\nMASL', 1, 0),
           Obese = ifelse(status != 'Lean', 1, 0),
           Status = ifelse(Lean == 1, 1, ifelse(Obese_wo_MASL == 1, 2, 3))) |>
    dplyr::select(-c(NAFL, dataset, tmt_batch, control, 
                     metabolome_id, metab_storage, status))
  
  # if (all(rownames(meta4wgcna) == rownames(mito_data_init))) {
  #   meta4wgcna <- cbind(meta4wgcna, mito_data_init)
  # }
  if (all(rownames(meta4wgcna) == rownames(mito_data_mefnorm))) {
    meta4wgcna <- cbind(meta4wgcna, mito_data_mefnorm)
  }
}

### Run WGCNA ####
# proteome4wgcna <- proteome_BeforeMitonorm
# proteome4wgcna <- proteome_norm
# proteome4wgcna <- mitoProteome
# proteome4wgcna <- mitoProteome_notNorm

{
  meta4wgcna <- meta4wgcna[match(colnames(proteome4wgcna), 
                                 rownames(meta4wgcna)),]
  
  message('Choose Soft Threshold')
  # choose soft threshold
  print(soft_threshold(t(proteome4wgcna), cor_func = 'bicor')) 
  
  message('Build WGCNA net')
  data_to_analyse <- t(proteome4wgcna)
  
  sth_power <- 6 # soft-threshold power, 11 for before and after mitonorm, 6 for mitonorm
  MMS <- 20
  MCH <- 0.15 # 0.15
  DS <- 2
  cor_type <- 'bicor' 
  net <- blockwiseModules(data_to_analyse, 
                          power = sth_power,
                          TOMType = "signed", 
                          networkType = 'signed hybrid', # !
                          minModuleSize = MMS,
                          reassignThreshold = 0, 
                          mergeCutHeight = MCH,
                          maxBlockSize = 12000,
                          deepSplit = DS, 
                          numericLabels = TRUE,
                          pamRespectsDendro = FALSE,
                          saveTOMs = TRUE, 
                          corType = cor_type, 
                          maxPOutliers = 0.1, # !
                          verbose = 3)
  
  message(sprintf('There were %i modules (including "grey") found with the next parameters:\nMMS = %i\nMCH = %f\nsoft threshold power = %i\nDS = %i',
                  ncol(net$MEs), MMS, MCH, sth_power, DS))
  
  # saveRDS(net,
  #         file = 'WGCNA/wgcna_net_proteome_withProteomeBeforeMitoNORM_DS1_ST11.rds')
  # net <- readRDS(file = 'WGCNA/wgcna_net_proteome_withProteomeBeforeMitoNORM.rds')
  
  # saveRDS(net,
  #         file = 'WGCNA/wgcna_net_proteome_withProteomeAftereMitoNORM_DS1_ST11.rds')
  # net <- readRDS(file = 'WGCNA/wgcna_net_proteome_withProteomeAftereMitoNORM_DS1_ST11.rds')
  
  # saveRDS(net,
  #         file = 'WGCNA/wgcna_net_MITOproteome_DS2_ST6.rds')
  # net <- readRDS(file = 'WGCNA/wgcna_net_MITOproteome_DS2_ST6.rds')
  
  # saveRDS(net,
  #         file = 'WGCNA/wgcna_net_MITOproteomeNonNormalised_DS2_ST6.rds')
  # net <- readRDS(file = 'WGCNA/wgcna_net_MITOproteomeNonNormalised_DS2_ST6.rds')
  
  table(net$colors) # number of modules
  
  print(dendrogram(net))
  
  module_code <- 'number'
  moduleTraitCor <- moduleTraitCor_calc(data_to_analyse, 
                                        net, 
                                        meta4wgcna, 
                                        me_code = module_code)
  
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, 
                                        nrow(data_to_analyse)) |>
    as.data.frame()
  
  moduleTraitCor_df <- data.frame(moduleTraitCor)
  
  meta_nice <- meta4wgcna
  moduleTraitCor_df_nice <- moduleTraitCor_df
  moduleTraitPvalue_df_nice <- moduleTraitPvalue
  # colnames(meta_nice) <- c('Lean', 'Obese wo MASL', 'MASL', 'Obese', 'Status')
  colnames(meta_nice) <- c('Lean', 'Obese wo MASL', 'MASL', 'Obese', 'Status',colnames(meta_nice)[6:ncol(meta_nice)])
  
  colnames(moduleTraitCor_df_nice) <- colnames(meta_nice)
  colnames(moduleTraitPvalue_df_nice) <- colnames(meta_nice)
  
  col_sort <- 'max_correlation'
  col_sort <- 'hclust'
  col_sort <- 'none'
  significance <- 1
  wgcna_heatmap(moduleTraitCor_df = moduleTraitCor_df_nice,
                moduleTraitPvalue_df = moduleTraitPvalue_df_nice,
                meta_df = meta_nice, 
                col_sort = col_sort,
                significance = significance) +
    geom_vline(xintercept = 5.5)
  
  # ggsave('WGCNA/MITOproteome/WGCNA_mitoProteomeAfterNorm_respAfterNorm.png',
  #        height = 4.1)
}

### MASL ####
{
  trait <- 'MASL'
  data_to_analyse <- as.data.frame(data_to_analyse)
  wgcna_Info_final <- wgcna_results(data_to_analyse = data_to_analyse,
                                    meta_df = meta4wgcna, 
                                    trait = trait, 
                                    net = net, 
                                    me_code = module_code)
  
  wgcna_Info_final$uniprot <- 
    uniprot_db[match(wgcna_Info_final$protein, 
                     uniprot_db$Entry.Name),]$Gene.Names
  wgcna_Info_final$uniprot <- sub('([^ ]*) .*$', '\\1', 
                                  wgcna_Info_final$uniprot)
  
  Info_final <- wgcna_Info_final
  Info_final
}
# write.table(wgcna_Info_final,
#             file = paste0('WGCNA/wgcnaResultTable_MMS',MMS
#                           ,'_MITOproteome_GS-[', trait, '].csv'),
#             row.names = F)
# write.table(wgcna_Info_final,
#             file = paste0('WGCNA/MITOproteomBeforeNorm/wgcnaResultTable_MMS',MMS
#                           ,'_MitoProteomeBeforeMitoNorm_GS-[', trait, '].csv'),
#             row.names = F)
# write.table(wgcna_Info_final,
#             file = paste0('WGCNA/MITOproteome/wgcnaResultTable_MMS',MMS
#                           ,'_MitoProteomeAfterMitoNorm_GS-[', trait, '].csv'),
#             row.names = F)

### Obese ####
{
  trait <- 'Obese'
  data_to_analyse <- as.data.frame(data_to_analyse)
  wgcna_Info_final <- wgcna_results(data_to_analyse = data_to_analyse,
                                    meta_df = meta4wgcna, 
                                    trait = trait, 
                                    net = net, 
                                    me_code = module_code)
  
  wgcna_Info_final$uniprot <- 
    uniprot_db[match(wgcna_Info_final$protein, 
                     uniprot_db$Entry.Name),]$Gene.Names
  wgcna_Info_final$uniprot <- sub('([^ ]*) .*$', '\\1', 
                                  wgcna_Info_final$uniprot)
  
  Info_final <- wgcna_Info_final
  
}

# write.table(wgcna_Info_final,
#             file = paste0('WGCNA/wgcnaResultTable_MMS',MMS
#                           ,'_proteomeBeforeMitoNorm_GS-[', trait, '].csv'),
#             row.names = F)

### Key drivers search ####

# Info_final <- read.delim('WGCNA/wgcnaResultTable_MMS20_proteomeBeforeMitoNorm_GS-[MASL].csv', sep = ' ')
Info_final <- read.delim('WGCNA/Proteome_before_MitoNorm/InfoFinal_withStat_MASL.csv', sep = ',', row.names = 1)
Info_final <- read.delim('WGCNA/MITOproteome/InfoFinal_withStat_MASL.csv', sep = ',', row.names = 1)

# rownames(Info_final) <- Info_final$protein
# Info_final$uniprot <-
#   uniprot_db[match(Info_final$protein,
#                    uniprot_db$Entry.Name),]$Gene.Names
# Info_final$uniprot <- sub('([^ ]*) .*$', '\\1',
#                           Info_final$uniprot)
{
  MM_m <- dplyr::select(Info_final, starts_with('MM')) |> as.matrix()
  ind_MM <- cbind(
    rownames(Info_final),
    paste0('MM.', Info_final$moduleColor))
  Info_final$MM <- MM_m[ind_MM]
  
  MMp_m <- dplyr::select(Info_final, starts_with('p.MM')) |> as.matrix()
  ind_MMp <- cbind(
    rownames(Info_final),
    paste0('p.MM.', Info_final$moduleColor))
  Info_final$MMp <- MMp_m[ind_MMp]
  
  protein_NOTfrom_grey <- Info_final$protein[Info_final$moduleColor != 0]
  dataset_wo_proteins_fromGrey <- Info_final |>
    dplyr::filter(protein %in% protein_NOTfrom_grey)
  
  dataset_wo_proteins_fromGrey <- 
    mutate(dataset_wo_proteins_fromGrey, 
           adj_pval_GS_wogrey = 
             p.adjust(eval(as.symbol(paste0('p.GS.', trait))), 
                      method = 'fdr'))
  
  gs_thres <- 0.6
  mm_thres <- 0.6
  Info_final$key_driver <- 
    ifelse(abs(Info_final[[paste0('GS.', trait)]]) >= gs_thres & Info_final$MM >= mm_thres & Info_final$moduleColor != 0, 1, 0)
  
  Info_final <- 
    mutate(Info_final,
           # adj_pval_GS = p.adjust(eval(as.symbol(paste0('p.GS.', trait))), method = 'fdr'),
           adj_pval_GS = dataset_wo_proteins_fromGrey$adj_pval_GS_wogrey[match(Info_final$protein, 
                                                                               dataset_wo_proteins_fromGrey$protein)],
           adj_pval_MM = p.adjust(MMp, method = 'fdr'),
           aver_pval = 0.5 * (MMp + eval(as.symbol(paste0('p.GS.', trait)))),
           max_pval_init = pmax(MMp, eval(as.symbol(paste0('p.GS.', trait)))),
           max_pval = ifelse(Info_final$moduleColor == 0, 1, pmax(MMp, eval(as.symbol(paste0('p.GS.', trait))))),
           max_padj = ifelse(Info_final$moduleColor == 0, 1, pmax(adj_pval_MM, adj_pval_GS)),
           geom_pval = sqrt(MMp * eval(as.symbol(paste0('p.GS.', trait)))),
           local_stat = -log10(max_pval) * eval(as.symbol(paste0('p.GS.', trait))),
           min_cor_withGrey = pmin(abs(MM), abs(eval(as.symbol(paste0('GS.', trait))))),
           min_cor = ifelse(Info_final$moduleColor == 0, 0, pmin(abs(MM), abs(eval(as.symbol(paste0('GS.', trait)))))))
  
  View(dplyr::select(Info_final, c('protein', 
                                   'uniprot', 
                                   'moduleColor',
                                   paste0('GS.', trait), paste0('p.GS.', trait), adj_pval_GS,
                                   'MM', 'key_driver', 'local_stat', 'MMp', 'adj_pval_MM', 'aver_pval', 'max_pval', 'max_padj', 'geom_pval', 'min_cor', 'max_pval_init')))
}

{
  ## Set threshold for key drivers
  
  quantile(Info_final$adj_pval_MM)
  padj_threshold_for_MM <- 0.05 # 4.194256e-02 -> proteome before mitoNorm, mitoproteome -> 4.223197e-02, proteome with normalized mitoproteins -> 3.565791e-02, metabolome -> 1.464289e-02 
  # quantiles for adjusted p-values
  quantile(Info_final$adj_pval_GS, c(0.01, 0.03, 0.035, 0.05, 0.1, 0.25, 0.5, 1), na.rm = T)
  # quntiles for non-adjusted p-values
  quantile(Info_final[[paste0('p.GS.', trait)]], c(0.01, 0.03, 0.05, 0.1, 0.25, 0.5, 1))
  padj_threshold <- 0.05
  ## for proteome
  MM_threshold <- min(abs(Info_final$MM[Info_final$adj_pval_MM <= padj_threshold_for_MM]))
  GS_threshold <- min(abs(Info_final[[paste0('GS.', trait)]][Info_final$adj_pval_GS <= padj_threshold]), na.rm = T)
  ## for metabolome
  # GS_threshold <- min(abs(Info_final[[paste0('GS.', trait)]][Info_final[[paste0('p.GS.', trait)]] <= padj_threshold]))
  # MM_threshold <- min(abs(Info_final$MM[Info_final$MMp <= padj_threshold_for_MM]))
  
  sum(abs(Info_final[[paste0('GS.', trait)]]) >= GS_threshold & Info_final$MM >= MM_threshold)
  sum(Info_final[[paste0('GS.', trait)]] >= GS_threshold & Info_final$MM >= MM_threshold)
  sum(Info_final[[paste0('GS.', trait)]] <= -GS_threshold & Info_final$MM >= MM_threshold)
  
  gs_thres <- GS_threshold - 0.00001
  mm_thres <- MM_threshold - 0.00001
  key_drivers_GSthres <- GS_threshold - 0.00001
  key_drivers_MMthres <- MM_threshold - 0.00001
  
  # gs_thres <- GS_threshold
  # mm_thres <- MM_threshold
  # key_drivers_GSthres <- GS_threshold
  # key_drivers_MMthres <- MM_threshold
  
  Info_final_filt <- Info_final %>%
    filter(moduleColor != 0) %>%
    filter(abs(eval(as.symbol(paste0('GS.', trait)))) >= gs_thres & 
             MM >= mm_thres)
  
  Info_final_modFilt <- Info_final %>%
    filter(moduleColor %in% unique(Info_final_filt$moduleColor)) 
  # filter(moduleColor != 0)
  
  Info_final$sign_modules <- 
    ifelse(Info_final$moduleColor %in% unique(Info_final_filt$moduleColor), 1, 0)
  
  c24a <- local({
    modules <- as.character(unique(Info_final_filt$moduleColor))
    setNames(c24[1:length(modules)], modules)
  })
  
  local_thres <- MM_threshold
  gs_pval_thres <-
    max(abs(Info_final[[paste0('p.GS.', trait)]][Info_final$adj_pval_GS <= padj_threshold]), na.rm = T)
  ggplot(Info_final_filt, aes(MM, 
                              # abs(eval(as.symbol(paste0('GS.', trait)))),
                              eval(as.symbol(paste0('GS.', trait))))) +
    geom_hline(yintercept = key_drivers_GSthres, linetype = 2, color = 'grey') +
    geom_hline(yintercept = -key_drivers_GSthres, linetype = 2, color = 'grey') +
    geom_hline(yintercept = 0, linetype = 1, color = 'black') +
    geom_vline(xintercept = key_drivers_MMthres, linetype = 2, color = 'grey') +
    # geom_point(aes(color = ifelse(MM < key_drivers_MMthres | abs(eval(as.symbol(paste0('GS.', trait)))) < key_drivers_GSthres, 
    #                               NA, as.character(moduleColor))), 
    #            alpha = 0.8) +
    geom_point(aes(color = ifelse(MM < key_drivers_MMthres | abs(eval(as.symbol(paste0('GS.', trait)))) < key_drivers_GSthres, 
                                  NA, eval(as.symbol(paste0('GS.', trait))) > 0)), 
               alpha = 0.8) +
    # scale_color_manual(na.value = 'grey',
    #                    values = c24a) +
    scale_color_manual(na.value = 'grey',
                       values = c("dodgerblue2", "#E31A1C")) +
    scale_x_continuous(breaks = seq(0.7, 0.9, 0.1)) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.2)) +
    ggrepel::geom_text_repel(
      # aes(label = ifelse(MM > local_thres & abs(eval(as.symbol(paste0('GS.', trait)))) > local_thres, 
      #                                  uniprot, NA)), 
      aes(
        # label = ifelse(MM > local_thres & eval(as.symbol(paste0('GS.', trait))) > key_drivers_GSthres | MM > local_thres & eval(as.symbol(paste0('GS.', trait))) < -local_thres, 
        #                  uniprot, NA)),
        label = ifelse(MM > local_thres & eval(as.symbol(paste0('GS.', trait))) > key_drivers_GSthres | MM > local_thres & eval(as.symbol(paste0('GS.', trait))) < -key_drivers_GSthres, 
                       uniprot, NA)),
      box.padding = 0.4, max.overlaps = 1000,
      min.segment.length = 0.1, force = 10,
      size = 2.5, seed = 347,
      segment.curvature = -0.1, segment.ncp = 3, segment.angle = 20,
      segment.color = '#00000070') +
    ylab('Gene Trait Significance') +
    xlab('Module Membership') +
    theme_light() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(), axis.line = element_line(),
          legend.position = "none"
    )
  
  # ggsave(paste0('WGCNA/Proteome_before_MitoNorm/keyDrivers_[',
  #               trait, ']_onlyKeyDrivers',
  #               '_[GSpadj', padj_threshold,
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[MMpadj', round(padj_threshold_for_MM, 3),
  #               '_50quantile]_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twoSided.png'),
  #        width = 3.5, height = 6)
  
  ggsave(paste0('WGCNA/Proteome_before_MitoNorm/keyDrivers_[',
                trait, ']_onlyKeyDrivers',
                '_[GSpadj', padj_threshold,
                ']_[GSpval', round(gs_pval_thres, 4),
                ']_[MMpadj', round(padj_threshold_for_MM, 3),
                '_50quantile]_[GS', round(GS_threshold, 3),
                ']_[MM', round(MM_threshold, 3),
                ']_twoSided.svg'),
         width = 3.5, height = 7, scale = 0.8)
  # ggsave(paste0('WGCNA/MITOproteome/keyDrivers_[',
  #               trait, ']_onlyKeyDrivers',
  #               '_[GSpadj', padj_threshold,
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[MMpadj', round(padj_threshold_for_MM, 3),
  #               '_50quantile]_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twoSided.svg'),
  #        width = 3.5, height = 7, scale = 0.7)
  
  # ggsave(paste0('WGCNA/MITOproteome/keyDrivers_[',
  #               trait, ']_onlyKeyDrivers',
  #               '_[GSpadj', padj_threshold,
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[MMpadj', round(padj_threshold_for_MM, 3),
  #               '_50quantile]_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twoSided.png'),
  #        width = 3.5, height = 6)
  
  # ggsave(paste0('WGCNA/MITOproteomBeforeNorm/keyDrivers_[',
  #               trait, ']_onlyKeyDrivers',
  #               '_[GSpadj', 0.615,#padj_threshold,
  #               ']_[GSpval', 0.05, #round(gs_pval_thres, 4),
  #               ']_[MMpadj', round(padj_threshold_for_MM, 3),
  #               '_50quantile]_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twoSided.png'),
  #        width = 3.5, height = 6)
  
  Info_final_ <- arrange(Info_final, sign_modules)
  ggplot(Info_final_, aes(MM, eval(as.symbol(paste0('GS.', trait))))) +
    geom_point(color = ifelse(Info_final_$sign_modules == 1, 
                              'grey65', 'grey90'), 
               size = 0.7,
               alpha = 0.7) +
    geom_point(aes(color = ifelse(MM < key_drivers_MMthres | abs(eval(as.symbol(paste0('GS.', trait)))) < key_drivers_GSthres, 
                                  NA, as.character(moduleColor))), 
               size = 0.7,
               alpha = 0.8) +
    geom_hline(yintercept = key_drivers_GSthres, linetype = 2, color = 'grey5') +
    geom_hline(yintercept = -key_drivers_GSthres, linetype = 2, color = 'grey5') +
    geom_hline(yintercept = 0, linetype = 1, color = 'grey5', linewidth = 0.3) +
    geom_vline(xintercept = key_drivers_MMthres, linetype = 2, color = 'grey5') +
    # scale_x_continuous(limits = c(thres,1)) +
    # scale_y_continuous(limits = c(thres,1)) +
    # scale_x_continuous(limits = c(0,1) +
    # scale_y_continuous(limits = c(0,max(abs(Info_final_[paste0('GS.', trait)]))))) +
    # scale_color_manual(na.value = 'grey', 
    #                    values = rev(ggthemes::tableau_color_pal()(8))) +
    scale_color_manual(na.value = NA,
                       values = c24a) +
    # scale_color_manual(na.value = NA,
    #                    values = c24) +
    ylab('Gene Trait Significance') +
    xlab('Module Membership') +
    theme_light() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(), axis.line = element_line(),
          legend.position = "none"
    )
  ggplot(Info_final_, aes(MM, eval(as.symbol(paste0('GS.', trait))))) +
    geom_point(color = ifelse(Info_final_$sign_modules == 1, 
                              'grey65', 'grey90'), 
               size = 0.5,
               alpha = 0.7) +
    geom_hline(yintercept = key_drivers_GSthres, linetype = 2, color = 'grey5') +
    geom_hline(yintercept = -key_drivers_GSthres, linetype = 2, color = 'grey5') +
    geom_hline(yintercept = 0, linetype = 1, color = 'grey5', linewidth = 0.3) +
    geom_vline(xintercept = key_drivers_MMthres, linetype = 2, color = 'grey5') +
    geom_point(aes(color = ifelse(MM < key_drivers_MMthres | abs(eval(as.symbol(paste0('GS.', trait)))) < key_drivers_GSthres, 
                                  NA, eval(as.symbol(paste0('GS.', trait))) > 0)),
               size = 0.5,
               alpha = 0.8) +
    # scale_x_continuous(limits = c(thres,1)) +
    # scale_y_continuous(limits = c(thres,1)) +
    # scale_x_continuous(limits = c(0,1) +
    # scale_y_continuous(limits = c(0,max(abs(Info_final_[paste0('GS.', trait)]))))) +
    # scale_color_manual(na.value = 'grey', 
    #                    values = rev(ggthemes::tableau_color_pal()(8))) +
    scale_color_manual(na.value = NA,
                       values = c("dodgerblue2", "#E31A1C")) +
    # scale_color_manual(na.value = NA,
    #                    values = c24) +
    ylab('Gene Trait Significance') +
    xlab('Module Membership') +
    theme_light() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(), axis.line = element_line(),
          legend.position = "none"
    )
  
  # ggsave(paste0('WGCNA/Proteome_before_MitoNorm/keydriversSearch_',
  #               trait, '_allproteins',
  #               '_[GSpadj', round(padj_threshold, 3),
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[50quantile_MMpadj', round(padj_threshold_for_MM, 3),
  #               ']_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twosided2.png'),
  #        width = 3.2, height = 3, scale = 0.8, dpi = 500)
  # ggsave(paste0('WGCNA/MITOproteome/keydriversSearch_',
  #               trait, '_allproteins',
  #               '_[GSpadj', round(padj_threshold, 3),
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[50quantile_MMpadj', round(padj_threshold_for_MM, 3),
  #               ']_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twosided2.png'),
  #        width = 3.2, height = 3, scale = 0.75, dpi = 500)
  
  # ggsave(paste0('WGCNA/MITOproteome/keydriversSearch_',
  #               trait, '_allproteins',
  #               '_[GSpadj', round(padj_threshold, 3),
  #               ']_[GSpval', round(gs_pval_thres, 4),
  #               ']_[50quantile_MMpadj', round(padj_threshold_for_MM, 3),
  #               ']_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twosided.png'),
  #        width = 3.2, height = 3)
  
  # ggsave(paste0('WGCNA/MITOproteomBeforeNorm/keyDrivers_[',
  #               trait, ']_allproteins',
  #               '_[GSpadj', 0.615,#padj_threshold,
  #               ']_[GSpval', 0.05, #round(gs_pval_thres, 4),
  #               ']_[MMpadj', round(padj_threshold_for_MM, 3),
  #               '_50quantile]_[GS', round(GS_threshold, 3),
  #               ']_[MM', round(MM_threshold, 3),
  #               ']_twoSided.png'),
  #        width = 3.2, height = 3)
  
  Info_final <- Info_final[order(Info_final[[paste0('p.GS.',
                                                    trait)]],
                                 decreasing = F),]
  # write.csv(Info_final,
  #           paste0('WGCNA/MITOproteome/InfoFinal_withStat_',
  #                  trait,
  #                  '.csv'))
}

### Check only modules with pval <= 0.05 to the specific trait ####
{
  sign_modules <- rownames(moduleTraitPvalue_df_nice[moduleTraitPvalue_df_nice[[trait]] <= 0.05,])
  sign_modules <- sub('ME', '', sign_modules)
  proteins_from_SignMod <- Info_final$protein[Info_final$moduleColor %in% sign_modules]
  dataset_w_proteins_fromSignMod <- Info_final |>
    dplyr::filter(protein %in% proteins_from_SignMod)
  
  dataset_w_proteins_fromSignMod <- 
    mutate(dataset_w_proteins_fromSignMod, 
           adj_pval_GS = 
             p.adjust(eval(as.symbol(paste0('p.GS.', trait))), 
                      method = 'fdr'))
  
  # write.csv(dataset_w_proteins_fromSignMod, 
  #           paste0('WGCNA/MITOproteome/CorRes_forSignModules[',
  #                  paste(sign_modules, collapse = '_'),']_',trait,'.csv'))
}

### Heatmap of key drivers ####
Info_final4gsea <- Info_final

gs_threshold <- c(-GS_threshold, GS_threshold)
gs_threshold <- GS_threshold
mm_threshold <- MM_threshold
rownames(meta_proteome) <- meta_proteome$Sample
palette <- circlize::colorRamp2(
  c(-1, 0, 1) * 0.7 * max(abs(proteome4wgcna)),
  c('dodgerblue2','white','#E31A1C' ))
ht <- TraitProtein_heatmap(wgcna_trait_mod = Info_final4gsea, 
                           proteome = proteome4wgcna, 
                           clinical = meta_proteome,
                           # clinical = mito_data,
                           # clinical = olink4wgcna,
                           chosen_trait = trait, 
                           gs_threshold = gs_threshold,
                           mm_threshold = mm_threshold,
                           uniprot_db = uniprot_db, 
                           meta=meta_proteome,
                           pallete = palette,
                           use_raster = F)
ht

save_heatmap(ht,
             wgcna_trait_mod = Info_final4gsea,
             chosen_trait = trait, 
             proteins_or_metabolites = 'proteins2',
             gs_threshold = gs_threshold,
             mm_threshold = mm_threshold, 
             width = 4.5, height = 2.3, extension = 'svg',
             dir_path = 'WGCNA/MITOproteome/')
# dir_path = 'current_results/Proteome_before_MitoNorm/')

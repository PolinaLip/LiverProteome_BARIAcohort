{
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
  library(DOSE)
  library(msigdbr)
  library(AnnotationHub)
  library(MeSHDbi)
  library(meshes)
  library(GOSemSim)
  library(rrvgo)
}

### Functions #####
{
  entrez2GeneName <- function(x, 
                              annot) {
    y <- strsplit(x, split = '/')[[1]]
    paste0(annot$uniprot[annot$Entrez %in% y], collapse = ', ')
  }
  
  entrez2GeneName_wrap <- function(data_res,
                                   annot){
    geneNames <- c()
    for (pathway in 1:nrow(data_res)) {
      geneName_curr <- entrez2GeneName(data_res[pathway,]$core_enrichment,
                                       annot = annot)
      geneNames <- c(geneNames, geneName_curr)
    }
    data_res$GeneNames <- geneNames
    return(data_res)
  }
  
  entrez2GeneName_wrapORA <- function(data_res,
                                      annot){
    geneNames <- c()
    for (pathway in 1:nrow(data_res)) {
      geneName_curr <- entrez2GeneName(data_res[pathway,]$geneID,
                                       annot = annot)
      geneNames <- c(geneNames, geneName_curr)
    }
    data_res$GeneNames <- geneNames
    return(data_res)
  }
}

{
  cell_marker_data <- read.delim('CellMarker2.0_Human__20251008.csv', sep = ',')
  # m_df <- msigdbr(species = "Homo sapiens") # retrieve all 8 human gene sets 
  # write.csv(m_df, 'MSigDb_20251008.csv')
  m_df <- read.delim('MSigDb_20251008.csv', sep = ',')
  
  ah <- AnnotationHub()
  hsa <- query(ah, c('MeSHDb', 'Homo sapiens'))
  file_hsa <- hsa[[1]]
  db <- MeSHDbi::MeSHDb(file_hsa)
}
#### Prepare data for GSEA ####
Info_final4gsea <- Info_final
Info_final4gsea <- read.delim('WGCNA/Proteome_before_MitoNorm/InfoFinal_withStat_MASL.csv', sep = ',', row.names = 1)
Info_final4gsea <- read.delim('WGCNA/MITOproteomBeforeNorm/InfoFinal_withStat_NSe.csv', sep = ',', row.names = 1)
Info_final4gsea <- read.delim('WGCNA/MITOproteome/InfoFinal_withStat_NSe.csv', sep = ',', row.names = 1)

trait <- 'NSe'
{
  entrez_ids <- 
    bitr(geneID = uniprot_db$Entry, 
         fromType = 'UNIPROT', toType = 'ENTREZID', 
         OrgDb = org.Hs.eg.db)
  entrez_ids_ = entrez_ids[!duplicated(entrez_ids[c("UNIPROT")]),]
  uniprot_db$Entrez <- entrez_ids_$ENTREZID[match(uniprot_db$Entry,
                                                  entrez_ids_$UNIPROT)]  
  
  Info_final4gsea$Entrez <- uniprot_db$Entrez[match(Info_final4gsea$protein,
                                                    uniprot_db$Entry.Name)]
  
  Info_final4gsea$Entrez[Info_final4gsea$uniprot == 'SHANK3'] <- '85358'
  
  cor_sign <- ifelse(Info_final4gsea[[sprintf('GS.%s', trait)]] > 0, 1, -1)
  
  proteinList <- cor_sign * -log10(Info_final4gsea$max_pval_init)
  names(proteinList) <- Info_final4gsea$Entrez
  proteinList <- proteinList[!is.na(names(proteinList))]
  proteinList[duplicated(names(proteinList))]
  proteinList <- proteinList[!duplicated(names(proteinList))]
  proteinList <- sort(proteinList, decreasing = TRUE)
}
head(proteinList)

#### GSEA #####

{
  ## GO enrichment
  message('===============================================\nRun GSEA with BP ontology (ClusterProfiler)\n')
  
  ego_bp <- gseGO(geneList = proteinList,
                  OrgDb        = org.Hs.eg.db,
                  ont          = "BP",
                  minGSSize    = 5,
                  maxGSSize    = 500,
                  pvalueCutoff = 0.05,
                  verbose      = TRUE)
  
  # goplot(ego_bp)
  ego_bp_res <- ego_bp@result
  
  if (nrow(ego_bp_res) == 0) {
    message('GO enrichment (BP ontology):\nThere are no significant pathways found')
  } else {
    ego_bp_res <- entrez2GeneName_wrap(ego_bp_res,
                                       annot = Info_final4gsea)
    View(ego_bp_res[ego_bp_res$NES > 0,])
    View(ego_bp_res[ego_bp_res$NES < 0,])
  }
  
  # write.csv(ego_bp_res,
  #           paste0('WGCNA/MITOproteomBeforeNorm/GSEA_GOBP_',trait,'.csv'))
  # write.csv(ego_bp_res,
  #           paste0('WGCNA/MITOproteome/GSEA_GOBP_',trait,'.csv'))
  write.csv(ego_bp_res,
            paste0('WGCNA/Proteome_before_MitoNorm/GSEA_GOBP_',trait,'.csv'))
  
  ##### Reduce amount of GO-BP terms #####
  ###### UP ######
  simMatrix <- calculateSimMatrix(ego_bp_res[ego_bp_res$NES > 0,]$ID,
                                  orgdb="org.Hs.eg.db",
                                  ont="BP",
                                  method="Rel")
  scores <- setNames(-log10(ego_bp_res[ego_bp_res$NES > 0,]$p.adjust),
                     ego_bp_res[ego_bp_res$NES > 0,]$ID)
  reducedTerms <- reduceSimMatrix(simMatrix,
                                  scores,
                                  threshold=0.7,
                                  orgdb="org.Hs.eg.db")
  
  png(filename = paste0('WGCNA/Proteome_before_MitoNorm/treemap_GOBP_', trait, '[UP]2.png'),
      width = 1900, height = 950, res = 220)
  treemapPlot(reducedTerms)
  dev.off()
  write.csv(reducedTerms,
            paste0('WGCNA/Proteome_before_MitoNorm/reducedTerms_GPBP_',
                   trait, '[UP]2.csv'))
  
  ###### DOWN ######
  simMatrix <- calculateSimMatrix(ego_bp_res[ego_bp_res$NES < 0,]$ID,
                                  orgdb="org.Hs.eg.db",
                                  ont="BP",
                                  method="Rel")
  scores <- setNames(-log10(ego_bp_res[ego_bp_res$NES < 0,]$p.adjust),
                     ego_bp_res[ego_bp_res$NES < 0,]$ID)
  reducedTerms <- reduceSimMatrix(simMatrix,
                                  scores,
                                  threshold=0.7,
                                  orgdb="org.Hs.eg.db")
  
  png(filename = paste0('WGCNA/Proteome_before_MitoNorm/treemap_GOBP_', trait, '[DOWN]2.png'),
      width = 1900, height = 950, res = 220)
  treemapPlot(reducedTerms)
  dev.off()
  
  write.csv(reducedTerms,
            paste0('WGCNA/Proteome_before_MitoNorm/reducedTerms_GPBP_',
                   trait, '[DOWN]2.csv'))
  
  message('===============================================\nRun GSEA with CC ontology (ClusterProfiler)\n')
  
  ego_cc <- gseGO(geneList = proteinList,
                  OrgDb        = org.Hs.eg.db,
                  ont          = "CC",
                  minGSSize    = 5,
                  maxGSSize    = 500,
                  pvalueCutoff = 0.05,
                  verbose      = TRUE)
  
  # goplot(ego_bp)
  ego_cc_res <- ego_cc@result
  
  if (nrow(ego_cc_res) == 0) {
    message('GO enrichment (CC ontology):\nThere are no significant pathways found')
  } else {
    ego_cc_res <- entrez2GeneName_wrap(ego_cc_res,
                                       annot = Info_final4gsea)
    View(ego_cc_res[ego_cc_res$NES > 0,])
    View(ego_cc_res[ego_cc_res$NES < 0,])
  }
  
  # write.csv(ego_cc_res,'WGCNA/MITOproteome/GSEA_GOCC.csv')
  write.csv(ego_cc_res,paste0('WGCNA/Proteome_before_MitoNorm/GSEA_GOCC_',trait,'.csv'))
  
  ##### Reduce amount of GO-CC terms #####
  ###### DOWN #####
  simMatrix <- calculateSimMatrix(ego_cc_res[ego_cc_res$NES < 0,]$ID,
                                  orgdb="org.Hs.eg.db",
                                  ont="CC",
                                  method="Rel")
  scores <- setNames(-log10(ego_cc_res[ego_cc_res$NES < 0,]$p.adjust),
                     ego_cc_res[ego_cc_res$NES < 0,]$ID)
  reducedTerms <- reduceSimMatrix(simMatrix,
                                  scores,
                                  threshold=0.7,
                                  orgdb="org.Hs.eg.db")
  
  png(filename = paste0('WGCNA/Proteome_before_MitoNorm/treemap_GOCC_', trait, '[DOWN]2.png'),
      width = 1200, height = 950, res = 220)
  treemapPlot(reducedTerms)
  dev.off()
  
  # write.csv(reducedTerms,
  #           paste0('WGCNA/Proteome_before_MitoNorm/reducedTerms_GPCC_',
  #                  trait, '[DOWN]2.csv'))
  
  ##### UP #####
  simMatrix <- calculateSimMatrix(ego_cc_res[ego_cc_res$NES > 0,]$ID,
                                  orgdb="org.Hs.eg.db",
                                  ont="CC",
                                  method="Rel")
  scores <- setNames(-log10(ego_cc_res[ego_cc_res$NES > 0,]$p.adjust),
                     ego_cc_res[ego_cc_res$NES > 0,]$ID)
  reducedTerms <- reduceSimMatrix(simMatrix,
                                  scores,
                                  threshold=0.7,
                                  orgdb="org.Hs.eg.db")
  
  png(filename = paste0('WGCNA/Proteome_before_MitoNorm/treemap_GOCC_', trait, '[UP]2.png'),
      width = 1900, height = 950, res = 220)
  treemapPlot(reducedTerms)
  dev.off()
  
  # write.csv(reducedTerms,
  #           paste0('WGCNA/Proteome_before_MitoNorm/reducedTerms_GPCC_',
  #                  trait, '[UP]2.csv'))
  
  message('===============================================\nRun GSEA with MF ontology (ClusterProfiler)\n')
  
  ego_mf <- gseGO(geneList = proteinList,
                  OrgDb        = org.Hs.eg.db,
                  ont          = "MF",
                  minGSSize    = 10,
                  maxGSSize    = 500,
                  pvalueCutoff = 0.05,
                  verbose      = TRUE)
  
  # goplot(ego_bp)
  
  if (!is.null(ego_mf)) {
    ego_mf_res <- ego_mf@result
    if (nrow(ego_mf_res) == 0) {
      message('GO enrichment (MF ontology):\nThere are no significant pathways found')
    } else {
      ego_mf_res <- entrez2GeneName_wrap(ego_mf_res,
                                         annot = Info_final4gsea)
      View(ego_mf_res[ego_mf_res$NES > 0,])
      View(ego_mf_res[ego_mf_res$NES < 0,])
    }
  } else {
    message('GO enrichment (MF ontology): NULL')
  }
  
  # write.csv(ego_mf_res,paste0('WGCNA/Proteome_before_MitoNorm/GSEA_GOMF_',trait,'.csv'))
  
  ### Reactome
  message('===============================================\nRun Reactome GSEA\n')
  
  reactome <- gsePathway(proteinList, 
                         pvalueCutoff = 0.05,
                         pAdjustMethod = "BH", 
                         verbose = FALSE, seed = 345)
  reactome_res <- reactome@result
  if (nrow(reactome_res) == 0) {
    message('Reactome:\nThere are no significant pathways found')
  } else {
    reactome_res <- entrez2GeneName_wrap(reactome_res,
                                         annot = Info_final4gsea)
    View(reactome_res[reactome_res$NES > 0,])
    View(reactome_res[reactome_res$NES < 0,])
  }
  # write.csv(reactome_res,paste0('WGCNA/MITOproteome/GSEA_REACTOME_',trait,'.csv'))
  # (rm(reactome_res))
}

#### Choose proteins for ORA ####

{
  gs <- -min(abs(Info_final[[paste0('GS.', trait)]][Info_final$adj_pval_GS <= 0.05]), na.rm = T)
  mm <- min(abs(Info_final$MM[Info_final$adj_pval_MM <= 0.05]))
  
  if (gs > 0) {
    Info_final4gsea$key_driver_forORA <- 
      ifelse(Info_final4gsea$moduleColor == 0, 0, 
             ifelse(Info_final4gsea[[paste0('GS.', trait)]] >= gs & 
                      Info_final4gsea$MM >= mm, 1, 0))
  } else if (gs < 0) {
    Info_final4gsea$key_driver_forORA <- 
      ifelse(Info_final4gsea$moduleColor == 0, 0,
             ifelse(Info_final4gsea[[paste0('GS.', trait)]] <= gs & 
                      Info_final4gsea$MM >= mm, 1, 0))
  }
  proteins_list <-
    Info_final4gsea$Entrez[Info_final4gsea$key_driver_forORA == 1]
  length(proteins_list)
}

### ORA ####

{
  ## GO enrichment
  message('===============================================\nRun GO ORA with BP ontology (ClusterProfiler)\n')
  
  ego_bp <- enrichGO(gene          = proteins_list,
                     universe      = Info_final4gsea$Entrez,
                     OrgDb         = org.Hs.eg.db,
                     minGSSize = 3,
                     ont           = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff  = 0.01,
                     qvalueCutoff  = 0.05,
                     readable      = TRUE)
  
  # goplot(ego_bp)
  ego_bp_res <- ego_bp@result
  
  if (nrow(ego_bp_res[ego_bp_res$p.adjust <= 0.05,]) == 0) {
    message('GO enrichment (BP ontology):\nThere are no significant pathways found\n')
  } else {
    message(sprintf('There are %i pathways with adj. p-value <= 0.05', 
                    nrow(ego_bp_res[ego_bp_res$p.adjust <= 0.05,])))
    View(ego_bp_res[ego_bp_res$p.adjust <= 0.05,])
  }
  
  message('===============================================\nRun GO ORA with CC ontology (ClusterProfiler)\n')
  
  ego_cc <- enrichGO(gene          = proteins_list,
                     universe      = Info_final4gsea$Entrez,
                     OrgDb         = org.Hs.eg.db, 
                     ont           = "CC",
                     pAdjustMethod = "BH",
                     minGSSize     = 3,
                     pvalueCutoff  = 0.01,
                     qvalueCutoff  = 0.05,
                     readable      = TRUE)
  
  # goplot(ego_cc)
  ego_cc_res <- ego_cc@result
  
  if (nrow(ego_cc_res[ego_cc_res$p.adjust <= 0.05,]) == 0) {
    message('GO enrichment (CC ontology):\nThere are no significant pathways found\n')
  } else {
    message(sprintf('There are %i pathways with adj. p-value <= 0.05', 
                    nrow(ego_cc_res[ego_cc_res$p.adjust <= 0.05,])))
    View(ego_cc_res[ego_cc_res$p.adjust <= 0.05,])
  }
  
  message('===============================================\nRun GO ORA with MF ontology (ClusterProfiler)\n')
  
  ego_mf <- enrichGO(gene          = proteins_list,
                     universe      = Info_final4gsea$Entrez,
                     OrgDb         = org.Hs.eg.db,
                     ont           = "MF",
                     pAdjustMethod = "BH",
                     minGSSize     = 3,
                     pvalueCutoff  = 0.01,
                     qvalueCutoff  = 0.05,
                     readable      = TRUE)
  
  # goplot(ego_mf)
  
  if (!is.null(ego_mf)) {
    ego_mf_res <- ego_mf@result
    if (nrow(ego_mf_res[ego_mf_res$p.adjust <= 0.05,]) == 0) {
      message('GO enrichment (MF ontology):\nThere are no significant pathways found for cluster N%i with "%s" abundance\n')
    } else {
      message(sprintf('There are %i pathways with adj. p-value <= 0.05', 
                      nrow(ego_mf_res[ego_mf_res$p.adjust <= 0.05,])))
      View(ego_mf_res[ego_mf_res$p.adjust <= 0.05,])
    }
  } else {
    message('There are no pathways found for GO-MF')
  }

  ### Reactome
  message('===============================================\nRun Reactome ORA\n')
  
  reactome <- enrichPathway(gene         = proteins_list, 
                            universe     = Info_final4gsea$Entrez,
                            pvalueCutoff = 0.05, 
                            readable     = TRUE)
  reactome_res <- reactome@result
  if (nrow(reactome_res[reactome_res$p.adjust <= 0.05,]) == 0) {
    message('Reactome ORA:\nThere are no significant pathways found')
  } else {
    message(sprintf('There are %i pathways with adj. p-value <= 0.05', 
                    nrow(reactome_res[reactome_res$p.adjust <= 0.05,])))
    View(reactome_res[reactome_res$p.adjust <= 0.05,])
  }
}

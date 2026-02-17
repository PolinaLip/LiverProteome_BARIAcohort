library(tidyverse)
library(ggfortify)

### Functions ####

{
  column_to_rownames_updated <- function(data, col_name) {
    data <- data %>%
      remove_rownames() %>%
      column_to_rownames(var = col_name)
    return(data)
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
  
  col_scaling <- function(dataset) {
    dataset_scaled <- apply(dataset, 2, scale) %>% as.data.frame()
    rownames(dataset_scaled) <- rownames(dataset)
    return(dataset_scaled)
  }
  
  boxcox <- function(dataset) {
    if (any(dataset < 0)) {
      total_min <- min(dataset, na.rm = T)
      dataset <- dataset - total_min + 1e-6
    }
    bc_model <- car::powerTransform(dataset, family='bcPower')
    # print(summary(bc_model))
    df_bc <- car::bcPower(dataset, bc_model$lambda)
    colnames(df_bc) <- colnames(dataset)
    return(df_bc)
  }
  
  irs_proteome <- function(dataset, meta) {
    
    dat1 <- dataset[colnames(dataset) %in% meta[meta$tmt_batch == 1,]$Sample] %>%
      apply(1, scale) %>% t %>% as.data.frame()
    colnames(dat1) <- colnames(dataset)[colnames(dataset) %in% meta[meta$tmt_batch == 1,]$Sample]
    dat2 <- dataset[colnames(dataset) %in% meta[meta$tmt_batch == 2,]$Sample] %>%
      apply(1, scale) %>% t %>% as.data.frame()
    colnames(dat2) <- colnames(dataset)[colnames(dataset) %in% meta[meta$tmt_batch == 2,]$Sample]
    dat3 <- dataset[colnames(dataset) %in% meta[meta$tmt_batch == 3,]$Sample] %>%
      apply(1, scale) %>% t %>% as.data.frame()
    colnames(dat3) <- colnames(dataset)[colnames(dataset) %in% meta[meta$tmt_batch == 3,]$Sample]
    
    sums1 <- matrixStats::rowLogSumExps(as.matrix(dat1))
    sums2 <- matrixStats::rowLogSumExps(as.matrix(dat2))
    sums3 <- matrixStats::rowLogSumExps(as.matrix(dat3))
    
    averages <- cbind(sums1, sums2, sums3) %>% apply(1, mean)
    
    fac1 <- averages - sums1
    fac2 <- averages - sums2
    fac3 <- averages - sums3
    
    irs_dat <- cbind(dat1 + fac1, dat2 + fac2, dat3 + fac3)
    
    return(irs_dat)
  }
  
  plot_pca <- function(dataset4pca, meta, var2color, x_pc, y_pc, frame=T, sample_label) {
    pca_res <- prcomp(as.data.frame(t(dataset4pca)))
    
    meta$tmt_batch <- factor(meta$tmt_batch)
    meta$dataset <- factor(meta$dataset)
    meta$NAFL <- factor(meta$NAFL)
    meta <- meta[match(colnames(dataset4pca), meta$Sample),]
    
    autoplt <-  autoplot(pca_res, 
                         data=meta, 
                         colour=var2color,
                         size = 3, 
                         x = x_pc,
                         y = y_pc, 
                         alpha = 1, 
                         frame = frame) +
      (if (sample_label) {
        list(geom_text_repel(label = meta$Sample))
      } else {
        list()
      }) +
      theme_light() +
      theme(panel.border = element_blank())
    
    if (var2color == 'NAFL') {
      autoplt + 
        scale_color_manual('NAFL', values = c('#1b9e77', 'grey70', '#d95f02'), labels = c('no', '?', 'yes')) +
        scale_fill_manual('NAFL', values = c('#1b9e77', 'grey70', '#d95f02'), labels = c('no', '?', 'yes'))
    } else if (var2color == 'tmt_batch') {
      autoplt +
        scale_color_manual('TMT batch', values = c('#a6cee3', '#1f78b4', '#b2df8a')) +
        scale_fill_manual('TMT batch', values = c('#a6cee3', '#1f78b4', '#b2df8a'))
    } else if (is.factor(meta[,var2color])) {
      autoplt +
        scale_color_manual('Status', values = c("#1b9e77", "#7570b3", "#d95f02"), labels = c('LEAN/CON', 'OBE/MASLD –','OBE/MASLD +')) +
        scale_fill_manual('Status', values = c("#1b9e77", "#7570b3", "#d95f02"), labels = c('LEAN/CON', 'OBE/MASLD –','OBE/MASLD +'))
    } else {
      autoplt + scale_color_viridis(na.value = 'pink') 
    } 
  }
}

### Normalization ####
{
  message('Select samples which are used in the study')
  proteome_dataset1 <- proteome_dataset1[colnames(proteome_dataset1) %in% 
                                           c(meta_proteome$Sample, 'RR44')]
  proteome_dataset2 <- proteome_dataset2[colnames(proteome_dataset2) %in% 
                                           c(meta_proteome$Sample, 'RR44')]
  
  whole_proteome_dataset <- 
    merge(proteome_dataset1, proteome_dataset2, by = 0)|>
    column_to_rownames_updated(col_name = 'Row.names')
  
  sample_boxplots(dataset = whole_proteome_dataset)
  sample_densities(dataset = whole_proteome_dataset) +
    coord_cartesian(xlim = c(-7, 7))
  
  whole_proteome_dataset <- whole_proteome_dataset  |>
    apply(2, function(x) robust_scalar(x)) |>
    as.data.frame()
  
  sample_boxplots(dataset = whole_proteome_dataset)
  sample_densities(dataset = whole_proteome_dataset) +
    coord_cartesian(xlim = c(-7, 7))
  
  # apply(whole_proteome_dataset, 2, e1071::skewness)
  
  message('BoxCox transformation of proteome data to reduce skewness')
  whole_proteome_bc <- boxcox(whole_proteome_dataset)
  whole_proteome_bc_sc <- whole_proteome_bc %>%
    apply(2, function(x) robust_scalar(x)) %>%
    as.data.frame()
  # apply(whole_proteome_bc_sc, 2, e1071::skewness)
  
  sample_densities(dataset = whole_proteome_bc_sc)
  sample_boxplots(whole_proteome_bc_sc)
  
  message('Perform IRS (internal reference scaling)')
  
  proteome_irs_cs <- irs_proteome(whole_proteome_bc_sc, 
                                  meta = meta_proteome) |>
    col_scaling()
  
  sample_boxplots(dataset = proteome_irs_cs)
  sample_densities(dataset = proteome_irs_cs)
  
  meta <- meta_proteome
  
  chosen_var <- 'tmt_batch' 
  plot_pca(dataset4pca = whole_proteome_dataset, 
           meta = meta, 
           var2color = chosen_var, 
           x_pc = 1, y_pc = 2, 
           frame = T, 
           sample_label = F) # +
  ggtitle('Before normalisation')
  
  # ggsave(paste0('pca_BEFOREnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.png'),
  #        width = 4.2, height = 3.2, scale = 1.1)
  # ggsave(paste0('pca_BEFOREnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.svg'),
  #        width = 4.2, height = 3.2, scale = 0.85)
  
  chosen_var <- 'status' 
  plot_pca(dataset4pca = whole_proteome_dataset, 
           meta = meta, 
           var2color = chosen_var, 
           x_pc = 1, y_pc = 2, 
           frame = F, 
           sample_label = F) # +
  ggtitle('Before normalisation')
  
  # ggsave(paste0('pca_BEFOREnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.png'),
  #        width = 4.2, height = 3.2, scale = 1.1)
  
  # ggsave(paste0('pca_BEFOREnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.svg'),
  #        width = 4.6, height = 3.2, scale = 0.85)
  
  chosen_var <- 'tmt_batch'
  plot_pca(dataset4pca = proteome_irs_cs, 
           meta = meta, 
           var2color = chosen_var, 
           x_pc = 1, y_pc = 2, 
           frame = F, 
           sample_label = F) # +
  ggtitle('After normalisation')
  
  # ggsave(paste0('pca_AFTERnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.png'),
  #        width = 4.2, height = 3.2, scale = 1.1)
  # ggsave(paste0('pca_AFTERnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.svg'),
  #        width = 4.2, height = 3.2, scale = 0.85)
  
  chosen_var <- 'status' 
  plot_pca(dataset4pca = proteome_irs_cs, 
           meta = meta, 
           var2color = chosen_var, 
           x_pc = 1, y_pc = 2, 
           frame = T, 
           sample_label = F)# +
  # ggtitle('After normalisation')
  # ggsave(paste0('pca_AFTERnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.png'),
  #        width = 4.2, height = 3.2, scale = 1.1)
  # ggsave(paste0('pca_AFTERnorm_', chosen_var,
  #               '_Proteome-rs-boxcox-rs-IRS4-cs.svg'),
  #        width = 4.6, height = 3.2, scale = 0.85)
}

# write.csv(x = proteome_irs_cs,'proteome_rs-boxcox-rs-IRS-cs.csv')

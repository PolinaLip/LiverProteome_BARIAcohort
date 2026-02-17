library(tidyverse)

### Functions ####

{
  column_to_rownames_updated <- function(data, col_name) {
    data <- data %>%
      remove_rownames() %>%
      column_to_rownames(var = col_name)
    return(data)
  }
  
  prepare_second_dataset <- function(dataset2){
    dataset2_ <- apply(dataset2, 2, function(x) as.numeric(x)) %>% as.data.frame()
    rownames(dataset2_) <- rownames(dataset2)
    dataset2 <- dataset2_
    dataset2 <- dplyr::filter(dataset2, CountOfPeptide > 1)
    dataset2 <- na.omit(dataset2)
    dataset2 <- dplyr::select(dataset2, !CountOfPeptide)
    return(dataset2)
  }
}
### Upload the data ####

{
  message('Upload Metadata for proteome')
  
  meta_proteome <- read.csv('metadata_for_proteome.csv', row.names = 1)
  
  meta_proteome$status <- factor(ifelse(meta_proteome$NAFL == 1, 'Obese with NAFL', 
                                        ifelse(meta_proteome$control == 1, 'Lean', 'Obese without NAFL')),
                                 levels = c("Lean", "Obese without NAFL", "Obese with NAFL"),
                                 labels = c("Lean", "Obese\nwithout\nMASL", "Obese\nwith\nMASL"))
  
  message('Upload Proteome datasets')
  
  proteome_dataset1 <- read.csv('dataset1_proteome.csv', sep = '\t') |>
    column_to_rownames_updated(col_name = 'Protein_ID')
  proteome_dataset1[proteome_dataset1 == 0] <- NA 
  proteome_dataset1 <- na.omit(proteome_dataset1)
  
  proteome_dataset2 <- read.csv('dataset2_proteome.csv', sep = '\t') |>
    column_to_rownames_updated(col_name = 'Name') |>
    prepare_second_dataset()
  
  message('Upload Metabolome')
  
  metabolome <- read.csv('rawvalues_all.csv', sep = '\t', row.names = 1)
  colnames(metabolome) <- sub('\\.GDDZ\\.', '_GDDZ_', colnames(metabolome))
  
  message('Upload UniprotDB')
  uniprot_db <- read.csv('uniprotkb_proteome_UP000005640_2025_09_30.tsv', sep = '\t')
  uniprot_db$Gene.Names_first <- apply(uniprot_db, 1, function(x) str_split(x[5], pattern = ' ')[[1]][1])
  
  uniprot_db_filtered <- dplyr::filter(uniprot_db, Entry.Name %in% unique(rownames(proteome_dataset1),
                                                                          rownames(proteome_dataset2)))
  
  message('Upload matched proteome/metabolome labels')
  matched_labels <- read.csv('meta4metabolome_proteome_ids.csv')
  
  message('Upload MEF')
  mito_sumabund <- read.delim('MEF_per_sample_[woK18_and_K4].csv', sep = ',')
  
  message('Upload updated clinical data')
  clin_updated <- read.delim('Clinical_updated_20251125.csv', sep = ',')
}


# LiverProteome_BARIAcohort
The repository contains code to analyse liver proteome, high-resolution respirometry data and clinical characteristics of people with obesity and MASLD from the BARIA cohort.

## upload_data.R
- Upload proteome, metadata and clinical data

## proteome_normalization.R
- To eliminate batch-effect in the proteomic data, several pre-processing steps were performed: 1. robust scaling; 2. Box-Cox transformation (boxcox function from MASS); 3. internal reference scaling (IRS) normalization, where an average over all samples in two available TMT experiments was used as a “mock” reference channel. 

## mitoproteome.R
- Mitochondrial proteome (mitoproteome) identification 
- Normalization of mitoproteome
- MEF (Mitochondrial enrichment factor) calculation
- MTEF (Mitochondrial Translation enrichment factor) calculation
- Statistics and plots for mitoproteome

## mtDNAproteins.R 
- mtDNA proteins identification
- CS activity (CSA) evaluation
- visualizations for the mtDNA proteins and CSA

## WGCNA.R
- prepare metadata for WGCNA
- run WGCNA
- Key drivers search
- Plot heatmap for key drivers

## GSEA_ORA.R
- GSEA and ORA (overrepresentation analysis) for the WGCNA results

## mito_pathways_analysis.R
- Identification of OXPHOS, FAO and TCA cycle pathways

## respirometry.R
- Analysis of high-resolution respirometry data

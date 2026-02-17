## Clinical characteristics
library(tidyverse)
library(rstatix)
library(ggpubr)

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
    stat.test <- stat.test %>% add_xy_position(x = "Status")
    
  } else if (test == 'tukey') {
    
    TUKEY <- TukeyHSD(x=res.aov, "Status", conf.level=0.95)
    cat(crayon::bold('\nTukey results:\n\n'))
    print(TUKEY)
    stat.test <- as.data.frame(TUKEY$Status)
    stat.test$group1 <- str_split_i(rownames(stat.test), '-', i = 1)
    stat.test$group2 <- str_split_i(rownames(stat.test), '-', i = 2)
    stat.test$p.adj <- round(stat.test$`p adj`, digits = 3)
    stat.test$p.adj.signif <- ifelse(stat.test$`p adj` <= 0.0001, '***',
                                     ifelse(stat.test$`p adj` <= 0.01, '**',
                                            ifelse(stat.test$`p adj` <= 0.05, '*', 
                                                   ifelse(stat.test$`p adj` <= 0.1, '#', ''))))
  }
  
  if (plot_test) {
    (bxp <- ggboxplot(data, 
                      x = "Status", 
                      y = trait, 
                      color = "Status",
                      add = "jitter", 
                      add.params = list(size = 3, alpha = 0.5))
    ) +
      stat_pvalue_manual(stat.test, label = what_pval, size = 3.2,
                         tip.length = 0.01, hide.ns = T,
                         y.position = max(data[trait], na.rm = T) + 
                           max(data[trait], na.rm = T) * 0.03, 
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
# Clinical data

# meta_proteome <- read.csv('metadata_upd_with_metab.csv', row.names = 1) %>%
#   #filter(metabolome_id != '') %>% # wo K4 and VH84 which are missing in metabolome data
#   dplyr::filter(!Sample %in% c('TS58', 'PE68', 'RF14', 'RR44.y'))

# meta_proteome$status <- ifelse(meta_proteome$NAFL == 1, 'Obese with NAFL', 
#                                ifelse(meta_proteome$control == 1, 'Lean', 'Obese without NAFL'))
# meta_proteome$status <- factor(meta_proteome$status, 
#                                levels = c("Lean", "Obese without NAFL", "Obese with NAFL"),
#                                labels = c("Lean", "Obese\nwithout\nMASL", "Obese\nwith\nMASL"))

clinical <- read.csv('clinical_data.csv', sep = ',')
clinical <- read.csv('initial_data/Clinical_updated_20251125.csv')
clinical$AdipoIR <- clinical$Clamp.FFA.0.min * clinical$Clamp.Insulin.0.min # Adipo-IR index

clinical_long <- clinical |>
  dplyr::filter(Event != 'OP  ') |>
  dplyr::filter(ID_upd != '') |> 
  dplyr::select(!OP.Liver.NS.Malate...Glutamate..NL.) |>
  dplyr::select(!c(ID, Group, Status, Sex, Comments.for.measurements)) |>
  pivot_longer(-c(ID_upd, Event), names_to = 'Parameter', values_to = 'value')

clinical_liver <- clinical |>
  dplyr::filter(Event == 'OP  ') |>
  dplyr::filter(ID_upd != '') |>
  dplyr::select(!c(ID, Group, Status, Sex, Comments.for.measurements)) |>
  dplyr::select(!OP.Liver.NS.Malate...Glutamate..NL.) |>
  pivot_longer(-c(ID_upd, Event), names_to = 'Parameter', values_to = 'value') |>
  dplyr::filter(grepl('Ballooning|Fibrosis.stage|mtDNA_log_NDtoLPL|Lipid_content|Steatosis.grade|Lobular.inflammation|OP\\.', Parameter))
clinical_liver$Status <- meta_proteome$status[match(clinical_liver$ID_upd, 
                                                    meta_proteome$Sample)]

clinical_long_ <- clinical_long |>
  dplyr::filter(!grepl('Ballooning|Fibrosis.stage|mtDNA_log_NDtoLPL|Lipid_content|Steatosis.grade|Lobular.inflammation|OP\\.', Parameter)) |>
  group_by(ID_upd, Parameter) |>
  summarise(value = ifelse(
    !is.na(value[1]),
    value[1], value[min(length(value), 2)]
  ))
clinical_long_$Status <- meta_proteome$status[match(clinical_long_$ID_upd, 
                                                    meta_proteome$Sample)]
# clinical$HIS <- 100 / (clinical$EGP_Basal * clinical$Insulin) # HIS index - hepatic insulin sensitivity index

clinical_summary <- clinical_long_ %>%
  group_by(Status, Parameter) %>%
  summarise(mean = mean(value, na.rm = T), 
            median = median(value, na.rm = T),
            sd = sd(value, na.rm = T), 
            q1 = quantile(value, 0.25, na.rm = T),
            q3 = quantile(value, 0.75, na.rm = T),
            .groups = 'keep') %>%
  ungroup() %>%
  mutate(summary = sprintf('%.1f ± %.1f', mean, sd))

clinical_liver_summary <- clinical_liver %>%
  group_by(Status, Parameter) %>%
  summarise(mean = mean(value, na.rm = T), 
            median = median(value, na.rm = T),
            sd = sd(value, na.rm = T), 
            q1 = quantile(value, 0.25, na.rm = T),
            q3 = quantile(value, 0.75, na.rm = T),
            .groups = 'keep') %>%
  ungroup() %>%
  mutate(summary = sprintf('%.1f ± %.1f', mean, sd))

# clinical <- clinical[match(meta_proteome$Sample, clinical$Proteomic_ID),]
# clinical <- dplyr::select(clinical, -c(Gewicht, Groesse, BMI2, Waist, WHR, T2D, Patient_ID))
#clinical$status_name <- meta[match(clinical$Proteomic_ID, meta$proteome_sample_name),]$status
# clinical$status_name <- meta_proteome[match(clinical$Proteomic_ID, meta_proteome$Sample),]$status

#===== ANOVA FOR CLINICAL DATA =========================================================

clinical_wide <- clinical_long_ |>
  pivot_wider(names_from = Parameter, values_from = value)
clinical_wide_liver <- clinical_liver |>
  pivot_wider(names_from = Parameter, values_from = value)

clinical_trait = 'Lipid_content'
current_formula = as.formula(sprintf("%s ~ Status", clinical_trait))

plot_chosen_trait_with_stat(clinical_wide, 
                            trait = clinical_trait, 
                            # trait_with_unit = 'TBARS (mmol/kg)',
                            formula4stat = current_formula, 
                            what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj'
                            # what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj'
                            sample_label = F, 
                            plot_test = T, 
                            test = 'tukey', 
                            step_incr = 0.01)

plot_chosen_trait_with_stat(clinical_wide_liver, 
                            trait = clinical_trait, 
                            # trait_with_unit = 'TBARS (mmol/kg)',
                            formula4stat = current_formula, 
                            what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj'
                            # what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj'
                            sample_label = F, 
                            plot_test = T, 
                            test = 'tukey', 
                            step_incr = 0.01)

plot_chosen_trait_with_stat(clinical_wide, 
                            trait = clinical_trait, 
                            # trait_with_unit = 'TBARS (mmol/kg)',
                            formula4stat = current_formula, 
                            what_pval = 'p.adj', # 'p.adj.signif', 'p.adj'
                            # what_pval = 'p.adj.signif', # 'p.adj.signif', 'p.adj'
                            sample_label = F, 
                            plot_test = T, 
                            test = 'ttest', 
                            step_incr = 0.01)

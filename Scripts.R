# Code for An et al. 2025, Sci Rep
# Longitudinal gene expression analysis in COVID-19 sepsis highlights dynamic 
# immune, cellular, and metabolic dysfunction in high severity patients 

# Load dependencies ####
library(tidyverse)
library(DESeq2)
library(PCAtools)
library(ggpubr)
library(patchwork)
library(DOSE)
library(GSVA)
library(ComplexHeatmap)
library(UpSetR)

source('Functions.R') # Pathway and DE analysis functions based off of PathlinkR (Blimkie, An, and Hancock, 2024)
classification <- read_csv('metadata.csv') # Please contact Dr. REW Hancock (bob@hancocklab.com) for patient metadata (cannot be shared publicly)
cts <- read_csv('combined_counts.csv') # counts data from GEO, GSE221234 and GSE222253

# Classify into phases ####
## classify samples into pseudotimes ####
# Figure out if a sample is lower SOFA than prev sample

for(BQC in unique(classification$BQC.ID)){
  sample <- classification %>% filter(BQC.ID == BQC) %>% arrange(admission_sampling)
  for(i in 1:nrow(sample)){
    if(i == 1){
      relative <- c('First')
    }
    if(i > 1){
      this_sample <- sample[i,]$SOFA_total_impute
      prev_sample <- sample[i-1,]$SOFA_total_impute
      if(this_sample < prev_sample){
        relative <- c(relative, 'Lower')
      }
      if(this_sample > prev_sample){
        relative <- c(relative, 'Higher')
      }
      if(this_sample == prev_sample){
        relative <- c(relative, 'Same')
      }
    }
  }
  sample$Relative <- relative
  if(!exists('classification_updated')){
    classification_updated <- sample
  } else {
    classification_updated <- rbind(classification_updated, sample)
  }
}

classification_updated <- classification_updated %>%
  mutate(
    ICU = case_when(
      admission_sampling >= adm2icu_adm & admission_sampling <= (adm2icu_adm + icu_adm2icu_dis) & icu_adm2icu_dis != 0 ~ 'Yes',
      TRUE ~ 'No'),
    hospital_duration = adm2icu_adm + icu_adm2icu_dis + icu_dis2dis) %>%
  
  filter(
    admission_sampling <= hospital_duration) %>% # remove some samples that were collected after discharge
  
  mutate(
    classification = case_when(
      SOFA_total_impute >= 12 & ICU == 'Yes' ~ 'Critical',
      
      ICU == 'Yes' & Relative == 'Lower' ~ 'Recovery',
      
      SOFA_total_impute >=2 & SOFA_total_impute < 12 & ICU == 'Yes' ~ 'Severe',
      Relative == 'Higher' & ICU == 'Yes' ~ 'Severe',
      SOFA_total_impute >= 7 & ICU == 'No' ~ 'Severe',
      
      SOFA_total_impute <2 & ICU == 'No' & admission_sampling > hospital_duration/2 ~ 'Discharge',
      Relative == 'Higher' & ICU == 'No' & admission_sampling < adm2icu_adm ~ 'Moderate',
      
      
      SOFA_total_impute >=2 & SOFA_total_impute <= 6 & ICU == 'No' & Relative != 'Lower' & admission_sampling < adm2icu_adm ~ 'Moderate',
      ICU == 'No' & Relative == 'Lower' ~ 'Discharge',
      ICU == 'No' & admission_sampling > adm2icu_adm + icu_adm2icu_dis ~ 'Discharge',
      
      SOFA_total_impute <2 & ICU == 'No' & admission_sampling <= hospital_duration/2 ~ 'Mild'
    )
  )

classification_updated %>% filter(is.na(classification))

# Manual assignment of some that were incorrectly classified or unclassified

BQC10233 <- classification_updated %>% filter(BQC.ID == 'BQC10233')
BQC10233[,'classification'] <- c('Discharge')

BQC11391 <- classification_updated %>% filter(BQC.ID == 'BQC11391')
BQC11391[,'classification'] <- c('Moderate')

BQC12011 <- classification_updated %>% filter(BQC.ID == 'BQC12011')
BQC12011[,'classification'] <- c('Moderate')

BQC10413 <- classification_updated %>% filter(BQC.ID == 'BQC10413')
BQC10413[,'classification'] <- c('Moderate')

BQC12765 <- classification_updated %>% filter(BQC.ID == 'BQC12765')
BQC12765[,'classification'] <- c('Moderate')

BQC10078 <- classification_updated %>% filter(BQC.ID == 'BQC10078')
BQC10078[,'classification'] <- c('Critical', 'Severe', 'Severe', 'Recovery', 'Discharge')

BQC10514 <- classification_updated %>% filter(BQC.ID == 'BQC10514')
BQC10514[,'classification'] <- c('Critical', 'Severe', 'Severe')

BQC10613 <- classification_updated %>% filter(BQC.ID == 'BQC10613')
BQC10613[,'classification'] <- c('Severe', 'Severe', 'Severe', 'Recovery', 'Discharge')

BQC11102 <- classification_updated %>% filter(BQC.ID == 'BQC11102')
BQC11102[,'classification'] <- c('Critical', 'Severe', 'Severe')

BQC11419 <- classification_updated %>% filter(BQC.ID == 'BQC11419')
BQC11419[,'classification'] <- c('Severe', 'Severe', 'Severe', 'Severe')

BQC11577 <- classification_updated %>% filter(BQC.ID == 'BQC11577')
BQC11577[,'classification'] <- c('Severe', 'Severe', 'Severe', 'Severe')

BQC11710 <- classification_updated %>% filter(BQC.ID == 'BQC11710')
BQC11710[,'classification'] <- c('Severe', 'Severe', 'Severe', 'Severe')

BQC12083 <- classification_updated %>% filter(BQC.ID == 'BQC12083')
BQC12083[,'classification'] <- c('Critical', 'Severe', 'Severe')

BQC12217 <- classification_updated %>% filter(BQC.ID == 'BQC12217')
BQC12217[,'classification'] <- c('Critical', 'Severe', 'Critical')

BQC12332 <- classification_updated %>% filter(BQC.ID == 'BQC12332')
BQC12332[,'classification'] <- c('Critical', 'Critical', 'Severe', 'Severe')

BQC12636 <- classification_updated %>% filter(BQC.ID == 'BQC12636')
BQC12636[,'classification'] <- c('Severe', 'Severe', 'Severe', 'Severe')

BQC12853 <- classification_updated %>% filter(BQC.ID == 'BQC12853')
BQC12853[,'classification'] <- c('Severe', 'Severe', 'Recovery', 'Recovery', 'Recovery')

BQC10843 <- classification_updated %>% filter(BQC.ID == 'BQC10843')
BQC10843[,'classification'] <- c('Severe', 'Moderate', 'Severe')

BQC11520 <- classification_updated %>% filter(BQC.ID == 'BQC11520')
BQC11520[,'classification'] <- c('Moderate', 'Moderate', 'Moderate', 'Discharge')

BQC12135 <- classification_updated %>% filter(BQC.ID == 'BQC12135')
BQC12135[,'classification'] <- c('Moderate', 'Discharge', 'Discharge')

# reclassify severe - recovery - severe to all severe
reclassified_samples <- classification_updated[0,]

for(recovery in classification_updated %>% filter(classification == 'Recovery') %>% .$VAR){
  sample <- classification_updated %>% filter(VAR == recovery)
  all_samples <- classification_updated %>% filter(BQC.ID == sample$BQC.ID %>% .[1])
  if(nrow(all_samples) == 3){
    if(all(all_samples$classification == c('Severe', 'Recovery', 'Severe'))){
      all_samples$classification <- c('Severe', 'Severe', 'Severe')
      reclassified_samples <- rbind(reclassified_samples, all_samples)
    }
  }
}

classification_final <- classification_updated %>%
  filter(!BQC.ID %in% c('BQC10843', 'BQC11520', 'BQC12135', #nonicu
                        'BQC10233', 'BQC11391', 'BQC12011', 'BQC10413', 'BQC12765', #unassigned
                        'BQC10078', 'BQC10514', 'BQC10613', 'BQC11102', 'BQC11419', 'BQC11577',
                        'BQC11710', 'BQC12083', 'BQC12217', 'BQC12332', 'BQC12636', 'BQC12853',
                        unique(reclassified_samples$BQC.ID))) %>%
  rbind(BQC10843) %>%
  rbind(BQC11520) %>%
  rbind(BQC12135) %>%
  
  rbind(BQC10078) %>%
  rbind(BQC10514) %>%
  rbind(BQC10613) %>%
  rbind(BQC11102) %>%
  rbind(BQC11419) %>%
  rbind(BQC11577) %>%
  rbind(BQC11710) %>%
  rbind(BQC12083) %>%
  rbind(BQC12217) %>%
  rbind(BQC12332) %>%
  rbind(BQC12636) %>%
  rbind(BQC12853) %>%
  
  rbind(reclassified_samples) %>%
  
  rbind(BQC10233) %>%
  rbind(BQC11391) %>%
  rbind(BQC12011) %>%
  rbind(BQC10413) %>%
  rbind(BQC12765)

dim(classification_final %>% filter(is.na(classification)))

classification_final$classification <- factor(classification_final$classification, levels = c('Mild', 'Moderate', 'Severe', 'Critical', 'Recovery', 'Discharge'))

# For plotting Figure S1

dates_long_final <- dates_long %>% filter(location != 'transfer_adm2adm') %>%
  filter(BQC.ID %in% classification_final$BQC.ID) %>%
  mutate(Location = case_when(location == 'icu_dis2dis' ~ 'No',
                              location == 'icu_adm2icu_dis' ~ 'Yes',
                              location == 'adm2icu_adm' ~ 'X'))

dates_long_final$Location <- factor(dates_long_final$Location, levels = c('No', 'Yes', 'X'))

order <- classification_final %>% arrange(desc(hospital_duration)) %>% unique()

dates_long_final$BQC.ID <- factor(dates_long_final$BQC.ID, levels = unique(order$BQC.ID))

noICU <- dates_long_final %>% filter(icu_adm == '', BQC.ID %in% classification_updated$BQC.ID)
ICU <- dates_long_final %>% filter(icu_adm != '', BQC.ID %in% classification_updated$BQC.ID)
icu_ids <- ICU$BQC.ID

ggarrange(
  
  ggplot(ICU, aes(x = days, y = BQC.ID)) +
    geom_col(aes(fill = Location)) +
    geom_point(aes(x = symptom2adm, y = BQC.ID), shape = 1) +
    geom_point(data = classification_final %>% filter(BQC.ID %in% icu_ids),
               aes(y = BQC.ID,
                   x = admission_sampling,
                   size = SOFA_total_impute,
                   colour = classification), alpha = 0.8) +
    scale_fill_manual(values = c('pink', 'orange',  'pink'), name = "ICU") +
    scale_colour_manual(values = c('orange', 'red', 'brown', 'grey40', 'blue', 'springgreen3'), name = 'Phase') +
    scale_size(range =c(1, 4), name = 'SOFA Score') +
    theme_bw() +
    rremove("xlab") +
    ylab('Hospitalized Patients (ICU)') +
    geom_point(aes(x = death_day, y = BQC.ID), shape = 4, colour = 'darkred') +
    theme(
      axis.text.y = element_blank(),
      axis.text.x = element_text(colour = 'black')
    ),
  
  ggplot(noICU, aes(x = days, y = BQC.ID)) +
    geom_col(data = noICU, aes(fill = Location)) +
    geom_point(aes(x = symptom2adm, y = BQC.ID), shape = 1) +
    geom_point(data = classification_final %>% filter(BQC.ID %in% noICU$BQC.ID),
               aes(y = BQC.ID,
                   x = admission_sampling,
                   size = SOFA_total_impute,
                   colour = classification), alpha = 0.8) +
    geom_point(aes(x = death_day, y = BQC.ID), shape = 4, colour = 'darkred') +
    scale_fill_manual(values = c('pink', 'orange', 'pink'), name = 'ICU') +
    scale_colour_manual(values = c('orange', 'red', 'brown', 'springgreen3'), name = 'Phase') +
    scale_size(range =c(1, 3), name = 'SOFA Score') +
    theme_bw() +
    rremove("xlab") +
    ylab('Hospitalized Patients (non-ICU)') +
    theme(
      axis.text.y = element_blank(),
      axis.text.x = element_text(colour = 'black')
    ),
  
  common.legend = TRUE, legend = 'right', ncol = 2) %>%
  
  annotate_figure(bottom = textGrob("Days relative to admission", gp = gpar(cex = 1)))

## SOFA scores and phase ####

phase_data <- left_join(classification_final, hospital_meta_with_SOFA)
phase_data$Phase <- phase_data$classification

# distribution of SOFA scores for each phase
ggarrange(
  
  ggplot(phase_data, aes(x = Phase, y = SOFA_total_impute)) +
    geom_boxplot(outlier.alpha = 0, aes(colour = Phase), show.legend = FALSE) +
    geom_jitter(alpha = 0.5, aes(colour = Phase), show.legend = FALSE, height = 0.2) +
    ylab('SOFA Score') +
    scale_colour_manual(values = c('orange', 'red', 'brown', 'grey40', 'blue', 'springgreen3')) +
    theme_bw()+
    theme(
      axis.title = element_text(colour = 'black', face = 'bold'),
      axis.text = element_text(colour = 'black')),
  
  ggplot(phase_data, aes(x = Phase, y = WHO_scale_impute)) +
    geom_boxplot(outlier.alpha = 0, aes(colour = Phase), show.legend = FALSE) +
    geom_jitter(alpha = 0.5, aes(colour = Phase), show.legend = FALSE, height = 0.2) +
    ylab('WHO Scale') +
    scale_colour_manual(values = c('orange', 'red', 'brown', 'grey40', 'blue', 'springgreen3')) +
    theme_bw() +
    theme(
      axis.title = element_text(colour = 'black', face = 'bold'),
      axis.text = element_text(colour = 'black')),
  
  nrow = 1)

## Contingency tables of samples used ####
phase_metadata <- plyr::rbind.fill(phase_data, followup_controls_final) #312 samples
all(phase_metadata$VAR %in% colnames(cts)) 

contingency_meta <- phase_metadata
names(contingency_meta)
contingency_meta[contingency_meta == ''] <- NA
columns <- names(contingency_meta %>% select(
  Temperature..1_sample,
  Systolic.BP..1_sample:O2.saturation.at.room.air...1_sample,
  Urine.output.over.24h._sample,
  Total.WBC.count._sample,
  Neutrophils..relative.value.._sample:Creatinine._sample,
  NT.proBNP._sample,
  BNP._sample,
  Sodium.Na.._sample,
  Potassium.K.._sample,
  C.reactive.protein..CRP.._sample:ALT._sample,
  Procalcitonin..PCT.._sample,
  Troponin.T.hs..high.sensitivity.._sample,
  Troponin.I.hs..high.sensitivity.._sample,
  Troponin.T._sample,
  APTT..activated.partial.thromboplastin.time.._sample,
  International.Normalized.Ratio..INR.._sample,
  Triglycerides._sample, 
  Total.Bilirubin._sample,
  Direct.bilirubin..conjugated._sample,
  Glucose._sample,
  Venous.lactate._sample,
  D.Dimer._sample,
  Fibrinogen._sample,
  Ferritin._sample,
  sampling_day,
  SOFA_total_impute, SOFA_resp_impute:WHO_scale_impute
) %>% select(!BNP._sample) %>% select(!Troponin.T._sample))

# Comparing patients in each cluster
cond_phase = c('Mild', 'Moderate', 'Severe', 'Critical', 'Recovery', 'Discharge')
table_phase <- data.frame(matrix(nrow = 0, ncol = length(cond_phase)))
colnames(table_phase) <- cond_phase
for(i in columns){
  print(i)
  table_phase <- rbind(table_phase, 
                       generate_summary(data = contingency_meta, 
                                        n = i, 
                                        group_column = 'Phase',
                                        conditions = cond_phase))
}

table_phase <- table_phase[,c(cond_phase, 'pval', 'star')] %>% rownames_to_column(var = 'old_name')

table_phase_final <- left_join(mapping_names, table_phase)
write_csv(table_phase_final, 'Results/contingency_table_phase.csv')

ggplot(contingency_meta, aes(x = Phase, y = Monocyte..relative.value.._sample)) +
  geom_boxplot() +
  geom_jitter()

# for metadata at arrival
arrival_contingency_meta <- contingency_meta[!duplicated(contingency_meta$BQC.ID),]
arrival_contingency_meta[arrival_contingency_meta == ''] <- NA
arrival_contingency_meta[arrival_contingency_meta == 'Checked'] <- 'Zchecked'

contingency_meta_char <- arrival_contingency_meta %>% select_if(is.character) %>% 
  mutate_all(funs(str_replace(., "Checked", "Zchecked")))

contingency_meta_nonchar <- arrival_contingency_meta %>% select(-names(contingency_meta_char), BQC.ID)
arrival_contingency_meta <- left_join(contingency_meta_char, contingency_meta_nonchar)

arrival_contingency_meta %>% select(ends_with('vax')) %>% colnames()

arrival_contingency_meta <- arrival_contingency_meta %>% 
  mutate(days_vax = as.Date(Date.of.admission.at.this.hospital._exit) - as.Date(Date.first.dose.received..yyyy.mm.dd._vax),
         vax_before = case_when(days_vax < 0 ~ 'No',
                                days_vax >= 0 ~ 'Yes'))

columns <- colnames(arrival_contingency_meta %>% select(
  hospital_duration, Vital.status.at.discharge._exit,
  icu_adm2icu_dis,
  symptom2adm,
  Age.at.arrival._base,
  Sex.at.birth._base,
  BMI._base,
  Drugs._base, 
  ICU.admission._exit,
  Prior.transient.ischemic.attack..TIA..._base:Malignant.neoplasm.._base,
  Dementia.._base:COPD..emphysema..chronic.bronchitis..._base,
  Obesity.._base:Rheumatologic.disease.._base,
  Baseline.creatinine._base,
  Neutrophil..relative.value...HIGHEST.value._exit,
  Lymphocyte..relative.value...LOWEST.value._exit,
  Monocyte..relative.valeur...HIGHEST.value._exit,
  Platelet..LOWEST.value._exit,
  postcovid,
  Asymptomatic._base,
  Temperature._arrival,
  Systolic.BP._arrival:On.arrival..FiO2._arrival,
  Neutrophil..relative.value...HIGHEST.value._exit:Ferritin..HIGHEST.value._exit,
  Treatments.administered...choice.Antifungal._exit:Treatments.administered...choice.Tocilizumab..Actemra.._exit,
  Joint.pain..Arthralgia..._base:Trouble.speaking..Aphasia...Dysphasia..._base,
  Has.the.participant.been.vaccinated._vax,
  Has.the.participant.had.any.new.disease.and.or.worsening.and.or.deterioration.of.a.pre.existing.disease._fup,
  TIA._exit:Acute.Respiratory.Distress.Syndrome..ARDS.._exit,
  Deep.vein.thrombosis..DVT.._exit:Disseminated.intravascular.coagulation..DIC.._exit,
  Positive.viral.infection.documented.during.hospitalization._exit,
  Positive.bacterial.culture.documented.during.hospitalization._exit,
  Ventilatory.support._exit,
  Oxygen.therapy_exit,
  SpO2..lowest.associated.with.the.highest.support._exit,
  FiO2..related.to.SPO2._exit,
  If.yes..check.all.that.apply....choice.Vasopressor.inotropic.support._exit:If.yes..check.all.that.apply....choice.Dialysis.or.hemofiltration._exit,
  Ability.to.self.care.at.discharge.versus.pre.COVID._exit,
  -NT.proBNP..HIGHEST.value._exit) %>% 
    select(!starts_with('Unnamed')) %>% 
    select(!BNP..HIGHEST.value._exit) %>% 
    select(!starts_with('Troponin')))

cond_icu = c('Yes', 'No')
table_icu <- data.frame(matrix(nrow = 0, ncol = length(cond_icu)))
colnames(table_icu) <- cond_icu
for(i in columns){
  print(i)
  table_icu <- rbind(table_icu, 
                     generate_summary(data = arrival_contingency_meta, 
                                      n = i, 
                                      group_column = 'ICU.admission._exit',
                                      conditions = cond_icu,
                                      round_digits = 2))
}

renamed_columns <- read_csv('rename_columns_quebec_followup.csv')
table_icu_updated <- full_join(renamed_columns, table_icu %>% rownames_to_column(var = 'old_name'))

# Gene Expression Analysis ####

## Prepare the count table ####

rownames(phase_metadata) <- phase_metadata$VAR
cts <- cts %>% column_to_rownames(var = 'ensg_id') %>% .[,rownames(phase_metadata)]
keep <- rowMeans(cts) >= 10
cts <- cts[keep,]
globin_genes <- c("ENSG00000206172", #HBA1
                  "ENSG00000188536", #HBA2
                  "ENSG00000244734", #HBB
                  "ENSG00000223609", #HBD
                  "ENSG00000213934", #HBG1
                  "ENSG00000196565") #HBG2

filtered_cts <- cts %>% as.data.frame() %>% 
  filter(!rownames(.) %in% c(globin_genes)) %>% #remove HBA1/2, HBB
  as.matrix() # 18556 genes for 312 samples

universe <- filtered_cts %>% rownames()

## Run PCA ####
phase_metadata <- phase_metadata %>% 
  mutate(stage = case_when(Phase %in% c('Mild', 'Moderate') ~ 'Initial',
                           Phase %in% c('Severe', 'Critical') ~ 'Peak',
                           Phase %in% c('Recovery', 'Discharge') ~ 'Convalescence',
                           TRUE ~ 'Followup'))

phase_cts <- filtered_cts[,phase_metadata$VAR] # select the followup meta samples from filtered cts

phase_metadata$Phase <- factor(phase_metadata$Phase, levels = c('Mild', 'Moderate', 'Severe', 'Critical', 'Recovery', 'Discharge', 'Followup'))
phase_metadata$batch_number <- as.factor(phase_metadata$batch_number) # make batch number a factor (currently an integer)
rownames(phase_metadata) <- phase_metadata$VAR

all(colnames(phase_cts) == rownames(phase_metadata))

pca_dds <- DESeqDataSetFromMatrix(
  countData = phase_cts,
  colData = phase_metadata,
  design = ~1)

phase_vst <- assay(vst(pca_dds))
p <- pca(phase_vst, metadata = phase_metadata, removeVar = 0.1)

pc_data <- p$rotated[,c('PC1', 'PC2')] %>% 
  rownames_to_column(var = 'VAR') %>% 
  left_join(as.data.frame(phase_metadata), by = 'VAR')
pc1_percent <- p$variance['PC1'] %>% round(digits = 2)
pc2_percent <- p$variance['PC2'] %>% round(digits = 2)

# Figure 1B

pca_plot <- ggplot(pc_data, aes(x = PC1, y = PC2, colour = Phase, shape = Sex.at.birth._base)) +
  geom_point(show.legend = TRUE, alpha = 0.9, size = 3) + 
  scale_color_manual(values = c('orange', 'red', 'brown', 'grey50', 'blue', 'springgreen3', 'violet'), name = 'Phase') +
  theme_bw() +
  xlim(-120, 130) +
  scale_shape_manual(values = c(19, 17), name = 'Sex') +
  theme(axis.title = element_text(size = 20, colour = 'black'),
        axis.text = element_text(size = 16, colour = 'black'),
        legend.title = element_text(size = 13, colour = 'black'),
        legend.text = element_text(size = 13, colour = 'black')) +
  xlab(paste0('PC1, ', pc1_percent, '% variation')) +
  ylab(paste0('PC2, ', pc2_percent, '% variation'))

dens1 <- ggplot(pc_data, aes(x = PC1, fill = Phase, colour = Phase)) + 
  geom_density(alpha = 0.4) + 
  theme_void() + 
  theme(legend.position = "none") +
  xlim(-120, 130) +
  scale_fill_manual(values = c('orange', 'red', 'brown', 'grey50', 'blue', 'springgreen3', 'violet'), name = 'Phase') +
  scale_colour_manual(values = c('orange', 'red', 'brown', 'grey50', 'blue', 'springgreen3', 'violet'), name = 'Phase')

dens2 <- ggplot(pc_data, aes(x = PC2, fill = Phase, colour = Phase)) + 
  geom_density(alpha = 0.4) + 
  theme_void() + 
  theme(legend.position = "none") + 
  coord_flip() +
  scale_fill_manual(values = c('orange', 'red', 'brown', 'grey50', 'blue', 'springgreen3', 'violet'), name = 'Phase')+
  scale_colour_manual(values = c('orange', 'red', 'brown', 'grey50', 'blue', 'springgreen3', 'violet'), name = 'Phase')

dens1 + plot_spacer() + pca_plot + dens2 + 
  plot_layout(ncol = 2, nrow = 2, widths = c(4, 1), heights = c(1, 4))

# Figure 1C

pc_data$stage <- factor(pc_data$stage, levels = c('Initial', 'Peak', 'Convalescence', 'Followup'))

pca_plot <- ggplot(pc_data, aes(x = PC1, y = PC2, colour = stage, shape = Sex.at.birth._base)) +
  geom_point(show.legend = TRUE, alpha = 0.9, size = 3) + #uncomment this to get the legend
  geom_point(show.legend = FALSE, alpha = 0.9, size = 3) +
  scale_color_manual(values = c('orange', 'red', 'darkgreen', 'violet'), name = 'Stage') +
  theme_bw() +
  xlim(-120, 130) +
  scale_shape_manual(values = c(19, 17), name = 'Sex') +
  theme(axis.title = element_text(size = 20, colour = 'black'),
        axis.text = element_text(size = 16, colour = 'black'),
        legend.title = element_text(size = 13, colour = 'black'),
        legend.text = element_text(size = 13, colour = 'black')) +
  xlab(paste0('PC1, ', pc1_percent, '% variation')) +
  ylab(paste0('PC2, ', pc2_percent, '% variation'))

dens1 <- ggplot(pc_data, aes(x = PC1, fill = stage, colour = stage)) + 
  geom_density(alpha = 0.4) + 
  theme_void() + 
  theme(legend.position = "none") +
  xlim(-120, 130) +
  scale_fill_manual(values = c('orange', 'red', 'darkgreen', 'violet'), name = 'Stage') +
  scale_colour_manual(values = c('orange', 'red', 'darkgreen', 'violet'), name = 'Stage')

dens2 <- ggplot(pc_data, aes(x = PC2, fill = stage, colour = stage)) + 
  geom_density(alpha = 0.4) + 
  theme_void() + 
  theme(legend.position = "none") + 
  coord_flip() +
  scale_fill_manual(values = c('orange', 'red', 'darkgreen', 'violet'), name = 'Stage') +
  scale_colour_manual(values = c('orange', 'red', 'darkgreen', 'violet'), name = 'Stage')

dens1 + plot_spacer() + pca_plot + dens2 + 
  plot_layout(ncol = 2, nrow = 2, widths = c(4, 1), heights = c(1, 4))

##Run DESeq2 ####
phase_dds <- DESeqDataSetFromMatrix(
  countData = phase_cts,
  colData = phase_metadata,
  design = ~Sex.at.birth._base + batch_number + Phase)

phase_dds <- DESeq(phase_dds, parallel = TRUE)

# Extract difference of phases using followup as a control
mild <- results(phase_dds, contrast = c('Phase', 'Mild', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15) # Eliminates artifact genes with incredibly high (log2FC >15) fold changes
moderate <- results(phase_dds, contrast = c('Phase', 'Moderate', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
severe <- results(phase_dds, contrast = c('Phase', 'Severe', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
critical <- results(phase_dds, contrast = c('Phase', 'Critical', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
recovery <- results(phase_dds, contrast = c('Phase', 'Recovery', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
discharge <- results(phase_dds, contrast = c('Phase', 'Discharge', 'Followup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)

# Extract differences of phases over time
mild2mod <- results(phase_dds, contrast = c('Phase', 'Moderate', 'Mild'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
mod2sev <- results(phase_dds, contrast = c('Phase', 'Severe', 'Moderate'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
sev2crit <- results(phase_dds, contrast = c('Phase', 'Critical', 'Severe'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
crit2recov <- results(phase_dds, contrast = c('Phase', 'Recovery', 'Critical'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
recov2dis <- results(phase_dds, contrast = c('Phase', 'Discharge', 'Recovery'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)

## Create volcano plots ####

minx <- min(mild$log2FoldChange, moderate$log2FoldChange, severe$log2FoldChange,
            critical$log2FoldChange, recovery$log2FoldChange, discharge$log2FoldChange)

maxx <- max(mild$log2FoldChange, moderate$log2FoldChange, severe$log2FoldChange,
            critical$log2FoldChange, recovery$log2FoldChange, discharge$log2FoldChange)

maxy <- min(mild$padj, moderate$padj, severe$padj,
            critical$padj, recovery$padj, discharge$padj) %>% log10()

ggarrange(
  volcano2(mild, title = 'Mild', basecolour = 'orange', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE, pad = 1.5),
  volcano2(moderate, title = 'Moderate', basecolour = 'red', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE),
  volcano2(severe, title = 'Severe', basecolour = 'brown', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE),
  volcano2(critical, title = 'Critical', basecolour = 'grey50', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE, pad = 1.5),
  volcano2(recovery, title = 'Recovery', basecolour = 'blue', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE),
  volcano2(discharge, title = 'Discharge', basecolour = 'springgreen3', xaxis = c(minx-0.1, maxx+0.1), yaxis = c(0, -maxy+2), absolute = TRUE),
  nrow = 2, ncol = 3
)

# Pathway Enrichment ####
## SIGORA ####

mild_sigora <- mild %>% add_fold_change() %>% pathway_enrichment('mild')
moderate_sigora <- moderate %>% add_fold_change() %>% pathway_enrichment('moderate')
severe_sigora <- severe %>% add_fold_change() %>% pathway_enrichment('severe')
critical_sigora <- critical %>% add_fold_change() %>% pathway_enrichment('critical')
recovery_sigora <- recovery %>% add_fold_change() %>% pathway_enrichment('recovery')
discharge_sigora <- discharge %>% add_fold_change() %>% pathway_enrichment('discharge')

mild2mod_sigora <- mild2mod %>% add_fold_change() %>% pathway_enrichment('mild2mod')
mod2sev_sigora <- mod2sev %>% add_fold_change() %>% pathway_enrichment('mod2sev')
sev2crit_sigora <- sev2crit %>% add_fold_change() %>% pathway_enrichment('sev2crit')
crit2recov_sigora <- crit2recov %>% add_fold_change() %>% pathway_enrichment('crit2recov')
recov2dis_sigora <- recov2dis %>% add_fold_change() %>% pathway_enrichment('recov2dis')

phase_pathways <- rbind(
  mild_sigora %>% mutate(group = 'vsFollow',
                         id = paste0('Mild\n', length(add_fold_change(mild, list = TRUE)))),
  moderate_sigora %>% mutate(group = 'vsFollow',
                             id = paste0('Mod.\n', length(add_fold_change(moderate, list = TRUE)))),
  severe_sigora %>% mutate(group = 'vsFollow',
                           id = paste0('Severe\n', length(add_fold_change(severe, list = TRUE)))),
  critical_sigora %>% mutate(group = 'vsFollow',
                             id = paste0('Crit.\n', length(add_fold_change(critical, list = TRUE)))),
  recovery_sigora %>% mutate(group = 'vsFollow',
                             id = paste0('Recov.\n', length(add_fold_change(recovery, list = TRUE)))),
  discharge_sigora %>% mutate(group = 'vsFollow',
                              id = paste0('Disch.\n', length(add_fold_change(discharge, list = TRUE)))),
  
  
  mild2mod_sigora %>% mutate(group = 'Time',
                          id = paste0('mild2mod\n', length(add_fold_change(mild2mod, list = TRUE)))), 
  mod2sev_sigora %>% mutate(group = 'Time',
                            id = paste0('mod2sev\n', length(add_fold_change(mod2sev, list = TRUE)))),
  sev2crit_sigora %>% mutate(group = 'Time',
                             id = paste0('sev2crit\n', length(add_fold_change(sev2crit, list = TRUE)))),
  crit2recov_sigora %>% mutate(group = 'Time',
                               id = paste0('crit2recov\n', length(add_fold_change(crit2recov, list = TRUE)))),
  recov2dis_sigora %>% mutate(group = 'Time',
                              id = paste0('recov2dis\n', length(add_fold_change(recov2dis, list = TRUE))))
  
)

plot_pathways(phase_pathways, group = 'vsFollow', n = 2, name_trunc = 40, name_width = 43)

# plot pathways of interest
pathway_interest <- c(
  'Platelet degranulation ',
  'Platelet activation, signaling and aggregation',
  'Common Pathway of Fibrin Clot Formation',
  'Neutrophil degranulation',
  'Interferon Signaling',
  'Interferon alpha/beta signaling',
  'Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell',
  'DAP12 signaling',
  'MHC class II antigen presentation',
  'Interleukin-1 signaling',
  'Interleukin-4 and Interleukin-13 signaling',
  'ER-Phagosome pathway',
  'Costimulation by the CD28 family',
  
  'Mitotic Prometaphase',
  'Separation of Sister Chromatids',
  'Heme biosynthesis',
  'RHO GTPase Effectors',
  'Chemokine receptors bind chemokines',
  'Cholesterol biosynthesis',
  'Glycogen synthesis',
  'Metabolism of carbohydrates',
  'TP53 Regulates Transcription of Genes Involved in G1 Cell Cycle Arrest'
)

all(pathway_interest %in% phase_pathways$description)

plot_pathways(phase_pathways, group = 'vsFollow', n = 1, specific_pathways = pathway_interest, name_trunc = 35, name_width = 38)

# plot only immune pathways
plot_pathways(phase_pathways, group = 'vsFollow', n = 1, immune = TRUE)

# plot relative to each phase transition
plot_pathways(phase_pathways, group = 'Time', n = 2)

# and individual pathways
plot_pathways(phase_pathways, group = 'Time', n = 1, specific_pathways = pathway_interest)

## Hallmark ####

mild_hm <- mild %>% add_fold_change() %>% pathway_enrichment('mild', analysis  = 'hallmark')
moderate_hm <- moderate %>% add_fold_change() %>% pathway_enrichment('moderate', analysis  = 'hallmark')
severe_hm <- severe %>% add_fold_change() %>% pathway_enrichment('severe', analysis  = 'hallmark')
critical_hm <- critical %>% add_fold_change() %>% pathway_enrichment('critical', analysis  = 'hallmark')
recovery_hm <- recovery %>% add_fold_change() %>% pathway_enrichment('recovery', analysis  = 'hallmark')
discharge_hm <- discharge %>% add_fold_change() %>% pathway_enrichment('discharge', analysis  = 'hallmark')

mild2mod_hm <- mild2mod %>% add_fold_change() %>% pathway_enrichment('mild2mod', analysis  = 'hallmark')
mod2sev_hm <- mod2sev %>% add_fold_change() %>% pathway_enrichment('mod2sev', analysis  = 'hallmark')
sev2crit_hm <- sev2crit %>% add_fold_change() %>% pathway_enrichment('sev2crit', analysis  = 'hallmark')
crit2recov_hm <- crit2recov %>% add_fold_change() %>% pathway_enrichment('crit2recov', analysis  = 'hallmark')
recov2dis_hm <- recov2dis %>% add_fold_change() %>% pathway_enrichment('recov2dis', analysis  = 'hallmark')

phase_pathways_hm <- rbind(
  mild_hm %>% mutate(group = 'vsFollow',
                     id = paste0('Mild\n', length(add_fold_change(mild, list = TRUE)))),
  moderate_hm %>% mutate(group = 'vsFollow',
                         id = paste0('Mod.\n', length(add_fold_change(moderate, list = TRUE)))),
  severe_hm %>% mutate(group = 'vsFollow',
                       id = paste0('Severe\n', length(add_fold_change(severe, list = TRUE)))),
  critical_hm %>% mutate(group = 'vsFollow',
                         id = paste0('Crit.\n', length(add_fold_change(critical, list = TRUE)))),
  recovery_hm %>% mutate(group = 'vsFollow',
                         id = paste0('Recov.\n', length(add_fold_change(recovery, list = TRUE)))),
  discharge_hm %>% mutate(group = 'vsFollow',
                          id = paste0('Disch.\n', length(add_fold_change(discharge, list = TRUE)))),
  
  
  mild2mod_hm %>% mutate(group = 'Time',
                         id = paste0('mild2mod\n', length(add_fold_change(mild2mod, list = TRUE)))),
  mod2sev_hm %>% mutate(group = 'Time',
                        id = paste0('mod2sev\n', length(add_fold_change(mod2sev, list = TRUE)))),
  sev2crit_hm %>% mutate(group = 'Time',
                         id = paste0('sev2crit\n', length(add_fold_change(sev2crit, list = TRUE)))),
  crit2recov_hm %>% mutate(group = 'Time',
                           id = paste0('crit2recov\n', length(add_fold_change(crit2recov, list = TRUE)))),
  recov2dis_hm %>% mutate(group = 'Time',
                          id = paste0('recov2dis\n', length(add_fold_change(recov2dis, list = TRUE))))
  
)

plot_pathways_hallmark(phase_pathways_hm, group = 'vsFollow')

gene_sets_interest <- c(
  'INTERFERON ALPHA RESPONSE',
  'INTERFERON GAMMA RESPONSE',
  'G2M CHECKPOINT',
  'E2F TARGETS',
  'ALLOGRAFT REJECTION',
  'HEME METABOLISM',
  'IL2 STAT5 SIGNALING'
)

all(gene_sets_interest %in% phase_pathways_hm$ID)

plot_pathways_hallmark(phase_pathways_hm, group = 'vsFollow', specific_pathways = gene_sets_interest)

plot_pathways_hallmark(phase_pathways_hm, group = 'Time')

## Plot pathway trend figures ####

# Figure 2C
pathway_interest <- c(
  'Platelet degranulation ',
  'Interferon alpha/beta signaling',
  'Platelet activation, signaling and aggregation',
  'Interleukin-1 signaling',
  'Cholesterol biosynthesis',
  'Heme biosynthesis',
  'Common Pathway of Fibrin Clot Formation',
  'Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell',
  'MHC class II antigen presentation',
  'Chemokine receptors bind chemokines',
  'Costimulation by the CD28 family'
)

plotlist <- list()
for(pathway_name in pathway_interest){
  pathway_genes <- phase_pathways %>% filter(group == 'vsFollow', description %in% pathway_name) %>% .$Genes %>% str_split(';') %>% unlist() %>% unique()
  pathway_summary <- foldchange_all_graph %>% filter(gene_name %in% pathway_genes) %>% group_by(phase, phase_short) %>% summarise(log2FoldChange = median(log2FoldChange))
  
  filt_pathways <- phase_pathways %>% filter(group == 'vsFollow', description == pathway_name) %>% mutate(
    full_id = case_when(grepl('Mild', id) ~ 'Mild',
                        grepl('Mod', id) ~ 'Moderate',
                        grepl('Severe', id) ~ 'Severe',
                        grepl('Crit', id) ~ 'Critical',
                        grepl('Recov', id) ~ 'Recovery',
                        grepl('Disch', id) ~ 'Discharge')
    
  )
  
  pathway_summary <- pathway_summary %>% mutate(
    sig_path = case_when(phase %in% filt_pathways$full_id ~ 'Yes',
                         TRUE ~ 'No')
  )
  
  pathway_summary$pathway = pathway_name
  pathway_name_trunc <- str_trunc(pathway_name, 35)
  plot <- ggplot(foldchange_all_graph %>% filter(gene_name %in% pathway_genes), aes(x = phase_short, y = log2FoldChange)) +
    geom_line(data = pathway_summary, aes(group = pathway), colour = 'black') +
    geom_point(data = pathway_summary, aes(colour = sig_path), show.legend = FALSE) +
    theme_bw() +
    rremove('ylab') +
    rremove('xlab') +
    scale_colour_manual(values = c('No' = 'black', 'Yes' = 'red'), name = 'Significant') +
    ggtitle(pathway_name_trunc) +
    geom_hline(yintercept = 0, linetype = 'dashed') +
    scale_y_continuous(expand = expansion(mult = 0.2)) +
    theme(
      axis.text.x = element_text(size = 10, colour = 'black'),
      axis.text.y = element_text(colour = 'black'),
      plot.title = element_text(size = 12, colour = 'black', face = 'bold')
    )
  
  plotlist <- append(plotlist, list(plot))
  
}

ggarrange(plotlist = plotlist, nrow = 11, ncol = 1) %>% 
  
  annotate_figure(bottom = textGrob("Phase", gp = gpar(cex = 1)),
                  left = textGrob("log2 Fold Change Relative to Controls", rot = 90))

# Figure S7
norm_cts <- counts(sig_dds, normalized=TRUE)

gs_paths <- list(infab = sigora_database %>% filter(pathway_name == 'Interferon alpha/beta signaling') %>% .$Ensembl.Gene.ID,
                 neut = sigora_database %>% filter(pathway_name == 'Neutrophil degranulation') %>% .$Ensembl.Gene.ID,
                 immunoreg = sigora_database %>% filter(pathway_name == 'Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell') %>% .$Ensembl.Gene.ID,
                 coag = sigora_database %>% filter(pathway_name == 'Platelet degranulation') %>% .$Ensembl.Gene.ID,
                 heme = sigora_database %>% filter(pathway_name == 'Heme biosynthesis') %>% .$Ensembl.Gene.ID,
                 il1sig = sigora_database %>% filter(pathway_name == 'Interleukin-1 signaling') %>% .$Ensembl.Gene.ID
)

# Run GSVA
gsva.es <- gsva(norm_cts, gs_paths)

pathways_metadata <- left_join(endotype_meta, t(gsva.es) %>% as.data.frame %>% rownames_to_column(var = 'VAR'))

plot_gsva_trends <- function(selection, metadata, title, refgroup = 'Followup', rot = 45){
  plot_pathway_data <- metadata %>% select(VAR, Phase, BQC.ID, selection)
  colnames(plot_pathway_data)[4] <- 'pathway'
  plot_pathway_data_line <- plot_pathway_data %>% group_by(Phase) %>% summarise(pathway = median(pathway)) %>% 
    mutate(group = 'selected_pathway')
  
  ggboxplot(plot_pathway_data, x = "Phase", y = "pathway", color = "Phase", 
            add = "jitter", legend = "none") +
    rotate_x_text(angle = rot)+
    geom_line(data = plot_pathway_data_line, aes(group = group))+
    stat_compare_means(label = "p.signif", method = "wilcox.test",
                       ref.group = refgroup, hide.ns = TRUE) +
    stat_summary(fun=median, geom="line", aes(group = 'a')) +
    rremove('ylab') +
    rremove('xlab') +
    ggtitle(title) +
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    scale_color_manual(values = c('orange', 'red', 'brown', 'black', 'blue', 'springgreen3', 'violet'), name = 'Phase')
}

ggarrange(
  plot_gsva_trends('coag', pathways_metadata, 'Platelet degranulation'),
  plot_gsva_trends('neut', pathways_metadata, 'Neutrophil degranulation'),
  plot_gsva_trends('immunoreg', pathways_metadata, 'Immunoregulatory interactions'),
  plot_gsva_trends('infab', pathways_metadata, 'Interferon alpha/beta signaling'),
  plot_gsva_trends('heme', pathways_metadata, 'Heme biosynthesis'),
  plot_gsva_trends('il1sig', pathways_metadata, 'Interleukin-1 signaling'),
  nrow = 2, ncol = 3) %>% 
  
  annotate_figure(bottom = textGrob("Phase", gp = gpar(cex = 1)),
                  left = textGrob("GSVA Enrichment Score", rot = 90, gp = gpar(cex = 1)))

table(phase_metadata$Phase, phase_metadata$Vital.status.at.discharge._exit)

# Enrichment of endotypes ####
load(file = 'signatures.RDS')

# Create normalized counts
sig_dds <- DESeqDataSetFromMatrix(
  countData = phase_cts,
  colData = phase_metadata,
  design = ~1)

sig_dds <- estimateSizeFactors(sig_dds)
norm_cts <- counts(sig_dds, normalized=TRUE)

# Run GSVA
gsva.es <- gsva(norm_cts, gs)

## Endotype Signatures ####

# assign top endotype for each sample

endotypes.gsva <- gsva.es[c(2,3,4,5,1),] %>% as.data.frame()

rm(output)
for(sample in colnames(endotypes.gsva)){
  df <- endotypes.gsva %>% select(all_of(sample))
  df$endotype <- rownames(df)
  colnames(df)[1] <- 'gsva'
  endotype <- df %>% arrange(desc(gsva)) %>% head(1)
  result <- data.frame(VAR = sample, top_endo = endotype[2])
  if(!exists('output')){
    output <- result
  }
  else{
    output <- rbind(output, result)
  }
}

endotype_meta <- left_join(phase_metadata, output) %>% 
  mutate(in_icu_cat = case_when(in_icu_impute == 1 ~ 'Yes',
                                TRUE ~ 'No'))

# Figure 5A
column_ha <- columnAnnotation(
  Phase = endotype_meta$Phase,
  Survival = endotype_meta$Vital.status.at.discharge._exit,
  ICU = endotype_meta$in_icu_cat,
  Endotype = factor(endotype_meta$endotype, levels = c('NPS', 'INF', 'IFN', 'ADA', 'IHD')),
  col = list(Survival = c('Deceased' = 'red', 'Alive' = 'darkgreen'),
             Phase = c('Mild' = 'orange', 'Moderate' = 'red', 'Severe' = 'brown',
                       'Critical' = 'grey50', 'Recovery' = 'blue', 'Discharge' = 'springgreen3',
                       'Followup' = 'violet'),
             ICU = c('Yes' = 'black', 'No' = 'grey'),
             Endotype = c('NPS' = 'red', 'INF' = 'purple', 'IHD' = 'orange', 'IFN' = 'green', 'ADA' = 'blue')))

Heatmap(gsva.es[c(2,3,4,5,1,6),],
        show_row_names = TRUE,
        show_column_names = FALSE,
        #cluster_columns = FALSE,
        cluster_rows = FALSE,
        column_split = factor(endotype_meta$endotype, levels = c('NPS', 'INF', 'IFN', 'ADA', 'IHD')),
        cluster_column_slices = FALSE,
        heatmap_legend_param = list(title = "GSVA enrich"),
        top_annotation = column_ha)

signature_metadata <- left_join(endotype_meta, t(gsva.es) %>% as.data.frame %>% rownames_to_column(var = 'VAR'))
signature_metadata$endotype <- factor(signature_metadata$endotype, levels = c('NPS', 'INF', 'IFN', 'ADA', 'IHD'))

endotype_matrix <- as.matrix(table(signature_metadata$endotype, signature_metadata$Phase))
endotype_matrix <- endotype_matrix[rev(rownames(endotype_matrix)),]

endotype_chisq <- chisq.test(endotype_matrix)

# Figure 5C
library(ggcorrplot)
ggcorrplot(t(endotype_chisq$residuals)[,rev(c('NPS', 'INF', 'IFN', 'ADA', 'IHD'))], method = "circle") + 
  scale_fill_gradient2(limit = c(-5,5), low = "blue", high =  "red", mid = "white", midpoint = 0, name = 'Residual') +
  theme_bw() +
  labs(x = 'Phase', y = 'Endotype', title = paste0('Chi-Squared Test: p = ', signif(endotype_chisq$p.value, digits = 3)))

signature_metadata_short <- signature_metadata %>% mutate(
  Phase = case_when(Phase == 'Mild' ~ 'm',
                    Phase == 'Moderate' ~ 'M',
                    Phase == 'Severe' ~ 'S',
                    Phase == 'Critical' ~ 'C',
                    Phase == 'Recovery' ~ 'R',
                    Phase == 'Discharge' ~ 'D',
                    Phase == 'Followup' ~ 'F')
)

# Figure 5D
signature_metadata_short$Phase <- factor(signature_metadata_short$Phase, levels = c('m', 'M', 'S', 'C', 'R', 'D', 'F'))

ggarrange(
  plot_gsva_trends('NPS', signature_metadata_short, 'NPS', refgroup = 'F', rot = 0),
  plot_gsva_trends('INF', signature_metadata_short, 'INF', refgroup = 'F', rot = 0),
  plot_gsva_trends('IFN', signature_metadata_short, 'IFN', refgroup = 'F', rot = 0),
  plot_gsva_trends('ADA', signature_metadata_short, 'ADA', refgroup = 'F', rot = 0),
  plot_gsva_trends('IHD', signature_metadata_short, 'IHD', refgroup = 'F', rot = 0),
  nrow = 1) %>% 
  
  annotate_figure(bottom = textGrob("Phase", gp = gpar(cex = 1)),
                  left = textGrob("GSVA Enrichment Score", rot = 90, gp = gpar(cex = 1)))

# Figure 5B
ggplot(signature_metadata, aes(x = Phase)) +
  geom_bar(aes(fill = endotype), position = 'fill') +
  scale_fill_manual(values = c('red', 'purple', 'green', 'blue', 'orange'), name = 'Endotype') +
  ylab('Proportion of Samples') +
  theme_bw()


# Repurposed drugs analysis ####

mild_drug <- mild %>% add_fold_change() %>% pathway_enrichment('mild', analysis = 'drug', error = 'up')
moderate_drug <- moderate %>% add_fold_change() %>% pathway_enrichment('moderate', analysis = 'drug', error = 'up')
severe_drug <- severe %>% add_fold_change() %>% pathway_enrichment('severe', analysis = 'drug', error = 'up')
critical_drug <- critical %>% add_fold_change() %>% pathway_enrichment('critical', analysis = 'drug', error = 'up')
recovery_drug <- recovery %>% add_fold_change() %>% pathway_enrichment('recovery', analysis = 'drug', error = 'up')
discharge_drug <- discharge %>% add_fold_change() %>% pathway_enrichment('discharge', analysis = 'drug', error = 'up')

phase_drugs <- rbind(
  mild_drug %>% mutate(group = 'drug',
                       id = 'Mild'),
  moderate_drug %>% mutate(group = 'drug',
                           id = 'Mod.'),
  severe_drug %>% mutate(group = 'drug',
                         id = 'Severe'),
  critical_drug %>% mutate(group = 'drug',
                           id = 'Crit.'),
  recovery_drug %>% mutate(group = 'drug',
                           id = 'Recov.'),
  discharge_drug %>% mutate(group = 'drug',
                            id = 'Disch.')
)

saveRDS(phase_drugs, file = 'ProcessedData/phase_drugs_old.RDS')

#drugs for use throughout disease
phase_drug_sig <- phase_drugs %>% filter(p.adjust < 0.01)

drug_matrix <- table(phase_drug_sig$Description, phase_drug_sig$id)
all_phase_drugs <- rownames(drug_matrix)[drug_matrix %>% rowSums() == 6]
phase_drug_sig_all <- phase_drug_sig %>% 
  filter(Description %in% all_phase_drugs)

phase <- c('Mild', 'Mod.')
phase_drug_sig_early <- phase_drug_sig %>% 
  filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))

phase <- c('Severe')
phase_drug_sig_severe <- phase_drug_sig %>% 
  filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))

phase <- c('Recov.', 'Disch.')
phase_drug_sig_recov <- phase_drug_sig %>% 
  filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))

phase <- c('Severe', 'Crit.', 'Recov.')
phase_drug_sig_icu <- phase_drug_sig %>% 
  filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))
drug_matrix_icu <- table(phase_drug_sig_icu$Description, phase_drug_sig_icu$id)
icu_phase_drugs <- rownames(drug_matrix_icu)[drug_matrix_icu %>% rowSums() == 3]
phase_drug_sig_icu <- phase_drug_sig %>% filter(Description %in% icu_phase_drugs)

phase <- c('Crit.')
phase_drug_sig_crit <- phase_drug_sig %>% 
  filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))

phase <- c('Mild', 'Mod.', 'Severe', 'Crit.')
phase_drug_sig_sick <- phase_drug_sig %>% filter(id %in% phase, !Description %in% (phase_drug_sig %>% filter(!id %in% phase) %>% .$Description))
drug_matrix_sick <- table(phase_drug_sig_sick$Description, phase_drug_sig_sick$id)
sick_phase_drugs <- rownames(drug_matrix_sick)[drug_matrix_sick %>% rowSums() == 4]
phase_drug_sig_sick <- phase_drug_sig %>% filter(Description %in% sick_phase_drugs)

phase_drug_sig_labelled <- phase_drug_sig %>% 
  mutate(category = case_when(Description %in% phase_drug_sig_early$Description ~ 'Early',
                              Description %in% phase_drug_sig_severe$Description ~ 'Severe',
                              Description %in% phase_drug_sig_crit$Description ~ 'Critical',
                              Description %in% sick_phase_drugs ~ 'Worsening',
                              Description %in% phase_drug_sig_all$Description ~ 'Throughout',
                              TRUE ~ 'Other'))

plot_pathways_hallmark(phase_drug_sig_labelled %>% filter(category != 'Other'), category = FALSE, group_name = 'drug')

organize_gene_ratio_graphs <- function(df, group_name){
  
  result <- df %>% mutate(GeneRatio = parse_ratio(GeneRatio)) %>% 
    group_by(Description) %>% 
    summarise(meanlog = mean(`-log10 p-adj`),
              meanGR = mean(GeneRatio)) %>% 
    
    arrange(desc(meanlog)) %>% head(10) %>% mutate(group = group_name)
  result$Description <- factor(result$Description, levels = c(result$Description))
  
  return(result)
}

graph_drugs <- rbind(
  organize_gene_ratio_graphs(phase_drug_sig_early, 'Initial'),
  
  organize_gene_ratio_graphs(phase_drug_sig_severe, 'Severe'),
  organize_gene_ratio_graphs(phase_drug_sig_crit, 'Critical'),
  organize_gene_ratio_graphs(phase_drug_sig_recov, 'Recovery'),
  organize_gene_ratio_graphs(phase_drug_sig_sick, 'Worsening'),
  organize_gene_ratio_graphs(phase_drug_sig_all, 'Throughout'))

graph_drugs$group <- factor(graph_drugs$group, levels = unique(graph_drugs$group))

ggplot(graph_drugs, aes(y = Description, x = meanlog, fill = meanGR)) +
  facet_wrap(~group, scales = 'free') +
  geom_col() +
  theme_bw() +
  ylab('Drug') +
  xlab('-log10 Adjusted P-value') +
  scale_fill_continuous(name = 'Gene Ratio') +
  theme(axis.text = element_text(colour = 'black'))

# Analysis comparing deceased vs survivng patients ####

# DESeq analysis
deathphase_dds <- DESeqDataSetFromMatrix(
  countData = phase_cts,
  colData = phase_metadata %>% mutate(deathphase = paste0(Vital.status.at.discharge._exit, Phase)),
  design = ~Sex.at.birth._base + batch_number + deathphase)

deathphase_dds <- DESeq(deathphase_dds, parallel = TRUE)

# Extract difference of phases using followup as a control
severe_death <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedSevere', 'AliveSevere'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
moderate_death <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedModerate', 'AliveModerate'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
critical_death <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedCritical', 'AliveCritical'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
recovery_death <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedRecovery', 'AliveRecovery'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)

severe_death_control <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedSevere', 'AliveFollowup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
severe_alive_control <- results(deathphase_dds, contrast = c('deathphase', 'AliveSevere', 'AliveFollowup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
crit_death_control <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedCritical', 'AliveFollowup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
crit_alive_control <- results(deathphase_dds, contrast = c('deathphase', 'AliveCritical', 'AliveFollowup'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)

death_sev_crit <- results(deathphase_dds, contrast = c('deathphase', 'DeceasedCritical', 'DeceasedSevere'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
alive_sev_crit <- results(deathphase_dds, contrast = c('deathphase', 'AliveCritical', 'AliveSevere'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)

# Pathway enrichment
severe_death_sigora <- severe_death %>% add_fold_change() %>% pathway_enrichment('severe')
critical_death_sigora <- critical_death %>% add_fold_change() %>% pathway_enrichment('critical')

severe_death_control_sigora <- severe_death_control %>% add_fold_change() %>% pathway_enrichment('critical')
severe_alive_control_sigora <- severe_alive_control %>% add_fold_change() %>% pathway_enrichment('critical')
crit_death_control_sigora <- crit_death_control %>% add_fold_change() %>% pathway_enrichment('critical')
crit_alive_control_sigora <- crit_alive_control %>% add_fold_change() %>% pathway_enrichment('critical')

death_sev_crit_sigora <- death_sev_crit %>% add_fold_change() %>% pathway_enrichment('critical')
alive_sev_crit_sigora <- alive_sev_crit %>% add_fold_change() %>% pathway_enrichment('critical')


death_pathways <- rbind(
  critical_death_sigora %>% mutate(group = 'death',
                                   id = paste0('Deceased vs Survived\nCritical Phase\n', length(add_fold_change(critical_death, list = TRUE)))),
  severe_death_control_sigora %>%  mutate(group = 'vsfollow',
                                          id = paste0('SevereD\n', length(add_fold_change(severe_death_control, list = TRUE)))),
  severe_alive_control_sigora %>% mutate(group = 'vsfollow',
                                         id = paste0('SevereA\n', length(add_fold_change(severe_alive_control, list = TRUE)))),
  crit_death_control_sigora %>% mutate(group = 'vsfollow',
                                       id = paste0('CriticalD\n', length(add_fold_change(crit_death_control, list = TRUE)))),
  crit_alive_control_sigora %>% mutate(group = 'vsfollow',
                                       id = paste0('CriticalA\n', length(add_fold_change(crit_alive_control, list = TRUE)))),
  death_sev_crit_sigora %>% mutate(group = 'time',
                                   id = paste0('Deceased\n', length(add_fold_change(death_sev_crit, list = TRUE)))),
  alive_sev_crit_sigora %>% mutate(group = 'time',
                                   id = paste0('Survived\n', length(add_fold_change(alive_sev_crit, list = TRUE))))
  
)

# Figure S8
plot_pathways(death_pathways, group = 'death', n = 1, name_width = 30, name_trunc = 50)

# Clinical data table comparing deceased and surviving patients at Critical phase
contingency_meta <- phase_metadata %>% filter(Phase %in% c('Critical'))

names(contingency_meta)
contingency_meta[contingency_meta == ''] <- NA

columns <- names(contingency_meta %>% select(
  Temperature..1_sample,
  Systolic.BP..1_sample:O2.saturation.at.room.air...1_sample,
  Urine.output.over.24h._sample,
  Total.WBC.count._sample,
  Neutrophils..relative.value.._sample:Creatinine._sample,
  NT.proBNP._sample,
  BNP._sample,
  Sodium.Na.._sample,
  Potassium.K.._sample,
  C.reactive.protein..CRP.._sample:ALT._sample,
  Procalcitonin..PCT.._sample,
  Troponin.T.hs..high.sensitivity.._sample,
  Troponin.I.hs..high.sensitivity.._sample,
  Troponin.T._sample,
  APTT..activated.partial.thromboplastin.time.._sample,
  International.Normalized.Ratio..INR.._sample,
  Triglycerides._sample, 
  Total.Bilirubin._sample,
  Direct.bilirubin..conjugated._sample,
  Glucose._sample,
  Venous.lactate._sample,
  D.Dimer._sample,
  Fibrinogen._sample,
  Ferritin._sample,
  sampling_day,
  SOFA_total_impute, SOFA_resp_impute:WHO_scale_impute
  
) %>% select(!BNP._sample) %>% select(!Troponin.T._sample) %>% 
  select(!NT.proBNP._sample) %>% select(!LDH._sample) %>% select(!Procalcitonin..PCT.._sample) %>% 
  select(!Troponin.I.hs..high.sensitivity.._sample) %>% select(!Triglycerides._sample) %>% 
  select(!Ferritin._sample)) 

# Comparing patients in each cluster
cond_death = c('Deceased', 'Alive')
table_death <- data.frame(matrix(nrow = 0, ncol = length(cond_death)))
colnames(table_death) <- cond_death
for(i in columns){
  print(i)
  table_death <- rbind(table_death, 
                       generate_summary(data = contingency_meta, 
                                        n = i, 
                                        group_column = 'Vital.status.at.discharge._exit',
                                        conditions = cond_death))
}

table_death <- table_death[,c(cond_death, 'pval', 'star')] %>% rownames_to_column(var = 'old_name')

# Signature generation ####

# Compare each phase to all other samples
vs_all_deseq <- function(phase){
  vs_all_metadata <- phase_metadata %>% 
    filter(Phase != 'Followup') %>% 
    mutate(this_phase = case_when(Phase %in% phase ~ 'Yes', TRUE ~ 'No'))
  
  phase_vs_all_dds <- DESeqDataSetFromMatrix(
    countData = phase_cts[,vs_all_metadata$VAR],
    colData = vs_all_metadata,
    design = ~Sex.at.birth._base + batch_number + this_phase)
  
  phase_vs_all_dds <- DESeq(phase_vs_all_dds, parallel = TRUE)
  
  phase_results <- results(phase_vs_all_dds, contrast = c('this_phase', 'Yes', 'No'), alpha = 0.05) %>% as.data.frame() %>% filter(abs(log2FoldChange) < 15)
  print(length(filter_p_fc(phase_results)))
  return(phase_results)
}

mild_vs_all <- vs_all_deseq('Mild')
moderate_vs_all <- vs_all_deseq('Moderate')
severe_vs_all <- vs_all_deseq('Severe')
critical_vs_all <- vs_all_deseq('Critical')
recovery_vs_all <- vs_all_deseq('Recovery')
discharge_vs_all <- vs_all_deseq('Discharge')

# sigora
mild_all_sigora <- mild_vs_all %>% add_fold_change() %>% pathway_enrichment('mild')
moderate_all_sigora <- moderate_vs_all %>% add_fold_change() %>% pathway_enrichment('moderate')
severe_all_sigora <- severe_vs_all %>% add_fold_change() %>% pathway_enrichment('severe')
critical_all_sigora <- critical_vs_all %>% add_fold_change() %>% pathway_enrichment('critical')
recovery_all_sigora <- recovery_vs_all %>% add_fold_change() %>% pathway_enrichment('recovery')
discharge_all_sigora <- discharge_vs_all %>% add_fold_change() %>% pathway_enrichment('discharge')

# combine mildmod = initial, severe/crit = peak, recov/dis = convalesce
initial_vs_all <- vs_all_deseq(c('Mild', 'Moderate'))
peak_vs_all <- vs_all_deseq(c('Severe','Critical'))
conv_vs_all <- vs_all_deseq(c('Recovery', 'Discharge'))

initial_vs_all_sigora <- initial_vs_all %>% add_fold_change() %>% pathway_enrichment('initial')
peak_vs_all_sigora <- peak_vs_all %>% add_fold_change() %>% pathway_enrichment('peak')
conv_vs_all_sigora <- conv_vs_all %>% add_fold_change() %>% pathway_enrichment('conv')

phase_vs_all_pathways <- rbind(
  mild_all_sigora %>% mutate(group = 'vsAll',
                             id = paste0('Mild\n', length(add_fold_change(mild_vs_all, list = TRUE)))),
  moderate_all_sigora %>% mutate(group = 'vsAll',
                                 id = paste0('Mod.\n', length(add_fold_change(moderate_vs_all, list = TRUE)))),
  severe_all_sigora %>% mutate(group = 'vsAll',
                               id = paste0('Severe\n', length(add_fold_change(severe_vs_all, list = TRUE)))),
  critical_all_sigora %>% mutate(group = 'vsAll',
                                 id = paste0('Crit.\n', length(add_fold_change(critical_vs_all, list = TRUE)))),
  recovery_all_sigora %>% mutate(group = 'vsAll',
                                 id = paste0('Recov.\n', length(add_fold_change(recovery_vs_all, list = TRUE)))),
  discharge_all_sigora %>% mutate(group = 'vsAll',
                                  id = paste0('Disch.\n', length(add_fold_change(discharge_vs_all, list = TRUE)))),
  
  initial_vs_all_sigora %>% mutate(group = 'vsAll_grouped',
                                   id = paste0('Initial\n', length(add_fold_change(initial_vs_all, list = TRUE)))),
  peak_vs_all_sigora %>% mutate(group = 'vsAll_grouped',
                                id = paste0('Peak\n', length(add_fold_change(peak_vs_all, list = TRUE)))),
  conv_vs_all_sigora %>% mutate(group = 'vsAll_grouped',
                                id = paste0('Conv.\n', length(add_fold_change(conv_vs_all, list = TRUE))))
)

plot_pathways(phase_vs_all_pathways, group = 'vsAll', n = 2)
ggsave('Figures_longitudinal/Fig20_vs_all_pathways.png', height = 35, width = 35, units = 'cm')

plot_pathways(phase_vs_all_pathways, group = 'vsAll_grouped', n = 2)
ggsave('Figures_longitudinal/Fig21_vs_all_grouped_pathways.png', height = 15, width = 30, units = 'cm')

## Create signatures for each stage ####

initial_sig <- initial_vs_all %>% add_fold_change() %>% arrange(desc(FoldChange)) %>% filter(padj < 0.05, FoldChange >= 1.5) %>% head(50) #47
peak_sig <- peak_vs_all %>% add_fold_change() %>% arrange(desc(FoldChange)) %>% filter(padj < 0.05, FoldChange >= 1.5) %>% head(50) #1415
conv_sig <- conv_vs_all %>% add_fold_change() %>% arrange(desc(FoldChange)) %>% filter(padj < 0.05, FoldChange >= 1.5) %>% head(50)  #313

# Fold changes for these genes in each cluster
initial_sig_fc <- data.frame('ensg_id' = rownames(initial_sig),
                             'initial_fc' = initial_vs_all[rownames(initial_sig),] %>% .$log2FoldChange,
                             'initial_p' = initial_vs_all[rownames(initial_sig),] %>% .$padj,
                             'peak_fc' = peak_vs_all[rownames(initial_sig),] %>% .$log2FoldChange,
                             'peak_p' = peak_vs_all[rownames(initial_sig),] %>% .$padj,
                             'conv_fc' = conv_vs_all[rownames(initial_sig),] %>% .$log2FoldChange,
                             'conv_p' = conv_vs_all[rownames(initial_sig),] %>% .$padj,
                             group = 'initial')

peak_sig_fc <- data.frame('ensg_id' = rownames(peak_sig),
                          'initial_fc' = initial_vs_all[rownames(peak_sig),] %>% .$log2FoldChange,
                          'initial_p' = initial_vs_all[rownames(peak_sig),] %>% .$padj,
                          'peak_fc' = peak_vs_all[rownames(peak_sig),] %>% .$log2FoldChange,
                          'peak_p' = peak_vs_all[rownames(peak_sig),] %>% .$padj,
                          'conv_fc' = conv_vs_all[rownames(peak_sig),] %>% .$log2FoldChange,
                          'conv_p' = conv_vs_all[rownames(peak_sig),] %>% .$padj,
                          group = 'peak')

conv_sig_fc <- data.frame('ensg_id' = rownames(conv_sig),
                          'initial_fc' = initial_vs_all[rownames(conv_sig),] %>% .$log2FoldChange,
                          'initial_p' = initial_vs_all[rownames(conv_sig),] %>% .$padj,
                          'peak_fc' = peak_vs_all[rownames(conv_sig),] %>% .$log2FoldChange,
                          'peak_p' = peak_vs_all[rownames(conv_sig),] %>% .$padj,
                          'conv_fc' = conv_vs_all[rownames(conv_sig),] %>% .$log2FoldChange,
                          'conv_p' = conv_vs_all[rownames(conv_sig),] %>% .$padj,
                          group = 'conv')

signatures <- rbind(initial_sig_fc, 
                    peak_sig_fc, conv_sig_fc)
signatures <- left_join(signatures, final_mapping)

signature_sets <- list(initial = rownames(initial_sig),
                       peak = rownames(peak_sig),
                       conv = rownames(conv_sig))

cluster_data <- phase_metadata %>% filter(Phase != 'Followup') %>% 
  mutate(Phase_grouped = case_when(Phase %in% c('Mild', 'Moderate') ~ 'Initial',
                                   Phase %in% c('Severe', 'Critical') ~ 'Peak',
                                   Phase %in% c('Recovery', 'Discharge') ~ 'Convalescence')) 

# Create normalized counts
cluster_dds <- DESeqDataSetFromMatrix(
  countData = phase_cts[,cluster_data$VAR],
  colData = cluster_data,
  design = ~1)

cluster_vst <- assay(vst(cluster_dds))

# Run GSVA
gsva.es <- gsva(cluster_vst, signature_sets) %>% as.data.frame()

rm(output)
for(sample in colnames(gsva.es)){
  df <- gsva.es %>% select(all_of(sample))
  df$endotype <- rownames(df)
  colnames(df)[1] <- 'gsva'
  endotype <- df %>% arrange(desc(gsva)) %>% head(1)
  result <- data.frame(VAR = sample, top_endo = endotype[2])
  if(!exists('output')){
    output <- result
  }
  else{
    output <- rbind(output, result)
  }
}

cluster_gsva <- left_join(cluster_data, output) 

column_ha <- columnAnnotation(
  Stage = cluster_gsva$Phase_grouped,
  Stage_assigned = cluster_gsva$endotype,
  col = list(
    Stage = c('Initial' = 'orange', 'Peak' = 'brown', 'Convalescence' = 'darkgreen'),
    Stage_assigned = c('initial' = 'orange', 'peak' = 'brown', 'conv' = 'darkgreen')))

Heatmap(as.matrix(gsva.es),
        show_row_names = TRUE,
        show_column_names = FALSE,
        cluster_rows = FALSE,
        column_split = cluster_gsva$Phase_grouped,
        heatmap_legend_param = list(title = "GSVA enrich"),
        top_annotation = column_ha)

table(cluster_gsva$endotype, cluster_gsva$Phase_grouped)

## LASSO to reduce gene set size ####
library(glmnet)

testing_data <- cluster_vst[signatures$ensg_id,cluster_data$VAR] %>% 
  t() %>% as.data.frame() %>% 
  rownames_to_column(var = 'VAR')#147 genes (50, 47, 50), with 2 duplicates
testing_data <- left_join(testing_data, cluster_data %>% select(VAR, Phase_grouped)) %>% 
  column_to_rownames(var = 'VAR') %>% select(!ends_with('.1'))

x <- model.matrix(Phase_grouped~., testing_data)[,-1]

# Note alpha=1 for lasso only and can blend with ridge penalty down to
# alpha=0 ridge only.

#perform k-fold cross-validation to find optimal lambda value
cv_model <- cv.glmnet(x, y=as.factor(testing_data$Phase_grouped), alpha=1, family="multinomial", nfolds = 10)

#find optimal lambda value that minimizes test MSE
best_lambda <- cv_model$lambda.min
best_lambda
plot(cv_model) 

# find best model
best_model <- glmnet(x, y=as.factor(testing_data$Phase_grouped), alpha=1, family="multinomial", lambda = best_lambda)
coefficients <- coef(best_model)

y_predicted <- predict(best_model, s = best_lambda, newx = x, type = 'class')

Heatmap(as.data.frame(y_predicted))

predictions <- data.frame(VAR = rownames(x), predicted = y_predicted)

initial_condensed_sig <- coefficients$Initial %>% as.matrix() %>% as.data.frame() %>% rownames_to_column(var = 'ensg_id') %>% filter(s0 != 0, ensg_id != '')
peak_condensed_sig <- coefficients$Peak %>% as.matrix() %>% as.data.frame() %>% rownames_to_column(var = 'ensg_id') %>% filter(s0 != 0, ensg_id != '')
conv_condensed_sig <- coefficients$Convalesce %>% as.matrix() %>% as.data.frame() %>% rownames_to_column(var = 'ensg_id') %>% filter(s0 != 0, ensg_id != '')

condensed_sig_genes <- c(initial_condensed_sig$ensg_id,
                         peak_condensed_sig$ensg_id,conv_condensed_sig$ensg_id) %>% unique()

condensed_sig <- list(initial = rownames(initial_sig)[rownames(initial_sig) %in% condensed_sig_genes],
                      peak = rownames(peak_sig)[rownames(peak_sig) %in% condensed_sig_genes],
                      conv = rownames(conv_sig)[rownames(conv_sig) %in% condensed_sig_genes])

condensed_sig <- list(initial = condensed_sig[[1]],
                      peak = condensed_sig[[2]],
                      conv = condensed_sig[[3]][condensed_sig[[3]] != 'ENSG00000152672']) #appears in both initial and conv

signatures <- signatures %>% mutate(
  condensed = case_when(ensg_id %in% condensed_sig[[1]] ~ 'Initial',
                        ensg_id %in% condensed_sig[[2]] ~ 'Peak',
                        ensg_id %in% condensed_sig[[3]] ~ 'Convalesce')
)

# Run GSVA
gsva.es <- gsva(cluster_vst, condensed_sig) %>% as.data.frame()

rm(output)
for(sample in colnames(gsva.es)){
  df <- gsva.es %>% select(all_of(sample))
  df$endotype <- rownames(df)
  colnames(df)[1] <- 'gsva'
  endotype <- df %>% arrange(desc(gsva)) %>% head(1)
  result <- data.frame(VAR = sample, top_endo = endotype[2])
  if(!exists('output')){
    output <- result
  }
  else{
    output <- rbind(output, result)
  }
}

cluster_gsva <- left_join(cluster_data, output) %>% left_join(predictions)

column_ha <- columnAnnotation(
  Stage = cluster_gsva$Phase_grouped,
  Stage_assigned = cluster_gsva$endotype,
  col = list(
    Stage = c('Initial' = 'orange', 'Peak' = 'brown', 'Convalescence' = 'darkgreen'),
    Stage_assigned = c('initial' = 'orange', 'peak' = 'brown', 'conv' = 'darkgreen'),
    Stage_predict = c('Initial' = 'orange', 'Peak' = 'brown', 'Convalescence' = 'darkgreen')))

Heatmap(as.matrix(gsva.es),
        show_row_names = TRUE,
        show_column_names = FALSE,
        cluster_rows = FALSE,
        column_split = cluster_gsva$Phase_grouped,
        heatmap_legend_param = list(title = "GSVA enrich"),
        top_annotation = column_ha)

table(cluster_gsva$X1, cluster_gsva$Phase_grouped)

# and the specific vst genes
vst_genes <- cluster_vst[condensed_sig_genes,]

vst_genes <- vst_genes %>% as.data.frame() %>% rownames_to_column(var = 'ensg_id') %>% left_join(final_map_condense) %>% 
  mutate(gene_name = case_when(is.na(gene_name) ~ ensg_id,
                               TRUE ~ gene_name)) %>% 
  column_to_rownames(var = 'gene_name') %>% select(!c(ensg_id, entrez_id))

# add labels to the gene signatures
label_sig_genes <- data.frame(ensg_id = condensed_sig_genes) %>% left_join(final_map_condense) %>% 
  mutate(gene_name = case_when(is.na(gene_name) ~ ensg_id,
                               TRUE ~ gene_name),
         signature = case_when(ensg_id %in% condensed_sig$initial ~ 'Initial',
                               ensg_id %in% condensed_sig$peak ~ 'Peak',
                               ensg_id %in% condensed_sig$conv ~ 'Convalescence')) %>% 
  column_to_rownames(var = 'gene_name') %>% select(!c(ensg_id, entrez_id))

row_ha <- rowAnnotation(S = label_sig_genes$signature,
                        col = list(S = c('Initial' = 'orange', 'Peak' = 'brown', 'Convalescence' = 'darkgreen')))

Heatmap(as.matrix(vst_genes %>% t() %>% scale() %>% t()),
        show_row_names = TRUE,
        show_column_names = FALSE,
        column_split = cluster_gsva$endotype,
        row_split = label_sig_genes$signature,
        heatmap_legend_param = list(title = "Scaled VST"),
        top_annotation = column_ha,
        left_annotation = row_ha,
        row_names_gp = grid::gpar(fontsize = 8))

## Validate on the Toronto dataset ####
# to generate Figure S9
toronto_meta <- read_csv('Toronto_metadata.csv') %>% as.data.frame() %>% 
  filter(time_point != 'Healthy') %>% 
  mutate(SOFA_collect = case_when(time_point == 'T1' & T1 == 1 ~ sofaD1,
                                  time_point == 'T1' & T1 == 0 ~ sofaD0,
                                  time_point == 'T1' & T1 %in% c(2,3) ~ sofaD2,
                                  time_point == 'T2' & T2 %in% c(6,7) ~ sofaD7,
                                  time_point == 'T2' & T2 == 8 ~ sofaD8,
                                  time_point == 'T2' & T2 == 10 ~ sofaD10)) %>% 
  mutate(SOFA_collect = case_when(is.na(SOFA_collect)  ~ sofaD7,
                                  TRUE ~ SOFA_collect))

toronto_cts <- read_csv('../Toronto2/RawData/combined_counts.csv') %>% 
  filter(grepl('ENSG', ensembl_gene_id)) %>% 
  column_to_rownames(var = 'ensembl_gene_id') %>% 
  as.matrix()

toronto_dds <- DESeqDataSetFromMatrix(
  countData = toronto_cts[,toronto_meta$sample_id],
  colData = toronto_meta,
  design = ~1)

toronto_vst <- assay(vst(toronto_dds))

gsva.es.toronto <- gsva(toronto_vst, condensed_sig[c(2,3)]) %>% as.data.frame()

rm(output)
for(sample in colnames(gsva.es.toronto)){
  df <- gsva.es.toronto %>% select(all_of(sample))
  df$endotype <- rownames(df)
  colnames(df)[1] <- 'gsva'
  endotype <- df %>% arrange(desc(gsva)) %>% head(1)
  result <- data.frame(sample_id = sample, top_endo = endotype[2])
  if(!exists('output')){
    output <- result
  }
  else{
    output <- rbind(output, result)
  }
}

toronto_gsva <- left_join(toronto_meta, output) %>% 
  mutate(timepoint_label = case_when(time_point == 'T1' ~ 'D1',
                                     time_point == 'T2' ~ 'D7'))

# use the glm model
missing_ensg <- signatures$ensg_id[!rownames(filtered_cts) %in% rownames(toronto_vst)]
test <- matrix(nrow = 2, ncol = ncol(toronto_vst))
colnames(test) <- colnames(toronto_vst)
rownames(test) <- missing_ensg
test[is.na(test)] <- 1

toronto_vst_full <- toronto_vst %>% rbind(toronto_vst, test)

testing_data_toronto <- toronto_vst_full[unique(signatures$ensg_id),] %>% 
  t() %>% as.data.frame() #%>% select(!ends_with('.1'))
testing_data_toronto$Phase_grouped <- rep('Initial', 84)
testing_data_toronto <- testing_data_toronto[,colnames(testing_data)]


testing_data_toronto <- model.matrix(Phase_grouped~., testing_data_toronto)[,-1]
toronto_predicted <- predict(best_model, s = best_lambda, newx = testing_data_toronto, type = 'class')

toronto_predicted <- data.frame(sample_id = rownames(testing_data_toronto), prediction = toronto_predicted)
toronto_gsva <- left_join(toronto_gsva, toronto_predicted)

column_ha <- columnAnnotation(
  Timepoint = toronto_gsva$timepoint_label,
  Mortality = toronto_gsva$mortality_label,
  COVID = toronto_gsva$covid,
  SOFA = toronto_gsva$SOFA_collect,
  Stage_assigned = toronto_gsva$endotype,
  col = list(
    Mortality = c('Deceased' = 'red', 'Survived' = 'green'),
    Timepoint = c('D1' = 'lightblue', 'D7' = 'darkblue'),
    COVID = c('Positive' = 'orange', 'Negative' = 'purple'),
    Stage_assigned = c('initial' = 'orange', 'peak' = 'brown', 'conv' = 'darkgreen')))

Heatmap(as.matrix(gsva.es.toronto),
        show_row_names = TRUE,
        show_column_names = FALSE,
        cluster_rows = FALSE,
        column_split = toronto_gsva$endotype,
        heatmap_legend_param = list(title = "GSVA enrich"),
        top_annotation = column_ha)

table(toronto_gsva$time_point, toronto_gsva$endotype, toronto_gsva$mortality)

lived_pval <- toronto_gsva %>% filter(mortality == 'Lived') %>% 
  select(endotype, timepoint_label) %>% table() %>% 
  chisq.test() %>% .$p.value %>% round(3)

died_pval <- toronto_gsva %>% filter(mortality == 'Died') %>% 
  select(endotype, timepoint_label) %>% table() %>% 
  fisher.test() %>% .$p.value %>% round(3)

pvals <- data.frame(
  mortality_label = c('Deceased', 'Survived'),
  pvalues = paste0('P = ', c(died_pval, lived_pval)))

ggplot(toronto_gsva, aes(x = timepoint_label)) +
  facet_wrap(~mortality_label) +
  geom_bar(aes(fill = endotype), position = 'fill') +
  theme_bw() +
  scale_fill_manual(values = c('darkgreen', 'brown'), name = 'Stage') +
  ylab('Proportion of Patients') +
  xlab('Time Point') +
  geom_text(data = pvals,
            aes(1.5, 1.05, 
                label = pvalues),
            hjust = 0.5)
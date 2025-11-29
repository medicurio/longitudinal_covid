# USEFUL FUNCTIONS

library(tidyverse)
library(ggrepel)
library(ComplexHeatmap)
library(DOSE)
library(ggpubr)
load('annotated_mapping.rds')

# Volcano Plot Function ---------------------------------------------------

volcano2 <- function(res, # dataframe of DESeq2 results
                     p_cutoff = 0.05, # adjusted pvalue cutoff, default <0.05
                     fc_cutoff = 1.5, # absolute fold change, default abs >1.5
                     n = 5, # number of top up and downregulated genes to label
                     title = NULL, # title of plot
                     absolute = FALSE, # make x-axis absolute fold change instead of log2fold change
                     xaxis = FALSE, yaxis = FALSE, # limits of x and y-axis
                     
                     list = c(), # list of genes to colour differently (e.g. list of overlapping genes)
                     basecolour = 'pink', listcolour = 'red', # colour of points for genes in list and not in list
                     list_label = 'Shared', # what to call list genes (e.g. Shared, Persistent, Unique, etc.)
                     
                     label = 'auto', # label the top 5 up/down DE genes (auto), top 5 up/down in list (list), or all in list (manual)
                     alpha = 0.5, # transparency of points
                     pad = 1.4 # padding of labels (adjust this if labels overlap)
                     ){
  
  # Annotate gene names to ensg ids
  mapping <- column_to_rownames(final_map_condense, var = 'ensg_id')
  res <- merge(res, mapping, by = 0, all.x = TRUE)
  res <- res %>% transmute(ensg_id = Row.names,
                           gene_name = case_when(is.na(gene_name) ~ Row.names,
                                                 !is.na(gene_name) ~ gene_name), #for non-annotated genes
                           entrez_id,
                           baseMean,
                           log2FoldChange,
                           padj,
                           significant = case_when(padj < p_cutoff & abs(log2FoldChange) > log2(fc_cutoff) ~ 'SIG',
                                                   TRUE ~ 'NS'),
                           in_list = case_when(ensg_id %in% list ~ 'YES'),
                           neglogp = -log10(padj))
  
  # Identify top up and down regulated genes
  updf <- res %>% filter(padj < p_cutoff, log2FoldChange >= log2(fc_cutoff))
  up <- updf %>% dim() %>% .[1]
  
  downdf <- res %>% filter(padj < p_cutoff, log2FoldChange <= log2(1/fc_cutoff))
  down <- downdf %>% dim() %>% .[1]
  
  # Label either the top 5 up/down genes, or top 5 up/down genes of genes in the list, or all in list
  if(label == 'auto'){
    upgenes <- updf %>% 
      arrange(desc(log2FoldChange^2 * log10(padj)^2)) %>% 
      filter(log2FoldChange < xaxis[2], !grepl('ENSG', gene_name)) %>% 
      head(n) %>% dplyr::select(gene_name) %>% unlist() # Label 5
    downgenes <- downdf %>% 
      arrange(desc(log2FoldChange^2 * log10(padj)^2)) %>% 
      filter(log2FoldChange > xaxis[1], !grepl('ENSG', gene_name)) %>% 
      head(n) %>% dplyr::select(gene_name) %>% unlist() # Label 5
    res <- res %>% mutate(label = case_when(gene_name %in% c(upgenes, downgenes) ~ gene_name))
    } 
  if(label == 'list'){
    upgenes <- updf %>% filter(in_list == 'YES') %>% arrange(desc(log2FoldChange^2 + log10(padj)^2)) %>% head(n) %>% dplyr::select(gene_name) %>% unlist() # Label 5
    downgenes <- downdf %>% filter(in_list == 'YES') %>% arrange(desc(log2FoldChange^2 + log10(padj)^2)) %>% head(n) %>% dplyr::select(gene_name) %>% unlist() # Label 5
    res <- res %>% mutate(label = case_when(gene_name %in% c(upgenes, downgenes) ~ gene_name))
    }
  if(label == 'manual'){
    res <- res %>% mutate(label = case_when((padj < p_cutoff & abs(log2FoldChange) > log2(fc_cutoff) & ensg_id %in% list) ~ gene_name)) 
    }

  total <- res %>% as.data.frame %>% rownames() %>% length() # total number of DE genes
  
  # Create the plot
  p <- ggplot(res, aes(x = log2FoldChange, y = neglogp)) +
    geom_point(aes(colour = significant), alpha = alpha, show.legend = FALSE, size = 1) +
    geom_point(data = res %>% filter(in_list == 'YES'), aes(x = log2FoldChange, y = neglogp), size = 1, colour = listcolour, alpha = alpha) +
    geom_hline(yintercept = -log10(p_cutoff), linetype="dashed", colour = 'gray20') +
    geom_vline(xintercept = c(log2(fc_cutoff), -log2(fc_cutoff)), linetype="dashed", colour = 'gray20') +
    scale_color_manual(values = c('lightgrey',basecolour)) +
    ylab(expression(bold(-log['10']~P[adj]))) +
    theme_bw() +
    theme(axis.text = element_text(  
      colour="black",
      size=11),
      axis.title = element_text(size = 13, face = 'bold', colour = "black"),
      plot.title = element_text(face = 'bold', size = 16),
      plot.subtitle = element_text(size = 14),
      plot.background = element_blank())+
    {if(class(yaxis) != 'logical') ylim(yaxis)} +
    {if(class(xaxis) != 'logical') xlim(xaxis)} +
    geom_text_repel(aes(label = label),
                    segment.color = 'darkgrey',
                    max.overlaps = Inf,
                    fontface = 'bold',
                    box.padding = pad) +
    {if(length(list) == 0) labs(title = title, subtitle = paste0("Up: ", up, ", Down: ", down))} + # if no list given
    {if(length(list) > 0) labs(title = title, subtitle = paste0("Up: ", up, ", Down: ", down, ", ", list_label, ": ", length(list)))} # if list given
  
  # For plotting with absolute fold change, not log2fold change
  if(absolute){
    p +
      xlab('Fold Change') +
      theme(axis.text.x = element_text(vjust = 0, size = 11))+
      {if(between(max(abs(xaxis)), 0, 6)) #up to 2^4
        scale_x_continuous(breaks=c(-6, -4, -2, 0, 2, 4, 6),
                           labels=c(-32, -16, -4, 1, 4, 16, 32), 
                           limits = xaxis)} +
      {if(between(max(abs(xaxis)), 6.001, log2(100))) #up to 2^6.64
        scale_x_continuous(breaks=c(-log2(100), -log2(10), 0, log2(10), log2(100)),
                           labels=c(expression(-10^2), expression(-10^1), 1, expression(10^1), expression(10^2)), 
                           limits = xaxis)} +
      {if(between(max(abs(xaxis)), log2(100), log2(1000))) #up to 2^9.97
        scale_x_continuous(breaks=c(-log2(1000), -log2(100), -log2(10), 0, log2(10), log2(100), log2(1000)),
                           labels=c(expression(-10^3), expression(-10^2), expression(-10^1), 1, expression(10^1), expression(10^2), expression(10^3)),
                           limits = xaxis)} +
      {if(between(max(abs(xaxis)), log2(1000), log2(10000))) #up to 2^13.29
        scale_x_continuous(breaks=c(-log2(10000), -log2(1000), -log2(100), -log2(10), 0, log2(10), log2(100), log2(1000), log2(10000)), 
                           labels=c(expression(-10^4), expression(-10^3), expression(-10^2), expression(-10^1), 1, expression(10^1), expression(10^2), expression(10^3), expression(10^4)), 
                           limits = xaxis)} +
      {if(between(max(abs(xaxis)), log2(10000), log2(100000))) #up to 2^16.61
        scale_x_continuous(breaks=c(-log2(10^5), -log2(10^3), -log2(10), 0, log2(10), log2(10^3), log2(10^5)), 
                           labels=c(expression(-10^5), expression(-10^3), expression(-10^1), 1, expression(10^1), expression(10^3), expression(10^5)), 
                           limits = xaxis)}
  } else{
    p # return plot
  }
}


# Pathway Enrichment Functions --------------------------------------------

# Load dependencies
library(sigora)
library(msigdbr)
library(ReactomePA)
library(clusterProfiler)

## Filtering for significant genes -----------------------------------------

filter_p_fc <- function(dataframe, p = 0.05, fc = 1.5, rownames = TRUE){
  filtered <- dataframe %>% filter(padj < p, abs(log2FoldChange) > log2(1.5))
  if(rownames){
    filtered_names <- rownames(filtered)
    return(filtered_names)
  } else {
    return(filtered)
  }
  
}

## Adding absolute fold change -----------------------------------------

# add a fold change column to DESeq output, and select only padj < 0.05 with absFC threshold (e.g. 1.5)
# can also output a list of genes that pass these thresholds (set list to TRUE)
add_fold_change <- function(dataframe, threshold = 1.5, pcutoff = 0.05, list = FALSE){
  df <- dataframe %>% filter(padj < pcutoff)
  fc <- c()
  for(i in df$log2FoldChange){
    if(2^(as.numeric(i)) < 1){
      fc <- c(fc, -1/(2^(as.numeric(i))))
    }
    else{
      fc <- c(fc, 2^(as.numeric(i)))
    }
  }
  df$FoldChange <- fc #add fold change column
  df <- dplyr::filter(df, FoldChange >= threshold | FoldChange <= -threshold) #filter fold change based on threshold
  if(!list){
    return(df)
  } else {
    return(rownames(df))
  }
  
}

## Creating pathway hierarchy -----------------------------------------

reactome_db <- read.table('ReactomePathwaysRelation.txt', sep = '\t')
reactome_names <- read_csv('ReactomeNames.csv')

HSA_react <- reactome_db %>% filter(grepl('HSA', V1))
names(HSA_react) <- c('Parent', 'Child')

path_steps_local <- function(pathway_id) { 
  if (filter(HSA_react, Child == pathway_id)[1] %>% as.character != "character(0)") { # Looks for the top pathway
    order <- c()
    level <- pathway_id
    while (level != "character(0)") {
      hsa_id <- filter(HSA_react, Child == level)[1] %>% as.character
      path_name <- filter(reactome_names, hsa_id == level)[2] %>% as.character
      order <- c(order, path_name)
      level <- hsa_id
    }
    order <- rev(order)
    order <- paste(order, collapse="; ")
    return(list(path_name, order)) #returns the top pathway name as well as the hierarchy of pathways (arranged from highest to lowest)
  }
  
  if(pathway_id == 'R-HSA-194840'){
    path_name <- 'Signal Transduction'
    order <- c('Signal Transduction; Signaling by Rho GTPases, Miro GTPases and RHOBTB3; Signaling by Rho GTPases; RHO GTPase cycle')
    return(list(path_name, order))
    
  } else {  # If already a top pathway, just return top pathway info
    path_name <- filter(reactome_names, hsa_id == pathway_id)[2] %>% as.character
    return(list(path_name, path_name))
  }
}

## Enrichment Function (slower) -----------------------------------------

# Performs pathway enrichment from a dataframe containing DE genes
# Output is a table of all the enriched pathways, tagged as either up or down
# As well as a file labelled sigora_"filename"_all.txt
# hallmark is from the msigdbr database
# drug is from dsigdb database

hallmark <- read_csv('hallmark_pathways.csv')
load('dSigDB.rds') # Cleaned drug database from dSigDB https://maayanlab.cloud/datasets2tools/landing/tool/DSigDB
data('reaH')
data('idmap')
sigora_database <- read_csv('sigora_database.csv')

### From DE genes -----------------------------------------
pathway_enrichment <- function(dataframe, filename, analysis = 'sigora', list = FALSE, error = 'none',
                               drugs_databases = 'all'){
  # dataframe: a dataframe of DE genes generated from using the "results" function, already filtered for absFC > 1.5 (or any other threshold)
  # filename: a string to name annotated files
  # analysis: default sigora (Reactome), can also be reactomePA (Reactome), hallmark (mSigDB), or drug (dSigDB)
  # error: sometimes if there are not enough DE genes in either up or down an error is thrown by SIGORA:
  # Error in aggregate.data.frame(as.data.frame(x), ...) : no rows to aggregate
  # This stops the function. Thus you will need to run the up and down separately, 
  # as if there is an error in "up" then the "down" part does not get run
  # so set error to "up" or "down" to run separately, default is "none"
  # drug database set to all, but can be D1/2/3/4
  
  dataframe <- dataframe %>% filter(padj < 0.05)
  
  if(analysis == 'sigora'){
    # Run SIGORA
    up <- dplyr::filter(dataframe, FoldChange > 0)
    down <- dplyr::filter(dataframe, FoldChange < 0)
    # not all DE genes are in the Reactome database. get amounts to later calculate gene ratio
    up_total <- up[rownames(up) %in% sigora_database$Ensembl.Gene.ID,] %>% nrow()
    down_total <- down[rownames(down) %in% sigora_database$Ensembl.Gene.ID,] %>% nrow()
    
    print(paste0('up: ', length(row.names(up)), ', down: ', length(row.names(down)))) # Print how many DE genes
    
    # Run SIGORA locally
    if(error == 'up' | error == 'none'){
      up_data <- sigora(reaH, 4, markers = TRUE, queryList = row.names(up))
      up_results <- up_data$summary_results %>% filter(Bonferroni <= 0.001)
      if(length(row.names(up_results) > 0)){
        up_results$id=filename
        up_results$direction='Up'
        up_results$Genes <- NA
        up_results$NumGenes <- NA
        for(pathid in up_results$pathwy.id){
          geneid <- up_data$detailed_results %>% as.data.frame() %>% filter(pathway == pathid)
          unique_entrez <- c(geneid$gene1, geneid$gene2)[!duplicated(c(geneid$gene1, geneid$gene2))]
          unique_genes <- final_map_condense %>% filter(entrez_id %in% unique_entrez)
          up_results$Genes[which(up_results$pathwy.id == pathid)] <- paste(unique_genes$gene_name, collapse = ';')
          up_results$NumGenes[which(up_results$pathwy.id == pathid)] <- length(unique_genes$gene_name)
        }
        up_results <- up_results %>% mutate(
          DEgenesReactome = up_total, 
          GeneRatio = NumGenes/DEgenesReactome) # ratio of k to total number of investigated DE genes
      }
    }
    
    if(error == 'down' | error == 'none'){
      down_data <- sigora(reaH, 4, markers = TRUE, queryList = row.names(down))
      down_results <- down_data$summary_results %>% filter(Bonferroni <= 0.001)
      if(length(row.names(down_results) > 0)){
        down_results$id=filename
        down_results$direction='Down'
        down_results$Genes <- NA
        down_results$NumGenes <- NA
        for(pathid in down_results$pathwy.id){
          geneid <- down_data$detailed_results %>% as.data.frame() %>% filter(pathway == pathid)
          unique_entrez <- c(geneid$gene1, geneid$gene2)[!duplicated(c(geneid$gene1, geneid$gene2))]
          unique_genes <- final_map_condense %>% filter(entrez_id %in% unique_entrez)
          down_results$Genes[which(down_results$pathwy.id == pathid)] <- paste(unique_genes$gene_name, collapse = ';')
          down_results$NumGenes[which(down_results$pathwy.id == pathid)] <- length(unique_genes$gene_name)
        }
        down_results <- down_results %>% mutate(
          DEgenesReactome = down_total, 
          GeneRatio = NumGenes/DEgenesReactome) # ratio of k to total number of investigated DE genes
      }
    }
    
    if(error == 'none'){
      total <- rbind(up_results, down_results)
    }
    
    if(error == 'down'){
      total <- down_results
    }
    if(error == 'up'){
      total <- up_results
    }
    total$`-log10 p-adj`=(-log((total$Bonferroni+1E-300), 10))
    
    # Annotate the "top" pathways
    total[, c("Top Pathway Name", 'Hierarchy')] <- NA # Generates two new columns to fill
    for (i in c(1:length(row.names(total)))) {
      total[i , c("Top Pathway Name", 'Hierarchy')] <- path_steps_local(total[i,1]) #Fills in column per row based on the first column (pathway id)
      print(i)
    }
    
    # Save as a table
    write.table(total, paste0('sigora_pathways_',filename,'.csv'), sep = ',', row.names=FALSE)
  }
  
  if(analysis == 'reactomePA'){
    mapping <- final_map_condense %>% column_to_rownames(var = 'ensg_id')
    dataframe <- merge(dataframe, mapping, by = 0, all.x = TRUE)
    
    up <- dplyr::filter(dataframe, FoldChange > 0)
    down <- dplyr::filter(dataframe, FoldChange < 0)
    print(paste0('up: ', length(row.names(up)), ', down: ', length(row.names(down)))) # Print how many DE genes
    
    up <- enrichPathway(up$entrez_id, readable = TRUE) %>% as.data.frame()
    if(length(row.names(up) > 0)){
      up$id=filename
      up$direction='Up'
    }
    down <- enrichPathway(down$entrez_id, readable = TRUE) %>% as.data.frame()
    if(length(row.names(down) > 0)){
      down$id=filename
      down$direction='Down'
    }
    total <- rbind(up, down)
    total$`-log10 p-adj`=(-log((total$p.adjust+1E-300), 10))
    names(total)[1] <- 'pathwy.id'
    names(total)[2] <- 'description'
    
    # Annotate the "top" pathways
    total[, c("Top Pathway Name", 'Hierarchy')] <- NA # Generates three new columns to fill
    for (i in c(1:length(row.names(total)))) {
      total[i , c("Top Pathway Name", 'Hierarchy')] <- path_steps_local(total[i,1]) #Fills in column per row based on the first column (pathway id)
      print(i)
    }
    
    # Save as a table
    write.table(total, paste0('react_pathways_',filename,'.csv'), sep = ',', row.names=FALSE)
    
  }
  
  if(analysis == 'hallmark'){
    database <- hallmark
    msigdbr_t2g = database %>% dplyr::distinct(gs_name, ensembl_gene) %>% as.data.frame()
    
    up <- dplyr::filter(dataframe, FoldChange > 0)
    down <- dplyr::filter(dataframe, FoldChange < 0)
    print(paste0('up: ', length(row.names(up)), ', down: ', length(row.names(down)))) # Print how many DE genes
    
    up <- enricher(gene = rownames(dataframe %>% filter(log2FoldChange > 0)), TERM2GENE = msigdbr_t2g, universe = universe) %>% as.data.frame()
    if(length(rownames(up)) != 0){
      up$direction <- 'Up'
    }
    
    
    down <- enricher(gene = rownames(dataframe %>% filter(log2FoldChange < 0)), TERM2GENE = msigdbr_t2g, universe = universe) %>% as.data.frame()
    if(length(rownames(down)) != 0){
      down$direction <- 'Down'
    }
    
    total <- rbind(up, down)
    total$id <- filename
    total$`-log10 p-adj`= -log10(total$p.adjust +1E-300)
    
  }
  
  if(analysis == 'drug'){
    
    drugs <- drugs_detailed_final %>% filter(Source %in% c('D1 ChEMBL', 'D1 PubChem')) %>% .$Drug 
    drugs_t2g = drugs_detailed_final %>%
      filter(tolower(Drug) %in% tolower(drugs)) %>% 
      select(!Source) %>%
      dplyr::distinct(Drug, ensg_id) %>% as.data.frame()
    
    up <- dplyr::filter(dataframe, FoldChange > 0)
    down <- dplyr::filter(dataframe, FoldChange < 0)
    print(paste0('up: ', length(row.names(up)), ', down: ', length(row.names(down)))) # Print how many DE genes
    
    up <- enricher(gene = rownames(dataframe %>% filter(log2FoldChange > 0)), TERM2GENE = drugs_t2g, universe = universe) %>% as.data.frame()
    if(length(rownames(up)) != 0){
      up$direction <- 'Up'
    }
    
    down <- enricher(gene = rownames(dataframe %>% filter(log2FoldChange < 0)), TERM2GENE = drugs_t2g, universe = universe) %>% as.data.frame()
    if(length(rownames(down)) != 0){
      down$direction <- 'Down'
    }
    
    total <- rbind(up, down)
    total$id <- filename
    total$`-log10 p-adj`= -log10(total$p.adjust +1E-300)
    
  }
  # Return the table
  return(total)
}

### From genelist -----------------------------------------
# if you only want to do a single gene list with sigora
sigora_genelist <- function(genelist){
  sigora_data <- sigora(reaH, 4, markers = TRUE, queryList = genelist)
  summary_results <- sigora_data$summary_results %>% filter(Bonferroni <= 0.001)
  if(length(row.names(summary_results) > 0)){
    summary_results$Genes <- NA
    summary_results$NumGenes <- NA
    for(pathid in summary_results$pathwy.id){
      geneid <- sigora_data$detailed_results %>% as.data.frame() %>% filter(pathway == pathid)
      unique_entrez <- c(geneid$gene1, geneid$gene2)[!duplicated(c(geneid$gene1, geneid$gene2))]
      unique_genes <- final_map_condense %>% filter(entrez_id %in% unique_entrez)
      summary_results$Genes[which(summary_results$pathwy.id == pathid)] <- paste(unique_genes$gene_name, collapse = ';')
      summary_results$NumGenes[which(summary_results$pathwy.id == pathid)] <- length(unique_genes$gene_name)
    }
    summary_results <- summary_results %>% mutate(
      DEgenesReactome = length(genelist), 
      GeneRatio = NumGenes/DEgenesReactome) # ratio of k to total number of investigated DE genes
  }
  return(summary_results)
}

# other helpful functions for graphing ----

# calculate standard error
stderror <- function(x) sd(x)/sqrt(length(x))

# convert a pvalue into a star or ns
convert_to_star <- function(pval){
  if(pval < 0.001){
    pval_convert <- '***'
  } else if(pval < 0.01){
    pval_convert <- '**'
  } else if(pval < 0.05){
    pval_convert <- '*'
  } else {
    pval_convert <- 'ns'
  }
  return(pval_convert)
}

# generate x limits for graphing volcano plots, finds max x and min x across multiple dfs
# all_df <- rbind(df1, df2, df3, etc.), where df is the results of DESeq2 
get_x_limits <- function(all_df){
  neg_val <- all_df %>% add_fold_change() %>% .$log2FoldChange %>% min() * 1.1
  pos_val <- all_df %>% add_fold_change() %>% .$log2FoldChange %>% max() * 1.1
  return(c(neg_val, pos_val))
}

# Plot pathways ----
plot_pathways <- function(csv, group_name, n, top_pathways = 'any', specific_pathways = 'any', immune = FALSE,
                          name_trunc = 30, name_width = 33,
                          max_pval = 50,
                          add_lines = FALSE, intercepts = NA,
                          facet_by_group = FALSE,
                          keep_missing = FALSE,
                          remove_gene_ratio = TRUE,
                          legend_multiply = 1,
                          pointsize = 5){
  # csv: the aggregate pathway results file
  # group_name: the group name to filter (e.g. DOL1, DOL3, etc.)
  # n: number of columns of final graph
  
  path_order <- csv$description[order(csv$`Top Pathway Name`, csv$id)] # Order by top pathway name
  csv$description <- factor(csv$description, levels = unique(path_order))
  csv <- csv %>% mutate(log100max = case_when(`-log10 p-adj` > max_pval ~ max_pval,
                                              `-log10 p-adj` <= max_pval ~ `-log10 p-adj`)) # add a -log10 values
  csv$direction <- factor(csv$direction, levels = c('Up', 'Down'))
  
  # Some top pathways don't automatically register - these have to be manually changed
  csv$`Top Pathway Name`[which(csv$description == 'COPII-mediated vesicle transport')] <- 'Vesicle-mediated transport'
  csv$`Top Pathway Name`[which(csv$description == 'COPI-mediated anterograde transport')] <- 'Vesicle-mediated transport'
  csv$`Top Pathway Name`[which(csv$description == 'ER to Golgi Anterograde Transport')] <- 'Vesicle-mediated transport'
  csv$`Top Pathway Name`[which(csv$description == 'Effects of PIP2 hydrolysis')] <- 'Signal Transduction'
  csv$`Top Pathway Name`[which(csv$description == 'Downregulation of SMAD2/3:SMAD4 transcriptional activity')] <- 'Signal Transduction'
  csv$`Top Pathway Name`[which(csv$`Top Pathway Name` == 'Organelle biogenesis and maintenance')] <- 'Organelle biogenesis/maintenance'
  csv$`Top Pathway Name`[which(csv$description == 'Orc1 removal from chromatin')] <- 'Cell Cycle'
  csv$`Top Pathway Name`[which(csv$description == 'Synthesis of DNA')] <- 'Cell Cycle'
  csv$`Top Pathway Name`[which(csv$description == 'DNA strand elongation')] <- 'Cell Cycle'
  csv$`Top Pathway Name`[which(csv$description == 'Influenza Infection')] <- 'Disease'
  csv$`Top Pathway Name`[which(csv$description == 'Activation of the pre-replicative complex')] <- 'Cell Cycle'
  
  if(top_pathways[1] == 'any'){
    top_pathways <- unique(csv$`Top Pathway Name`)
  }
  if(specific_pathways[1] == 'any'){
    specific_pathways <- unique(csv$description)
  }
  
  csv_graph <- csv %>% filter(group %in% group_name)
  # organize the groups (e.g. D1, D7, etc.)
  csv_graph$group <- factor(csv_graph$group, levels = group_name)
  # organize the id/comparisons (the different column names, e.g. sepsis vs healthy) in the appropriate order
  csv_graph$id <- factor(csv_graph$id, levels = unique(csv_graph$id))
  
  # select pathways and organize order
  csv_graph <- csv_graph %>% filter(`Top Pathway Name` %in% top_pathways, description %in% specific_pathways)
  if(specific_pathways[1] != 'any'){
    csv_graph$description <- factor(csv_graph$description, levels = rev(specific_pathways))
  }
  csv_graph <- csv_graph %>% filter(!is.na(`-log10 p-adj`))
  
  # this is for immune specific pathways
  if(immune){
    csv_graph <- csv %>% filter(group %in% group_name, `Top Pathway Name` == 'Immune System')
    csv_graph <- csv_graph %>% mutate(`Top Pathway Name` = case_when(
      grepl('Cytokine Signaling in Immune system', Hierarchy) ~ 'Cytokine Signaling',
      grepl('Innate Immune System', Hierarchy) ~ 'Innate Immune System',
      grepl('Adaptive Immune System', Hierarchy) ~ 'Adaptive Immune System'))
    csv_graph$id <- factor(csv_graph$id, levels = unique(csv_graph$id))
  }
  
  # find duplicated pathways, and only show the one that is more enriched (higher p-value), this is for the figure generation
  duplicates <- csv_graph %>% group_by(description, id, group) %>% summarise(counts = n()) %>% filter(counts > 1)
  notduplicates <- csv_graph %>% group_by(description, id, group) %>% summarise(counts = n()) %>% filter(counts == 1)
  csv_clean <- matrix(nrow = 0, ncol = ncol(csv_graph)) %>% as.data.frame()
  colnames(csv_clean) <- colnames(csv_graph) # this creates an empty data frame for plotting
  csv_dupes <- csv_clean
  
  # this chooses the top enriched pathway of duplicates
  # and also adds the other pathway into csv_dupes
  if(nrow(duplicates) > 0){
    for(i in 1:nrow(duplicates)){ 
      row <- duplicates[i,]
      print(duplicates[i,])
      choices <- csv_graph %>% 
        filter(description == row$description & id == row$id & group == row$group) %>% #select the row from csv_graph with up/down
        arrange(desc(`-log10 p-adj`)) #choose the one that has higher -log10 p value
      choice1 <- choices[1,]
      choice2 <- choices[2,]
      csv_clean <- rbind(csv_clean, choice1)
      csv_dupes <- rbind(csv_dupes, choice2)
    }
    
    # this adds the non-duplicated pathways back to csv_clean
    for(i in 1:nrow(notduplicates)){ 
      row <- notduplicates[i,]
      choice2 <- csv_graph %>% 
        filter(description == row$description & id == row$id & group == row$group)
      csv_clean <- rbind(csv_clean, choice2)
    }
  } else {
    csv_clean <- csv_graph
    csv_dupes <- csv_clean[0,]
  }
  
  # now organize pathways into n columns
  # how many pathways per top pathway
  pathway_numbers <- csv_clean %>% select(`Top Pathway Name`, description) %>% unique() %>% 
    group_by(`Top Pathway Name`) %>% summarise(pathways = n() + 1) # add 1 to account for the extra space the facet takes up
  pathway_numbers <- pathway_numbers %>% arrange(pathways) #arrange ascending
  
  df <- pathway_numbers %>% tail(n) # the n largest top pathways
  
  for(i in (n+1):nrow(pathway_numbers)){
    add <- pathway_numbers %>% tail(i) %>% .[1,]
    df_smallest <- df %>% arrange(pathways) %>% head(1)
    
    #pathway group to add to
    group_name <- df_smallest$`Top Pathway Name`
    
    df <- df %>% mutate(
      pathways = case_when(`Top Pathway Name` == group_name ~ pathways + add$pathways,
                           TRUE ~ pathways),
      `Top Pathway Name` = case_when(`Top Pathway Name` == group_name ~ paste0(`Top Pathway Name`, ',' ,add$`Top Pathway Name`),
                                     TRUE ~ `Top Pathway Name`)
      
    )
  }
  
  if(n == 1){
    column_list <- list(df$`Top Pathway Name`[1] %>% str_split(',') %>% unlist())
  } else if(n == 2){
    column_list <- list(df$`Top Pathway Name`[1] %>% str_split(',') %>% unlist(),
                        df$`Top Pathway Name`[2] %>% str_split(',') %>% unlist())
  } else if(n == 3){
    column_list <- list(df$`Top Pathway Name`[1] %>% str_split(',') %>% unlist(),
                        df$`Top Pathway Name`[2] %>% str_split(',') %>% unlist(),
                        df$`Top Pathway Name`[3] %>% str_split(',') %>% unlist())
  }
  
  # Plot pathways
  
  plotlist <- list()
  
  if(remove_gene_ratio){
    for(n in 1:length(column_list)){
      plot <- ggplot(csv_clean %>% filter(`Top Pathway Name` %in% column_list[n][[1]]), 
                     aes(x = id, y=description, fill=log100max, shape= direction)) + 
        geom_point(size = pointsize) + #adds in the triangles
        geom_point(data = csv_dupes %>% filter(`Top Pathway Name` %in% column_list[n][[1]]), 
                   aes(x = id, y = description), shape = 8, size = 2, colour = 'white', show.legend = FALSE) + # adds an asterix if pathway is duplicated
        scale_y_discrete(labels = function(x) str_wrap(str_trunc(x, name_trunc), width = name_width))+
        
        {if(facet_by_group)facet_grid(~group,
                                      scales = 'free',
                                      space = 'free')}+
        {if(!facet_by_group)ggforce::facet_col(
          facets = ~`Top Pathway Name`,
          scales = "free_y",
          space = "free")} +
        
        theme_bw() +
        theme(axis.text = element_text( face="bold", 
                                        colour="black",
                                        size=12),
              strip.text.x = element_text(size = 12, face = 'bold', colour = "black"),
              legend.text = element_text(size = 12*legend_multiply),
              legend.title = element_text(size = 13*legend_multiply)) +
        rremove('xlab') +
        rremove('ylab') +
        scale_shape_manual(values = c('Down' = 25 , 'Up' = 24), name = 'Regulation', na.value = NA, drop = FALSE) +
        scale_fill_continuous(name = expression(P[adjusted]), 
                              limits = c(0, 50), 
                              breaks = c(10, 20, 30, 40, 50),
                              labels = c(expression(10^-10), expression(10^-20), expression(10^-30), expression(10^-40), expression(10^-50)),
                              low = "blue", high = "red",
                              na.value = NA) +
        guides(shape = guide_legend(override.aes = list(size = 5*legend_multiply))) +
        
        
        {if(!facet_by_group)scale_x_discrete(drop = F)} +
        {if(keep_missing)scale_x_discrete(drop = F)} +
        
        {if(add_lines)geom_vline(xintercept = intercepts)}+
        
        coord_cartesian(clip = 'off') #makes dots that are too big go outside the boundaries
      
      plotlist <- append(plotlist, list(plot))
    }
  } else {
    for(n in 1:length(column_list)){
      plot <- ggplot(csv_clean %>% filter(`Top Pathway Name` %in% column_list[n][[1]]), 
                     aes(x = id, y=description, fill=log100max, size=GeneRatio, shape= direction)) + 
        geom_point() + #adds in the triangles
        geom_point(data = csv_dupes %>% filter(`Top Pathway Name` %in% column_list[n][[1]]), 
                   aes(x = id, y = description), shape = 8, size = 2, colour = 'white', show.legend = FALSE) + # adds an asterix if pathway is duplicated
        scale_y_discrete(labels = function(x) str_wrap(str_trunc(x, name_trunc), width = name_width))+
        
        {if(facet_by_group)facet_grid(~group,
                                      scales = 'free',
                                      space = 'free')}+
        {if(!facet_by_group)ggforce::facet_col(
          facets = ~`Top Pathway Name`,
          scales = "free_y",
          space = "free")} +
        
        theme_bw() +
        theme(axis.text = element_text( face="bold", 
                                        colour="black",
                                        size=12),
              strip.text.x = element_text(size = 12, face = 'bold', colour = "black")) +
        rremove('xlab') +
        rremove('ylab') +
        scale_shape_manual(values = c('Down' = 25 , 'Up' = 24), name = 'Regulation', drop = FALSE) +
        scale_size_continuous(range = c(4,10), 
                              limits = c(0, ceiling(max(csv_clean$GeneRatio)*10)/10), 
                              breaks = c(0, ceiling(max(csv_clean$GeneRatio)*10)/20, ceiling(max(csv_clean$GeneRatio)*10)/10)) +
        scale_fill_gradient(name = expression(-log[10]~P[adj]), limits = c(0, 100), low = "blue", high = "red") +
        guides(size = guide_legend(override.aes = list(shape = 24), order = 3),
               shape = guide_legend(order = 2),
               fill = guide_colorbar(order = 1)) +
        {if(!facet_by_group)scale_x_discrete(drop = F)} +
        
        {if(add_lines)geom_vline(xintercept = intercepts)}+
        
        coord_cartesian(clip = 'off') #makes dots that are too big go outside the boundaries
      
      plotlist <- append(plotlist, list(plot))
    }
  }
  
  if(n > 1){
    plot <- ggarrange(plotlist = plotlist, ncol = n, common.legend = TRUE, legend = 'right')
    return(plot)
  } else {
    return(plot)
  }
}

# plot pathways from hallmark results
plot_pathways_hallmark <- function(csv, group_name, facet_by_group = FALSE, hidecategory = FALSE, specific_pathways = 'any',
                                   remove_gene_ratio = TRUE, pointsize = 5, keep_missing = FALSE,
                                   add_lines = FALSE, intercepts = NA){
  #csv is the dataframe with all the hallmark results
  #group is what you assigned e.g. DOL1, DOL3, etc.
  
  
  names(csv)[2] <- 'description'
  csv <- csv %>% mutate(GeneRatio = parse_ratio(GeneRatio))
  csv <- csv %>% mutate(log100max = case_when(`-log10 p-adj` > 50 ~ 50,
                                              `-log10 p-adj` <= 50 ~ `-log10 p-adj`))
  csv$direction <- factor(csv$direction, levels = c('Up', 'Down'))
  csv$id <- factor(csv$id, levels = unique(csv$id))
  

  
  # use category of hallmark, otherwise have own category in dataframe
  cell_comp <- c("APICAL SURFACE", "APICAL JUNCTION", "PEROXISOME")
  
  development <- c("MYOGENESIS", "ANGIOGENESIS", "SPERMATOGENESIS", "ADIPOGENESIS",
                   "EPITHELIAL MESENCHYMAL TRANSITION", "PANCREAS BETA CELLS")
  
  dna_damage <- c("DNA REPAIR", "UV RESPONSE DN", "UV RESPONSE UP")
  
  immune <- c("ALLOGRAFT REJECTION", "COMPLEMENT", "COAGULATION", 
              "INFLAMMATORY RESPONSE", "INTERFERON ALPHA RESPONSE", "INTERFERON GAMMA RESPONSE",
              "IL6 JAK STAT3 SIGNALING")
  
  metabolism <- c( "BILE ACID METABOLISM", "CHOLESTEROL HOMEOSTASIS", "GLYCOLYSIS", "XENOBIOTIC METABOLISM",
                   "FATTY ACID METABOLISM", "HEME METABOLISM", "OXIDATIVE PHOSPHORYLATION")
  
  stress <- c("HYPOXIA", "APOPTOSIS",  "UNFOLDED PROTEIN RESPONSE",
              "PROTEIN SECRETION", "REACTIVE OXYGEN SPECIES PATHWAY")
  
  proliferation <- c("E2F TARGETS", "G2M CHECKPOINT", "MITOTIC SPINDLE", "P53 PATHWAY",
                     "MYC TARGETS V1", "MYC TARGETS V2")                 
  
  signaling <- c('ANDROGEN RESPONSE', "ESTROGEN RESPONSE EARLY", "ESTROGEN RESPONSE LATE",
                 "KRAS SIGNALING DN", "KRAS SIGNALING UP", "MTORC1 SIGNALING", "NOTCH SIGNALING",
                 "HEDGEHOG SIGNALING", "PI3K AKT MTOR SIGNALING", "TGF BETA SIGNALING",
                 "IL2 STAT5 SIGNALING", "TNFA SIGNALING VIA NFKB", "WNT BETA CATENIN SIGNALING")
  
  csv <- csv %>% mutate(category = case_when(
    description %in% cell_comp ~ 'Cellular',
    description %in% development ~ 'Development',
    description %in% dna_damage ~ 'DNA Damage',
    description %in% immune ~ 'Immune',
    description %in% metabolism ~ 'Metabolic',
    description %in% stress ~ 'Stress',
    description %in% proliferation ~ 'Growth',
    description %in% signaling ~ 'Signaling'
  ))
  
  csv_graph <- csv %>% filter(group %in% group_name)
  
  if(specific_pathways[1] == 'any'){
    specific_pathways <- unique(csv$description)
  }

  csv_graph$id <- factor(csv_graph$id, levels = unique(csv_graph$id))
  csv_graph$group <- factor(csv_graph$group, levels = group_name)
  csv_graph$description <- factor(csv_graph$description, levels = rev(specific_pathways))
  csv_graph <- csv_graph %>% filter(description %in% specific_pathways)
  
  # find duplicated pathways, and only show the one that is more enriched (higher p-value), this is for the figure generation
  duplicates <- csv_graph %>% group_by(description, id, group) %>% summarise(counts = n()) %>% filter(counts > 1)
  notduplicates <- csv_graph %>% group_by(description, id, group) %>% summarise(counts = n()) %>% filter(counts == 1)
  csv_clean <- matrix(nrow = 0, ncol = ncol(csv_graph)) %>% as.data.frame()
  colnames(csv_clean) <- colnames(csv_graph) # this creates an empty data frame for plotting
  csv_dupes <- csv_clean
  
  # this chooses the top enriched pathway of duplicates
  # and also adds the other pathway into csv_dupes
  if(nrow(duplicates) > 0){
    for(i in 1:nrow(duplicates)){ 
      row <- duplicates[i,]
      print(duplicates[i,])
      choices <- csv_graph %>% 
        filter(description == row$description & id == row$id & group == row$group) %>% #select the row from csv_graph with up/down
        arrange(desc(`-log10 p-adj`)) #choose the one that has higher -log10 p value
      choice1 <- choices[1,]
      choice2 <- choices[2,]
      csv_clean <- rbind(csv_clean, choice1)
      csv_dupes <- rbind(csv_dupes, choice2)
    }
    
    # this adds the non-duplicated pathways back to csv_clean
    for(i in 1:nrow(notduplicates)){ 
      row <- notduplicates[i,]
      choice2 <- csv_graph %>% 
        filter(description == row$description & id == row$id & group == row$group)
      csv_clean <- rbind(csv_clean, choice2)
    }
  } else {
    csv_clean <- csv_graph
    csv_dupes <- csv_clean[0,]
  }
  
  # Plot pathways
  if(remove_gene_ratio){
    ggplot(csv_clean, aes(x = id, y=description, fill=log100max, shape= direction)) + 
      geom_point(size = pointsize) + 
      geom_point(data = csv_dupes, aes(x = id, y = description), shape = 8, size = 2, colour = 'white', show.legend = FALSE) + # adds an asterix if pathway is duplicated
      {if(facet_by_group)facet_grid(category~group,
                                    scales = 'free',
                                    space = 'free')}+
      {if(facet_by_group & hidecategory)facet_grid(~group,
                                                   scales = 'free',
                                                   space = 'free')}+
      {if(!facet_by_group)ggforce::facet_col(
        facets = ~category,
        scales = "free_y",
        space = "free")}+
      
      theme_bw() +
      theme(axis.text = element_text( face="bold", 
                                      colour="black",
                                      size=12),
            strip.text.x = element_text(size = 12, face = 'bold', colour = "black"),
            strip.text.y = element_text(size = 12, face = 'bold', colour = "black", angle = 0)) +
      labs(x = '', y = '') +
      scale_shape_manual(values = c('Down' = 25 , 'Up' = 24), name = 'Regulation', na.value = NA, drop = FALSE) +
      scale_fill_continuous(name = expression(P[adjusted]), 
                            limits = c(0, 50), 
                            breaks = c(10, 20, 30, 40, 50),
                            labels = c(expression(10^-10), expression(10^-20), expression(10^-30), expression(10^-40), expression(10^-50)),
                            low = "blue", high = "red",
                            na.value = NA) +
      guides(shape = guide_legend(override.aes = list(size = 5))) +
      {if(keep_missing)scale_x_discrete(drop = F)} +
      {if(add_lines)geom_vline(xintercept = intercepts)}+
      coord_cartesian(clip = 'off') #makes dots that are too big go outside the boundaries
  } else {
    ggplot(csv_clean, aes(x = id, y=description, fill=log100max, size=GeneRatio, shape= direction)) + 
      geom_point() + 
      geom_point(data = csv_dupes, aes(x = id, y = description), shape = 8, size = 2, colour = 'white', show.legend = FALSE) + # adds an asterix if pathway is duplicated
      {if(facet_by_group)facet_grid(category~group,
                                    scales = 'free',
                                    space = 'free')}+
      {if(facet_by_group & hidecategory)facet_grid(~group,
                                                   scales = 'free',
                                                   space = 'free')}+
      {if(!facet_by_group)ggforce::facet_col(
        facets = ~category,
        scales = "free_y",
        space = "free")}+
      
      theme_bw() +
      theme(axis.text = element_text( face="bold", 
                                      colour="black",
                                      size=12),
            strip.text.x = element_text(size = 12, face = 'bold', colour = "black"),
            strip.text.y = element_text(size = 12, face = 'bold', colour = "black", angle = 0)) +
      labs(x = '', y = '') +
      scale_shape_manual(values = c('Down' = 25 , 'Up' = 24), name = 'Regulation', drop = FALSE) +
      scale_size_continuous(range = c(4,10), 
                            limits = c(0, ceiling(max(csv_clean$GeneRatio)*10)/10), 
                            breaks = c(0, ceiling(max(csv_clean$GeneRatio)*10)/20, 
                                       ceiling(max(csv_clean$GeneRatio)*10)/10)) +
      scale_fill_gradient(name = expression(-log[10]~P[adj]), low = "blue", high = "red") +
      guides(size = guide_legend(override.aes = list(shape = 24), order = 3),
             shape = guide_legend(order = 2),
             fill = guide_colorbar(order = 1)) +
      coord_cartesian(clip = 'off') #makes dots that are too big go outside the boundaries
  }
}


# Generate a fold change heatmap -----------------------------------------

foldchange_heatmap <- function(csv, #merged dataframe containing enriched pathways from the pathway_enrichment function
                               pathway = '', #pathway name
                               path_id = '', manual_title = '', #pathway id, need manually add name
                               df_list, #list of gene expression dataframes generated from DESeq2 result function, has fold change and pvals
                               col_split, col_labels, col_order, # how the heatmap should separate samples
                               #get_all = FALSE, # set to TRUE if you want all genes in the Reactome pathway
                               genelist = c(), # specific list of genes
                               genelist_encoding = 'ensg', # or can be hgnc
                               sig = TRUE, # only plot significiant genes (padj < 0.05, fc > 1.5)
                               vjust = 0.7, 
                               rot = 0, 
                               get_p = FALSE, 
                               get_fc = FALSE, 
                               
                               show1.5 = FALSE, # set to true if you want to see significant genes with fc < 1.5 (* are greyed out)
                               removesig = TRUE, # causes non-significant genes to be greyed out
                               size = 12, 
                               group_name = NA) # if you only want genes that are significant in a specific group (e.g. D7 vs D1 group)
{
  
  if(path_id == ''){
    path_id <- sigora_database %>% filter(pathway_name == pathway) %>% dplyr::select(pathway_id) %>% unlist() %>% .[1] %>% as.character()
    title <- pathway
  } else {
    title <- manual_title
  }
  
  # get all the genes in the pathway of interest
  genes <- sigora_database %>% filter(pathway_id == path_id) %>% dplyr::select(Ensembl.Gene.ID) %>% unlist()
  ensg <- final_map_condense %>% filter(ensg_id %in% genes)

  if(length(genelist) > 0){ #if getting a specific list of genes (HGNC symbols)
    title <- manual_title
    genes <- genelist
    if(genelist_encoding == 'ensg'){
      ensg <- final_map_condense %>% filter(ensg_id %in% genes, !is.na(entrez_id))     
    }
    if(genelist_encoding == 'hgnc'){
      ensg <- final_map_condense %>% filter(gene_name %in% genes, !is.na(entrez_id)) 
    }
  }
  
  #get fold changes and significance for each dataframe in df_list
  df_fc <- ensg
  df_p <- ensg
  sig_genes <- c()
  
  for(n in 1:length(df_list)){
    fold_change <- df_list[[n]] %>% filter(rownames(.) %in% ensg$ensg_id) %>% dplyr::select(log2FoldChange) %>% rownames_to_column()
    names(fold_change) <- c('ensg_id', names(df_list)[n])
    df_fc <- left_join(df_fc, fold_change, by = 'ensg_id')
    signif <- df_list[[n]] %>% filter(rownames(.) %in% ensg$ensg_id) %>% dplyr::select(padj) %>% rownames_to_column()
    names(signif) <- c('ensg_id', names(df_list)[n])
    df_p <- left_join(df_p, signif, by = 'ensg_id')
    
    sig_genes <- c(sig_genes, filter_p_fc(df_list[[n]]))
  }
  
  sig_genes <- sig_genes[!duplicated(sig_genes)]
  if(sig){
    df_fc <- df_fc %>% filter(ensg_id %in% sig_genes)
    df_p <- df_p %>% filter(ensg_id %in% sig_genes)
  }
  
  if(!is.na(group_name)){
    time_genes <- csv %>% filter(pathwy.id == path_id, group == group_name) %>%
      dplyr::select(Genes) %>%
      unlist()
    time_list <- c()
    for(entry in time_genes){
      time_list <- c(time_list, str_split(entry, ';'))
    }
    time_list <- time_list %>% unlist()
    time_list <- time_list[!duplicated(time_list)]
    df_fc <- df_fc %>% filter(gene_name %in% time_list)
    df_p <- df_p %>% filter(gene_name %in% time_list)
  }
  
  
  mat_fc <- df_fc[,c(2, 4:ncol(df_fc))] %>% column_to_rownames(var = 'gene_name') %>% as.matrix()
  mat_fc[is.na(mat_fc)] <- 0
  
  mat_p <- df_p[,c(2, 4:ncol(df_fc))] %>% column_to_rownames(var = 'gene_name') %>% as.matrix()
  mat_p[is.na(mat_p)] <- 1 #turns NAs into 1s
  mat_p <- mat_p[rownames(mat_fc), ] #only plot the genes listed in mat_fc, this is because some genes with a fold change have a p value of NA, which makes mat_fc and mat_p have different dimensions and therefore screw up plotting
  
  if(removesig){
    mat_fc[mat_p > 0.05] <- 0
    mat_fc[abs(mat_fc) < log2(1.5)] <- 0
  }
  
  limit = max(abs(mat_fc), na.rm = TRUE) %>% round()
  if((limit %% 2) == 0){
    range = c(-limit, -limit/2, 0, limit/2, limit)
  } else {
    limit <- limit + 1
    range = c(-limit, -limit/2, 0, limit/2, limit)
  }
  
  
  if(get_p){
    return(mat_p)
  }
  
  if(get_fc){
    return(mat_fc)
  }
  
  draw(Heatmap(mat_fc,
               column_labels = col_labels,
               cell_fun = function(j, i, x, y, w, h, fill) {
                 if(abs(mat_fc[i,j]) > log2(1.5)){
                   if(mat_p[i, j] < 0.001) {
                     grid.text("***", x, y, vjust = vjust, rot = 180)
                   } else if(mat_p[i, j] < 0.01) {
                     grid.text("**", x, y, vjust = vjust, rot = 180)
                   } else if(mat_p[i, j] < 0.05) {
                     grid.text("*", x, y, vjust = vjust, rot = 180)
                   } 
                 }
                 if(abs(mat_fc[i,j]) < log2(1.5) & show1.5 == TRUE){
                   if(mat_p[i, j] < 0.001) {
                     grid.text("***", x, y, vjust = vjust, rot = 180, gp = gpar(col = 'grey'))
                   } else if(mat_p[i, j] < 0.01) {
                     grid.text("**", x, y, vjust = vjust, rot = 180,  gp = gpar(col = 'grey'))
                   } else if(mat_p[i, j] < 0.05) {
                     grid.text("*", x, y, vjust = vjust, rot = 180,  gp = gpar(col = 'grey'))
                   }
                 }
                 
               },
               cluster_columns = FALSE,
               column_names_rot = rot,
               column_names_centered = TRUE,
               column_names_max_height = unit(12, "cm"),
               column_split = factor(col_split, levels = col_order),
               col = circlize::colorRamp2(c(-limit, 0, limit), c("blue", "gray90", "red")),
               column_title_gp = gpar(fontsize = 13),
               row_names_gp = grid::gpar(fontsize = size),
               heatmap_legend_param = list(at = range,
                                           labels = c(-2^limit, -2^(limit/2), 1, 2^(limit/2), 2^limit)),
               name = 'Fold\nChange'), column_title = title)
}

# Create demographic contingency tables -----------------------------------------

generate_summary <- function(data, n, group_column, conditions, str = TRUE, round_digits = 1){
  # where n is the index of the column to calculate
  # conditions are the names of the groups (e.g. healthy, Lived_T1, etc.) which is in the group_column
  # str is for categorical variables to select the option (e.g. Yes, Obese, Caucasian, etc.) - if nothing given, will default into second alphabetical choice (e.g. M for F/M, Y for N/Y)
  # use Wilcoxon rank-sum test if comparing two groups, or Kruskall Wallis if more than two groups for continuous variables
  # use Chi-squared test unless any expected value < 5, then use Fisher exact test (unless there are more than 2 groups)
  
  # for numeric variables
  if(class(data[[n]]) == 'numeric' | class(data[[n]]) == 'integer'){
    data <- data %>% filter(!!sym(group_column) %in% conditions)
    results <- data %>% group_by(!!sym(group_column)) %>%
      summarize(mean_size = mean(!!sym(n), na.rm = TRUE) %>% round(digits = round_digits),
                std = sd(!!sym(n), na.rm = TRUE) %>% round(digits = round_digits),
                counts = sum(!is.na(.data[[n]])))
    table <- results %>% transmute(!!sym(group_column), !!as.name(n) := case_when(!is.na(mean_size) ~ paste0(mean_size, ' ± ', std, ' (', counts, ')'),
                                                                                  is.na(mean_size) ~ 'NA')) %>% t()
    colnames(table) <- table[1,] 
    table <- table[2, , drop = FALSE] %>% as.data.frame()
    
    if(length(conditions) == 2){
      print('Using Wilcoxon Rank Sum')
      stat <- wilcox.test(data[[n]] ~ data[[group_column]], data = data, exact = FALSE)
    }
    if(length(conditions) > 2){
      print('Using Kruskal Wallis')
      stat <- kruskal.test(data[[n]] ~ data[[group_column]], data = data)
    }
    table$pval <- stat$p.value %>% round(digits = 3)
    table <- table %>% mutate(star = case_when(stat$p.value >= 0.05 ~ 'NS',
                                               stat$p.value < 0.05 & stat$p.value >= 0.01 ~ '*',
                                               stat$p.value < 0.01 & stat$p.value >= 0.001~ '**',
                                               stat$p.value < 0.001 ~ '***'))
    return(table)
  }
  
  # for categorical variables
  if(class(data[[n]]) == 'character'){
    data <- data %>% filter(!!sym(group_column) %in% conditions)
    vars <- as.factor(data[[n]]) %>% levels()
    if(length(vars) >= 2){
      cont_table <- data.frame(matrix(nrow = 0, ncol = length(vars)))
      colnames(cont_table) <- vars
      for(i in conditions){
        df <- as.data.frame(table(data %>% filter(!!sym(group_column) == i) %>% dplyr::select(all_of(n))))
        df <- t(df) %>% as.data.frame()
        colnames(df) <- df[1,]
        df <- df[2, , drop = FALSE] %>% as.data.frame()
        cont_table <- plyr::rbind.fill(cont_table, df)
      }
      rownames(cont_table) <- conditions
      cont_table <- mutate_all(cont_table, function(x) as.numeric(as.character(x))) %>% as.matrix()
      cont_table <- cont_table %>% replace(is.na(.), 0)
      
      chi <- chisq.test(cont_table)
      if(str){
        str = vars[2]
      }
      
      result <- cont_table %>% data.frame() %>% mutate(percent = formatC(.data[[str]]/rowSums(.)*100, format = 'f', digits = 1),
                                                       ratio = paste0('(', .data[[str]], '/', rowSums(.), ')'),
                                                       comb = paste0(percent, '% ', ratio))
      
      table <- result %>% t() %>% as.data.frame() %>% tail(1)
      
      if(min(chi$expected) > 5){
        print('Using Chi-squared')
        table$pval <- chi$p.value %>% round(digits = 3)
        table <- table %>% mutate(star = case_when(chi$p.value >= 0.05 ~ 'NS',
                                                   chi$p.value < 0.05 & chi$p.value >= 0.01 ~ '*',
                                                   chi$p.value < 0.01 & chi$p.value >= 0.001~ '**',
                                                   chi$p.value < 0.001 ~ '***'))
      }
      if(min(chi$expected) < 5){ # use Fisher's exact test
        print('Using Fisher')
        fisher <- fisher.test(cont_table)
        table$pval <- fisher$p.value %>% round(digits = 3)
        table <- table %>% mutate(star = case_when(fisher$p.value >= 0.05 ~ 'NS',
                                                   fisher$p.value < 0.05 & fisher$p.value >= 0.01 ~ '*',
                                                   fisher$p.value < 0.01 & fisher$p.value >= 0.001~ '**',
                                                   fisher$p.value < 0.001 ~ '***'))
      }
      rownames(table) <- paste0(n, ' (', str, ')')
      return(table)
    }
    if(length(vars) < 2){ # this deals with any variables that have only one variable in the end
      table <- data.frame(columns = c(conditions, 'pval', 'star'),
                          values = NA) %>% 
        column_to_rownames(var = 'columns')
      colnames(table) <- paste0(n, ' (', vars, ')')
      table <- table %>% t()
      return(table)
    }
  }
}
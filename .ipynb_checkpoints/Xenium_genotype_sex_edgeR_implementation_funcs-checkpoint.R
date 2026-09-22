library(data.table)
library(dplyr)
library(SingleCellExperiment)
library(scuttle)
library(scran)
library(tibble)
library(edgeR)

#
genes_480 = fread("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv")
genes_5K = fread("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv")

#
genes_480_noNeg = genes_480[grep("ENSMUS", genes_480$EnsemblID), "EnsemblID"][[1]]
genes_5K_noNeg = genes_5K[grep("ENSMUS", genes_5K$EnsemblID), "EnsemblID"][[1]]
#genes of interest
genes_480_5K_noNeg = intersect(genes_480_noNeg, genes_5K_noNeg)
subclasses_of_interest = c("005 L5 IT CTX Glut", "007 L2/3 IT CTX Glut", "052 Pvalb Gaba", "053 Sst Gaba", 
                           "061 STR D1 Gaba", "319 Astro-TE NN")

#cluster combinations of the same subclass
cluster_combinations_sameSub = fread("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/type_combinations_sameSub_Yao2023.csv")
#subset cluster combinations for those in subclasses of interest
cluster_combinations_reduced = cluster_combinations_sameSub[(subclass.1 %in% subclasses_of_interest) & (subclass.2 %in% subclasses_of_interest)]

#combining slides function
#combining slides, function
combine_slide_func <- function(slide1, slide2){
  slide1_copy = copy(slide1)
  slide2_copy = copy(slide2)
  #slide1 and slide2 should be SingleCellExperiment objects
  common_cols <- intersect(
    colnames(colData(slide1_copy)),
    colnames(colData(slide2_copy))
  )
  
  colData(slide1_copy) <- colData(slide1_copy)[, common_cols]
  colData(slide2_copy) <- colData(slide2_copy)[, common_cols]
  
  combined_sce <- cbind(slide1_copy, slide2_copy)
  return(combined_sce)
}

###removing non-genes/non-negative control probes
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$cluster_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "cluster_name", "Genotype_alias")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    cluster_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  clusters = unique(aggr_counts.filt$cluster_name)
  n <- length(clusters)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(clusters[i])
    current <- aggr_counts.filt[, aggr_counts.filt$cluster_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_cluster <- sce[, as.character(sce$cluster_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_cluster)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_cluster, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_cluster),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_cluster)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_cluster)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_cluster)$Hemibrain_name), na.rm=TRUE)

    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(cluster_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_cluster/ISO/",output_file), row.names=FALSE)
}


supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$supertype_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "supertype_name", "Genotype_alias")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    supertype_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  supertypes = unique(aggr_counts.filt$supertype_name)
  n <- length(supertypes)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(supertypes[i])
    current <- aggr_counts.filt[, aggr_counts.filt$supertype_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_supertype <- sce[, as.character(sce$supertype_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_supertype)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_supertype, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_supertype),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_supertype)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_cluster)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_supertype)$Hemibrain_name), na.rm=TRUE)
    # average or sum of transcripts per cell across all cells in annotation
    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(supertype_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_supertype/ISO/",output_file), row.names=FALSE)
}


subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$subclass_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "subclass_name", "Genotype_alias")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    subclass_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  subclasses = unique(aggr_counts.filt$subclass_name)
  n <- length(subclasses)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(subclasses[i])
    current <- aggr_counts.filt[, aggr_counts.filt$subclass_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_subclass <- sce[, as.character(sce$subclass_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_subclass)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_subclass, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_subclass),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_subclass)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_cluster)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_subclass)$Hemibrain_name), na.rm=TRUE)
    # average or sum of transcripts per cell across all cells in annotation
    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(subclass_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_subclass/ISO/",output_file), row.names=FALSE)
}

#####using slide as a covariate
cluster_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = gene_subset
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$cluster_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "cluster_name", "Genotype_alias", "Slide_ID")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    cluster_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  clusters = unique(aggr_counts.filt$cluster_name)
  n <- length(clusters)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(clusters[i])
    current <- aggr_counts.filt[, aggr_counts.filt$cluster_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_cluster <- sce[, as.character(sce$cluster_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_cluster)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_cluster, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_cluster),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_cluster)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_cluster)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_cluster)$Hemibrain_name), na.rm=TRUE)
    
    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ||
        nlevels(factor(current_coldata$Slide_ID)) < 2) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Slide_ID) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        cluster_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(cluster_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_cluster/ISO/",output_file), row.names=FALSE)
}



supertype_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$supertype_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "supertype_name", "Genotype_alias", "Slide_ID")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    supertype_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  supertypes = unique(aggr_counts.filt$supertype_name)
  n <- length(supertypes)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(supertypes[i])
    current <- aggr_counts.filt[, aggr_counts.filt$supertype_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_supertype <- sce[, as.character(sce$supertype_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_supertype)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_supertype, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_supertype),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_supertype)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_supertype)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_supertype)$Hemibrain_name), na.rm=TRUE)
    
    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ||
        nlevels(factor(current_coldata$Slide_ID)) < 2) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Slide_ID) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        supertype_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(supertype_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_supertype/ISO/",output_file), row.names=FALSE)
}



subclass_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes <- function(sce, output_file, ensembl_symbol_file, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$subclass_name)]
  #sce <- sce[, sce$subclass_name %in% subclasses_of_interest]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "subclass_name", "Genotype_alias", "Slide_ID")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  col.data = colData(aggr_counts.filt)
  col.data$Genotype_alias = factor(col.data$Genotype_alias, levels=c("WT", "hKO"))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    subclass_name = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    num_cells=numeric(),
    mean_num_cells_per_hemibrain=numeric(),
    mean_transcripts_per_cell=numeric(),
    total_transcripts=numeric(),
    grand_mean_transcripts_per_cell_across_hemibrains=numeric(),
    mean_total_transcripts_across_hemibrains=numeric(),
    num_hemibrains=numeric()
  )
  subclasses = unique(aggr_counts.filt$subclass_name)
  n <- length(subclasses)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  for(i in 1:n){
    label <- as.character(subclasses[i])
    current <- aggr_counts.filt[, aggr_counts.filt$subclass_name == label]
    current_coldata <- colData(current)
    # Use original per-cell SCE
    cells_in_subclass <- sce[, as.character(sce$subclass_name) == label]
    
    # Number of cells
    num_cells <- ncol(cells_in_subclass)
    
    # Extract per-cell transcript counts
    cell_transcripts <- colSums(assay(cells_in_subclass, "counts"))
    
    # Build data.table with cell_id, hemibrain, and transcript info
    hemi_dt <- data.table(
      cell_id = colnames(cells_in_subclass),
      cell_transcripts = cell_transcripts,
      Hemibrain_name = colData(cells_in_subclass)$Hemibrain_name
    )
    #average number of cells 
    #print(table(colData(cells_in_subclass)$Hemibrain_name))
    mean_num_cells_per_hemibrain <- mean(table(colData(cells_in_subclass)$Hemibrain_name), na.rm=TRUE)
    
    mean_transcripts_per_cell <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE))][[1]]
    total_transcripts <- hemi_dt[, .(total_transcripts = sum(cell_transcripts))][[1]]
    # Mean or sum per hemibrain (average or total transcripts per cell within hemibrain)
    hemi_means_by_hemibrain <- hemi_dt[, .(mean_transcripts_per_cell = mean(cell_transcripts, na.rm=TRUE)), by = Hemibrain_name]
    hemi_sums_by_hemibrain <- hemi_dt[, .(total_transcripts = sum(cell_transcripts)), by = Hemibrain_name]
    
    # Then average the mean transcripts per cell across hemibrains (grand mean)
    grand_mean_transcripts_per_cell_across_hemibrains <- mean(hemi_means_by_hemibrain$mean_transcripts_per_cell)
    #average across hemibrains of total transcripts
    mean_total_transcripts_across_hemibrains <- mean(hemi_sums_by_hemibrain$total_transcripts)
    
    
    #number of hemibrains
    num_hemibrains <- length(unique(hemi_dt$Hemibrain_name))
    # Step 1: Check factor levels BEFORE making model.matrix()
    if (nlevels(factor(current_coldata$Genotype_alias)) < 2 ||
        nlevels(factor(current_coldata$Sex)) < 2 ||
        nlevels(factor(current_coldata$Slide_ID)) < 2) {
      
      # Not enough levels to build design matrix
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    # Create design matrix
    design <- model.matrix(~ factor(Sex) + factor(Slide_ID) + factor(Genotype_alias, levels = c("WT", "hKO")), data = current_coldata)
    
    # Check design matrix rank
    if (qr(design)$rank < ncol(design)) {
      # Not full rank; skip to avoid dispersion = NA error
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    #Check residual degrees of freedom
    residual_df <- nrow(design) - qr(design)$rank
    if (residual_df <= 0) {
      # Not enough residual df to estimate dispersion
      res_full <- rbind(res_full, data.table(
        subclass_name = label,
        gene = NA, logFC = NA, logCPM = NA,
        F = NA, PValue = NA, FDR = NA, num_cells=num_cells,
        mean_num_cells_per_hemibrain=mean_num_cells_per_hemibrain,
        mean_transcripts_per_cell=mean_transcripts_per_cell,
        total_transcripts=total_transcripts,
        grand_mean_transcripts_per_cell_across_hemibrains=grand_mean_transcripts_per_cell_across_hemibrains,
        mean_total_transcripts_across_hemibrains=mean_total_transcripts_across_hemibrains,
        num_hemibrains=num_hemibrains
      ), fill = TRUE)
      setTxtProgressBar(pb, i)
      next
    }
    
    y <- DGEList(counts(current), samples = current_coldata)
    y <- calcNormFactors(y)
    y <- estimateDisp(y, design)
    
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- glmQLFTest(fit, coef = ncol(design))
    res_new <- copy(res$table)
    res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
    res_new <- data.table(res_new, keep.rownames = "gene")
    res_new <- cbind(subclass_name = label, res_new)
    
    res_new$num_cells <- num_cells
    res_new$mean_num_cells_per_hemibrain <- mean_num_cells_per_hemibrain
    res_new$mean_transcripts_per_cell<-mean_transcripts_per_cell
    res_new$total_transcripts<-total_transcripts
    res_new$grand_mean_transcripts_per_cell_across_hemibrains<-grand_mean_transcripts_per_cell_across_hemibrains
    res_new$mean_total_transcripts_across_hemibrains<-mean_total_transcripts_across_hemibrains
    res_new$num_hemibrains <- num_hemibrains
    
    res_full <- rbind(res_full, res_new, fill = TRUE)
    setTxtProgressBar(pb, i)
  }
  # Adjust p-values across all results
  res_full$p.adj.BH.all = p.adjust(res_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  res_full <- left_join(x=res_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  # Close progress bar
  close(pb)
  #save output file
  write.csv(res_full, file = paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_genotypeDEGs_by_subclass/ISO/",output_file), row.names=FALSE)
}





##cluster to cluster DEGs; calculates DEG output for a pair of clusters, with sex as covariate; one genotype, one slide
cluster_to_cluster_DEGs_sexCovar_noSlide_noGenotype_func <- function(sce, cluster1, cluster2, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$cluster_name)]
  sce <- sce[, sce$cluster_name %in% c(cluster1, cluster2)]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "cluster_name")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  
  col.data = colData(aggr_counts.filt)
  col.data$cluster_name = factor(col.data$cluster_name, levels=c(cluster2, cluster1))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    cluster.1 = character(),
    cluster.2 = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    n_cells.1=numeric(),
    avg_transcripts_per_cell_across_hemibrains.1=numeric(),
    n_hemibrains.1=numeric(),
    n_cells.2=numeric(),
    avg_transcripts_per_cell_across_hemibrains.2=numeric(),
    n_hemibrains.2=numeric()
  )
  
  current <- aggr_counts.filt
  current_coldata <- colData(current)
  #cells in clusters
  cells_in_cluster.1 <- sce[, as.character(sce$cluster_name) == cluster1]
  cells_in_cluster.2 <- sce[, as.character(sce$cluster_name) == cluster2]
  
  # Number of cells
  n_cells.1 <- ncol(cells_in_cluster.1)
  n_cells.2 <- ncol(cells_in_cluster.2)
  
  # Extract per-cell transcript counts
  cell_transcripts.1 <- colSums(assay(cells_in_cluster.1, "counts"))
  cell_transcripts.2 <- colSums(assay(cells_in_cluster.2, "counts"))
  # Build data.table with cell_id, hemibrain, and transcript info
  hemi_dt.1 <- data.table(
    cell_id = colnames(cells_in_cluster.1),
    cell_transcripts = cell_transcripts.1,
    Hemibrain_name = colData(cells_in_cluster.1)$Hemibrain_name
  )
  hemi_dt.2 <- data.table(
    cell_id = colnames(cells_in_cluster.2),
    cell_transcripts = cell_transcripts.2,
    Hemibrain_name = colData(cells_in_cluster.2)$Hemibrain_name
  )
  
  # Mean per hemibrain (average transcripts per cell within hemibrain)
  hemi_means.1 <- hemi_dt.1[, .(mean_transcripts_per_cell = mean(cell_transcripts)), by = Hemibrain_name]
  hemi_means.2 <- hemi_dt.2[, .(mean_transcripts_per_cell = mean(cell_transcripts)), by = Hemibrain_name]
  
  # Then average across hemibrains
  avg_transcripts_per_cell_across_hemibrains.1 <- mean(hemi_means.1$mean_transcripts_per_cell)
  avg_transcripts_per_cell_across_hemibrains.2 <- mean(hemi_means.2$mean_transcripts_per_cell)
  #number of hemibrains
  n_hemibrains.1 <- length(unique(hemi_dt.1$Hemibrain_name))
  n_hemibrains.2 <- length(unique(hemi_dt.2$Hemibrain_name))
  #Check factor levels BEFORE making model.matrix()
  if (nlevels(factor(current_coldata$cluster_name)) < 2 ||
      nlevels(factor(current_coldata$Sex)) < 2 ) {
    
    # Not enough levels to build design matrix
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  #handles case where filtered cells don't have both clusters represented
  if(length(unique(col.data$cluster_name)) != 2){
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  # Create design matrix
  design <- model.matrix(~ factor(Sex) + factor(cluster_name, levels = c(cluster2, cluster1)), data = current_coldata)
  
  # Check design matrix rank
  if (qr(design)$rank < ncol(design)) {
    # Not full rank; skip to avoid dispersion = NA error
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  #Check residual degrees of freedom
  residual_df <- nrow(design) - qr(design)$rank
  if (residual_df <= 0) {
    # Not enough residual df to estimate dispersion
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  y <- DGEList(counts(current), samples = current_coldata)
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  
  fit <- glmQLFit(y, design, robust = TRUE)
  res <- glmQLFTest(fit, coef = ncol(design))
  res_new <- copy(res$table)
  res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
  res_new <- data.table(res_new, keep.rownames = "gene")
  res_new <- cbind(cluster.1 = cluster1, cluster.2 = cluster2, res_new)
  
  res_new$n_cells.1 <- n_cells.1
  res_new$avg_transcripts_per_cell_across_hemibrains.1 <- avg_transcripts_per_cell_across_hemibrains.1
  res_new$n_hemibrains.1 <- n_hemibrains.1
  
  res_new$n_cells.2 <- n_cells.2
  res_new$avg_transcripts_per_cell_across_hemibrains.2 <- avg_transcripts_per_cell_across_hemibrains.2
  res_new$n_hemibrains.2 <- n_hemibrains.2
  
  res_full <- rbind(res_full, res_new, fill = TRUE)
  return(res_full)
}


#cluster_to_cluster_DEGs_sexCovar_noSlide_noGenotype_func(sce=sce_ExpX3_adatas_45661_WT, cluster1="0056 L5 IT CTX Glut_1", cluster2="0055 L5 IT CTX Glut_1")

#function to loop over cluster pairs
loop_cluster_to_cluster_DEGs_sexCovar_noSlide_noGenotype_func <- function(sce, ensembl_symbol_file, save_table=FALSE, output_file=NULL, gene_subset=NULL){
  #cluster pairs that are in the data
  sce_clusters = colData(sce)$cluster_name %>% unique()
  #subset of cluster combos in singlecellexperiment object
  cluster_combinations_sceSub = cluster_combinations_reduced[(cluster.1 %in% sce_clusters) &
                                                               (cluster.2 %in% sce_clusters)]
  #data of all de results
  de_results_full <- NULL
  #setting up progress bar
  n <- nrow(cluster_combinations_sceSub)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  #
  for(j in 1:nrow(cluster_combinations_sceSub)){
    cluster1 = cluster_combinations_sceSub[j, cluster.1]
    cluster2 = cluster_combinations_sceSub[j, cluster.2]
    de_results <- cluster_to_cluster_DEGs_sexCovar_noSlide_noGenotype_func(sce=sce, cluster1=cluster1, cluster2=cluster2, gene_subset=gene_subset)
    # Skip this iteration if de_results is empty
    if (length(de_results) == 0) {
      setTxtProgressBar(pb, j)# Update progress bar
      next
    }
    de_results_full <- rbind(de_results_full, de_results)
    setTxtProgressBar(pb, j)  # Update progress bar
  }
  de_results_full$p.adj.BH.all = p.adjust(de_results_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  de_results_full <- left_join(x=de_results_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  #
  de_results_full[, cluster_pair := paste(cluster1, "vs", cluster2)]
  close(pb)  # Close progress bar
  if(save_table & (length(output_file) > 0)){
    write.csv(de_results_full, paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_cluster_vs_cluster_DEGs/",output_file), row.names=FALSE)
  }
  else{
    return(de_results_full)
  }
}

###
cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func <- function(sce, cluster1, cluster2, gene_subset=NULL){
  if(length(gene_subset) >0){
    genes = intersect(gene_subset, rownames(sce))
  } 
  else{
    genes = rownames(sce)[grep("ENSMUS|NegControlProbe", rownames(sce))]
  }
  sce <- sce[genes, ]
  sce <- sce[, !is.na(sce$cluster_name)]
  sce <- sce[, sce$cluster_name %in% c(cluster1, cluster2)]
  groups.sce <- colData(sce)[, c("Hemibrain_name", "Sex", "cluster_name", "Slide_ID")]
  aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
  aggr_counts.filt <- aggr_counts[,aggr_counts$ncells >= 10]
  
  col.data = colData(aggr_counts.filt)
  col.data$cluster_name = factor(col.data$cluster_name, levels=c(cluster2, cluster1))
  col.data$Sex = factor(col.data$Sex, levels=c("M", "F"))
  res_full <- data.table(
    cluster.1 = character(),
    cluster.2 = character(),
    gene = character(),
    logFC = numeric(),
    logCPM = numeric(),
    F = numeric(),
    PValue = numeric(),
    FDR = numeric(),
    n_cells.1=numeric(),
    avg_transcripts_per_cell_across_hemibrains.1=numeric(),
    n_hemibrains.1=numeric(),
    n_cells.2=numeric(),
    avg_transcripts_per_cell_across_hemibrains.2=numeric(),
    n_hemibrains.2=numeric()
  )
  
  current <- aggr_counts.filt
  current_coldata <- colData(current)
  #cells in clusters
  cells_in_cluster.1 <- sce[, as.character(sce$cluster_name) == cluster1]
  cells_in_cluster.2 <- sce[, as.character(sce$cluster_name) == cluster2]
  
  # Number of cells
  n_cells.1 <- ncol(cells_in_cluster.1)
  n_cells.2 <- ncol(cells_in_cluster.2)
  
  # Extract per-cell transcript counts
  cell_transcripts.1 <- colSums(assay(cells_in_cluster.1, "counts"))
  cell_transcripts.2 <- colSums(assay(cells_in_cluster.2, "counts"))
  # Build data.table with cell_id, hemibrain, and transcript info
  hemi_dt.1 <- data.table(
    cell_id = colnames(cells_in_cluster.1),
    cell_transcripts = cell_transcripts.1,
    Hemibrain_name = colData(cells_in_cluster.1)$Hemibrain_name
  )
  hemi_dt.2 <- data.table(
    cell_id = colnames(cells_in_cluster.2),
    cell_transcripts = cell_transcripts.2,
    Hemibrain_name = colData(cells_in_cluster.2)$Hemibrain_name
  )
  
  # Mean per hemibrain (average transcripts per cell within hemibrain)
  hemi_means.1 <- hemi_dt.1[, .(mean_transcripts_per_cell = mean(cell_transcripts)), by = Hemibrain_name]
  hemi_means.2 <- hemi_dt.2[, .(mean_transcripts_per_cell = mean(cell_transcripts)), by = Hemibrain_name]
  
  # Then average across hemibrains
  avg_transcripts_per_cell_across_hemibrains.1 <- mean(hemi_means.1$mean_transcripts_per_cell)
  avg_transcripts_per_cell_across_hemibrains.2 <- mean(hemi_means.2$mean_transcripts_per_cell)
  #number of hemibrains
  n_hemibrains.1 <- length(unique(hemi_dt.1$Hemibrain_name))
  n_hemibrains.2 <- length(unique(hemi_dt.2$Hemibrain_name))
  #Check factor levels BEFORE making model.matrix()
  if (nlevels(factor(current_coldata$cluster_name)) < 2 ||
      nlevels(factor(current_coldata$Sex)) < 2  ||
      nlevels(factor(current_coldata$Slide_ID)) < 2) {
    
    # Not enough levels to build design matrix
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  #handles case where filtered cells don't have both clusters represented
  if(length(unique(col.data$cluster_name)) != 2){
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  # Create design matrix
  design <- model.matrix(~ factor(Slide_ID)+ factor(Sex) + factor(cluster_name, levels = c(cluster2, cluster1)), data = current_coldata)
  
  # Check design matrix rank
  if (qr(design)$rank < ncol(design)) {
    # Not full rank; skip to avoid dispersion = NA error
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  #Check residual degrees of freedom
  residual_df <- nrow(design) - qr(design)$rank
  if (residual_df <= 0) {
    # Not enough residual df to estimate dispersion
    res_full <- rbind(res_full, data.table(
      cluster.1 = cluster1,
      cluster.2 = cluster2,
      gene = NA, logFC = NA, logCPM = NA,
      F = NA, PValue = NA, FDR = NA, 
      n_cells.1=n_cells.1,
      avg_transcripts_per_cell_across_hemibrains.1=avg_transcripts_per_cell_across_hemibrains.1,
      n_hemibrains.1=n_hemibrains.1,
      n_cells.2=n_cells.2,
      avg_transcripts_per_cell_across_hemibrains.2=avg_transcripts_per_cell_across_hemibrains.2,
      n_hemibrains.2=n_hemibrains.2
    ), fill = TRUE)
    return(res_full)
  }
  
  y <- DGEList(counts(current), samples = current_coldata)
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design)
  
  fit <- glmQLFit(y, design, robust = TRUE)
  res <- glmQLFTest(fit, coef = ncol(design))
  res_new <- copy(res$table)
  res_new$FDR <- p.adjust(res_new$PValue, method = "BH")
  res_new <- data.table(res_new, keep.rownames = "gene")
  res_new <- cbind(cluster.1 = cluster1, cluster.2 = cluster2, res_new)
  
  res_new$n_cells.1 <- n_cells.1
  res_new$avg_transcripts_per_cell_across_hemibrains.1 <- avg_transcripts_per_cell_across_hemibrains.1
  res_new$n_hemibrains.1 <- n_hemibrains.1
  
  res_new$n_cells.2 <- n_cells.2
  res_new$avg_transcripts_per_cell_across_hemibrains.2 <- avg_transcripts_per_cell_across_hemibrains.2
  res_new$n_hemibrains.2 <- n_hemibrains.2
  
  res_full <- rbind(res_full, res_new, fill = TRUE)
  return(res_full)
}

loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func <- function(sce, ensembl_symbol_file, save_table=FALSE, output_file=NULL, gene_subset=NULL){
  #cluster pairs that are in the data
  sce_clusters = colData(sce)$cluster_name %>% unique()
  #subset of cluster combos in singlecellexperiment object
  cluster_combinations_sceSub = cluster_combinations_reduced[(cluster.1 %in% sce_clusters) &
                                                               (cluster.2 %in% sce_clusters)]
  #data of all de results
  de_results_full <- NULL
  #setting up progress bar
  n <- nrow(cluster_combinations_sceSub)
  pb <- txtProgressBar(min = 0, max = n, style = 3)
  #
  for(j in 1:nrow(cluster_combinations_sceSub)){
    cluster1 = cluster_combinations_sceSub[j, cluster.1]
    cluster2 = cluster_combinations_sceSub[j, cluster.2]
    de_results <- cluster_to_cluster_DEGs_sexCovar_noSlide_noGenotype_func(sce=sce, cluster1=cluster1, cluster2=cluster2, gene_subset=gene_subset)
    # Skip this iteration if de_results is empty
    if (length(de_results) == 0) {
      setTxtProgressBar(pb, j)# Update progress bar
      next
    }
    de_results_full <- rbind(de_results_full, de_results)
    setTxtProgressBar(pb, j)  # Update progress bar
  }
  de_results_full$p.adj.BH.all = p.adjust(de_results_full$PValue, method="BH")
  #add gene symbol
  ensembl_symbol_file = fread(ensembl_symbol_file)
  names(ensembl_symbol_file)[2] = "gene_symbol"
  de_results_full <- left_join(x=de_results_full, y=ensembl_symbol_file, by=c("gene"="EnsemblID"))
  #
  de_results_full[, cluster_pair := paste(cluster.1, "vs", cluster.2)]
  close(pb)  # Close progress bar
  if(save_table & (length(output_file) > 0)){
    write.csv(de_results_full, paste0("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_cluster_vs_cluster_DEGs/",output_file), row.names=FALSE)
  }
  else{
    return(de_results_full)
  }
}
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 27 11:50:19 2025

@author: mneme
"""

import warnings

warnings.filterwarnings("ignore")

import os
import logging
import random
import scipy
import anndata2ri
import matplotlib.pyplot as plt
import numpy
import pandas
import rpy2.rinterface_lib.callbacks
import scanpy
import seaborn
from rpy2.robjects import pandas2ri
import rpy2.robjects
from rpy2.robjects.conversion import localconverter
import default_converter
import gc

from tqdm import tqdm

scanpy.settings.verbosity = 0
rpy2.rinterface_lib.callbacks.logger.setLevel(logging.ERROR)

pandas2ri.activate()
anndata2ri.activate()
import anndata


clust_annot = pandas.read_csv("/storage1/fs1/hwgabel/Active/mnemera/RNAseq/Yao2023_mouse/Supplementary_tables/WMB-tax-20231215/cluster_annotation_full_with_colors_and_accession_20231215.csv")
class_access_dict = clust_annot.loc[:, ("cell_set_accession.class", "class")].drop_duplicates().set_index('cell_set_accession.class')['class'].to_dict()
subclass_access_dict = clust_annot.loc[:, ("cell_set_accession.subclass", "subclass")].drop_duplicates().set_index('cell_set_accession.subclass')['subclass'].to_dict()
supertype_access_dict = clust_annot.loc[:, ("cell_set_accession.supertype", "supertype")].drop_duplicates().set_index('cell_set_accession.supertype')['supertype'].to_dict()
cluster_access_dict = clust_annot.loc[:, ("cell_set_accession.cluster", "cluster")].drop_duplicates().set_index('cell_set_accession.cluster')['cluster'].to_dict()
neurotransmitter_dict = clust_annot.loc[:, ("cluster", "neurotransmitter")].drop_duplicates().set_index('cluster')['neurotransmitter'].to_dict()


def unLog2(x):
    return 2 ** x - 1

vUnLog2 = numpy.vectorize(unLog2)

def getNonZeroMin(arr):
    return arr[arr > 0].min()

def unNormHelper(arr, denom):
    return numpy.round(arr / denom)

def unNorm(adata):
    tmp = vUnLog2(numpy.array(adata.X.todense()))
    denoms = numpy.apply_along_axis(getNonZeroMin, 1, tmp)
    for i in range(tmp.shape[0]):
        tmp[i] = unNormHelper(tmp[i], denoms[i])
    adata.layers["counts"] = scipy.sparse.csr_matrix(tmp.astype(int))
    return adata

#making categories actually have category attribute
def category_func(adata):
    adata.obs["subclass_name"] = adata.obs["class_name"].astype("category")
    adata.obs["subclass_name"] = adata.obs["subclass_name"].astype("category")
    adata.obs["supertype_name"] = adata.obs["supertype_name"].astype("category")
    adata.obs["cluster_name"] = adata.obs["cluster_name"].astype("category")
    adata.obs["neurotransmitter"] = adata.obs["neurotransmitter"].astype("category")
    return(adata)

adata = scanpy.read_h5ad("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/anndata_objects_Yao2023_scRNAseq/cluster.0056.0055.h5ad")

adata = unNorm(adata) # Adding the unnormed layer to the adata object

adata.layers["counts"] # Pulling the csr matrix of the inferred counts in adata
#turn .X into raw values (needed for anndata2ri)
adata.X = adata.layers["counts"]
#mapping supertype_name from supertype_label
adata.obs['class_name'] = adata.obs['class'].map(class_access_dict)
adata.obs['subclass_name'] = adata.obs['subclass'].map(subclass_access_dict)
adata.obs['supertype_name'] = adata.obs['supertype'].map(supertype_access_dict)
adata.obs['cluster_name'] = adata.obs['cluster'].map(cluster_access_dict)
adata.obs['neurotransmitter'] = adata.obs['cluster_name'].map(neurotransmitter_dict)


adata = category_func(adata)


scRNAseq_meta = pandas.read_csv("/storage1/fs1/hwgabel/Active/mnemera/2023_yao_tosort/abc_download_root/metadata/WMB-10X/20231215/cell_metadata.csv")

# Make sure cell_label is the index in scRNAseq_meta
# Drop overlapping columns from the metadata
scRNAseq_meta_indexed = scRNAseq_meta.set_index("cell_label").drop(columns=["cell_barcode", "library_label"])
del scRNAseq_meta
#
# Extract cell_label-like values from adata.obs.index
adata.obs["cell_label_clean"] = adata.obs.index.str.replace(r"-\d+$", "", regex=True)
# Join on the cleaned version of cell labels
adata.obs = adata.obs.join(scRNAseq_meta_indexed, on="cell_label_clean", how="left")



##convert to SingleCellExperiment object
with localconverter(anndata2ri.converter):
    rpy2.robjects.globalenv["sce_adata"] = anndata2ri.py2rpy(adata)


#save SingleCellExperiment files
rpy2.robjects.r('saveRDS(sce_adata, file = "/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects_Yao2023_scRNAseq/cluster.0056.0055.sce.rds")')


import itertools
def pairwise_combinations_df(df, column_name):
  """
  Generates pairwise combinations from a Pandas column and returns a DataFrame.

  Args:
    df: Pandas DataFrame.
    column_name: Name of the column to generate combinations from.

  Returns:
    Pandas DataFrame with two columns representing pairwise combinations.
  """
  values = df[column_name].drop_duplicates().tolist()
  combinations = list(itertools.combinations(values, 2))
  return pandas.DataFrame(combinations, columns=[f'{column_name}.1', f'{column_name}.2'])

#
cluster_combinations = pairwise_combinations_df(clust_annot, "cluster")
    

def cluster_cluster_edgeR_DEG_func(adata, output_filename):
  """
    Generates cluster-cluster DEGs for a given SingleCellExperiment object

    Args:
        adata: anndata object
        output_filename: name for the output CSV file
  """
  adata = unNorm(adata)  # Adding the unnormed layer to the adata object
  
  # Turn .X into raw values (needed for anndata2ri)
  adata.X = adata.layers["counts"]
  
  # Map names
  adata.obs['class_name'] = adata.obs['class'].map(class_access_dict)
  adata.obs['subclass_name'] = adata.obs['subclass'].map(subclass_access_dict)
  adata.obs['supertype_name'] = adata.obs['supertype'].map(supertype_access_dict)
  adata.obs['cluster_name'] = adata.obs['cluster'].map(cluster_access_dict)
  adata.obs['neurotransmitter'] = adata.obs['cluster_name'].map(neurotransmitter_dict)
  
  adata = category_func(adata)
  
  # Extract cell_label-like values from adata.obs.index
  adata.obs["cell_label_clean"] = adata.obs.index.str.replace(r"-\d+$", "", regex=True)
  adata.obs = adata.obs.join(scRNAseq_meta_indexed, on="cell_label_clean", how="left")
  
  # Convert to R SCE object
  with localconverter(anndata2ri.converter):
    rpy2.robjects.globalenv["sce_adata"] = anndata2ri.py2rpy(adata)
  
  rpy2.robjects.globalenv["output_filename"] = output_filename
  
  rpy2.robjects.r('''
            library(data.table)
            library(dplyr)
            library(SingleCellExperiment)
            library(edgeR)
            library(scuttle)
            library(tibble)
    
            cluster_to_cluster_DEGs_scRNAseq_func <- function(sce) {
                sce <- sce[grep("ENSMUS", rownames(sce)), ]
                sce <- sce[, !is.na(sce$cluster_name)]
                groups.sce <- colData(sce)[, c("donor_label", "donor_sex", "cluster_name")]
                aggr_counts <- aggregateAcrossCells(sce, ids=groups.sce)
                aggr_counts.filt <- aggr_counts[, aggr_counts$ncells >= 10]
    
                col.data <- colData(aggr_counts.filt)
                cluster1 <- sort(unique(col.data$cluster_name))[1]
                cluster2 <- sort(unique(col.data$cluster_name))[2]
    
                col.data$cluster_name <- factor(col.data$cluster_name, levels=c(cluster2, cluster1))
                res_full <- data.table(
                    cluster.1 = character(),
                    cluster.2 = character(),
                    gene = character(),
                    logFC = numeric(),
                    logCPM = numeric(),
                    F = numeric(),
                    PValue = numeric(),
                    FDR = numeric()
                )
    
                current <- aggr_counts.filt
                current_coldata <- colData(current)
    
                if (
                    nlevels(factor(current_coldata$cluster_name)) < 2 ||
                    nlevels(factor(current_coldata$donor_sex)) < 2 ||
                    nlevels(factor(current_coldata$donor_label)) < 2
                ) {
                    res_full <- rbind(res_full, data.table(
                        cluster.1 = cluster1,
                        cluster.2 = cluster2,
                        gene = NA, logFC = NA, logCPM = NA,
                        F = NA, PValue = NA, FDR = NA), fill = TRUE)
                    return(res_full)
                }
    
                if (length(unique(col.data$cluster_name)) != 2) {
                    res_full <- rbind(res_full, data.table(
                        cluster.1 = cluster1,
                        cluster.2 = cluster2,
                        gene = NA, logFC = NA, logCPM = NA,
                        F = NA, PValue = NA, FDR = NA), fill = TRUE)
                    return(res_full)
                }
    
                design <- model.matrix(
                    ~ factor(donor_sex) + factor(cluster_name, levels=c(cluster2, cluster1)),
                    data = current_coldata
                )
    
                if (qr(design)$rank < ncol(design)) {
                    res_full <- rbind(res_full, data.table(
                        cluster.1 = cluster1,
                        cluster.2 = cluster2,
                        gene = NA, logFC = NA, logCPM = NA,
                        F = NA, PValue = NA, FDR = NA), fill = TRUE)
                    return(res_full)
                }
    
                residual_df <- nrow(design) - qr(design)$rank
                if (residual_df <= 0) {
                    res_full <- rbind(res_full, data.table(
                        cluster.1 = cluster1,
                        cluster.2 = cluster2,
                        gene = NA, logFC = NA, logCPM = NA,
                        F = NA, PValue = NA, FDR = NA), fill = TRUE)
                    return(res_full)
                }
    
                y <- DGEList(counts(current), samples=current_coldata)
                y <- calcNormFactors(y)
                y <- estimateDisp(y, design)
    
                fit <- glmQLFit(y, design, robust=TRUE)
                res <- glmQLFTest(fit, coef=ncol(design))
                res_new <- copy(res$table)
                res_new$FDR <- p.adjust(res_new$PValue, method="BH")
                res_new <- data.table(res_new, keep.rownames="gene")
                res_new <- cbind(cluster.1=cluster1, cluster.2=cluster2, res_new)
                res_full <- rbind(res_full, res_new, fill=TRUE)
                return(res_full)
            }
    
            de_results <- cluster_to_cluster_DEGs_scRNAseq_func(sce_adata)
            write.csv(de_results, paste0(
                "/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_cluster_vs_cluster_DEGs_Yao2023_scRNAseq/",
                output_filename), row.names=FALSE)
        ''')


adata2 = scanpy.read_h5ad("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/anndata_objects_Yao2023_scRNAseq/cluster.0057.0055.h5ad")
cluster_cluster_edgeR_DEG_func(adata=adata2,
                               output_filename="cluster.0057.0055.edgeR.de.results.Yao2023.scRNAseq.csv")


cluster_cluster_edgeR_DEG_func(adata=adata,
                               output_filename="cluster.0056.0055.edgeR.de.results.Yao2023.scRNAseq.csv")


directory = "/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/anndata_objects_Yao2023_scRNAseq/"
files_with_cluster = [f for f in os.listdir(directory) if "cluster" in f]

for file in tqdm(files_with_cluster, desc="Processing items"):
    adata_obj = scanpy.read_h5ad(directory+file)
    filename = file.strip(".h5ad")
    cluster_cluster_edgeR_DEG_func(adata=adata_obj, output_filename=filename+".edgeR.de.results.Yao2023.scRNAseq.csv")
    del adata_obj
    gc.collect()
    

#picking up where left off
output_files = os.listdir("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/edgeR_cluster_vs_cluster_DEGs_Yao2023_scRNAseq/")
x_files_made = len([f for f in output_files if f.endswith(".edgeR.de.results.Yao2023.scRNAseq.csv")])-1

 # Resume loop from x_files_made
for file in tqdm(files_with_cluster[x_files_made:], desc="Processing items"):
    filename = file.strip(".h5ad")
    output_filename = filename + ".edgeR.de.results.Yao2023.scRNAseq.csv"
    adata_obj = scanpy.read_h5ad(os.path.join(directory, file))
    cluster_cluster_edgeR_DEG_func(adata=adata_obj, output_filename=output_filename)
    del adata_obj
    gc.collect()
    
    



completed_prefixes = {
    f.replace(".edgeR.de.results.Yao2023.scRNAseq.csv", "")
    for f in output_files if f.endswith(".edgeR.de.results.Yao2023.scRNAseq.csv")
}
# Specify the file to exclude
file_to_skip = "cluster.5225.5218.h5ad"

# Filter input files: exclude completed and the slow-loading file
files_to_process = [
    f for f in files_with_cluster
    if f.replace(".h5ad", "") not in completed_prefixes and f != file_to_skip
]


for file in tqdm(files_to_process, desc="Processing items"):
  print(file)
  filename = file.replace(".h5ad", "")
  adata_obj = scanpy.read_h5ad(os.path.join(directory, file))
  print("read complete")
  if adata_obj.shape[0] >= 100000:
      continue
  elif numpy.max(adata_obj.X) >= 1000:
      continue
  else:
      cluster_cluster_edgeR_DEG_func(adata=adata_obj, output_filename=filename + ".edgeR.de.results.Yao2023.scRNAseq.csv")
  del adata_obj
  gc.collect()
  
  
adata_test = scanpy.read_h5ad("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/anndata_objects_Yao2023_scRNAseq/cluster.5225.5218.h5ad")
cluster_cluster_edgeR_DEG_func(adata=adata_test, output_filename="cluster.5225.5218.edgeR.de.results.Yao2023.scRNAseq.csv")
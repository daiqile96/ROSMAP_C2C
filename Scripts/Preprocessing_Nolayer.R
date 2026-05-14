# load in arguments
args=(commandArgs(TRUE))
print(args)

if(length(args)==0) {
  stop("Error: No arguments supplied!")
} else {
  batch = as.numeric(args[[1]])
}

library(SingleCellExperiment)

# Set directories
wk.dir = "/home/jyang51/YangLabData/stang/CTS_TWAS/ROS_MAP_data/DLPFC_ScRNA/per_sample"
res.dir = "~/projects/Projects/C2C_ROSMAP/Data/DLPFC_ScRNA"

# get sample names
files = list.files(wk.dir, pattern="expression")
samples = sapply(strsplit(files, "_"), "[", 1)
start = (batch - 1) * 100 + 1
end = min(batch * 100, length(samples))
sub.samples = samples[start:end]

# place holder for expression matrix and cell annotation matrix
expression_matrix_all<-c()
cell_annotation_all<-c()

# read in expression and cell annotation for each sample
for (sample in sub.samples){
  print(sample)
  file.path = file.path(wk.dir, paste0(sample, "_expression_matrix.rdata"))
  cell.path = file.path(wk.dir, paste0(sample, "_cell_annotation.rdata"))
  load(file.path)
  load(cell.path)
  
  expression_matrix_all <- cbind(expression_matrix_all,
                                 expression_matrix)
  cell_annotation_all <-rbind(cell_annotation_all,
                              cell_annotation_sample)
  
}

gene_metadata <- data.frame(
  name = rownames(expression_matrix_all)
)

########## Quality Control ###############
SCE <- SingleCellExperiment(
  assays = list(counts = expression_matrix_all), # wrap in a list
  rowData = gene_metadata,
  colData = cell_annotation_all,
  metadata = list(name = "SCE")
)

# basic filters
rosmap_data <- scater::addPerCellQC(SCE)
min.features <- 200
min.cells <- 3

sce_counts <- counts(rosmap_data)

if (min.features > 0) {
  nfeatures <- Matrix::colSums(x = sce_counts > 0)
  sce_counts <- sce_counts[, which(x = nfeatures >= min.features)]
}

# filter genes on the number of cells expressing
if (min.cells > 0) {
  num.cells <- Matrix::rowSums(x = sce_counts > 0)
  sce_counts <- sce_counts[which(x = num.cells >= min.cells), ]
}
rosmap_data<-rosmap_data[rownames(sce_counts), colnames(sce_counts)]

# Identify mitochondrial genes in the data
is.mito <- grep("MT-", rownames(rosmap_data))
# Calculate per-cell quality control metrics, including the percentage of mitochondrial reads
per.cell <- scuttle::perCellQCMetrics(rosmap_data, subsets=list(Mito=is.mito))
# Add the percentage of mitochondrial reads to the cell metadata
colData(rosmap_data)[['subsets_Mito_percent']] <- per.cell$subsets_Mito_percent
# Filter out cells with high mitochondrial gene expression (>15%)
rosmap_data <- rosmap_data[, colData(rosmap_data)$subsets_Mito_percent < 15]


# Filter out samples
# Aggregate the cell types per sample (column)
sample_cell_types <- table(colData(rosmap_data)$individualID, colData(rosmap_data)$cell.type)
# Count the number of unique cell types per sample
num_cell_types_per_sample <- apply(sample_cell_types, 1, function(x) sum(x > 5))
# Identify samples with less than two unique cell types
samples_to_remove <- names(num_cell_types_per_sample[num_cell_types_per_sample < 2])
# Filter out these samples from the SCE object
rosmap_data <- rosmap_data[, !colData(rosmap_data)$individualID %in% samples_to_remove]


# Define the scale factor for normalization
scale.factor <- 1e4
# Calculate library sizes using the scale factor
lib.sizes <- colSums(counts(rosmap_data)) / scale.factor
# Perform normalization using size factors and log-transform the counts
assay(rosmap_data, 'logcounts') <- scuttle::normalizeCounts(rosmap_data, size.factors=lib.sizes, log=FALSE, center.size.factors=FALSE)
assay(rosmap_data, 'logcounts') <- log1p(assay(rosmap_data, 'logcounts'))

# saveRDS(rosmap_data,
#         file = file.path(wk.dir, 'all_samples.rdata'))

# ############### LIANA ##############################
# Sys.setenv(GITHUB_PAT = "YOUR_GITHUB_PAT_HERE")
#
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
#
# if (!requireNamespace("remotes", quietly = TRUE))
#   install.packages("remotes")
#
# devtools::install_github('saezlab/liana')

library(reticulate)
use_condaenv("cell2cell")

suppressMessages({
  library(dplyr, quietly = TRUE)
  library(tidyr, quietly = TRUE)
  library(purrr, quietly = TRUE)
  library(forcats, quietly = TRUE)
  library(textshape, quietly = TRUE)
  library(ggpubr, quietly = TRUE)
  library(rstatix, quietly = TRUE)
  library(reshape2, quietly = TRUE)
  library(tibble, quietly = TRUE)

  library(scater, quietly = TRUE)
  library(scuttle, quietly = TRUE)

  library(ggplot2, quietly = TRUE)

  library(liana, quietly = TRUE)
  library(decoupleR, quietly = TRUE)
  c2c <- reticulate::import(module = "cell2cell")
})

rosmap_data <- liana_bysample(sce = rosmap_data,
                              method = c('natmi', 'sca', 'logfc', 
                                         'cellphonedb', 'connectome'),
                              sample_col = "individualID", # context dimension column from SCE metadata
                              idents_col = "cell.type", # cell types column from SCE metadata
                              resource = 'Consensus',
                              expr_prop = 0.1, # must be expressed in expr_prop fraction of cells
                              min_cells = 5,
                              assay.type = 'logcounts', # run on log- and library-normalized counts
                              aggregate_how = 'both', # aggregate magnitude and specificity
                              verbose = TRUE,
                              inplace = TRUE,
                              permutation.params=list(nperms=100))

method = 'No_Layer'
out.dir = file.path(res.dir, method)

if (!dir.exists(out.dir)){
  dir.create(out.dir, recursive = T)
}

saveRDS(rosmap_data@metadata[['liana_res']],
        file = file.path(out.dir,
                         paste0('liana_res_batch', batch,'.rds')))


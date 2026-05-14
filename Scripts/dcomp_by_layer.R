# load in arguments
args=(commandArgs(TRUE))
print(args)

if(length(args)==0) {
  stop("Error: No arguments supplied!")
} else {
  n_boot = as.numeric(args[[1]])
  n_thread = as.numeric(args[[2]])
  n_permute = as.numeric(args[[3]])
  index = as.numeric(args[[4]])
}

methods <- c('logfc.logfc_comb', 'cellphonedb.lr.mean', 
             'natmi.edge_specificity', 'natmi.prod_weight')
layers <- 0:7
combinations_df <- expand.grid(Method = methods, Layer = layers)

method = combinations_df[index, 'Method']
layer = combinations_df[index, 'Layer']


# Load required libraries
library(readr)
library(readxl)
library(dplyr)
library(tensor)
library(ggplot2)
set.seed(1217)
source('~/projects/Projects/STDCC/Package/STACCato/R/dcomp.R')

############# Set Up ############################
# Define working directories
wk.dir <- "~/projects/Projects/C2C_ROSMAP/"
data.dir <- file.path(wk.dir, "Data/DLPFC_ScRNA", method)
out.dir <- file.path(wk.dir, "Results", paste0("Layer_", layer), method)
figure.out.dir <- file.path(out.dir, 'Figures')

# Create output directories if they do not exist
if (!dir.exists(out.dir)) {
  dir.create(out.dir, recursive = TRUE)
}
if (!dir.exists(figure.out.dir)) {
  dir.create(figure.out.dir, recursive = TRUE)
}


############# 1. Load Data #######################
##### 1.1 Load cell-cell communication tensor #####
if (layer == 0){
  tsr.path = file.path(data.dir, paste0('c2ctensor_no_layer.rds'))
} else {
  tsr.path <- file.path(data.dir, paste0('c2ctensor_layer_', layer, '.rds'))
}
c2ctensor <- readRDS(tsr.path)
dim(c2ctensor)

# Remove ligand-receptor pairs with 0 expressions in all samples
r.idx <- which(sapply(1:dim(c2ctensor)[2], function(i) mean(c2ctensor[, i, , ] == 0)) < 1)
c2ctensor <- c2ctensor[, r.idx, , ]
dim(c2ctensor)

##### 1.2 Load and process clinical variables #####
clinical.var.file <- file.path(wk.dir, 'Data/DLPFC_ScRNA/dataset_basic_processed_Feb_2024.tsv')
clinical.features <- read_tsv(clinical.var.file) %>%
  filter(cogdx != 6) %>% 
  mutate(
    NCI = ifelse(cogdx == 1, 1, 0),
    MCI = ifelse(cogdx %in% c(2, 3), 1, 0),
    AD = ifelse(cogdx %in% c(4, 5), 1, 0)
  ) %>%
  select(projid, study, age_death, educ, msex, 
         apoe_E2, apoe_E4, TOMM40_VL, TOMM40_L, TOMM40_S, 
         NCI, MCI, AD)

# Additional clinical data from Excel
long_742_path <- file.path(wk.dir, "Data/DLPFC_ScRNA/dataset_742_long_06-07-2022.xlsx")
long_742 <- read_xlsx(long_742_path) %>%
  group_by(projid) %>%
  slice_max(fu_year, n = 1) %>%
  select(projid, study, ad_rx, lipid_lowering_nonstatin_rx, diuretic_rx)

# Merge clinical data frames
clinical.features <- merge(clinical.features, long_742, by = c('projid', 'study'))

# Additional merge with ROSMAP clinical data
temp <- read.csv(file.path(wk.dir, 'Data/DLPFC_ScRNA/ROSMAP_clinical.csv'))
clinical.features <- merge(clinical.features, temp[, c('projid', 'individualID')], by = 'projid')
clinical.features = clinical.features[complete.cases(clinical.features),]

##### 1.3 find samples with scRNA-seq data and clinical data ######
samples = intersect(dimnames(c2ctensor)[[1]],  clinical.features$individualID)

## get clinical features for selected samples 
rownames(clinical.features) = clinical.features$individualID
sub.cov = clinical.features[samples, c('msex', 'educ', 'age_death', 
                                       'MCI', 'AD', 
                                       'apoe_E2', 'apoe_E4',
                                       'TOMM40_VL', 'TOMM40_L', 'TOMM40_S',
                                       'ad_rx', 'lipid_lowering_nonstatin_rx', 
                                       'diuretic_rx')]
cov.ind <- as.matrix(cbind('intercept' = rep(1, nrow(sub.cov)), 
                           sub.cov))
cov.names = colnames(cov.ind)    
print(layer)
print(table(sub.cov$AD))
print(table(sub.cov$MCI))
  

##### 1.4 Get c2c tensor for selected samples #####
c2ctensor <- c2ctensor[samples,,,]
lrs = dimnames(c2ctensor)[[2]]
senders = dimnames(c2ctensor)[[3]]
receivers = dimnames(c2ctensor)[[4]]

# check communication events with expressions = 0
mean(c2ctensor == 0) # 0.6527983
print(dim(c2ctensor))
c2ctensor <- as.tensor(c2ctensor)

############# 2. Decomposition ########
# Determine the number of components for ligand-receptor pair
r2 = cal_eigen_varexp(c2ctensor, 2, c(1,3,4), varexp = 1)
# Determine the number of components for sender cell type
r3 = cal_eigen_varexp(c2ctensor, 3, c(1,2,4), varexp = 1)
# Determine the number of components for receiver cell type
r4 = cal_eigen_varexp(c2ctensor, 4, c(1,2,3), varexp = 1)
r = c(ncol(cov.ind), r2$rank, r3$rank, r4$rank)

pdf(file.path(figure.out.dir, 'r_lr.pdf'), 
    height = 4, width = 8)
plot(r2$p)
dev.off()

pdf(file.path(figure.out.dir, 'r_sender.pdf'), 
    height = 4, width = 8)
plot(r3$p)
dev.off()

pdf(file.path(figure.out.dir, 'r_receiver.pdf'), 
    height = 4, width = 8)
plot(r4$p)
dev.off()

# STACCato Decomposition
staccato_all_cov = staccato(tsr=c2ctensor,
                            X_covar1=cov.ind,
                            lr.names = lrs,
                            sender.names = senders,
                            receiver.names = receivers,
                            core_shape = r)

saveRDS(staccato_all_cov, 
        file.path(out.dir, 
                  'staccato_all_cov.rds'))


# Bootstrap 
P = boot_p(n_boot = n_boot,
           dcomp_res = staccato_all_cov,
           n_thread = n_thread,
           lr.names = lrs,
           sender.names = senders,
           receiver.names = receivers)

saveRDS(P, 
        file.path(out.dir,
                  'staccato_all_cov_P.rds'))


######### Prepare input for GSEA
permute.out.dir <- file.path(out.dir, 'Permutation')
if (!dir.exists(permute.out.dir)) {
  dir.create(permute.out.dir, recursive = TRUE)
}

transform_disease_effect <- function(data, disease_var, out_dir, idx) {
  disease_eff <- get_full_effect(data$C_ts, var = disease_var, val = 'effect')
  disease_eff_wide <- disease_eff %>%
    mutate(CellPair = paste0(Sender, ' - ', Receiver)) %>%
    dplyr::select(LR, CellPair, effect) %>%
    dcast(., LR ~ CellPair)
  
  write.table(disease_eff_wide, 
              file.path(out_dir, 
                        paste0(disease_var, '_Eff_', idx, '.txt')),
              col.names = TRUE,
              row.names = FALSE,
              sep = '\t',
              quote = FALSE)
}

transform_disease_effect(staccato_all_cov, "AD",
                         permute.out.dir, idx = 0)
transform_disease_effect(staccato_all_cov, "MCI",
                         permute.out.dir, idx = 0)

permutation = function(idx){
  
  rownames(clinical.features) = clinical.features$individualID
  sub.cov = clinical.features[samples, ]
  
  sub.cov = sub.cov %>%
    mutate(Status = case_when(
      NCI == 1 ~ 'NCI',
      MCI == 1 ~ 'MCI',
      AD == 1 ~ 'AD'
    )) %>% 
    mutate(Status = sample(Status, size = length(Status), replace = F),
           MCI = ifelse(Status == 'MCI', 1, 0),
           AD = ifelse(Status == 'AD', 1, 0),
           NCI = ifelse(Status == 'NCI', 1, 0))
    
  sub.cov = sub.cov[, c('msex', 'educ', 'age_death',
                        'MCI', 'AD',
                        'apoe_E2', 'apoe_E4',
                        'TOMM40_VL', 'TOMM40_L', 'TOMM40_S',
                        'ad_rx', 'lipid_lowering_nonstatin_rx',
                        'diuretic_rx')]
    
  cov.ind <- as.matrix(cbind('intercept' = rep(1, nrow(sub.cov)),
                             sub.cov))
  r = c(ncol(cov.ind), r2$rank, r3$rank, r4$rank)
  
  ######## STACCato Decomposition ################
  staccato_all_cov = staccato(tsr=c2ctensor,
                              X_covar1=cov.ind,
                              lr.names = lrs,
                              sender.names = senders,
                              receiver.names = receivers,
                              core_shape = r)
  
  ######### Prepare input for GSEA
  transform_disease_effect(staccato_all_cov, "AD",
                           permute.out.dir, idx)
  transform_disease_effect(staccato_all_cov, "MCI",
                           permute.out.dir, idx)
  
}

library(parallel)
mclapply(1:n_permute, 
         permutation, 
         mc.cores = n_thread)


##### Extract estimated disease effect and p-value #####
# Function to merge effects and p-values
get_effect_and_pval <- function(B, P, var) {
  eff <- get_full_effect(B, var = var, val = 'effect')
  pval <- get_full_effect(P, var = var, val = 'pval')
  eff_pval <- merge(eff, pval, by = c('LR', 'Sender', 'Receiver'))
  return(eff_pval)
}

# Calculate effects and p-values for AD and MCI
AD_eff_pval <- get_effect_and_pval(B = staccato_all_cov$C_ts, 
                                   P = P, 
                                   var = 'AD')
MCI_eff_pval <- get_effect_and_pval(B = staccato_all_cov$C_ts, 
                                    P = P, 
                                    var = 'MCI')

# Save effects and p-values
write.table(AD_eff_pval, 
            file = file.path(out.dir, 'AD_eff_pval.txt'), 
            sep = '\t', row.names = FALSE, quote = FALSE)
write.table(MCI_eff_pval, 
            file = file.path(out.dir, 'MCI_eff_pval.txt'), 
            sep = '\t', row.names = FALSE, quote = FALSE)

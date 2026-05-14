library(dplyr)
library(readr)
library(readxl)

wk.dir <- "~/projects/Projects/C2C_ROSMAP/"
data.dir <- file.path(wk.dir, "Data/DLPFC_ScRNA")
method <- "cellphonedb.lr.mean"

# Load clinical variables (same processing as dcomp_by_layer.R)
clinical.features <- read_tsv(file.path(data.dir, 'dataset_basic_processed_Feb_2024.tsv')) %>%
  filter(cogdx != 6) %>%
  mutate(
    NCI = ifelse(cogdx == 1, 1, 0),
    MCI = ifelse(cogdx %in% c(2, 3), 1, 0),
    AD = ifelse(cogdx %in% c(4, 5), 1, 0)
  ) %>%
  select(projid, study, age_death, educ, msex,
         apoe_E2, apoe_E4, TOMM40_VL, TOMM40_L, TOMM40_S,
         NCI, MCI, AD)

long_742 <- read_xlsx(file.path(data.dir, 'dataset_742_long_06-07-2022.xlsx')) %>%
  group_by(projid) %>%
  slice_max(fu_year, n = 1) %>%
  select(projid, study, ad_rx, lipid_lowering_nonstatin_rx, diuretic_rx)

clinical.features <- merge(clinical.features, long_742, by = c('projid', 'study'))

temp <- read.csv(file.path(data.dir, 'ROSMAP_clinical.csv'))
clinical.features <- merge(clinical.features, temp[, c('projid', 'individualID')], by = 'projid')
clinical.features <- clinical.features[complete.cases(clinical.features), ]

# Collect info for each layer
results <- list()

for (layer in 0:7) {
  # Load tensor
  if (layer == 0) {
    tsr.path <- file.path(data.dir, method, 'c2ctensor_no_layer.rds')
  } else {
    tsr.path <- file.path(data.dir, method, paste0('c2ctensor_layer_', layer, '.rds'))
  }
  c2ctensor <- readRDS(tsr.path)
  dim_before <- dim(c2ctensor)

  # Remove LR pairs with 0 expressions in all samples
  r.idx <- which(sapply(1:dim(c2ctensor)[2], function(i) mean(c2ctensor[, i, , ] == 0)) < 1)
  c2ctensor <- c2ctensor[, r.idx, , ]
  dim_after <- dim(c2ctensor)

  # Find overlapping samples
  samples <- intersect(dimnames(c2ctensor)[[1]], clinical.features$individualID)
  rownames(clinical.features) <- clinical.features$individualID
  sub.cov <- clinical.features[samples, ]

  # Count significant CCC events (top 5% by effect + p < 0.05)
  # Uses slice_head(prop = 0.05) to match plot.R logic
  res.dir <- file.path(wk.dir, "Results", paste0("Layer_", layer), method)
  ad_eff <- read.table(file.path(res.dir, 'AD_eff_pval.txt'),
                       sep = '\t', header = TRUE)
  n_sig <- ad_eff %>%
    arrange(desc(abs(effect))) %>%
    slice_head(prop = 0.05) %>%
    filter(pval < 0.05) %>%
    nrow()

  results[[length(results) + 1]] <- data.frame(
    Layer = ifelse(layer == 0, "Layer-independent",
                   ifelse(layer == 7, "WM", paste0("Layer ", layer))),
    N_Samples = length(samples),
    N_ADD = sum(sub.cov$AD),
    N_MCI = sum(sub.cov$MCI),
    N_NCI = sum(sub.cov$NCI),
    N_Cell_Types = dim_after[3],
    N_LR_Pairs = dim_after[2],
    N_Sig_CCC = n_sig
  )
}

table_s1 <- bind_rows(results)

out.path <- file.path(wk.dir, "Results/Table_S1.txt")
write.table(table_s1, out.path, sep = '\t', row.names = FALSE, quote = FALSE)

cat("\nTable S1:\n")
print(table_s1)
cat("\nSaved to:", out.path, "\n")

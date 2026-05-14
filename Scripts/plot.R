library(ggplot2)
library(viridis)
library(igraph)
library(ggraph)
library(scatterpie)
library(gridExtra)
library(CCPlotR)
library(circlize)

source('~/projects/Projects/STDCC/Package/STACCato/R/dcomp.R')

colours = c("Astrocyte" = "#009292FF",
            "Excitatory Neurons" = "#490092FF",
            "Inhibitory Neurons" = "#6DB6FFFF",
            "Microglia" = "#920000FF",
            "Oligodendrocytes" = "#FFFF6DFF",
            "OPCs" = "#FFB6DBFF")
n_top_ints = 50

cells = c("Astrocyte", "Excitatory Neurons", "Inhibitory Neurons",
          "Microglia", "OPCs", "Oligodendrocytes")
labels = c('Ast', "Ex", "In", "Mic", "OPCs", "Oli")

wk.dir = "~/projects/Projects/C2C_ROSMAP/"

####### Create example data #########

set.seed(123)  # for reproducibility

data <- data.frame(
  Category = factor(rep(names(colours), each = 10)),
  Value = runif(60)
)

# Plot the data using a bar plot
p <- ggplot(data, aes(x = Category, y = Value, fill = Category)) +
  geom_bar(stat = "identity", position = "dodge") +  # using bars with actual values
  scale_fill_manual(values = colours) +
  theme_bw() +
  theme(legend.title = element_text(size = 20),
        legend.text = element_text(size = 15)) +
  labs(fill = "Cell Type")  # Customizing the fill legend title 
my_legned = ggpubr::get_legend(p)

method = 'cellphonedb.lr.mean'

figure.out.dir = file.path(wk.dir, 'Results/Figures', method)

if (dir.exists(figure.out.dir) == FALSE){
  dir.create(figure.out.dir)
}

# #### Get number of cells in Section 2.2 ####
# library(dplyr)
# library(readxl)
# library(readr)
# layer.info.dir = "~/projects/Projects/C2C_ROSMAP/Data/DLPFC_ScRNA"
# layer.path = file.path(layer.info.dir, "layer_predict_400_151673_all.txt")
# layers = read.table(layer.path, sep = '\t', header = T)
# 
# # Samples with clinical features 
# clinical.var.file <- file.path(wk.dir, 'Data/DLPFC_ScRNA/dataset_basic_processed_Feb_2024.tsv')
# clinical.features <- read_tsv(clinical.var.file) %>%
#   filter(cogdx != 6) %>% 
#   mutate(
#     NCI = ifelse(cogdx == 1, 1, 0),
#     MCI = ifelse(cogdx %in% c(2, 3), 1, 0),
#     AD = ifelse(cogdx %in% c(4, 5), 1, 0)
#   ) %>%
#   select(projid, study, age_death, educ, msex, 
#          apoe_E2, apoe_E4, TOMM40_VL, TOMM40_L, TOMM40_S, 
#          NCI, MCI, AD)
# 
# # Additional clinical data from Excel
# long_742_path <- file.path(wk.dir, "Data/DLPFC_ScRNA/dataset_742_long_06-07-2022.xlsx")
# long_742 <- read_xlsx(long_742_path) %>%
#   group_by(projid) %>%
#   slice_max(fu_year, n = 1) %>%
#   dplyr::select(projid, study, ad_rx, lipid_lowering_nonstatin_rx, diuretic_rx)
# 
# # Merge clinical data frames
# clinical.features <- merge(clinical.features, long_742, by = c('projid', 'study'))
# 
# # Additional merge with ROSMAP clinical data
# temp <- read.csv(file.path(wk.dir, 'Data/DLPFC_ScRNA/ROSMAP_clinical.csv'))
# clinical.features <- merge(clinical.features, temp[, c('projid', 'individualID')], by = 'projid')
# clinical.features = clinical.features[complete.cases(clinical.features),]
# 
# sum(clinical.features$individualID %in% layers$individualID)
# # 395 samples with cell type annotations and clinical features
# 
# layers_395 = layers[layers$individualID %in% clinical.features$individualID, ]
# print(nrow(layers_395))
# 
# 
# #### Table 1 ####
# for (layer in 1:7){
#   ############# 1. Load Data #######################
#   ##### 1.1 Load cell-cell communication tensor #####
#   if (layer == 0){
#     tsr.path = file.path(data.dir, paste0('c2ctensor_no_layer.rds'))
#   } else {
#     tsr.path <- file.path(data.dir, paste0('c2ctensor_layer_', layer, '.rds'))
#   }
#   c2ctensor <- readRDS(tsr.path)
#   
#   # Remove ligand-receptor pairs with 0 expressions in all samples
#   r.idx <- which(sapply(1:dim(c2ctensor)[2], function(i) mean(c2ctensor[, i, , ] == 0)) < 1)
#   c2ctensor <- c2ctensor[, r.idx, , ]
#   
#   ##### 1.2 Load and process clinical variables #####
#   clinical.var.file <- file.path(wk.dir, 'Data/DLPFC_ScRNA/dataset_basic_processed_Feb_2024.tsv')
#   clinical.features <- read_tsv(clinical.var.file) %>%
#     filter(cogdx != 6) %>% 
#     mutate(
#       NCI = ifelse(cogdx == 1, 1, 0),
#       MCI = ifelse(cogdx %in% c(2, 3), 1, 0),
#       AD = ifelse(cogdx %in% c(4, 5), 1, 0)
#     ) %>%
#     select(projid, study, age_death, educ, msex, 
#            apoe_E2, apoe_E4, TOMM40_VL, TOMM40_L, TOMM40_S, 
#            NCI, MCI, AD)
#   
#   # Additional clinical data from Excel
#   long_742_path <- file.path(wk.dir, "Data/DLPFC_ScRNA/dataset_742_long_06-07-2022.xlsx")
#   long_742 <- read_xlsx(long_742_path) %>%
#     group_by(projid) %>%
#     slice_max(fu_year, n = 1) %>%
#     select(projid, study, ad_rx, lipid_lowering_nonstatin_rx, diuretic_rx)
#   
#   # Merge clinical data frames
#   clinical.features <- merge(clinical.features, long_742, by = c('projid', 'study'))
#   
#   # Additional merge with ROSMAP clinical data
#   temp <- read.csv(file.path(wk.dir, 'Data/DLPFC_ScRNA/ROSMAP_clinical.csv'))
#   clinical.features <- merge(clinical.features, temp[, c('projid', 'individualID')], by = 'projid')
#   clinical.features = clinical.features[complete.cases(clinical.features),]
#   
#   ##### 1.3 find samples with scRNA-seq data and clinical data ######
#   samples = intersect(dimnames(c2ctensor)[[1]],  clinical.features$individualID)
#   
#   ## get clinical features for selected samples 
#   rownames(clinical.features) = clinical.features$individualID
#   sub.cov = clinical.features[samples, c('msex', 'educ', 'age_death', 
#                                          'MCI', 'AD', 
#                                          'apoe_E2', 'apoe_E4',
#                                          'TOMM40_VL', 'TOMM40_L', 'TOMM40_S',
#                                          'ad_rx', 'lipid_lowering_nonstatin_rx', 
#                                          'diuretic_rx')]
#   cov.ind <- as.matrix(cbind('intercept' = rep(1, nrow(sub.cov)), 
#                              sub.cov))
#   cov.names = colnames(cov.ind)    
#   print(layer)
#   print(table(sub.cov$AD))
#   print(table(sub.cov$MCI))
#   
#   c2ctensor <- c2ctensor[samples,,,]
#   print(dim(c2ctensor))
# }
# 


#### Get all effects #####

all_eff_pval = NULL

for (layer in c(0:7)){
  
  
  res.dir = file.path(wk.dir, paste0("Results/Layer_", layer), method)
  
  
  temp_AD_eff_pval = read.table(file.path(res.dir, 'AD_eff_pval.txt'),
                                sep = '\t',
                                header = T) %>% 
    mutate(Layer = layer,
           Var = "AD")
  
  temp_MCI_eff_pval = read.table(file.path(res.dir, 'MCI_eff_pval.txt'),
                                 sep = '\t',
                                 header = T) %>% 
    mutate(Layer = layer,
           Var = "MCI")
  
  all_eff_pval = rbind(all_eff_pval, temp_AD_eff_pval)
  all_eff_pval = rbind(all_eff_pval, temp_MCI_eff_pval)
  
}

write.table(all_eff_pval,
            file = file.path(figure.out.dir, 'all_eff_pval.txt'),
            sep = '\t',
            row.names = F,
            quote = F)

all_eff_pval = all_eff_pval %>% 
  mutate(label = ifelse(Layer == 0,
                        paste0("No Layer: ", Var),
                        paste0("Layer ", Layer, ": ", Var)))


head(all_eff_pval)

#### Figure 1A, 1B ###########

# read in layer information 
res.dir = "~/projects/Projects/C2C_ROSMAP/Data/DLPFC_ScRNA"
layer.summary.path = file.path(res.dir, "layer_predict_summary.txt")
layer.summary = read.table(layer.summary.path, sep = '\t', header = T)

# plot
F1_A = ggplot(layer.summary, aes(x=factor(layer,
                                       label = c(1:6, 'WM')), y=Count, col = factor(layer))) + 
  geom_boxplot() +
  labs(x = 'Layer', y = 'Cell Counts') + 
  theme_classic() +
  theme(text = element_text(size = 12, face="bold"), legend.position = 'none')


cell.type.summary.path = file.path(res.dir,
                                   "layer_predict_cell_type_proportions.txt")
cell.type.summary = read.table(cell.type.summary.path, sep = '\t', header = T)

layer.labs <- c(paste('Layer', 1:6), 'WM')
names(layer.labs) <- 1:7

colours = c("Astrocyte" = "#009292FF",
            "Excitatory Neurons" = "#490092FF",
            "Inhibitory Neurons" = "#6DB6FFFF",
            "Microglia" = "#920000FF",
            "Oligodendrocytes" = "#FFB6DBFF",
            "OPCs" = "#FFFF6DFF")

F1_B = ggplot(cell.type.summary, aes(x=cell.type, y=Proportions, fill=cell.type)) + 
  geom_boxplot(outlier.size = 0.2) + 
  facet_wrap(~layer, ncol = 7,
             labeller = labeller(layer = layer.labs)) +
  scale_fill_manual(values = colours,
                    labels = c('Ast', 'Ex', 'In', 'Mic', 'Oli', 'OPCs')) +
  theme_bw() +
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        text = element_text(size = 12, face="bold")) +
  labs(y = 'Cell Type Proportions', fill = 'Cell Type') +
  scale_y_continuous(transform = 'sqrt')





#### Figure 1C, 1D #########

# Step 1: Group by 'label', sort by absolute value of effect, and select the top 5% rows
sig_ccc <- all_eff_pval %>%
  group_by(label) %>%
  arrange(desc(abs(effect))) %>%  # Sort by absolute effect in descending order
  slice_head(prop = 0.05) %>%
  filter(pval < 0.05) %>% 
  mutate(CCC = paste(Sender, Receiver, LR, sep = '-')) %>%
  ungroup()

# Step 2: Create a list of top 1000 CCCs for each label
ccc_list <- sig_ccc %>%
  group_by(label) %>%
  summarize(top_CCCs = list(CCC))

overlap_matrix <- combn(unique(sig_ccc$label), 2, function(x) {
  label1 <- ccc_list %>% filter(label == x[1]) %>% pull(top_CCCs) %>% unlist()
  label2 <- ccc_list %>% filter(label == x[2]) %>% pull(top_CCCs) %>% unlist()
  length(intersect(label1, label2))/length(union(label1, label2))
}, simplify = FALSE)

overlap_df <- data.frame(t(combn(unique(sig_ccc$label), 2)), overlap = unlist(overlap_matrix))
colnames(overlap_df) <- c("Label1", "Label2", "Overlap")

overlap_df = overlap_df %>% 
  mutate(Group1 = ifelse(grepl("AD", Label1), 'AD', 'MCI'),
         Group2 = ifelse(grepl("AD", Label2), 'AD', 'MCI'),
         Group = paste(Group1, Group2, sep = '-'))


df_compare_no_layer_to_layers = overlap_df %>% 
  filter(Label2 == 'No Layer: AD', Group == 'AD-AD') %>% 
  mutate(Label1 = sapply(strsplit(Label1, ":", fixed = TRUE), "[", 1),
         Label2 = sapply(strsplit(Label2, ":", fixed = TRUE), "[", 1))
df_compare_no_layer_to_layers$Label1 = factor(df_compare_no_layer_to_layers$Label1, labels = c(1:6, 'WM'))

F1_C = ggplot(data=df_compare_no_layer_to_layers, aes(x=Label1, y=Overlap, fill = factor(Label1))) +
  geom_bar(stat="identity")+
  theme_classic() +
  theme(legend.position = 'none', 
        text = element_text(size=12, face='bold')) +
  xlab('Layer') + ylab('Jaccard Index')


F1_D = ggplot(overlap_df %>% 
             filter(Label2 != 'No Layer: AD', Group == 'AD-AD') %>% 
             mutate(Label1 = sapply(strsplit(Label1, ":", fixed = TRUE), "[", 1),
                    Label2 = sapply(strsplit(Label2, ":", fixed = TRUE), "[", 1)) %>% 
             mutate(Label2 = factor(Label2, labels = c(paste('Layer', 2:6), 'WM'))), 
           aes(Label1, Label2, fill = Overlap)) +
  geom_tile(color = "white") +
  scale_fill_gradient(name = 'Jaccard \n Index', low = "white", high = "red", limits = c(0, 1)) + 
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 12, face = "bold")) +
  labs(x = "", y = "")  +
  geom_text(aes(label = sprintf("%.2f", Overlap)), color = "black")

F1 = grid.arrange(F1_A + labs(tag = 'A'), 
                  F1_B + labs(tag = 'B'), 
                  F1_C + labs(tag = 'C'), 
                  F1_D + labs(tag = 'D'), 
                  ncol = 3,
                  widths = c(1.1, 1.1, 1),
                  layout_matrix = rbind(c(1, 3, 4),
                                        c(2, 2, 2)))
ggsave(file.path(figure.out.dir,
                 'Figure1.png'),
       F1,
       height = 8, width = 18)

#### Figure S1 ########
# Apply the top 5% cutoff using the 95th percentile
all_eff_pval_to_plot <- all_eff_pval %>%
  group_by(label) %>%
  mutate(
    # Calculate the 95th percentile of the absolute effect sizes
    eff_cutoff = quantile(abs(effect), 0.95),
    # Classify the direction of the effect based on the cutoff
    Direction = case_when(
      effect >= eff_cutoff ~ "Up",  # Upregulated if effect is greater than or equal to the 95th percentile
      effect <= -eff_cutoff ~ "Down",  # Downregulated if effect is less than or equal to the negative 95th percentile
      TRUE ~ "Not Significant"  # Otherwise, not significant
    )
  ) %>%
  ungroup() %>%  # Remove grouping
  mutate(
    Direction = factor(Direction, levels = c("Down", "Up", "Not Significant"))
  )

# For AD
ad_data <- all_eff_pval_to_plot[all_eff_pval_to_plot$Var == "AD", ] %>% 
  mutate(Layer = factor(Layer,
                        levels = c(0:7), 
                        labels = c('Layer-independent',
                                   paste0('Layer ', 1:6),
                                   'White Matter')))

# Summarize if necessary (optional, depending on what you want to display)
summary_eff_ad = ad_data %>%
  group_by(Layer) %>%
  summarise(
    eff_cutoff = quantile(abs(effect), 0.95)  # Summarize the 95th percentile cutoff for each label
  )

FS_1 <- ggplot(ad_data, aes(x=effect, y=-1 * log10(pval), col=Direction)) + 
  geom_point() + 
  scale_color_manual(values=c("blue", "red", "black")) + 
  facet_wrap(~Layer, ncol = 2) + 
  labs(x='Estimated ADD Effects', y='-log10(p-value)') + 
  theme_linedraw() + 
  theme(text = element_text(size = 18, face='bold'),
        legend.position = 'bottom') + 
  geom_vline(data=summary_eff_ad, aes(xintercept=eff_cutoff), col="red", linetype="dashed") + 
  geom_vline(data=summary_eff_ad, aes(xintercept=-1 * eff_cutoff), col="red", linetype="dashed") + 
  geom_hline(yintercept = -1 * log(0.05, base = 10), color = "red", linetype = "dashed") +
  scale_x_continuous(breaks = c(round(min(ad_data$effect), 2), 
                                -0.05, 
                                0, 
                                0.05, 
                                round(max(ad_data$effect),2)), 
                     limits = c(round(min(ad_data$effect), 2) - 0.01, 
                                round(max(ad_data$effect),2) + 0.01)) +
  ggtitle("")


ggsave(file.path(figure.out.dir, 
                 'FS_1.png'), 
       FS_1,
       height = 14, width = 14)

#### Figure S4 ############

# For MCI
mci_data <- all_eff_pval_to_plot[all_eff_pval_to_plot$Var == "MCI", ]  %>% 
  mutate(Layer = factor(Layer,
                        levels = c(0:7), 
                        labels = c('Layer-independent',
                                   paste0('Layer ', 1:6),
                                   'White Matter')))
summary_eff_mci = mci_data %>%
  group_by(Layer) %>%
  summarise(
    eff_cutoff = quantile(abs(effect), 0.95)  # Summarize the 95th percentile cutoff for each label
  )

FS_4 <- ggplot(mci_data, aes(x=effect, y=-1 * log10(pval), col=Direction)) + 
  geom_point() + 
  scale_color_manual(values=c("blue", "red", "black")) + 
  facet_wrap(~Layer, ncol = 2) + 
  labs(x='Estimated MCI Effects', y='-log10(p-value)') + 
  theme_linedraw() + 
  theme(text = element_text(size = 15, face='bold'),
        legend.position = 'bottom') + 
  geom_vline(data=summary_eff_mci, aes(xintercept=eff_cutoff), col="red", linetype="dashed") + 
  geom_vline(data=summary_eff_mci, aes(xintercept=-1 * eff_cutoff), col="red", linetype="dashed") + 
  geom_hline(yintercept = -1 * log(0.05, base = 10), color = "red", linetype = "dashed") +
  scale_x_continuous(breaks = c(round(min(mci_data $effect), 2), 
                                -0.05, 
                                0, 
                                0.05, 
                                round(max(mci_data$effect),2)), 
                     limits = c(round(min(mci_data$effect), 2) - 0.01, 
                                round(max(mci_data$effect),2) + 0.01)) +
  ggtitle("")

ggsave(file.path(figure.out.dir, 
                 'FS_4.png'), 
       FS_4,
       height = 14, width = 14)

#### Figure S5 #############
df_compare_no_layer_to_layers = overlap_df %>% 
  filter(Label2 == 'No Layer: MCI', Group == 'MCI-MCI') %>% 
  mutate(Label1 = sapply(strsplit(Label1, ":", fixed = TRUE), "[", 1),
         Label2 = sapply(strsplit(Label2, ":", fixed = TRUE), "[", 1))
df_compare_no_layer_to_layers$Label1 = factor(df_compare_no_layer_to_layers$Label1, labels = c(1:6, 'WM'))

FS_5A = ggplot(data=df_compare_no_layer_to_layers, aes(x=Label1, y=Overlap, fill = factor(Label1))) +
  geom_bar(stat="identity")+
  theme_classic() +
  theme(legend.position = 'none', 
        text = element_text(size=12, face='bold')) +
  xlab('Layer') + ylab('Jaccard Index')

FS_5B = ggplot(overlap_df %>% 
             filter(Label2 != 'No Layer: MCI', Group == 'MCI-MCI') %>% 
             mutate(Label1 = sapply(strsplit(Label1, ":", fixed = TRUE), "[", 1),
                    Label2 = sapply(strsplit(Label2, ":", fixed = TRUE), "[", 1)) %>% 
             mutate(Label2 = factor(Label2, labels = c(paste('Layer', 2:6), 'WM'))), 
           aes(Label1, Label2, fill = Overlap)) +
  geom_tile(color = "white") +
  scale_fill_gradient(name = 'Jaccard \n Index', low = "white", high = "red", limits = c(0, 1)) + 
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 12, face = "bold")) +
  labs(x = "", y = "")  +
  geom_text(aes(label = sprintf("%.2f", Overlap)), color = "black")


FS_5 = grid.arrange(FS_5A + labs(tag = 'A'), 
                  FS_5B + labs(tag = 'B'), 
                  ncol = 2)
ggsave(file.path(figure.out.dir,
                 'FS_5.png'),
       FS_5,
       height = 4, width = 10)

#### Figure 2 ####

# Filter top 50 positive and top 50 negative in the no-layer (Layer == 0)
nolayer_top_pos = sig_ccc %>%   
  filter(Layer == 0, Var == "AD", effect > 0) %>%   
  arrange(desc(effect)) %>%  
  slice_head(n = 50) %>%   
  mutate(source = Sender, 
         target = Receiver, 
         ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
         score = effect) %>%   
  mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))

nolayer_top_neg = sig_ccc %>%   
  filter(Layer == 0, Var == "AD", effect < 0) %>%   
  arrange(effect) %>%  
  slice_head(n = 50) %>%   
  mutate(source = Sender, 
         target = Receiver, 
         ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
         score = effect) %>%   
  mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))

# Combine positive and negative from no-layer results
nolayer_top = bind_rows(nolayer_top_pos, nolayer_top_neg)

# Add effect direction category based on no-layer results (Layer == 0)
nolayer_top = nolayer_top %>%
  mutate(effect_category = ifelse(effect > 0, "Positive", "Negative"))

# Filter `tmp` based on the top 50 positive and top 50 negative CCC from no-layer results
tmp_pos = all_eff_pval %>%   
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%   
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%   
  filter(Var == "AD", CCC %in% nolayer_top$CCC[nolayer_top$effect > 0]) %>%   
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels)) %>%   
  mutate(cells = paste(Sender, Receiver, sep = '-'))


min_eff = min(tmp_pos$effect)
max_eff = max(tmp_pos$effect)

# Plot the data, faceting by Layer and effect direction from no-layer results
p_pos = ggplot(tmp_pos %>%               
             mutate(Layer = factor(Layer, 
                                   levels = c(0:7), 
                                   labels = c('Layer-independent',
                                              paste0('Layer ', 1:6),
                                              'White Matter'))), 
           aes(x = cells, y = LR, col = effect)) +   
  geom_point(size = 4) +   
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +    
  scale_colour_gradient2(name = 'Estimated \n ADD Effect',
                         low = "blue", high = "red", mid = "white", 
                         midpoint = 0, 
                         limits = c(min_eff, max_eff)) +   
  theme_linedraw() +   
  theme(axis.text.x = element_text(angle = 45, hjust = 1),         
        text = element_text(size = 17, face='bold'),
        legend.margin = margin(0, 15, 0, 0)) +   
  labs(x = '', y = '', fill = 'Effect') +   
  facet_wrap(~Layer,
             ncol = 4) 



# Filter `tmp` based on the top 50 positive and top 50 negative CCC from no-layer results
tmp_neg = all_eff_pval %>%   
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%   
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%   
  filter(Var == "AD", CCC %in% nolayer_top$CCC[nolayer_top$effect < 0]) %>%   
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels)) %>%   
  mutate(cells = paste(Sender, Receiver, sep = '-'))


min_eff = min(tmp_neg$effect)
max_eff = max(tmp_neg$effect)

# Plot the data, faceting by Layer and effect direction from no-layer results
p_neg = ggplot(tmp_neg %>%               
             mutate(Layer = factor(Layer, 
                                   levels = c(0:7), 
                                   labels = c('Layer-independent',
                                              paste0('Layer ', 1:6),
                                              'White Matter'))), 
           aes(x = cells, y = LR, col = effect)) +   
  geom_point(size = 4) +   
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +    
  scale_colour_gradient2(name = 'Estimated \n ADD Effect',
                         low = "blue", high = "red", mid = "white", 
                         midpoint = 0, 
                         limits = c(min_eff, max_eff)) +   
  theme_linedraw() +   
  theme(axis.text.x = element_text(angle = 45, hjust = 1),         
        text = element_text(size = 17, face='bold'),
        legend.margin = margin(0, 15, 0, 0)) +   
  labs(x = '', y = '', fill = 'Effect') +   
  facet_wrap(~Layer,
             ncol = 4) 


F2 = grid.arrange(p_pos + labs(tag = 'A'), 
                          p_neg + labs(tag = 'B'), 
                          nrow = 2, heights = c(0.4, 0.6))

# Save the combined plot
ggsave(file.path(figure.out.dir, 
                 'Figure2.png'), 
       F2, height = 24, width = 20,  dpi = 300)

#### Figure 3, Figure S6  ########


tmp_sig_eff_with_layer  = sig_ccc %>% 
  mutate(source = factor(Sender, levels = cells, labels = labels),
         target = factor(Receiver, levels = cells, labels = labels), 
         ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
         score = effect) %>% 
  select(source, target, ligand, receptor, score, Layer, Var) 


label_colours = c("Ast" = "#009292FF",
                  "Ex" = "#490092FF",
                  "In" = "#6DB6FFFF",
                  "Mic" = "#920000FF",
                  "Oli" = "#FFFF6DFF",
                  "OPCs" = "#FFB6DBFF")

my_circos = function(cc_df, cex, direction){
  
  input_df <- cc_df %>% mutate(source = factor(source), 
                               target = factor(target)) %>% group_by(source, target) %>% 
    tally()
  

  cell_cols = label_colours
  
  par(cex = cex)
  chordDiagram(input_df, scale = FALSE, grid.col = cell_cols, 
               annotationTrack = c("grid", "name"), directional = 1, 
               direction.type = c("arrows", "diffHeight"), link.arr.type = "big.arrow", 
               link.arr.length = 0.1, diffHeight = -mm_h(0.5), 
               preAllocateTracks = list(track.height = mm_h(10), 
                                        track.margin = c(mm_h(2), -mm_h(4))))
  mtext(paste0(direction, ' (n=', sum(input_df$n), ')'), 
        side = 3, line = -1, at = 0, cex = 2)
  
}

cell_type_communications_combined_plot = function(var, title) {
  
  # Define the output file for the combined plot
  png(file.path(figure.out.dir, paste0(title, '.png')),
      width = 2400, height = 2000)  # Adjust dimensions as needed
  
  # Set up a 4x2 grid for 8 plots
  par(mfrow = c(4, 4))
  
  letters_A_to_H <- LETTERS[1:8]
  
  # Loop over the layers to create each plot
  for (layer in c(0, 1:7)) {
    
    # Plot Positive direction
    my_circos(tmp_sig_eff_with_layer %>% filter(score > 0, 
                                                Var == var, 
                                                Layer == layer),
              cex = 1.8,
              direction = 'Positive')
    
    if (layer == 0){
      tag = paste0(letters_A_to_H[1], ' (Layer-independent)')
    } else if (layer == 7) {
      tag = paste0(letters_A_to_H[layer+1], ' (White Matter)')
    } else {
      tag = paste0(letters_A_to_H[layer+1], ' (Layer ', layer, ')')
    }
    
    mtext(tag, 
          side = 3, line = 0, at = -0.8, cex = 2, font = 2, color = 'blue')
    
    circos.clear()  # Clear circos plot before the next one
    
    # Plot Negative direction
    my_circos(tmp_sig_eff_with_layer %>% filter(score < 0, 
                                                Var == var, 
                                                Layer == layer),
              cex = 1.8,
              direction = 'Negative')
    
    circos.clear()  # Clear circos plot before the next one
  }
  
  dev.off()  # Close the graphics device to finalize the PNG file
}

# Call the function to create the combined plot
cell_type_communications_combined_plot("AD", 'Figure_3')
# Call the function to create the combined plot
cell_type_communications_combined_plot("MCI", 'FS_6')

#### Figure 4 ####

library(readr)
# Read in the file
gwas_catalog_dir = '~/projects/Projects/C2C_ROSMAP/Data'
gwas_catalog_path = file.path(gwas_catalog_dir, 
                              'gwas-association-downloaded_2024-10-28-MONDO_0004975-withChildTraits.tsv')
data <- read_tsv(gwas_catalog_path)
x = unique(data[, "MAPPED_TRAIT"])
# Display the first few rows
gwas_ad_data <- data[data[, "MAPPED_TRAIT"] == 'Alzheimer disease',]
split_data <- unlist(strsplit(data$MAPPED_GENE[data[, "MAPPED_TRAIT"] == 'Alzheimer disease'],
                              "\\s*,\\s*|\\s*-\\s*"))

library(patchwork)
# Process for Microglia as Sender (Panel A)
layer5_sender = sig_ccc %>%
  filter(Layer == 5, Var == "AD", Sender == 'Microglia') %>%
  mutate(source = Sender,
         target = Receiver,
         ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
         score = effect) %>%
  mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))


layer5_sender_selected = layer5_sender %>%
  filter(ligand %in% split_data | receptor %in% split_data)

tmp_sender = all_eff_pval %>%
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
  filter(Var == "AD", CCC %in% layer5_sender_selected$CCC) %>%
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels),
         cells = paste(Sender, Receiver, sep = '-'))

# Process for Microglia as Receiver (Panel B)
layer5_receiver = sig_ccc %>%
  filter(Layer == 5, Var == "AD", Receiver == 'Microglia') %>%
  mutate(source = Sender,
         target = Receiver,
         ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
         score = effect) %>%
  mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))

layer5_receiver_selected = layer5_receiver %>%
  filter(ligand %in% split_data | receptor %in% split_data)

unique(rbind(unique(layer5_receiver_selected[, c('ligand', 'receptor')]),
unique(layer5_sender_selected[, c('ligand', 'receptor')])))

tmp_receiver = all_eff_pval %>%
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
  filter(Var == "AD", CCC %in% layer5_receiver_selected$CCC) %>%
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels),
         cells = paste(Sender, Receiver, sep = '-'))

# Calculate min and max effect across both datasets for consistent color scaling
min_eff = min(c(tmp_sender$effect, tmp_receiver$effect))
max_eff = max(c(tmp_sender$effect, tmp_receiver$effect))

# Plot for Sender (Panel A)
F4_A = ggplot(tmp_sender %>% filter(Layer %in% c(0, 4:6)) %>%
                    mutate(Layer = factor(Layer, levels = c(5, 0, 4, 6), 
                                          labels = c('Layer 5', 'No Layer', 'Layer 4', 'Layer 6'))),
                  aes(x = cells, y = LR, col = effect)) +
  geom_point(size = 4) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
  scale_colour_gradient2(name = 'Estimated ADD Effect',low = "blue", high = "red", mid = "white",
                         midpoint = 0, limits = c(min_eff, max_eff)) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', title = 'Layer 5 Microglia as Sender', tag = 'A') +
  facet_wrap(~Layer, ncol = 8)

# Plot for Receiver (Panel B)
F4_B = ggplot(tmp_receiver %>% filter(Layer %in% c(0, 4:6)) %>%
                      mutate(Layer = factor(Layer, levels = c(5, 0, 4, 6), 
                                            labels = c('Layer 5', 'No Layer', 'Layer 4', 'Layer 6'))),
                    aes(x = cells, y = LR, col = effect)) +
  geom_point(size = 4) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
  scale_colour_gradient2(name = 'Estimated ADD Effect', low = "blue", high = "red", mid = "white",
                         midpoint = 0, limits = c(min_eff, max_eff)) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', title = 'Layer 5 Microglia as Receiver', tag = 'B') +
  facet_wrap(~Layer, ncol = 8)

# Combine plots with shared legend and adjust legend width
F4 = (F4_A | F4_B) + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "bottom",
        legend.key.width = unit(3, "cm"))  # Adjust the width as needed

# Save the combined plot with the adjusted legend width
ggsave(file.path(figure.out.dir, 'Figure_4.png'),
       F4, height = 14, width = 20, dpi = 300)

#### Figure S2, Figure S3 ############
layer5_sender_not_selected = layer5_sender %>%
  filter(!(ligand %in% split_data | receptor %in% split_data))

tmp_sender = all_eff_pval %>%
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
  filter(Var == "AD", CCC %in% layer5_sender_not_selected$CCC) %>%
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels),
         cells = paste(Sender, Receiver, sep = '-'))

layer5_receiver_not_selected = layer5_receiver %>%
  filter(!(ligand %in% split_data | receptor %in% split_data))

tmp_receiver = all_eff_pval %>%
  mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
         receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
  mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
  filter(Var == "AD", CCC %in% layer5_receiver_not_selected$CCC) %>%
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels),
         cells = paste(Sender, Receiver, sep = '-'))

# Calculate min and max effect across both datasets for consistent color scaling
min_eff = min(c(tmp_sender$effect, tmp_receiver$effect))
max_eff = max(c(tmp_sender$effect, tmp_receiver$effect))

# Plot for Sender 
FS_2 = ggplot(tmp_sender %>% filter(Layer %in% c(0, 4:6)) %>%
                    mutate(Layer = factor(Layer, levels = c(5, 0, 4, 6), 
                                          labels = c('Layer 5', 'Layer-independent', 'Layer 4', 'Layer 6'))),
                  aes(x = cells, y = LR, col = effect)) +
  geom_point(size = 4) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
  scale_colour_gradient2(name = 'Estimated \n ADD Effect', low = "blue", high = "red", mid = "white",
                         midpoint = 0, limits = c(min_eff, max_eff)) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', title = 'Layer 5 Microglia as Sender') +
  facet_wrap(~Layer, ncol = 8)

# Plot for Receiver
FS_3 = ggplot(tmp_receiver %>% filter(Layer %in% c(0, 4:6)) %>%
                      mutate(Layer = factor(Layer, levels = c(5, 0, 4, 6), 
                                            labels = c('Layer 5', 'Layer-independent', 'Layer 4', 'Layer 6'))),
                    aes(x = cells, y = LR, col = effect)) +
  geom_point(size = 4) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
  scale_colour_gradient2(name = 'Estimated \n ADD Effect',
                         low = "blue", high = "red", mid = "white",
                         midpoint = 0, limits = c(min_eff, max_eff)) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', title = 'Layer 5 Microglia as Receiver') +
  facet_wrap(~Layer, ncol = 8)

# Save the combined plot with the adjusted legend width
ggsave(file.path(figure.out.dir, 'FS_2.png'),
       FS_2, height = 35, width = 20, dpi = 300)

# Save the combined plot with the adjusted legend width
ggsave(file.path(figure.out.dir, 'FS_3.png'),
       FS_3, height = 35, width = 20, dpi = 300)


#### Figure 5 ####

tmp_check_direction <- all_eff_pval %>%
  group_by(label) %>%
  mutate(
    eff_cutoff = quantile(abs(effect), 0.95),  # Compute 95% quantile of effect within each group
    Direction = case_when(
      effect >= eff_cutoff ~ 1,
      effect <= -1 * eff_cutoff ~ -1,
      TRUE ~ 0
    ),
    CCC = paste(Sender, Receiver, LR, sep = '-')) %>% 
  group_by(Layer, CCC) %>% 
  mutate(n = n()) %>% 
  filter(n == 2) %>%
  select(Layer, CCC, Var, effect, Direction)

AD_summary_eff = all_eff_pval %>%
  filter(Var == 'AD') %>% 
  group_by(Layer) %>%  # Replace 'group' with your actual grouping variable
  summarise(eff_cutoff = quantile(abs(effect), 0.95)) 

MCI_summary_eff = all_eff_pval %>%
  filter(Var == 'MCI') %>% 
  group_by(Layer) %>%  # Replace 'group' with your actual grouping variable
  summarise(eff_cutoff = quantile(abs(effect), 0.95)) 

# Reshape for 'effect'
wide_effect <- dcast(tmp_check_direction, CCC + Layer ~ Var, 
                     value.var = "effect")
# Reshape for 'direction'
wide_direction <- dcast(tmp_check_direction, CCC + Layer ~ Var, 
                        value.var = "Direction")
final_wide <- full_join(wide_effect, wide_direction, by = c("CCC", "Layer"),
                        suffix = c(".eff", ".direct")) %>% 
  mutate(label = case_when(
    AD.direct != 0 & MCI.direct != 0 ~ 'Both',
    AD.direct != 0 & MCI.direct == 0 ~ 'ADD only',
    AD.direct == 0 & MCI.direct != 0 ~ 'MCI only',
    TRUE ~ 'None'
  )) %>% 
  mutate(label = factor(label,
                        levels = c('None', 'MCI only',
                                   'ADD only', 'Both')))

# Assuming all necessary data (final_wide, AD_summary_eff, MCI_summary_eff) is loaded and available
layer.labs <- c(paste('Layer', 1:6), 'White Matter', 'Layer-independent')
names(layer.labs) <- c(1:7, 0)

F5 = ggplot(final_wide, aes(x=AD.eff, y=MCI.eff, colour = label)) +
  geom_point() +
  scale_color_manual(values = c(
    "Both" = "darkred",   
    "ADD only" = "dodgerblue",  
    "MCI only" = "limegreen", 
    "None" = "gray30"   
  ), name = "Significance") +
  geom_vline(xintercept=0, color="gray50") +  
  geom_hline(yintercept=0, color="gray50") +
  geom_vline(data=AD_summary_eff, aes(xintercept=-1 * eff_cutoff), 
             col="dodgerblue", linetype="dashed") +
  geom_vline(data=AD_summary_eff, aes(xintercept=eff_cutoff), 
             col="dodgerblue", linetype="dashed") +
  geom_hline(data=MCI_summary_eff, aes(yintercept=-1 * eff_cutoff), 
             col="limegreen", linetype="dashed") +
  geom_hline(data=MCI_summary_eff, aes(yintercept=eff_cutoff), 
             col="limegreen", linetype="dashed") +
  facet_wrap(~Layer, ncol = 4,
             labeller = labeller(Layer = layer.labs)) + 
  labs(x = "Estimated ADD Effect", 
       y = "Estimated MCI Effect") +
  theme_linedraw() + 
  theme(text = element_text(size = 20))

ggsave(file.path(figure.out.dir,
                 'Figure5.png'),
       F5,
       height = 9, width = 18, dpi = 300)

#### Figure S7 ###

# Filter for Layer 5 and Layer 6 where AD and MCI have opposite directions
opposite_direction_layer_5 <- final_wide %>%
  filter(Layer == 5, AD.direct != MCI.direct, AD.direct != 0, MCI.direct != 0)

opposite_direction_layer_6 <- final_wide %>%
  filter(Layer == 6, AD.direct != MCI.direct, AD.direct != 0, MCI.direct != 0)

# Combine results from Layer 5 and Layer 6
opposite_direction_events <- bind_rows(opposite_direction_layer_5, 
                                       opposite_direction_layer_6) %>%
  mutate(split_CCC = strsplit(as.character(CCC), "-")) %>%
  mutate(Sender = sapply(split_CCC, function(x) x[1]),
         Receiver = sapply(split_CCC, function(x) x[2]),
         LR = sapply(split_CCC, function(x) x[3])) %>%
  select(-split_CCC) %>%   
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels)) %>%   
  mutate(cells = paste(Sender, Receiver, sep = '-'))

opposite_direction_events_long <- opposite_direction_events %>%
  tidyr::pivot_longer(cols = c(AD.eff, MCI.eff), 
                      names_to = "Condition", 
                      values_to = "effect")

layer_labels <- c(
  `5` = "Layer 5", `6` = "Layer 6"
)

condition_labels <- c(
  "AD.eff" = "Estimated ADD Effect", "MCI.eff" = "Estimated MCI Effect"
)


FS_7 = ggplot(opposite_direction_events_long, 
           aes(x = cells, y = LR, 
               col = effect)) +
  geom_point(size = 4) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
  scale_colour_gradient2(name = 'Estimated \n Disease Effect', low = "blue", high = "red", mid = "white", 
                         midpoint = 0) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face='bold'),
        strip.text = element_text(size = 24, face = "bold")) +
  labs(x = '', y = '') +
  facet_grid(Layer~Condition, scales = 'free', space = 'free_y', 
             labeller = labeller(Layer = layer_labels, Condition = condition_labels)) 

ggsave(file.path(figure.out.dir,
                 'FS_7.png'),
       FS_7,
       height = 24, width = 24, dpi = 300)



# #### Figure S4 ####
# 
# selected_related_sig_in_layer5 = sig_ccc %>%
#   mutate(source = Sender,
#          target = Receiver,
#          ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
#          receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
#          score = effect) %>%
#   filter(Var == "AD", Layer == 5, grepl("APP", ligand))  %>%
#   mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))
# 
# tmp = all_eff_pval %>%
#   filter(Layer %in% c(0, 5), Sender == 'Microglia' | Receiver == 'Microglia' ) %>%
#   mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
#          receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
#   mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
#   filter(Var == "AD", CCC %in% selected_related_sig_in_layer5$CCC)  %>%
#   mutate(Sender = factor(Sender, levels = cells, labels = labels),
#          Receiver = factor(Receiver, levels = cells, labels = labels)) %>%
#   mutate(cells = paste(Sender,
#                        Receiver,
#                        sep = '-'))
# 
# min_eff = min(tmp$effect)
# max_eff = max(tmp$effect)
# 
# FS_4B = ggplot(tmp %>%
#              mutate(Layer = factor(Layer,
#                                    levels = c(0,5),
#                                    labels = c('Layer-Indepedent', 'Layer 5'))),
#            aes(x = cells, y = LR,
#                col = effect)) +
#   geom_point(size = 4) +
#   scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
#   scale_colour_gradient2(low = "blue", high = "red", mid = "white",
#                          midpoint = 0,
#                          limits = c(min_eff, max_eff)) +
#   theme_linedraw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         text = element_text(size = 17, face='bold')) +
#   labs(x = '', y = '', fill = 'AD Effect') +
#   facet_wrap(~Layer)
# 
# selected_related_sig_in_layer5 = sig_ccc %>%
#   mutate(source = Sender,
#          target = Receiver,
#          ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
#          receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2),
#          score = effect) %>%
#   filter(Var == "AD", Layer == 5, grepl("APOE", ligand))  %>%
#   mutate(CCC = paste(source, target, ligand, receptor, sep = '-'))
# 
# tmp = all_eff_pval %>%
#   filter(Layer %in% c(0, 5), Sender == 'Microglia' | Receiver == 'Microglia' ) %>%
#   mutate(ligand = sapply(strsplit(LR, "^", fixed = TRUE), "[", 1),
#          receptor = sapply(strsplit(LR, "^", fixed = TRUE), "[", 2)) %>%
#   mutate(CCC = paste(Sender, Receiver, ligand, receptor, sep = '-')) %>%
#   filter(Var == "AD", CCC %in% selected_related_sig_in_layer5$CCC)  %>%
#   mutate(Sender = factor(Sender, levels = cells, labels = labels),
#          Receiver = factor(Receiver, levels = cells, labels = labels)) %>%
#   mutate(cells = paste(Sender,
#                        Receiver,
#                        sep = '-'))
# 
# min_eff = min(tmp$effect)
# max_eff = max(tmp$effect)
# 
# 
# FS_4A = ggplot(tmp %>%
#                  mutate(Layer = factor(Layer,
#                                        levels = c(0,5),
#                                        labels = c('Layer-Indepedent', 'Layer 5'))),
#                aes(x = cells, y = LR,
#                    col = effect)) +
#   geom_point(size = 4) +
#   scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) +
#   scale_colour_gradient2(name = 'AD Effect', low = "blue", high = "red", mid = "white",
#                          midpoint = 0,
#                          limits = c(min_eff, max_eff)) +
#   theme_linedraw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         text = element_text(size = 17, face='bold')) +
#   labs(x = '', y = '', fill = 'AD Effect') +
#   facet_wrap(~Layer)
# 
# FS_4 = grid.arrange(FS_4A + labs(tag = 'A'), FS_4B,
#                     ncol = 1)
# 
# ggsave(file.path(figure.out.dir,
#                  'FS_4.png'),
#        FS_4,
#        height = 12, width = 12, dpi = 300)












# Compare different CCC methods
library(ggplot2)
library(viridis)
library(igraph)
library(ggraph)
library(scatterpie)
library(gridExtra)
library(CCPlotR)
library(circlize)
library(dplyr)
source('~/projects/Projects/STDCC/Package/STACCato/R/dcomp.R')

wk.dir = "~/projects/Projects/C2C_ROSMAP/Results"
layer_0.dir = file.path(wk.dir, 'Layer_0')
methods = c("cellphonedb.lr.mean", "logfc.logfc_comb", 
            "natmi.edge_specificity", "natmi.prod_weight")


# apoe_eff_pval = NULL
# 
# for (method in methods){
#   
#   
#   res.dir = file.path(layer_0.dir, method)
#   
#   temp_apoe_e2_eff_pval = read.table(file.path(res.dir, 'apoe_E2_eff.txt'),
#                                    sep = '\t',
#                                    header = T) %>% 
#     mutate(Method = method,
#            Var = "apoe_E2")
#   
#   
#   temp_apoe_e4_eff_pval = read.table(file.path(res.dir, 'apoe_E4_eff.txt'),
#                                       sep = '\t',
#                                       header = T) %>% 
#     mutate(Method = method,
#            Var = "apoe_E4")
#   
#   apoe_eff_pval = rbind(apoe_eff_pval, temp_apoe_e2_eff_pval)
#   apoe_eff_pval = rbind(apoe_eff_pval, temp_apoe_e4_eff_pval)
#   
# }
# 
# cells = c("Astrocyte", "Excitatory Neurons", "Inhibitory Neurons",
#           "Microglia", "OPCs", "Oligodendrocytes")
# labels = c('AST', "EX", "IN", "MG", "OPC", "OL")
# 
# library(stringr)
# apoe_e4_eff_pval <- apoe_eff_pval %>%
#   filter(Var == 'apoe_E4') 
# 
# plot_by_method = function(method, full_df, target_gene){
#   
#   df = full_df %>% 
#     filter(Method == method) %>% 
#     filter(grepl(target_gene, LR)) %>% 
#     mutate(Sender = factor(Sender, levels = cells, labels = labels),
#            Receiver = factor(Receiver, levels = cells, labels = labels)) %>% 
#     mutate(cells = paste(Sender, 
#                          Receiver, 
#                          sep = '-'))
#   
#   min_eff = min(df$effect)
#   max_eff = max(df$effect)
#   
#   p_out = ggplot(df, 
#                  aes(x = cells, y = LR, 
#                      col = effect)) +
#     geom_point(size = 2) +
#     scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
#     scale_colour_gradient2(low = "blue", high = "red", mid = "white", 
#                            midpoint = 0,
#                            limits = c(min_eff, max_eff)) +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1),
#           text = element_text(size = 12, face='bold')) +
#     labs(x = '', y = '', fill = 'Effect') +
#     facet_wrap(~Method, ncol = 4, scales = 'free') 
#   
#   return(p_out)
#   
# }
# 
# p1 = plot_by_method('cellphonedb.lr.mean', apoe_e4_eff_pval, "APOE") + 
#   labs(tag = 'A')
# p2 = plot_by_method('natmi.prod_weight', lipid_eff_pval, "APOE") + 
#   labs(tag = 'B')
# p3 = plot_by_method('logfc.logfc_comb', lipid_eff_pval, "APOE") + 
#   labs(tag = 'C')
# p4 = plot_by_method('natmi.edge_specificity', lipid_eff_pval, "APOE") + 
#   labs(tag = 'D')
# 
# p_all = grid.arrange(p1, p2, p3, p4)


medication_eff_pval = NULL

for (method in methods){
  
  
  res.dir = file.path(layer_0.dir, method)
  
  temp_ad_rx_eff_pval = read.table(file.path(res.dir, 'ad_rx_eff_pval.txt'),
                                   sep = '\t',
                                   header = T) %>% 
    mutate(Method = method,
           Var = "ad_rx")
  
  
  temp_lipid_rx_eff_pval = read.table(file.path(res.dir, 'lipid_lowering_nonstatin_rx_eff_pval.txt'),
                                      sep = '\t',
                                      header = T) %>% 
    mutate(Method = method,
           Var = "lipid_rx")
  
  temp_diuretic_rx_eff_pval = read.table(file.path(res.dir, 'diuretic_rx_eff_pval.txt'),
                                         sep = '\t',
                                         header = T) %>% 
    mutate(Method = method,
           Var = "diuretic_rx")
  
  medication_eff_pval = rbind(medication_eff_pval, temp_ad_rx_eff_pval)
  medication_eff_pval = rbind(medication_eff_pval, temp_lipid_rx_eff_pval)
  medication_eff_pval = rbind(medication_eff_pval, temp_diuretic_rx_eff_pval)
}

# https://www-tandfonline-com.proxy.library.emory.edu/doi/full/10.1517/14728222.2013.789862#d1e849
# cholesterol-lowering drugs, statins, might increase the expression of LRP1 
# and other LDL receptors in the liver Citation[118], and at the BBB Citation[119,120]
# which could lead to increased Aβ clearance.
# In liver: https://www.sciencedirect.com/science/article/pii/S002604951000301X?pes=vor
# at the BBB: https://www-ahajournals-org.proxy.library.emory.edu/doi/10.1161/01.STR.0000143452.85382.d1
# https://www.sciencedirect.com/science/article/pii/S0021925820602459?pes=vor




cells = c("Astrocyte", "Excitatory Neurons", "Inhibitory Neurons",
          "Microglia", "OPCs", "Oligodendrocytes")
labels = c('AST', "EX", "IN", "MG", "OPC", "OL")

library(stringr)
lipid_eff_pval <- medication_eff_pval %>%
  filter(Var == 'lipid_rx') 

plot_by_method = function(method, full_df, target_gene){
  
  df = full_df %>% 
    filter(Method == method) %>% 
    filter(grepl(target_gene, LR)) %>% 
    mutate(Sender = factor(Sender, levels = cells, labels = labels),
           Receiver = factor(Receiver, levels = cells, labels = labels)) %>% 
    mutate(cells = paste(Sender, 
                         Receiver, 
                         sep = '-'))
  
  min_eff = min(df$effect)
  max_eff = max(df$effect)
  
  p_out = ggplot(df, 
                 aes(x = cells, y = LR, 
                     col = effect)) +
    geom_point(size = 2) +
    scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
    scale_colour_gradient2(low = "blue", high = "red", mid = "white", 
                           midpoint = 0,
                           limits = c(min_eff, max_eff)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          text = element_text(size = 12, face='bold')) +
    labs(x = '', y = '', fill = 'Effect') +
    facet_wrap(~Method, ncol = 4, scales = 'free') 
  
  return(p_out)
  
}

p1 = plot_by_method('cellphonedb.lr.mean', lipid_eff_pval, "LRP1$") + 
  labs(tag = 'A')
p2 = plot_by_method('natmi.prod_weight', lipid_eff_pval, "LRP1$") + 
  labs(tag = 'B')
p3 = plot_by_method('logfc.logfc_comb', lipid_eff_pval, "LRP1$") + 
  labs(tag = 'C')
p4 = plot_by_method('natmi.edge_specificity', lipid_eff_pval, "LRP1$") + 
  labs(tag = 'D')

p_all = grid.arrange(p1, p2, p3, p4)

figure.out.dir = file.path(layer_0.dir, 'Figures')

if (dir.exists(figure.out.dir) == FALSE){
  dir.create(figure.out.dir)
}

ggsave(file.path(figure.out.dir, 'LRP1_related_statins_eff.png'),
       p_all, 
       height = 8,
       width = 20)


# lipid_related_genes = c('LDLR')
# 
# cells = c("Astrocyte", "Excitatory Neurons", "Inhibitory Neurons",
#           "Microglia", "OPCs", "Oligodendrocytes")
# labels = c('AST', "EX", "IN", "MG", "OPC", "OL")
# 
# library(stringr)
# lipid_eff_pval <- medication_eff_pval %>%
#   filter(Var == 'lipid_rx') 
# 
# plot_by_method = function(method, full_df, target_gene){
#   
#   df = full_df %>% 
#     filter(Method == method) %>% 
#     filter(str_detect(LR, target_gene)) %>% 
#     mutate(Sender = factor(Sender, levels = cells, labels = labels),
#            Receiver = factor(Receiver, levels = cells, labels = labels)) %>% 
#     mutate(cells = paste(Sender, 
#                          Receiver, 
#                          sep = '-'))
#   
#   min_eff = min(df$effect)
#   max_eff = max(df$effect)
#   
#   p_out = ggplot(df, 
#                  aes(x = cells, y = LR, 
#                      col = effect)) +
#     geom_point(size = 2) +
#     scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
#     scale_colour_gradient2(low = "blue", high = "red", mid = "white", 
#                            midpoint = 0,
#                            limits = c(min_eff, max_eff)) +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1),
#           text = element_text(size = 12, face='bold')) +
#     labs(x = '', y = '', fill = 'Effect') +
#     facet_wrap(~Method, ncol = 4, scales = 'free') 
#   
#   return(p_out)
#   
# }
# 
# p1 = plot_by_method('cellphonedb.lr.mean', lipid_eff_pval, 'LDLR') + 
#   labs(tag = 'A')
# p2 = plot_by_method('natmi.prod_weight', lipid_eff_pval, 'LDLR') + 
#   labs(tag = 'B')
# p3 = plot_by_method('logfc.logfc_comb', lipid_eff_pval, 'LDLR') + 
#   labs(tag = 'C')
# p4 = plot_by_method('natmi.edge_specificity', lipid_eff_pval, 'LDLR') + 
#   labs(tag = 'D')
# 
# p_all = grid.arrange(p1, p2, p3, p4)
# 
# figure.out.dir = file.path(layer_0.dir, 'Figures')
# 
# if (dir.exists(figure.out.dir) == FALSE){
#   dir.create(figure.out.dir)
# }
# 
# ggsave(file.path(figure.out.dir, 'LDLR_related_statins_eff.png'),
#        p_all, 
#        height = 8,
#        width = 20)

############ Check AD/MCI-associated effects ###############
all_eff_pval = NULL

for (method in methods){
  
  
  res.dir = file.path(layer_0.dir, method)
  
  temp_AD_eff_pval = read.table(file.path(res.dir, 'AD_eff_pval.txt'),
                                sep = '\t',
                                header = T) %>% 
    mutate(Method = method,
           Var = "AD")
  
  temp_MCI_eff_pval = read.table(file.path(res.dir, 'MCI_eff_pval.txt'),
                                 sep = '\t',
                                 header = T) %>% 
    mutate(Method = method,
           Var = "MCI")
  
  all_eff_pval = rbind(all_eff_pval, temp_AD_eff_pval)
  all_eff_pval = rbind(all_eff_pval, temp_MCI_eff_pval)
  
}

######### Check correlation ################
library(tidyr)
all_eff_pval_wide <- all_eff_pval %>% 
  select(LR, Sender, Receiver, effect, Method, Var) %>% 
  pivot_wider(names_from = Method, values_from = effect)

library(pheatmap)
ad_eff_pval = all_eff_pval_wide %>% filter(Var == "AD")

# Calculate the range for both x and y axes
x_range <- range(ad_eff_pval$cellphonedb.lr.mean, na.rm = TRUE)
y_range <- range(ad_eff_pval$natmi.prod_weight, na.rm = TRUE)

# Set the limits to the same range (use the combined range of x and y)
common_range <- range(c(x_range, y_range))

# Create the scatter plot with equal x and y limits
plot(ad_eff_pval$cellphonedb.lr.mean, ad_eff_pval$natmi.prod_weight,
     main = "Scatter Plot of cellphonedb.lr.mean vs natmi.prod_weight",
     xlab = "cellphonedb.lr.mean",
     ylab = "natmi.prod_weight",
     pch = 19,  # Points style
     col = "blue",  # Points color
     xlim = common_range,  # Set x-axis limit
     ylim = common_range   # Set y-axis limit
)

plot(ad_eff_pval[, 5], ad_eff_pval[, 6])
# Select columns 5 to 8
selected_columns <- ad_eff_pval[, 5:8]

# Create the pairwise scatter plot
pairs(selected_columns)


cor_matrix <- cor(ad_eff_pval[5:8])

# Define the color palette with white for zero
breaks <- seq(-1, 1, length.out = 51)  # Adjust the sequence to match your color palette length
color_palette <- colorRampPalette(c("blue", "white", "red"))(50)

# Create the heatmap with customized color for zero
pheatmap(cor_matrix, 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         display_numbers = TRUE, 
         color = color_palette, 
         breaks = breaks)




######### Check overlap in top 1000 AD-associated CCC events ################
top_1000_ccc <- all_eff_pval %>%
  filter(Var == 'AD') %>% 
  group_by(Method) %>%
  arrange(desc(abs(effect))) %>%  # Sort by absolute effect in descending order
  slice_head(n = 1000) %>%
  mutate(CCC = paste(Sender, Receiver, LR, sep = '-')) %>%
  ungroup()

# Step 2: Create a list of top 1000 CCCs for each label
ccc_list <- top_1000_ccc %>%
  group_by(Method) %>%
  summarize(top_CCCs = list(CCC)) 

overlap_matrix <- combn(unique(top_1000_ccc$Method), 2, function(x) {
  label1 <- ccc_list %>% filter(Method == x[1]) %>% pull(top_CCCs) %>% unlist()
  label2 <- ccc_list %>% filter(Method == x[2]) %>% pull(top_CCCs) %>% unlist()
  length(intersect(label1, label2))/length(union(label1, label2))
}, simplify = FALSE)

overlap_df <- data.frame(t(combn(unique(top_1000_ccc$Method), 2)), overlap = unlist(overlap_matrix))
colnames(overlap_df) <- c("Method1", "Method2", "Overlap")

########### Plot top 50 AD-associated CCC events ##############

library(dplyr)
library(ggplot2)
# Filter for top 50 effects for each method
top_ccc <- all_eff_pval %>%
  filter(Var == 'AD') %>%
  group_by(Method) %>%
  arrange(desc(abs(effect))) %>%
  slice_head(n = 50) %>% 
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels)) %>%
  mutate(cells = paste(Sender, Receiver, sep = '-'))

# Create individual plots for each method
plots <- top_ccc %>%
  split(.$Method) %>%  # Split the data by Method
  lapply(function(df) {
    min_eff <- min(df$effect, na.rm = TRUE)
    max_eff <- max(df$effect, na.rm = TRUE)
    
    ggplot(df, aes(x = cells, y = LR, col = effect)) +
      geom_point(size = 2) +
      scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
      scale_colour_gradient2(name = 'AD effect',
                             low = "blue", high = "red", mid = "white", 
                             midpoint = 0,
                             limits = c(min_eff, max_eff),
                             na.value = "transparent") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            text = element_text(size = 17, face = 'bold')) +
      labs(x = '', y = '', fill = 'Effect') +
      ggtitle(unique(df$Method)) +
      theme(legend.position = "right")
  })


combined_plot <- (plots[[1]] + plots[[2]] + plots[[3]] + plots[[4]])
ggsave(file.path(figure.out.dir, 'Compare_4_Methods_Top50.png'),
       combined_plot,
       height = 14,
       width = 28)

########### Plot top 200 AD-associated CCC events ##############

library(dplyr)
library(ggplot2)
# Calculate the top 1% threshold for each method
top_n = 200
top_ccc <- all_eff_pval %>%
  filter(Var == 'AD') %>%
  group_by(Method) %>%
  arrange(desc(abs(effect))) %>%  # Sort by absolute effect in descending order
  slice_head(n = 200) %>% 
  mutate(Sender = factor(Sender, levels = cells, labels = labels),
         Receiver = factor(Receiver, levels = cells, labels = labels)) %>%
  mutate(cells = paste(Sender, Receiver, sep = '-'))

# Filter the data for the two methods
data_cellphonedb <- top_ccc %>% filter(Method == 'cellphonedb.lr.mean') %>% 
  select(LR, cells, effect)
data_natmi <- top_ccc %>% filter(Method == 'natmi.prod_weight') %>% 
  select(LR, cells, effect)

combined_data <- full_join(data_cellphonedb, data_natmi, by = c("LR", "cells"), 
                           suffix = c(".cellphonedb", ".natmi"))

# View the combined data
print(combined_data)

# Determine the minimum and maximum effect for each method
min_eff_cellphonedb <- min(data_cellphonedb$effect)
max_eff_cellphonedb <- max(data_cellphonedb$effect)

min_eff_natmi <- min(data_natmi$effect)
max_eff_natmi <- max(data_natmi$effect)

# Create the first plot for CellPhoneDB
p1 <- ggplot(combined_data, 
             aes(x = cells, y = LR, col = effect.cellphonedb)) +
  geom_point(size = 2) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
  scale_colour_gradient2(name = 'AD effect',
                         low = "blue", high = "red", mid = "white", 
                         midpoint = 0,
                         limits = c(min_eff_cellphonedb, max_eff_cellphonedb),
                         na.value = "transparent") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', fill = 'Effect') +
  ggtitle("CellPhoneDB") +
  theme(legend.position = "right")

# Create the second plot for NATMI
p2 <- ggplot(combined_data, 
             aes(x = cells, y = LR, col = effect.natmi)) +
  geom_point(size = 2) +
  scale_size_continuous(range = c(1, 7), breaks = c(0.5, 1, 2, 3)) + 
  scale_colour_gradient2(name = 'AD effect',
                         low = "blue", high = "red", mid = "white", 
                         midpoint = 0,
                         limits = c(min_eff_natmi, max_eff_natmi),
                         na.value = "transparent") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 17, face = 'bold')) +
  labs(x = '', y = '', fill = 'Effect') +
  ggtitle("NATMI") +
  theme(legend.position = "right")

# Combine the two plots using patchwork
combined_plot <- p1 + p2 + plot_layout(ncol = 2)

# Display the combined plot
print(combined_plot)

ggsave(file.path(figure.out.dir, 'Compare_CellPhoneDB_Natmi.png'),
       combined_plot,
       height = 15,
       width = 24)



#### Extract estimated medication effect and p-value #####
source('~/projects/Projects/STDCC/Package/STACCato/R/dcomp.R')
wk.dir = "~/projects/Projects/C2C_ROSMAP/Results"
layer_0.dir = file.path(wk.dir, 'Layer_0')
methods = c("cellphonedb.lr.mean", "logfc.logfc_comb", 
            "natmi.edge_specificity", "natmi.prod_weight")

get_effect_and_pval <- function(B, P, var) {
  eff <- get_full_effect(B, var = var, val = 'effect')
  pval <- get_full_effect(P, var = var, val = 'pval')
  eff_pval <- merge(eff, pval, by = c('LR', 'Sender', 'Receiver'))
  return(eff_pval)
}

for (method in methods){

  res.dir = file.path(layer_0.dir, method)

  staccato_all_cov = readRDS(file.path(res.dir, 'staccato_all_cov.rds'))
  staccato_all_cov_P = readRDS(file.path(res.dir, 'staccato_all_cov_P.rds'))

  # Calculate effects and p-values for medications
  ad_rx_eff_pval <- get_effect_and_pval(B = staccato_all_cov$C_ts,
                                        P = staccato_all_cov_P,
                                        var = 'ad_rx')

  lipid_lowering_nonstatin_rx_eff_pval <- get_effect_and_pval(B = staccato_all_cov$C_ts,
                                                              P = staccato_all_cov_P,
                                                              var = 'lipid_lowering_nonstatin_rx')

  diuretic_rx_eff_pval <- get_effect_and_pval(B = staccato_all_cov$C_ts,
                                              P = staccato_all_cov_P,
                                              var = 'diuretic_rx')

  write.table(ad_rx_eff_pval,
              file = file.path(res.dir, 'ad_rx_eff_pval.txt'),
              sep = '\t', row.names = FALSE, quote = FALSE)

  write.table(lipid_lowering_nonstatin_rx_eff_pval,
              file = file.path(res.dir, 'lipid_lowering_nonstatin_rx_eff_pval.txt'),
              sep = '\t', row.names = FALSE, quote = FALSE)

  write.table(diuretic_rx_eff_pval,
              file = file.path(res.dir, 'diuretic_rx_eff_pval.txt'),
              sep = '\t', row.names = FALSE, quote = FALSE)

}


############# Extract APOE-e2 and e4-asscoiated effects #########

source('~/projects/Projects/STDCC/Package/STACCato/R/dcomp.R')
wk.dir = "~/projects/Projects/C2C_ROSMAP/Results"
layer_0.dir = file.path(wk.dir, 'Layer_0')
methods = c("cellphonedb.lr.mean", "logfc.logfc_comb", 
            "natmi.edge_specificity", "natmi.prod_weight")

get_effect_and_pval <- function(B, P, var) {
  eff <- get_full_effect(B, var = var, val = 'effect')
  pval <- get_full_effect(P, var = var, val = 'pval')
  eff_pval <- merge(eff, pval, by = c('LR', 'Sender', 'Receiver'))
  return(eff_pval)
}

for (method in methods){
  
  res.dir = file.path(layer_0.dir, method)
  
  staccato_all_cov = readRDS(file.path(res.dir, 'staccato_all_cov.rds'))
  staccato_all_cov_P = readRDS(file.path(res.dir, 'staccato_all_cov_P.rds'))
  
  # Calculate effects and p-values for medications
  apoe_E2_eff <- get_effect_and_pval(B = staccato_all_cov$C_ts,
                                     P = staccato_all_cov_P,
                                     var = 'apoe_E2')
  
  apoe_E4_eff <- get_effect_and_pval(B = staccato_all_cov$C_ts,
                                     P = staccato_all_cov_P,
                                     var = 'apoe_E4')
  write.table(apoe_E2_eff,
              file = file.path(res.dir, 'apoe_E2_eff.txt'),
              sep = '\t', row.names = FALSE, quote = FALSE)
  
  write.table(apoe_E4_eff,
              file = file.path(res.dir, 'apoe_E4_eff.txt'),
              sep = '\t', row.names = FALSE, quote = FALSE)
  
}


############## Unique ligand-receptor pairs #################

LRs = unique(medication_eff_pval$LR)
write.table(LRs, 
            file.path(wk.dir, 'LRs.txt'), row.names = F,
            col.names = F, sep = '\t', quote = F)
 
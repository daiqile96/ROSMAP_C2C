library(dplyr)
library(ggplot2)
library(gridExtra)

wk.dir <- "~/projects/Projects/C2C_ROSMAP/"
data.dir <- file.path(wk.dir, "Data/DLPFC_ScRNA")
figure.out.dir <- file.path(wk.dir, "Results/Figures/cellphonedb.lr.mean")
method <- 'cellphonedb.lr.mean'

if (!dir.exists(figure.out.dir)) {
  dir.create(figure.out.dir, recursive = TRUE)
}

# Read raw layer predictions
layer.path <- file.path(data.dir, "layer_predict_400_151673_all.txt")
layers <- read.table(layer.path, sep = '\t', header = TRUE)

# Generate layer_predict_summary: cell counts per sample per layer
layer.summary <- layers %>%
  group_by(individualID, layer) %>%
  summarise(Count = n(), .groups = 'drop')

write.table(layer.summary,
            file.path(data.dir, "layer_predict_summary.txt"),
            sep = '\t', row.names = FALSE, quote = FALSE)

# Generate layer_predict_cell_type_proportions: cell type proportions per sample per layer
cell.type.summary <- layers %>%
  group_by(individualID, layer, cell.type) %>%
  summarise(n = n(), .groups = 'drop') %>%
  group_by(individualID, layer) %>%
  mutate(Proportions = n / sum(n)) %>%
  ungroup() %>%
  select(individualID, layer, cell.type, Proportions)

write.table(cell.type.summary,
            file.path(data.dir, "layer_predict_cell_type_proportions.txt"),
            sep = '\t', row.names = FALSE, quote = FALSE)

########## Figure 1A: Cell counts per layer ##########
F1_A <- ggplot(layer.summary, aes(x = factor(layer,
                                              labels = c(1:6, 'WM')),
                                  y = Count,
                                  col = factor(layer))) +
  geom_boxplot() +
  labs(x = 'Layer', y = 'Cell Counts') +
  theme_classic() +
  theme(text = element_text(size = 12, face = "bold"),
        legend.position = 'none')

########## Figure 1B: Cell type proportions per layer ##########
colours <- c("Astrocyte" = "#009292FF",
             "Excitatory Neurons" = "#490092FF",
             "Inhibitory Neurons" = "#6DB6FFFF",
             "Microglia" = "#920000FF",
             "Oligodendrocytes" = "#FFB6DBFF",
             "OPCs" = "#FFFF6DFF")

layer.labs <- c(paste('Layer', 1:6), 'WM')
names(layer.labs) <- 1:7

F1_B <- ggplot(cell.type.summary, aes(x = cell.type, y = Proportions, fill = cell.type)) +
  geom_boxplot(outlier.size = 0.2) +
  facet_wrap(~layer, ncol = 7,
             labeller = labeller(layer = layer.labs)) +
  scale_fill_manual(values = colours,
                    labels = c('Ast', 'Ex', 'In', 'Mic', 'Oli', 'OPCs')) +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        text = element_text(size = 12, face = "bold")) +
  labs(y = 'Cell Type Proportions', fill = 'Cell Type') +
  scale_y_continuous(transform = 'sqrt')

########## Figure 1C & 1D: Jaccard index ##########

# Load AD effects across all layers
all_eff_pval <- NULL
for (layer in 0:7) {
  res.dir <- file.path(wk.dir, paste0("Results/Layer_", layer), method)
  temp <- read.table(file.path(res.dir, 'AD_eff_pval.txt'),
                     sep = '\t', header = TRUE) %>%
    mutate(Layer = layer, Var = "AD")
  all_eff_pval <- rbind(all_eff_pval, temp)
}

all_eff_pval <- all_eff_pval %>%
  mutate(label = ifelse(Layer == 0,
                        paste0("No Layer: ", Var),
                        paste0("Layer ", Layer, ": ", Var)))

# Top 5% significant CCC events
sig_ccc <- all_eff_pval %>%
  group_by(label) %>%
  arrange(desc(abs(effect))) %>%
  slice_head(prop = 0.05) %>%
  filter(pval < 0.05) %>%
  mutate(CCC = paste(Sender, Receiver, LR, sep = '-')) %>%
  ungroup()

# Pairwise Jaccard index
ccc_list <- sig_ccc %>%
  group_by(label) %>%
  summarize(top_CCCs = list(CCC))

overlap_matrix <- combn(unique(sig_ccc$label), 2, function(x) {
  label1 <- ccc_list %>% filter(label == x[1]) %>% pull(top_CCCs) %>% unlist()
  label2 <- ccc_list %>% filter(label == x[2]) %>% pull(top_CCCs) %>% unlist()
  length(intersect(label1, label2)) / length(union(label1, label2))
}, simplify = FALSE)

overlap_df <- data.frame(t(combn(unique(sig_ccc$label), 2)), overlap = unlist(overlap_matrix))
colnames(overlap_df) <- c("Label1", "Label2", "Overlap")

overlap_df <- overlap_df %>%
  mutate(Group1 = ifelse(grepl("AD", Label1), 'AD', 'MCI'),
         Group2 = ifelse(grepl("AD", Label2), 'AD', 'MCI'),
         Group = paste(Group1, Group2, sep = '-'))

# Figure 1C: Each layer vs no-layer
df_compare_no_layer_to_layers <- overlap_df %>%
  filter(Label2 == 'No Layer: AD', Group == 'AD-AD') %>%
  mutate(Label1 = sapply(strsplit(Label1, ":", fixed = TRUE), "[", 1),
         Label2 = sapply(strsplit(Label2, ":", fixed = TRUE), "[", 1))
df_compare_no_layer_to_layers$Label1 <- factor(df_compare_no_layer_to_layers$Label1,
                                                labels = c(1:6, 'WM'))

F1_C <- ggplot(data = df_compare_no_layer_to_layers,
               aes(x = Label1, y = Overlap, fill = factor(Label1))) +
  geom_bar(stat = "identity") +
  theme_classic() +
  theme(legend.position = 'none',
        text = element_text(size = 12, face = 'bold')) +
  xlab('Layer') + ylab('Jaccard Index')

# Figure 1D: Pairwise between layers
F1_D <- ggplot(overlap_df %>%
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
  labs(x = "", y = "") +
  geom_text(aes(label = sprintf("%.2f", Overlap)), color = "black")

########## Combine into Figure 1 ##########
F1 <- grid.arrange(F1_A + labs(tag = 'A'),
                   F1_B + labs(tag = 'B'),
                   F1_C + labs(tag = 'C'),
                   F1_D + labs(tag = 'D'),
                   ncol = 3,
                   widths = c(1.1, 1.1, 1),
                   layout_matrix = rbind(c(1, 3, 4),
                                         c(2, 2, 2)))

ggsave(file.path(figure.out.dir, 'Figure1.png'),
       F1,
       height = 8, width = 18)

cat("Done. Figure1.png saved to", figure.out.dir, "\n")

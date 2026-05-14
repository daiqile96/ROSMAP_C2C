library(dplyr)
library(purrr)
library(readr)
library(ggplot2)

# Initial variables
layer = 0
wk.dir <- "~/projects/Projects/C2C_ROSMAP/"
layer_0.dir = file.path(wk.dir, 'Results/Layer_0')

methods <- c('logfc.logfc_comb', 'cellphonedb.lr.mean', 
             'natmi.edge_specificity', 'natmi.prod_weight')

##### Load and process clinical variables #####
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

temp <- read.csv(file.path(wk.dir, 'Data/DLPFC_ScRNA/ROSMAP_clinical.csv'))
clinical.features <- merge(clinical.features, temp[, c('projid', 'individualID')], by = 'projid')
controls = clinical.features$individualID[clinical.features$NCI == 1]

# Initialize an empty list to store data frames
all_data <- list()

# get communication scores
for (method in methods) {
  
  # Construct the directory and file paths
  data.dir <- file.path(wk.dir, "Data/DLPFC_ScRNA", method)
  tsr.path <- file.path(data.dir, paste0('c2ctensor_no_layer.rds'))
  
  # Read the tensor file
  c2ctensor <- readRDS(tsr.path)
  
  # Convert the tensor to a data frame
  tensor_df <- as.data.frame(as.table(c2ctensor))
  
  # Rename columns
  colnames(tensor_df) <- c('Subject', 'LR', 'Sender', 'Receiver', 'Score')
  
  # Group by LR, Sender, and Receiver, then calculate the mean
  tensor_df_mean <- tensor_df %>%
    filter(Subject %in% controls) %>% 
    group_by(LR, Sender, Receiver) %>%
    summarise(mean = mean(Score, na.rm = TRUE)) 
  
  colnames(tensor_df_mean) <- c('LR', 'Sender', 'Receiver', 
                                paste0(method, '.score'))
  
  # Add the resulting data frame to the list
  all_data[[paste0(method, '.score')]] <- tensor_df_mean
}


# get estimated AD effects
for (method in methods) {
  
  res.dir = file.path(layer_0.dir, method)
  AD_eff = read.table(file.path(res.dir, 'AD_eff_pval.txt'),
                                sep = '\t',
                                header = T) %>%
    select(LR, Sender, Receiver, effect) %>%
    rename_with(~ paste0(method, '.ad_effect'), effect)
  
  # Add the resulting data frame to the list
  all_data[[paste0(method, '.ad_effect')]] <- AD_eff
}


# Merge all data frames by LR, Sender, Receiver
final_df <- reduce(all_data, full_join, by = c("LR", "Sender", "Receiver"))

# View the final merged data frame
head(final_df)


figure.out.dir = file.path(layer_0.dir, 'Figures')
# Calculate the top 1% thresholds
cellphonedb_threshold <- quantile(final_df$cellphonedb.lr.mean.score, 0.99)
natmi_threshold <- quantile(final_df$natmi.prod_weight.score, 0.99)

# Determine shared top 1% interactions
final_df <- final_df %>%
  mutate(
    category = case_when(
      cellphonedb.lr.mean.score >= cellphonedb_threshold & natmi.prod_weight.score >= natmi_threshold ~ "Shared Top 1%",
      cellphonedb.lr.mean.score >= cellphonedb_threshold ~ "Top 1% CellPhoneDB",
      natmi.prod_weight.score >= natmi_threshold ~ "Top 1% NATMI",
      TRUE ~ "Other"
    )
  )

# Define colors for each category
colors <- c("Shared Top 1%" = "red", "Top 1% CellPhoneDB" = "blue", "Top 1% NATMI" = "green", "Other" = "black")

# Plot with custom colors and a legend
p <- ggplot(final_df, aes(x = cellphonedb.lr.mean.score, y = natmi.prod_weight.score, color = category)) +
  geom_point(shape = 19) +  # Points style
  labs(x = "cellphonedb.lr.mean", y = "natmi.prod_weight", color = "Category") +  # Axis labels and legend title
  theme(text = element_text(size = 20, face = 'bold')) +
  scale_color_manual(values = colors)  # Use the defined colors

# Save the plot
ggsave(file.path(figure.out.dir, 'Compare_Communication_Scores.png'),
       p, 
       height = 8,
       width = 12)

# Function to format p-value for display
format_p_value <- function(p_value) {
  if (p_value < .Machine$double.eps) {
    return("< 2.2e-16")  # R's default threshold for very small p-values
  } else {
    return(format(p_value, scientific = TRUE, digits = 3))
  }
}

# Function to format regression coefficient for display
format_coefficient <- function(coef) {
  return(format(coef, scientific = FALSE, digits = 3))
}

# Calculate p-value and regression coefficient for the first plot
lm_fit1 <- lm(abs(cellphonedb.lr.mean.ad_effect) ~ cellphonedb.lr.mean.score, data = final_df)
p_value1 <- summary(lm_fit1)$coefficients[2, 4]
coef1 <- summary(lm_fit1)$coefficients[2, 1]
formatted_p_value1 <- format_p_value(p_value1)
formatted_coef1 <- format_coefficient(coef1)

# Calculate p-value and regression coefficient for the second plot
lm_fit2 <- lm(abs(natmi.prod_weight.ad_effect) ~ natmi.prod_weight.score, data = final_df)
p_value2 <- summary(lm_fit2)$coefficients[2, 4]
coef2 <- summary(lm_fit2)$coefficients[2, 1]
formatted_p_value2 <- format_p_value(p_value2)
formatted_coef2 <- format_coefficient(coef2)

# First plot
p1 <- ggplot(final_df, aes(x = cellphonedb.lr.mean.score, y = abs(cellphonedb.lr.mean.ad_effect))) +
  geom_point(color = "blue", shape = 19) +  # Points style and color
  labs(x = "mean communication score in controls", y = "absolute estimated AD effects") +  # Axis labels
  theme(text = element_text(size = 20, face='bold'))  +  
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  ggtitle('cellphonedb.lr.mean')  +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 2, 
           label = paste("p-value:", formatted_p_value1, "\nCoefficient:", formatted_coef1), 
           size = 6, color = "black")

# Second plot
p2 <- ggplot(final_df, aes(x = natmi.prod_weight.score, y = abs(natmi.prod_weight.ad_effect))) +
  geom_point(color = "blue", shape = 19) +  # Points style and color
  labs(x = "mean communication score in controls", y = "absolute estimated AD effects") +  # Axis labels
  theme(text = element_text(size = 20, face='bold'))  +  
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  ggtitle('natmi.prod_weight')  +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 2, 
           label = paste("p-value:", formatted_p_value2, "\nCoefficient:", formatted_coef2), 
           size = 6, color = "black")

# Arrange plots side by side
library(gridExtra)
p_all <- grid.arrange(p1, p2, ncol = 2)

# Save the plot
ggsave(file.path(figure.out.dir, 'Communication_Scores_vs_Effects.png'),
       p_all, 
       height = 8,
       width = 20)

# read in estimated communication scores
liana_res <- tmp %>%
  bind_rows(.id = "sample_new") %>%
  mutate(sample_new = factor(sample_new, levels = unique(sample_new)))

colnames(liana_res)
methods = c("cellphonedb.lr.mean", "logfc.logfc_comb", 
            "natmi.edge_specificity", "natmi.prod_weight")





# compare effects vs. scores



liana_res$cellphonedb.1_pvalue = 1 - liana_res$cellphonedb.pvalue
liana_res$magnitude_rank.1_rank = 1 - liana_res$magnitude_rank
liana_res$specificity_rank.1_rank = 1 - liana_res$specificity_rank

# Calculate the correlation matrix
cor_matrix <- cor(liana_res[c('magnitude_rank.1_rank', 'specificity_rank.1_rank',
                              'natmi.prod_weight', 'natmi.edge_specificity',
                              'sca.LRscore', 
                              'cellphonedb.lr.mean', 'cellphonedb.1_pvalue',
                              'connectome.weight_sc', 'logfc.logfc_comb')])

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

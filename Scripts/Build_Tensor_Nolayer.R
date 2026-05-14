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


res.dir = "~/projects/Projects/C2C_ROSMAP/Data/DLPFC_ScRNA"
out.dir = file.path(res.dir, 'No_Layer')

all_df = NULL

for (batch in 1:5){
  df = readRDS(file.path(out.dir,
                          paste0('liana_res_batch', batch,'.rds')))

  all_df = c(all_df, df)

}


############### NATMI (magnitude) ##################
method = 'natmi.prod_weight'
out.dir = file.path(res.dir, method)

if (!dir.exists(out.dir)){
  dir.create(out.dir, recursive = T)
}

context_df_dict <- liana:::preprocess_scores(context_df_dict = all_df,
                                             score_col = method,
                                             outer_frac = 1/3, # Fraction of samples as threshold to include cells and LR pairs.
                                             invert = FALSE,
                                             non_negative = FALSE, # fills negative values
)

sorted_samples = sort(names(all_df))

tensor <- liana_tensor_c2c(context_df_dict = context_df_dict,
                           sender_col = "source", # Column name of the sender cells
                           receiver_col = "target", # Column name of the receiver cells
                           ligand_col = "ligand.complex", # Column name of the ligands
                           receptor_col = "receptor.complex", # Column name of the receptors
                           score_col = method, # Column name of the communication scores to use
                           how ='outer',  # What to include across all samples
                           context_order=sorted_samples, # Order to store the contexts in the tensor
                           conda_env = 'cell2cell', # used to pass an existing conda env with cell2cell
                           build_only = TRUE,# , # set this to FALSE to combine the downstream rank selection and decomposition steps all here
                           device = NULL
)

c2ctensor <- tensor$tensor
dimnames(c2ctensor) = tensor$order_names

saveRDS(c2ctensor,
        file = file.path(out.dir, 'c2ctensor_no_layer.rds'))


############### NATMI (specificity) ##################
method = 'natmi.edge_specificity'
out.dir = file.path(res.dir, method)

if (!dir.exists(out.dir)){
  dir.create(out.dir, recursive = T)
}

context_df_dict <- liana:::preprocess_scores(context_df_dict = all_df,
                                             score_col = method,
                                             outer_frac = 1/3, # Fraction of samples as threshold to include cells and LR pairs.
                                             invert = FALSE,
                                             non_negative = FALSE, # fills negative values
)

sorted_samples = sort(names(all_df))

tensor <- liana_tensor_c2c(context_df_dict = context_df_dict,
                           sender_col = "source", # Column name of the sender cells
                           receiver_col = "target", # Column name of the receiver cells
                           ligand_col = "ligand.complex", # Column name of the ligands
                           receptor_col = "receptor.complex", # Column name of the receptors
                           score_col = method, # Column name of the communication scores to use
                           how ='outer',  # What to include across all samples
                           context_order=sorted_samples, # Order to store the contexts in the tensor
                           conda_env = 'cell2cell', # used to pass an existing conda env with cell2cell
                           build_only = TRUE,# , # set this to FALSE to combine the downstream rank selection and decomposition steps all here
                           device = NULL
)

c2ctensor <- tensor$tensor
dimnames(c2ctensor) = tensor$order_names

saveRDS(c2ctensor,
        file = file.path(out.dir, 'c2ctensor_no_layer.rds'))

############### cellphonedb.lr.mean ##################
method = 'cellphonedb.lr.mean'
out.dir = file.path(res.dir, method)

if (!dir.exists(out.dir)){
  dir.create(out.dir, recursive = T)
}

context_df_dict <- liana:::preprocess_scores(context_df_dict = all_df,
                                             score_col = method,
                                             outer_frac = 1/3, # Fraction of samples as threshold to include cells and LR pairs.
                                             invert = FALSE,
                                             non_negative = FALSE, # fills negative values
)

sorted_samples = sort(names(all_df))

tensor <- liana_tensor_c2c(context_df_dict = context_df_dict,
                           sender_col = "source", # Column name of the sender cells
                           receiver_col = "target", # Column name of the receiver cells
                           ligand_col = "ligand.complex", # Column name of the ligands
                           receptor_col = "receptor.complex", # Column name of the receptors
                           score_col = method, # Column name of the communication scores to use
                           how ='outer',  # What to include across all samples
                           context_order=sorted_samples, # Order to store the contexts in the tensor
                           conda_env = 'cell2cell', # used to pass an existing conda env with cell2cell
                           build_only = TRUE,# , # set this to FALSE to combine the downstream rank selection and decomposition steps all here
                           device = NULL
)

c2ctensor <- tensor$tensor
dimnames(c2ctensor) = tensor$order_names

saveRDS(c2ctensor,
        file = file.path(out.dir, 'c2ctensor_no_layer.rds'))

############### logfc.logfc_comb ##################
method = 'logfc.logfc_comb'
out.dir = file.path(res.dir, method)

if (!dir.exists(out.dir)){
  dir.create(out.dir, recursive = T)
}

context_df_dict <- liana:::preprocess_scores(context_df_dict = all_df,
                                             score_col = method,
                                             outer_frac = 1/3, # Fraction of samples as threshold to include cells and LR pairs.
                                             invert = FALSE,
                                             non_negative = FALSE, # fills negative values
)

sorted_samples = sort(names(all_df))

tensor <- liana_tensor_c2c(context_df_dict = context_df_dict,
                           sender_col = "source", # Column name of the sender cells
                           receiver_col = "target", # Column name of the receiver cells
                           ligand_col = "ligand.complex", # Column name of the ligands
                           receptor_col = "receptor.complex", # Column name of the receptors
                           score_col = method, # Column name of the communication scores to use
                           how ='outer',  # What to include across all samples
                           context_order=sorted_samples, # Order to store the contexts in the tensor
                           conda_env = 'cell2cell', # used to pass an existing conda env with cell2cell
                           build_only = TRUE,# , # set this to FALSE to combine the downstream rank selection and decomposition steps all here
                           device = NULL
)

c2ctensor <- tensor$tensor
dimnames(c2ctensor) = tensor$order_names

saveRDS(c2ctensor,
        file = file.path(out.dir, 'c2ctensor_no_layer.rds'))




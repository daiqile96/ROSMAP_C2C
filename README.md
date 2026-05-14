# ROSMAP_C2C

Analysis of **cell-cell communication (CCC)** patterns in **Alzheimer's Disease Dementia (ADD)** and **Mild Cognitive Impairment (MCI)** using the ROS/MAP dorsolateral prefrontal cortex (DLPFC) single-nucleus RNA-seq dataset.

CCC is examined across cortical layers (Layers 1–6, White Matter, and layer-independent) by integrating spatial-transcriptomic-inferred layer assignments with snRNA-seq from 6 major cell types (Astrocytes, Excitatory Neurons, Inhibitory Neurons, Microglia, Oligodendrocytes, OPCs) across 395 samples.

---

## Input Data

| File | Location | Description |
|------|----------|-------------|
| `{sample}_expression_matrix.rdata` | `/home/jyang51/YangLabData/stang/CTS_TWAS/ROS_MAP_data/DLPFC_ScRNA/per_sample/` | Per-sample scRNA-seq expression matrices (cluster path) |
| `{sample}_cell_annotation.rdata` | same as above | Per-sample cell type annotations |
| `layer_predict_400_151673_all.txt` | `Data/DLPFC_ScRNA/` | CeLEry-inferred cortical layer assignments for ~1.5M cells |
| `dataset_basic_processed_Feb_2024.tsv` | `Data/DLPFC_ScRNA/` | Clinical/demographic variables (cogdx, age, sex, education, APOE, TOMM40) |
| `dataset_742_long_06-07-2022.xlsx` | `Data/DLPFC_ScRNA/` | Longitudinal medication data (AD rx, lipid-lowering, diuretic) |
| `ROSMAP_clinical.csv` | `Data/DLPFC_ScRNA/` | Maps projid to individualID |
| `gwas-association-downloaded_2024-10-28-...tsv` | `Data/` | NHGRI-EBI GWAS Catalog entries for Alzheimer's disease (used in Figure 4) |
| `dcomp.R` | `~/projects/Projects/STDCC/Package/STACCato/R/` | STACCato decomposition functions (sourced by `dcomp_by_layer.R`, `plot.R`, and exploratory scripts) |

---

## Pipeline Scripts (Run in Order)

Steps 1–2 can run in parallel. Step 3 depends on step 2. Steps 1–3 require access to the cluster for raw expression data. Steps 4+ can run locally.

### 1. `Preprocessing.R` / `Preprocessing.sh`
**Purpose:** Preprocess scRNA-seq data for a specific cortical layer.

- **Input:** raw expression data from cluster (`/home/jyang51/YangLabData/stang/.../per_sample/`), `layer_predict_400_151673_all.txt`
- Filters cells to a specific cortical layer (argument: layer number 1–7)
- Quality control: filters cells (<200 genes), genes (<3 cells), mitochondrial content (>15%), and samples (<2 cell types)
- Normalizes expression (library-size normalization + log1p)
- Runs **LIANA** cell-cell communication analysis with 5 scoring methods (NATMI, SCA, logFC, CellPhoneDB, Connectome)
- Builds 4D communication tensors (samples x LR pairs x sender x receiver) for 4 methods:
  - `natmi.prod_weight` (magnitude)
  - `natmi.edge_specificity` (specificity)
  - `cellphonedb.lr.mean`
  - `logfc.logfc_comb`
- **Output:** `Data/DLPFC_ScRNA/{method}/c2ctensor_layer_{layer}.rds`

### 2. `Preprocessing_Nolayer.R` / `Preprocessing_Nolayer.sh`
**Purpose:** Same preprocessing pipeline but without layer stratification (layer-independent analysis).

- **Input:** raw expression data from cluster (same as step 1)
- Processes the entire snRNA-seq dataset without filtering by cortical layer
- Runs LIANA by sample batches (5 batches of ~79 samples each) to avoid memory issues — without layer filtering, all ~1.5M cells are included, making it too large to process in a single run
- **Output:** `Data/DLPFC_ScRNA/No_Layer/liana_res_batch{1-5}.rds`

### 3. `Build_Tensor_Nolayer.R` / `Build_Tensor_Nolayer.sh`
**Purpose:** Assemble communication tensors from batch results for the layer-independent analysis.

- **Input:** `liana_res_batch{1-5}.rds` from step 2
- Combines the 5 batch LIANA results
- Builds the same 4 communication tensors as in step 1
- **Output:** `Data/DLPFC_ScRNA/{method}/c2ctensor_no_layer.rds`

### 4. `generate_layer_summaries.R`
**Purpose:** Generate layer summary data from raw layer predictions.

- **Input:** `layer_predict_400_151673_all.txt`
- Computes:
  - `layer_predict_summary.txt` — cell counts per sample per layer
  - `layer_predict_cell_type_proportions.txt` — cell type proportions per sample per layer
- Also generates **Figure 1** (requires `AD_eff_pval.txt` from step 5)
- **Output:** `Data/DLPFC_ScRNA/layer_predict_summary.txt`, `Data/DLPFC_ScRNA/layer_predict_cell_type_proportions.txt`, `Results/Figures/cellphonedb.lr.mean/Figure1.png`

### 5. `dcomp_by_layer.R` / `dcomp_by_layer.sh`
**Purpose:** Core analysis — tensor decomposition and statistical testing.

- **Input:** `c2ctensor_*.rds` from steps 1/3, clinical data (`dataset_basic_processed_Feb_2024.tsv`, `dataset_742_long_06-07-2022.xlsx`, `ROSMAP_clinical.csv`), `dcomp.R` from STACCato
- Loads the communication tensor for a given method/layer combination (4 methods x 8 layers = 32 jobs)
- Loads clinical covariates (sex, education, age at death, APOE genotype, TOMM40 haplotypes, medications, cognitive diagnosis)
- Determines tensor ranks via eigenvalue variance explained
- Runs **STACCato** supervised tensor decomposition to estimate covariate effects on CCC
- Performs **bootstrap** for p-value estimation
- Runs **permutation tests** (shuffling disease labels) to generate null distributions for GSEA
- **Output:**
  - `Results/Layer_{0-7}/{method}/staccato_all_cov.rds` — decomposition results
  - `Results/Layer_{0-7}/{method}/staccato_all_cov_P.rds` — bootstrap p-values
  - `Results/Layer_{0-7}/{method}/AD_eff_pval.txt`, `MCI_eff_pval.txt` — estimated effects and p-values
  - `Results/Layer_{0-7}/{method}/Permutation/AD_Eff_{idx}.txt`, `MCI_Eff_{idx}.txt` — permuted effects

### 6. `generate_table_s1.R`
**Purpose:** Generate Table S1 from tensor files, clinical data, and decomposition results.

- **Input:** `c2ctensor_*.rds` from steps 1/3, clinical data, `AD_eff_pval.txt` from step 5
- Computes: sample counts, ADD/MCI/NCI counts, number of cell types, LR pairs, and significant CCC events (top 5% by effect size with p < 0.05)
- **Output:** `Results/Table_S1.txt`

---

## Publication Figure Script

### `plot.R`
**Purpose:** Generates all main and supplementary figures for the manuscript, using the `cellphonedb.lr.mean` method.

#### Figures produced (output directory: `Results/Figures/cellphonedb.lr.mean/`):

| Figure | Output File | Lines | Description |
|--------|-------------|-------|-------------|
| **Figure 1** | `Figure1.png` | ~204-322 | 4-panel: (A) cell counts per layer, (B) cell type proportions, (C) Jaccard index vs. layer-independent, (D) pairwise Jaccard heatmap |
| **Figure 2** | `Figure2.png` | ~461-575 | (A) Top 50 positive ADD effects, (B) top 50 negative ADD effects from layer-independent, tracked across all layers |
| **Figure 3** | `Figure_3.png` | ~577-665 | Circos/chord diagrams of cell-type communication for significant ADD events (positive vs. negative) across all 8 analyses |
| **Figure 4** | `Figure_4.png` | ~669-774 | (A) Microglia as sender, (B) Microglia as receiver: ADD effects on GWAS risk gene CCC events in Layer 5 vs. layer-independent, Layer 4, Layer 6 |
| **Figure 5** | `Figure5.png` | ~845-922 | Scatter plot of ADD vs. MCI effects, faceted by layer, with significance categories |
| **Figure S1** | `FS_1.png` | ~324-382 | Volcano plots of ADD effects vs. -log10(p-value), faceted by layer |
| **Figure S2** | `FS_2.png` | ~776-838 | Layer 5 Microglia as sender: non-GWAS-gene CCC events |
| **Figure S3** | `FS_3.png` | ~776-842 | Layer 5 Microglia as receiver: non-GWAS-gene CCC events |
| **Figure S4** | `FS_4.png` | ~384-422 | Volcano plots of MCI effects vs. -log10(p-value), faceted by layer |
| **Figure S5** | `FS_5.png` | ~424-459 | (A) Jaccard index: MCI CCC events each layer vs. layer-independent, (B) pairwise Jaccard heatmap for MCI |
| **Figure S6** | `FS_6.png` | ~577-667 | Circos/chord diagrams for significant MCI events across all 8 analyses |
| **Figure S7** | `FS_7.png` | ~924-977 | CCC events with opposite ADD vs. MCI effect directions in Layers 5 and 6 |

---

## Exploratory / Analysis Scripts (NOT used in the manuscript)

### `compare_methods.R`
Compares communication scores and estimated ADD effects across the 4 scoring methods for the layer-independent (Layer 0) analysis. Generates scatter plots (CellPhoneDB vs. NATMI), score-vs-effect plots, and a correlation heatmap across methods. Exploratory analysis to justify method selection.

### `compare_estimated_effects_by_different_methods.R`
Compares estimated covariate effects (AD medications, APOE) across the 4 scoring methods for the layer-independent analysis. Generates LRP1-related statin effect plots, correlation heatmaps of AD effects, Jaccard overlap of top-1000 AD-associated CCC events, and top-50/200 dot plots comparing CellPhoneDB and NATMI. Also saves medication and APOE effect/p-value tables.

### `LayerSummary.Rmd`
Interactive R Markdown report producing an HTML document with the same core analyses as `plot.R` (volcano plots, cell-count and cell-type-proportion summaries, Jaccard heatmaps and bar charts, circos diagrams, Layer 5 Microglia APP and FGF ligand analyses). Exploratory version of `plot.R` with less polished formatting.

---

## Directory Structure

```
ROSMAP_C2C/
  Data/
    DLPFC_ScRNA/           # Input data and communication tensors
      {method}/            # Tensors per scoring method
  Results/
    Layer_{0-7}/           # Decomposition results per layer
      {method}/            # Results per scoring method
    Figures/               # Publication figures
      {method}/
  Scripts/                 # All analysis scripts
```

## Dependencies

- **R packages:** SingleCellExperiment, scater, scuttle, liana, decoupleR, reticulate, tensor, dplyr, tidyr, ggplot2, circlize, CCPlotR, patchwork, gridExtra, pheatmap, ggpubr, rstatix, reshape2, readr, readxl, parallel
- **Python packages:** cell2cell, gseapy, pandas, numpy
- **Conda environment:** `cell2cell`
- **Custom package:** STACCato (from `~/projects/Projects/STDCC/Package/STACCato/`)

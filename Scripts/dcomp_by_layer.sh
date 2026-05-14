#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=10G
#SBATCH --time=2-00:00:00
#SBATCH --partition=preemptable,week-long-cpu,month-long-cpu,largemem
#SBATCH --job-name=dcomp
#SBATCH --error=/home/qdai8/projects/logs/job.%A_%a.error
#SBATCH --output=/home/qdai8/projects/logs/job.%A_%a.out

# Load necessary modules and set up the environment
module load R

# Define base and script directories
project_dir="/home/qdai8/projects/Projects/C2C_ROSMAP"
r_scripts="${project_dir}/Scripts/"
# python_script="${r_scripts}/gsea.py"

# Variables from SLURM
index=${SLURM_ARRAY_TASK_ID}
n_boot=1999
n_thread=10
n_permute=1999

# Function to run R scripts
run_r_script() {
    script=$1
    args=$2
    Rscript ${script} ${args}
}

# # Function to run GSEA analysis
# run_gsea() {
#     disease=$1
#     in_dir="${project_dir}/Results/Layer_${layer}/${disease}_Eff.txt"
#     out_dir="${project_dir}/Results/Layer_${layer}/${disease}_Eff_GSEA"
#     tmp_dir="${project_dir}/Results/Layer_${layer}/${disease}_GSEA/"
#     mkdir -p ${tmp_dir}
#     python3 ${python_script} ${in_dir} ${out_dir} ${tmp_dir}
# }

# Execute decomposition by layer
run_r_script "${r_scripts}/dcomp_by_layer.R" "${n_boot} ${n_thread} ${n_permute} ${index}"

# sbatch --array=1-32 /home/qdai8/projects/Projects/C2C_ROSMAP/Scripts/dcomp_by_layer.sh

#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=2-00:00:00
#SBATCH --partition=preemptable,week-long-cpu,month-long-cpu,largemem
#SBATCH --job-name=build_tensor
#SBATCH --error=/home/qdai8/projects/logs/job.%J.error
#SBATCH --output=/home/qdai8/projects/logs/job.%J.out

source ~/.bashrc
conda activate cell2cell 
module load R/4.3.2
Rscript /home/qdai8/projects/Projects/C2C_ROSMAP/Scripts/Build_Tensor_Nolayer.R


# sbatch /home/qdai8/projects/Projects/C2C_ROSMAP/Scripts/Build_Tensor_Nolayer.sh


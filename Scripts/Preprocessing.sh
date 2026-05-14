#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=5
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=30G
#SBATCH --time=2-00:00:00
#SBATCH --partition=preemptable,week-long-cpu,month-long-cpu,largemem
#SBATCH --job-name=preprocessing
#SBATCH --error=/home/qdai8/projects/logs/job.%A_%a.error
#SBATCH --output=/home/qdai8/projects/logs/job.%A_%a.out

layer=${SLURM_ARRAY_TASK_ID}
source ~/.bashrc
conda activate cell2cell 
module load R/4.3.2
Rscript /home/qdai8/projects/Projects/C2C_ROSMAP/Scripts/Preprocessing.R ${layer} 

# sbatch --array=1-7 /home/qdai8/projects/Projects/C2C_ROSMAP/Scripts/Preprocessing.sh
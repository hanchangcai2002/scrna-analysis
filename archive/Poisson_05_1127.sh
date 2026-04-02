#!/bin/bash
#SBATCH -p RM-shared
#SBATCH -N 1
#SBATCH --time=72:00:00
#SBATCH -c 48
#SBATCH --job-name=Poisson
#SBATCH --output=logs/Poisson_%a.out
#SBATCH --error=logs/Poisson_%a.err
#SBATCH --mail-user=h6cai@ucsd.edu
#SBATCH --mail-type=ALL

cd /ocean/projects/med220007p/hcai5/out

module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env


Rscript /ocean/projects/med220007p/hcai5/code/Poisson_05_1127.R

#!/bin/bash
#SBATCH -N 1
#SBATCH -p RM
#SBATCH -t 24:00:00
#SBATCH --ntasks-per-node=128

cd /jet/home/hcai5/Jul14

module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env

Rscript ./4_DE_analysis.R
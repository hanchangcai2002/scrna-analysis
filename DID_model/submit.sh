#!/bin/bash
#SBATCH -N 2
#SBATCH -p RM-512
#SBATCH -t 72:00:00
#SBATCH --ntasks-per-node=128

cd /jet/home/hcai5/Jul17

module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env

Rscript /jet/home/hcai5/Jul17/DID2.R
#!/bin/bash
#SBATCH -N 1
#SBATCH -p RM-shared
#SBATCH -t 24:00:00
#SBATCH -c 48
#SBATCH --mail-user=h6cai@ucsd.edu
#SBATCH --mail-type=end
#SBATCH -o UTR0725-%j

cd /ocean/projects/med220007p/hcai5/out
Rscript /ocean/projects/med220007p/hcai5/code/0725_UTR.R
#!/bin/bash
#SBATCH -p RM-512
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2 --mem=32G
#SBATCH --array=13-24
#SBATCH --time=72:00:00
#SBATCH --job-name=compB_1105
#SBATCH --output=logs/compB_%a.out
#SBATCH --error=logs/compB_%a.err
#SBATCH --mail-user=h6cai@ucsd.edu
#SBATCH --mail-type=ALL

cd /ocean/projects/med220007p/hcai5/out

module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env

echo "=========================================="
echo "Processing chunk ${SLURM_ARRAY_TASK_ID}"
echo "Node: ${SLURM_NODELIST}"
echo "Start time: $(date)"
echo "=========================================="

start_time=$(date +%s)

Rscript ../code/chunk_comparison_1104.R \
  --prepared_dir ../data/prepared \
  --chunk_id ${SLURM_ARRAY_TASK_ID} \
  --out_dir ./Nov04

exit_code=$?
end_time=$(date +%s)
elapsed=$((end_time - start_time))

echo "=========================================="
echo "Chunk ${SLURM_ARRAY_TASK_ID} completed"
echo "Exit code: ${exit_code}"
echo "Time: $((elapsed/60))m $((elapsed%60))s"
echo "End time: $(date)"
echo "=========================================="

if [ ${exit_code} -eq 0 ]; then
    echo "✓ Chunk ${SLURM_ARRAY_TASK_ID} completed successfully"
else
    echo "✗ Chunk ${SLURM_ARRAY_TASK_ID} failed with exit code ${exit_code}"
fi
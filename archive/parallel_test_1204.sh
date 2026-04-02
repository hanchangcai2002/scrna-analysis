#!/bin/bash
#SBATCH -p RM-shared
#SBATCH --nodes=1
#SBATCH -c 48
#SBATCH --time=72:00:00
#SBATCH --job-name=parallel
#SBATCH --output=logs/parallel_%a.out
#SBATCH --error=logs/parallel_%a.err
#SBATCH --mail-user=h6cai@ucsd.edu
#SBATCH --mail-type=ALL

cd /ocean/projects/med220007p/hcai5/out

module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env

echo "=========================================="
echo "Start time: $(date)"
echo "=========================================="

start_time=$(date +%s)

Rscript ../code/parallel_1204.R \
  --prepared_dir ../data/prepared \
  --chunk_id 0 \
  --out_dir ./Dec04 \
  --ncores 3

exit_code=$?
end_time=$(date +%s)
elapsed=$((end_time - start_time))

echo "=========================================="
echo "Exit code: ${exit_code}"
echo "Time: $((elapsed/60))m $((elapsed%60))s"
echo "End time: $(date)"
echo "=========================================="

if [ ${exit_code} -eq 0 ]; then
    echo "✓ Chunk completed successfully"
else
    echo "✗ Chunk failed with exit code ${exit_code}"
fi
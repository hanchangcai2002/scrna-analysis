#!/bin/bash
#SBATCH -p RM-shared
#SBATCH -n 1
#SBATCH --job-name=test_chunk00
#SBATCH --output=logs/test_chunk00.out
#SBATCH --error=logs/test_chunk00.err
#SBATCH --cpus-per-task=1
#SBATCH --time=4:00:00
#SBATCH --mail-user=h6cai@ucsd.edu
#SBATCH --mail-type=all


cd /ocean/projects/med220007p/hcai5/out


module load gcc/13.3.1-p20240614
module load anaconda3/2024.10-1
conda activate bioc_env

echo "=========================================="
echo "Testing chunk_id=0"
echo "Start time: $(date)"
echo "=========================================="
module list
Rscript --version

start_time=$(date +%s)

Rscript ../code/chunk_comparison_1104.R \
  --prepared_dir ../data/prepared \
  --chunk_id 0 \
  --out_dir ./Nov04

exit_code=$?

end_time=$(date +%s)
elapsed=$((end_time - start_time))
elapsed_mins=$((elapsed / 60))
elapsed_secs=$((elapsed % 60))

echo "=========================================="
echo "Exit code: ${exit_code}"
echo "End time: $(date)"
echo "Elapsed time: ${elapsed_mins}m ${elapsed_secs}s (${elapsed} seconds total)"
echo "=========================================="

if [ ${exit_code} -eq 0 ]; then
    echo "✓ Test completed successfully"
else
    echo "✗ Test failed with exit code ${exit_code}"
fi
#!/bin/bash
#SBATCH --qos batch
#SBATCH --partition compute
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 22
#SBATCH --mem 16G
#SBATCH --time 0-8:00
#SBATCH --array=0-7

################################################################################
# Run significance threshold tests with 10,000 permutations
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-13
################################################################################

set -eou pipefail

##### VARIABLES #####

# Sample size
sample_sizes=(10 20 30 40 50 60 80 100)

# R container
base_dir=/projects/compsci/vmp/ri_f1_power
container=${base_dir}/containers/r_qtl2.sif

# Current sample size from array
n=${sample_sizes[${SLURM_ARRAY_TASK_ID}]}

module load singularity

singularity exec ${container} Rscript bxd_permutations.R ${n}


#!/bin/bash
#SBATCH --qos batch
#SBATCH --partition compute
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 4G
#SBATCH --time 0-1:00
#SBATCH --array=0-7

################################################################################
# Test 1000 perm simulation to determine memory and speed
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-11
################################################################################
set -eou pipefail

##### VARIABLES #####

# Heritability
h=$1

# Effect size
eff_size=$2

# Sample size
sample_sizes=(10 20 30 40 50 60 80 100)

# R container
base_dir=/projects/compsci/vmp/ri_f1_power
container=${base_dir}/containers/r_qtl2.sif

##### MAIN #####

# Current sample size from array
n=${sample_sizes[${SLURM_ARRAY_TASK_ID}]}

module load singularity

singularity exec ${container} Rscript bxd_test_sim.R ${h} ${eff_size} ${n}

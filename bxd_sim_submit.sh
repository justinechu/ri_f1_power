#!/bin/bash
#SBATCH --qos batch
#SBATCH --partition compute
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 4G
#SBATCH --time 0-1:00

################################################################################
# Run 1000 perm simulation with 3 variables
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-11
################################################################################


##### VARIABLES #####

# Heritability
herits=(0.1 0.2 0.4 0.6 0.8 0.9)

# Effect sizes
eff_sizes=(0.1 0.2 0.4 0.6 0.8 1.0)

##### MAIN #####

# For each heritability and effect size
for h in ${herits[@]}
do
  for eff_size in ${eff_sizes[@]}
  do
    sbatch bxd_test_sim.sh ${h} ${eff_size}
  done
done
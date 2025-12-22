################################################################################
# Summarize thresholds for each sample size
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-16
################################################################################

library(tidyverse)
library(qtl2convert)
library(qtl2)

##### VARIABLES #####

# Base project directory.
base_dir = '/projects/compsci/vmp/ri_f1_power'

# Data directory.
data_dir = file.path(base_dir, 'data')

# BXD data directory.
bxd_dir = file.path(data_dir, 'BXD')

# BXD genotype file (on GRCm39)
bxd_geno_file = file.path(bxd_dir, 'BXD_geno_GRCm39.csv')

# Results directory.
results_dir = file.path(base_dir, 'results')

# BXD results directory.
bxd_out_dir = file.path(results_dir, 'BXD')

# Figure directory.
fig_dir = file.path(base_dir, 'figures')

# BXD figure directory.
bxd_fig_dir = file.path(fig_dir, 'BXD')

# Sample sizes
sample_size = c(10, 20, 30, 40, 50, 60, 80, 100)


##### MAIN #####

# Added sample size column
# for (n in sample_size) {
#   data = readr::read_csv(file.path(bxd_out_dir, paste0("n_", n, "_threshold_permutations.csv")))
#   data$sample_size = n
#   file_name <- paste("n", n, "threshold_permutations", sep = "_")
#   write_csv(data, file = file.path(bxd_out_dir, paste(file_name, "csv", sep = ".")))
#   }

# Get file names
filenames = dir(path = bxd_out_dir, pattern = "_threshold_permutations_20250619.csv$", full.names = TRUE)

# Read in files and combine to one df
data = lapply(filenames, readr::read_csv, show_col_types = FALSE) %>% bind_rows()

# Calculate 95% threshold for each sample size
data = data %>% 
  pivot_longer(cols = c(BXD, F1), names_to = "cross_type", values_to = "threshold") %>% 
  group_by(sample_size, cross_type) %>% 
  summarize(threshold = quantile(threshold, 0.95))

# Write out thresholds file
write_csv(data, file = file.path(bxd_out_dir, "bxd_n_thresholds_20250619.csv"))

# Read in file
thresholds = readr::read_csv("/projects/compsci/vmp/ri_f1_power/results/BXD/bxd_n_thresholds_20250619.csv")

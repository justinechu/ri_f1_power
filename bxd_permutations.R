################################################################################
# Threshold permutations with input from command line
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-13
################################################################################

library(tidyverse)
library(qtl2convert)
library(qtl2)
library(mvtnorm)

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


# Heritability
h = 0.5

# Effect size
eff_size = 0.5

# Create vector of effect sizes for each strain
bxd_eff_size = c(-eff_size, eff_size)
f1_eff_size = c(0, eff_size)

# Arguments from terminal
args = commandArgs(trailingOnly = TRUE)

# Check for all arguments necessary
if (length(args) != 1) {
  stop("Arguments required: sample_size")
}

# Sample size
n = args[1]


##### MAIN #####

# Create scratch directory: temp directory for each combination
scratch_dir = file.path('/flashscratch/chuj', paste0("bxd_threshold_n_", n))
dir.create(scratch_dir, recursive = TRUE, showWarnings = FALSE)

### Create BXD genoprobs and kinship matrix.

# Read in the BXD genotypes.
geno = readr::read_csv(bxd_geno_file)

# Get the markers.
markers = geno[,1:4]

# Remove the marker columns and the F1 BXD strains.
geno = geno |>
  select(-chr, -cm, -mb, -ends_with('F1')) |>
  mutate(across(everything(), .fns = function(z) { 
    str_replace(z, pattern = 'U', replacement = 'N')}))

# Choose random subset of strains to use
strains_subset = sample(names(geno[2:199]), n)
geno = geno[, c("marker", strains_subset)]

write_csv(geno, file = file.path(scratch_dir, 'geno.csv'))

# Create marker maps and write out.
pmap = markers[,c(2, 1, 4)]
colnames(pmap)[3] = 'pos'
write_csv(pmap, file = file.path(scratch_dir, 'pmap.csv'))

gmap = markers[,c(2, 1, 3)]
colnames(gmap)[3] = 'pos'
write_csv(gmap, file = file.path(scratch_dir, 'gmap.csv'))

# Create cross info and write out.
cross_info = data.frame(id = colnames(geno)[-1],
                        cross_direction = 'BxD')
write_csv(cross_info, file = file.path(scratch_dir, 'cross_info.csv'))

# Write out the control file.
write_control_file(output_file = file.path(scratch_dir, 'cross.json'), 
                   crosstype   = 'risib', 
                   geno_file   = 'geno.csv',
                   gmap_file   = 'gmap.csv', 
                   pmap_file   = 'pmap.csv',
                   crossinfo_file  = 'cross_info.csv',
                   crossinfo_codes = c('BxD' = 0L),
                   geno_codes      = c(B = 1L, D = 2L),
                   alleles         = c('B', 'D'),
                   geno_transposed = TRUE, 
                   overwrite       = TRUE, 
                   xchr = 'X')

# Read in the cross object.
cross = read_cross2(file.path(scratch_dir, 'cross.json'), quiet = FALSE)

# Calculate the genoprobs.
probs_strains = calc_genoprob(cross = cross,
                              map = cross$gmap
                              )

# Calculate the overall kinship matrix.
K = calc_kinship(probs = probs_strains)

# Calculate the LOCO kinship matrices.
K_loco = calc_kinship(probs_strains, type = 'loco')


### Create BXD-F1 genoprobs and kinship matrices

# Change the genotypes to B and H.
geno_f1 = geno |>
  pivot_longer(cols = starts_with('BXD')) |>
  mutate(value = if_else(value == 'D', 'H', value)) |>
  pivot_wider()

write_csv(geno_f1, file = file.path(scratch_dir, 'geno_f1.csv'))

# Create covariates file with sex.
covar = data.frame(id  = colnames(geno_f1)[-1],
                   sex = 'female')
write_csv(covar, file = file.path(scratch_dir, 'covar.csv'))

# Write out the control file.
write_control_file(output_file = file.path(scratch_dir, 'bxd_F1_cross.json'),
                   crosstype   = 'bc',
                   geno_file   = 'geno_f1.csv',
                   gmap_file   = 'gmap.csv',
                   pmap_file   = 'pmap.csv',
                   covar_file  = 'covar.csv',
                   sex_covar   = 'sex',
                   sex_codes   = c(female = 'female', male = 'male'),
                   geno_codes  = c(B = 1L, H = 2L, D = 3L),
                   alleles     = c('B', 'D'),
                   na.strings  = c('-', 'NA', 'N'),
                   geno_transposed = TRUE,
                   overwrite       = TRUE,
                   xchr = 'X')

# Read in the cross object.
f1_cross = read_cross2(file.path(scratch_dir, 'bxd_F1_cross.json'), quiet = FALSE)

# Calculate the genoprobs.
f1_probs = calc_genoprob(f1_cross)

# Calculate the overall kinship matrix.
K_f1 = calc_kinship(probs = f1_probs)

# Calculate LOCO kinship
f1_K_loco = calc_kinship(f1_probs, type = 'loco')

### Simulate phenotypes

# Randomly select a chr to simulate QTL at
chr = sample(names(probs_strains), 1)

# Randomly select a marker to simulate QTL at
marker = sample(cross$pmap[[chr]], 1)

# LOCO kinship matrix for subset of strains
K_loco_chr = K_loco[[chr]]
f1_K_loco_chr = f1_K_loco[[chr]]

# Get genoprobs at specific marker and for subset of strains
probs_marker = pull_genoprobpos(genoprobs = probs_strains,
                                marker = names(marker)
                                )

probs_marker_f1 = pull_genoprobpos(genoprobs = f1_probs,
                                   marker = names(marker)
                                   )

# Generate correlated Gaussian noise
noise_bxd = t(rmvnorm(n = 1, sigma = K))
noise_f1 = t(rmvnorm(n = 1, sigma = K_f1))

# Implement effect size to genoprobs
bxd_eff = probs_marker %*% bxd_eff_size
f1_eff = probs_marker_f1 %*% f1_eff_size

# Create phenotypes
pheno_bxd = h*bxd_eff + ((1-h)*noise_bxd)
pheno_f1 = h*f1_eff + ((1-h)*noise_f1)

# Threshold permutations
perm_bxd <- scan1perm(genoprobs = probs_strains,
                      pheno = pheno_bxd,
                      kinship = K_loco_chr,
                      n_perm = 10000,
                      cores = 20
                      )

perm_f1 <- scan1perm(genoprobs = f1_probs,
                     pheno = pheno_f1,
                     kinship = f1_K_loco_chr,
                     n_perm = 10000,
                     cores = 20
                     )

# Save data to df
data = data.frame(perm_bxd, perm_f1)
colnames(data) = c("BXD", "F1")
data$sample_size = n

# Write out threshold results
file_name <- paste("n", n, "threshold_permutations_20250619", sep = "_")
write_csv(data,
          file = file.path(bxd_out_dir, paste(file_name, "csv", sep = "."))
          )

################################################################################
# BXD QTL simulation with 1000 perms
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-24
################################################################################

library(tidyverse)
library(mvtnorm)
library(qtl2)
library(qtl2convert)

##### VARIABLES #####

# Arguments from terminal
args = commandArgs(trailingOnly = TRUE)

# Check for all arguments necessary
if (length(args) != 3) {
  stop("Arguments required: herit, eff_size, sample_size")
}

# Heritability
h = as.numeric(args[1])

# Effect size
eff_size = as.numeric(args[2])

# Sample size
n = as.numeric(args[3])

print(c(h, eff_size, n))

# Base project directory
base_dir = '/projects/compsci/vmp/ri_f1_power'

# Data directory
data_dir = file.path(base_dir, 'data')

# BXD data directory
bxd_dir = file.path(data_dir, 'BXD')

# BXD genotype file (on GRCm39)
bxd_geno_file = file.path(bxd_dir, 'BXD_geno_GRCm39.csv')

# Results directory
results_dir = file.path(base_dir, 'results')

# BXD results directory
bxd_out_dir = file.path(results_dir, 'BXD')

# Scratch directory
scratch_dir = file.path('/flashscratch/chuj', paste("bxd", h, eff_size, n, sep = "_"))

# Number of permutations
n_perm = 1000

# Threshold
thr = 0.0

##### FUNCTIONS #####

##### FUNCTIONS #####

# Create scan1 object and return LOD score
get_lod <- function(genoprobs, pheno, kinship) {
  scan1(genoprobs = genoprobs,
        pheno = pheno,
        kinship = kinship)
}

# Harvest LOD peak
get_lod_peak <- function(lod, map, thr, prob) {
  find_peaks(scan1_output = lod,
             map = map,
             threshold = thr,
             prob = prob)
}

# Calculate simulated phenotypes
calc_sim_pheno <- function(probs, h, eff_size, kinship) {
  # Generate correlated Gaussian noise
  noise = t(rmvnorm(n = 1, sigma = kinship))
  
  # Implement effect size to genoprobs
  eff = probs %*% eff_size
  
  # Create phenotypes
  pheno = h*(eff) + ((1-h)*noise)
  
  return(pheno)
}

##### MAIN #####

# Create scratch directory: temp directory for each combination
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
probs = calc_genoprob(cross = cross,
                      map = cross$gmap)

# Calculate the overall kinship matrix.
K = calc_kinship(probs = probs)

# Calculate the LOCO kinship matrices.
K_loco = calc_kinship(probs, type = 'loco')


### Create BXD-F1 genoprobs and kinship matrices

# Change the genotypes to B and H.
geno_f1 = geno |>
  pivot_longer(cols = starts_with('BXD')) |>
  mutate(value = if_else(value == 'D', 'H', value)) |>
  pivot_wider()

write_csv(geno_f1, file = file.path(scratch_dir, 'geno_f1.csv'))

# Create covariates file with sex.
covar = data.frame(id  = colnames(geno)[-1],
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

# Calculate overall kinship for F1
f1_K = calc_kinship(f1_probs, type = 'overall')

# Calculate LOCO kinship
f1_K_loco = calc_kinship(f1_probs, type = 'loco')

### Run simulations

# Create df to store simulation data
sim_data = expand.grid(h = h,
                       effect_size = eff_size,
                       sample_size = n,
                       perm = c(1:n_perm))

# Create space for data in df
data_columns = c("chr",
                 "marker",
                 "LOD_BXD",
                 "LOD_F1",
                 "max_pos_BXD",
                 "max_pos_F1",
                 "ci_lo_BXD",
                 "ci_hi_BXD",
                 "ci_lo_F1",
                 "ci_hi_F1",
                 "D_freq_BXD",
                 "D_freq_F1",
                 "slope_BXD",
                 "slope_F1",
                 "pheno_var_BXD",
                 "pheno_var_F1")

sim_data[data_columns] = 0

# Create vector of effect sizes
bxd_eff_size = c(-eff_size, eff_size)
f1_eff_size = c(0, eff_size)

for (i in 1:n_perm) {
  
  # Randomly select a chr to simulate QTL at and save to df
  chr = sample(names(probs), 1)
  sim_data[i, "chr"] = chr
  
  # Randomly select a marker to simulate QTL at and save to df
  # pmap: list of chr with markers for each
  marker = sample(cross$pmap[[chr]], 1)
  sim_data[i, "marker"] = marker
  
  # Subset of strains to use
  strains_subset = sample(names(geno[2:199]), n)
  
  # Overall kinship matrix for subset of strains
  K_chr = K[strains_subset, strains_subset]
  f1_K_chr = f1_K[strains_subset, strains_subset]
  
  # LOCO kinship matrix for subset of strains
  K_loco_chr = K_loco[[chr]][strains_subset, strains_subset]
  f1_K_loco_chr = f1_K_loco[[chr]][strains_subset, strains_subset]
  
  # Get genoprobs at specific marker and for subset of strains
  probs_marker = pull_genoprobpos(genoprobs = probs,
                                  marker = names(marker)
                                  ) [strains_subset, ]
  
  probs_marker_f1 = pull_genoprobpos(genoprobs = f1_probs,
                                     marker = names(marker)
                                     ) [strains_subset, 1:2]
  
  # Save D allele frequency to df
  # BXD = (2 * number of DD) / (2 * number of strains)
  # F1 = (2 * number of DD) / (2 * number of strains)
  sim_data[i, "D_freq_BXD"] = (2*sum(probs_marker[, 2])) / (2*n)
  sim_data[i, "D_freq_F1"] = (sum(probs_marker[, 2])) / (2*n)
  
  # Create simulated phenotypes
  pheno_bxd = calc_sim_pheno(probs_marker, h, bxd_eff_size, K_chr)
  pheno_f1 = calc_sim_pheno(probs_marker_f1, h, f1_eff_size, f1_K_chr)
  
  # Save effect size slope to df
  sim_data[i, "slope_BXD"] = fit1(probs_marker, pheno_bxd, K_loco_chr)$coef[[2]]
  sim_data[i, "slope_F1"] = fit1(probs_marker_f1, pheno_f1, f1_K_loco_chr)$coef[[2]]
  
  # Save phenotype variance to df
  sim_data[i, "pheno_var_BXD"] = var(pheno_bxd)
  sim_data[i, "pheno_var_F1"] = var(pheno_f1)
  
  # LOD scores for BXD
  lod_bxd = get_lod(probs[strains_subset, chr], pheno_bxd, K_loco_chr)
  
  # Get max peak for BXD
  peaks_bxd = get_lod_peak(lod_bxd, cross$pmap, thr, prob = 0.95)
  
  # LOD scores for F1
  lod_f1 = get_lod(f1_probs[strains_subset, chr], pheno_f1, f1_K_loco_chr)
  
  # Get max peak for F1
  peaks_f1 = get_lod_peak(lod_f1, cross$pmap, thr, prob = 0.95)
  
  # Save LOD peak scores
  sim_data[i, "LOD_BXD"] = peaks_bxd$lod
  sim_data[i, "LOD_F1"] = peaks_f1$lod
  
  # Save position of LOD peaks
  sim_data[i, "max_pos_BXD"] = peaks_bxd$pos
  sim_data[i, "max_pos_F1"] = peaks_f1$pos
  
  # Save support interval bounds
  sim_data[i, "ci_lo_BXD"] = peaks_bxd$ci_lo
  sim_data[i, "ci_hi_BXD"] = peaks_bxd$ci_hi
  sim_data[i, "ci_lo_F1"] = peaks_f1$ci_lo
  sim_data[i, "ci_hi_F1"] = peaks_f1$ci_hi
  
} # for(i)

file_name <- paste("h", h, "eff_size", eff_size, "n", n,"lod_scores", sep = "_")
write_csv(sim_data,
          file = file.path(bxd_out_dir, paste(file_name, "csv", sep = "."))
          )

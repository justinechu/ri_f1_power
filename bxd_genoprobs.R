library(tidyverse)
library(qtl2convert)
library(qtl2)

#### VARIABLES #####

# Base project directory.
base_dir = 'C:/Users/chuj/Documents/JC_ssp_gatti_lab_2025'

# Data directory.
data_dir = file.path(base_dir, 'data')

# BXD data directory.
bxd_data_dir = file.path(data_dir, 'BXD')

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


##### MAIN #####

### Create BXD genoprobs and kinship matrix.

# Read in the BXD genotypes.
geno = read_csv(bxd_geno_file)

# Get the markers.
markers = geno[,1:4]

# Remove the marker columns and the F1 BXD strains.
geno = geno |>
  select(-chr, -cm, -mb, -ends_with('F1')) |>
  mutate(across(everything(), .fns = function(z) { 
    str_replace(z, pattern = 'U', replacement = 'N')}))

write_csv(geno, file = file.path(bxd_data_dir, 'geno.csv'))

# Create marker maps and write out.
# Columns 2, 1, 4 are used for columns in pmap
pmap = markers[,c(2, 1, 4)]
colnames(pmap)[3] = 'pos'
write_csv(pmap, file = file.path(bxd_data_dir, 'pmap.csv'))

# Columns 2, 1, 3 are used for columns in pmap
gmap = markers[,c(2, 1, 3)]
colnames(gmap)[3] = 'pos'
write_csv(gmap, file = file.path(bxd_data_dir, 'gmap.csv'))

# Create cross info and write out.
cross_info = data.frame(id = colnames(geno)[-1],
                        cross_direction = 'BxD')
write_csv(cross_info, file = file.path(bxd_data_dir, 'cross_info.csv'))

# Write out the control file.
write_control_file(output_file = file.path(bxd_data_dir, 'cross.json'), 
                   crosstype   = 'risib', 
                   geno_file   = 'geno.csv',
                   gmap_file   = 'gmap.csv', 
                   pmap_file   = 'pmap.csv',
                   crossinfo_file  = 'cross_info.csv',
                   crossinfo_codes = c('BxD' = 0L),
                   geno_codes      = c(B = 1L, H = 2L, D = 3L),
                   alleles         = c('B', 'D'),
                   geno_transposed = TRUE, 
                   overwrite       = TRUE, 
                   xchr = 'X')

# Read in the cross object.
cross = read_cross2(file.path(bxd_data_dir, 'cross.json'), quiet = FALSE)

# Calculate the genoprobs.
probs = calc_genoprob(cross = cross,
                      map = cross$gmap
                      )

# Calculate the overall kinship matrix.
K = calc_kinship(probs)

# Calculate the LOCO kinship matrices.
K_loco = calc_kinship(probs, type = 'loco')

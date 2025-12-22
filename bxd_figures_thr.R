################################################################################
# Plot power curves and interval widths from QTL power simulations, BXD and F1
# Saved to bxd_h_eff_size_n_power_summary_data.csv
# 
# Saved to bxd_h_eff_size_n_power_data.csv
# with standard error for BXD and F1 groups
#
# Justine Chu
# justine.chu@jax.org
# 2025-07-08
################################################################################

library(tidyverse)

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


##### MAIN #####

# Read in threshold file and get mean threshold across sample sizes
thresholds = readr::read_csv(file.path(bxd_out_dir, "bxd_n_thresholds_20250619.csv"))
threshold = mean(thresholds$threshold)

# Get file names
filenames = dir(path = bxd_out_dir, pattern = "_lod_scores.csv$", full.names = TRUE)

# Read in files and combine to one df
data = lapply(filenames, readr::read_csv, show_col_types = FALSE) %>% 
  bind_rows() %>% 
  filter(sample_size != 10) %>% 
  filter(h >= 0.2 & h <= 0.8)

### Calculate summary of power, interval width, and marker distance

# Pivot lod columns
lods_pivot = data %>% 
  # Select columns
  select(h, effect_size, sample_size, perm, marker, LOD_BXD, LOD_F1) %>% 
  # Pivot
  pivot_longer(cols = c(LOD_BXD, LOD_F1), 
               names_to = "cross_type", 
               names_prefix = "LOD_", 
               values_to = "LOD")

# Pivot ci_lo columns
ci_lo_pivot = data %>% 
  select(h, effect_size, sample_size, perm, marker, ci_lo_BXD, ci_lo_F1) %>% 
  pivot_longer(cols = c(ci_lo_BXD, ci_lo_F1), 
               names_to = "cross_type", 
               names_prefix = "ci_lo_", 
               values_to = "ci_lo")

# Pivot ci_hi columns
ci_hi_pivot = data %>% 
  select(h, effect_size, sample_size, perm, marker, ci_hi_BXD, ci_hi_F1) %>% 
  pivot_longer(cols = c(ci_hi_BXD, ci_hi_F1), 
               names_to = "cross_type", 
               names_prefix = "ci_hi_", 
               values_to = "ci_hi")

# Calculate power
# cols: h, effect_size, sample_size, marker, cross_type, LOD, ci_lo, ci_hi
power_data = lods_pivot %>% 
  left_join(ci_lo_pivot) %>% 
  left_join(ci_hi_pivot) %>% 
  filter(h >= 0.2 & h <= 0.8) %>% 
  group_by(h, effect_size, sample_size, cross_type) %>% 
  summarize(power = mean(LOD >= threshold & (marker >= ci_lo & marker <= ci_hi))) %>% 
  mutate(effect_size = as.character(effect_size))

# Calculate interval widths
interval_data = lods_pivot %>% 
  left_join(ci_lo_pivot) %>% 
  left_join(ci_hi_pivot) %>% 
  filter(LOD >= threshold & (marker >= ci_lo & marker <= ci_hi)) %>% 
  mutate(ci = ci_hi - ci_lo) %>% 
  group_by(h, effect_size, sample_size, cross_type) %>% 
  summarize(ci = mean(ci)) %>% 
  mutate(effect_size = as.character(effect_size)) 

# Pivot max_pos
max_pos_pivot = data %>% 
  select(h, effect_size, sample_size, perm, marker, max_pos_BXD, max_pos_F1) %>% 
  pivot_longer(cols = c(max_pos_BXD, max_pos_F1), 
               names_to = "cross_type", 
               names_prefix = "max_pos_", 
               values_to = "max_pos")

# Calculate marker distance
# Simulated QTL marker distance to actual marker simulated at
max_pos_data = max_pos_pivot %>% 
  left_join(lods_pivot) %>% 
  left_join(ci_lo_pivot) %>% 
  left_join(ci_hi_pivot) %>% 
  filter(LOD >= threshold & (marker >= ci_lo & marker <= ci_hi)) %>%
  mutate(distance = abs(max_pos - marker)) %>% 
  group_by(h, effect_size, sample_size, cross_type) %>% 
  summarize(distance = mean(distance)) %>% 
  mutate(effect_size = as.character(effect_size))

# Write out data to csv
write_csv(power_data, file = file.path(bxd_out_dir, "bxd_h_eff_size_n_power_data_thr.csv"))
write_csv(interval_data, file = file.path(bxd_out_dir, "bxd_h_eff_size_n_interval_data_thr.csv"))
write_csv(max_pos_data, file = file.path(bxd_out_dir, "bxd_h_eff_size_n_distance_data_thr.csv"))


### Plots 

# Read in data
power_data = read_csv(file.path(bxd_out_dir, "bxd_h_eff_size_n_power_data_thr.csv")) %>%
  mutate(effect_size = as.character(effect_size))

ggplot(data = power_data,
       # Layer with x as sample size and y as power, separate cross type by color
       mapping = aes(x = sample_size, y = power, color = effect_size)) +
  
  # Plot points
  geom_point(size = 1.5) +
  
  # Add lines connecting points for BXD and F1
  geom_line(aes(y = power, linetype = cross_type), linewidth = 1) +
  
  # Add horizontal line at power = 0.8
  geom_hline(yintercept = 0.8, color = "red") +
  
  # Subplot by heritability
  facet_wrap(~h) +
  
  # Add title and labels
  labs(title = "BXD QTL Power Simulations",
       x = "Number of Strains",
       y = "Power",
       linetype = "Cross",
       color = "Effect Size") +
  
  # X-axis tick marks
  scale_x_continuous(breaks = seq(0, 100, 20)) +
  
  theme(title = element_text(size = 18),
        text = element_text(size = 16),
        legend.title = element_text(size = 14))

# Save plot to BXD figures directory
ggsave("bxd_power_vs_sample_size_thr.png",
       path = bxd_fig_dir,
       width = 2400,
       height = 1800,
       units = "px",
       dpi = 300)

# Save plot to BXD figures directory
ggsave(filename = "bxd_power.svg",
       path = bxd_fig_dir,
       width = 8,
       height = 7,
       dpi = 600)

# Interval width vs sample size
# interval_data = read_csv(file.path(bxd_out_dir, "bxd_h_eff_size_n_interval_data_thr.csv")) %>% 
#   mutate(effect_size = as.character(effect_size))

ggplot(data = interval_data,
       mapping = aes(x = sample_size, y = ci, color = effect_size)) +
  geom_point(size = 2) +
  geom_line(aes(y = ci, linetype = cross_type), linewidth = 1.3) +
  facet_wrap(~h) +
  labs(title = "BXD QTL Support Interval Width",
       x = "Number of Strains",
       y = "Interval Width",
       linetype = "Cross",
       color = "Effect Size") +
  scale_x_continuous(breaks = seq(0, 100, 20)) +
  theme(title = element_text(size = 18), 
        text = element_text(size = 16),
        legend.title = element_text(size = 14))

# Save plot to BXD figures directory
ggsave("bxd_interval_width_vs_sample_size_thr.png",
       path = bxd_fig_dir,
       width = 2400,
       height = 1800,
       units = "px",
       dpi = 300)

# Save plot to BXD figures directory
ggsave(filename = "bxd_interval_width.svg",
       path = bxd_fig_dir,
       width = 8,
       height = 7,
       dpi = 600)

# Plot marker distances
# max_pos_data = read_csv(file.path(bxd_out_dir, "bxd_h_eff_size_n_distance_data_thr.csv")) %>% 
#   mutate(effect_size = as.character(effect_size))

ggplot(data = max_pos_data,
       mapping = aes(x = sample_size, y = distance, color = effect_size)) +
  geom_point(size = 2) +
  geom_line(aes(y = distance, linetype = cross_type), linewidth = 1.3) +
  facet_wrap(~h) +
  labs(title = "BXD QTL Marker Distance",
       x = "Number of Strains",
       y = "Distance",
       linetype = "Cross",
       color = "Effect Size") +
  theme(title = element_text(size = 18), 
        text = element_text(size = 16),
        legend.title = element_text(size = 14))

# Save plot to BXD figures directory
ggsave("bxd_marker_distance_vs_sample_size_thr.png",
       path = bxd_fig_dir,
       width = 2400,
       height = 1800,
       units = "px",
       dpi = 300)

# Save plot to BXD figures directory
ggsave(filename = "bxd_marker_distance.svg",
       path = bxd_fig_dir,
       width = 8,
       height = 7,
       dpi = 600)

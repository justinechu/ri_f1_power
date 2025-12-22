################################################################################
# Plot power curves from QTL mapping power simulations with BXD and BXD-F1
# Saved to bxd_h_eff_size_n_power_summary_data.csv
# 
# Saved to bxd_h_eff_size_n_power_data.csv
# with standard error for BXD and F1 groups
#
# Justine Chu
# justine.chu@jax.org
# 2025-06-11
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

# BXD same threshold data directory
bxd_same_thr_dir = file.path(bxd_out_dir, 'same_threshold')

# Heritability
herit <- c(0.1, 0.2, 0.4, 0.6, 0.8, 0.9)

# Percent variation / effect size
percent_var <- c(0.1, 0.2, 0.4, 0.6, 0.8, 1.0)

# Sample size (number of strains)
sample_size <- c(10, 20, 30, 40, 50, 60, 80, 100)


##### MAIN #####

# Get file names
filenames = dir(path = bxd_same_thr_dir, pattern = "_lod_scores.csv$", full.names = TRUE)

# Read in files and combine to one df
data = lapply(filenames, readr::read_csv, show_col_types = FALSE) %>% bind_rows()

# Calculate power
summary_data = data %>% 
  select(h, effect_size, sample_size, LOD_BXD, LOD_F1) %>% 
  pivot_longer(cols = c(LOD_BXD, LOD_F1), names_to = "cross_type", names_prefix = "LOD_", values_to = "LOD") %>% 
  group_by(h, effect_size, sample_size, cross_type) %>% 
  summarize(power = mean(LOD > 3)) %>% 
  mutate(effect_size = as.character(effect_size)) %>% 
  group_by(cross_type) %>% 
  mutate(st_err = sd(power)/sqrt(n()))

# Write out data to csv
write_csv(summary_data, file = file.path(bxd_out_dir, "bxd_h_eff_size_n_power_data.csv"))

# Make plots
ggplot(data = summary_data,
       # Layer with x as sample size and y as power, separate cross type by color
       mapping = aes(x = sample_size, y = power, color = effect_size)
       ) +
  
  # Plot points
  geom_point(size = 1.5) +
  
  # Add lines connecting points for BXD and F1
  geom_line(aes(y = power, linetype = cross_type), linewidth = 1) +
  
  # Add horizontal line at power = 0.8
  geom_hline(yintercept = 0.8, color = "red") +
  
  # Subplot by heritability
  facet_wrap(~h) +
  
  # Add title and labels
  labs(
    title = "BXD QTL Power Simulations",
    x = "Number of Strains",
    y = "Power",
    linetype = "Cross",
    color = "Effect Size"
    ) +
  
  # X-axis tick marks
  scale_x_continuous(breaks = seq(0, 100, 20)) +
  
  theme(
    title = element_text(size = 14),
    text = element_text(size = 12)
    )

# Save plot to BXD figures directory
ggsave("bxd_power_vs_sample_size.png",
       path = bxd_fig_dir,
       width = 2400,
       height = 1800,
       units = "px",
       dpi = 300
       )


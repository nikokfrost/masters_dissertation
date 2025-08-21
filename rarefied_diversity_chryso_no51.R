library(dplyr)
library(tidyr)
library(vegan)

# 0. Remove morphospecies 51 and make plot names unique
chryso2 <- chryso_counts %>%
  filter(combined_morphospecies_id != "51") %>%
  mutate(plot_u = paste(site, plot, sep = "_"))

# 1. Build plot-level abundance (without morphospecies 51)
plot_abund <- chryso2 %>%
  group_by(plot_u, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  )

# 2. Turn into matrix
plot_mat <- plot_abund %>%
  column_to_rownames("plot_u") %>%
  as.matrix()

# 3. Drop any all-zero rows (plots with zero total after removal)
nonzero    <- rowSums(plot_mat) > 0
plot_mat2  <- plot_mat[nonzero, , drop = FALSE]

# 4. Rarefaction size = smallest non-zero total
min_samp <- min(rowSums(plot_mat2))
cat("Rarefying to", min_samp, "individuals per plot (without morphospecies 51)\n")

# 5. Rarefy & compute metrics
rare_rich   <- rarefy(plot_mat2, sample = min_samp)
obs_rich    <- specnumber(plot_mat2)
shannon_div <- diversity(plot_mat2, index = "shannon")
evenness    <- shannon_div / log(obs_rich)

# 6. Assemble into a tibble
plot_diversity_no51 <- tibble(
  plot               = rownames(plot_mat2),
  site               = sub("_.*", "", plot),
  total_abundance    = rowSums(plot_mat2),
  rarefied_richness  = rare_rich,
  observed_richness  = obs_rich,
  shannon_diversity  = shannon_div,
  pielou_evenness    = evenness
)

print(plot_diversity_no51)

# 4. Now build the **site‐level** abundance matrix
site_abund <- chryso2 %>%
  group_by(site, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm = TRUE), .groups="drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  )

site_mat <- site_abund %>%
  column_to_rownames("site") %>%
  as.matrix()

# 5. Drop any all-zero sites (unlikely, but for safety)
site_mat2 <- site_mat[rowSums(site_mat) > 0, , drop = FALSE]

# 6. Rarefy to the smallest non-zero site total
min_samp_site <- min(rowSums(site_mat2))
cat("Rarefying sites to", min_samp_site, "individuals per site\n")

rare_rich_site <- rarefy(site_mat2, sample = min_samp_site)

# 7. Compute site‐level indices
obs_rich_site  <- specnumber(site_mat2)
shannon_site   <- diversity(site_mat2, index = "shannon")
evenness_site  <- shannon_site / log(obs_rich_site)

# 8. Assemble site‐level results
site_diversity_no51 <- tibble(
  site               = rownames(site_mat2),
  total_abundance    = rowSums(site_mat2),
  rarefied_richness  = rare_rich_site,
  observed_richness  = obs_rich_site,
  shannon_diversity  = shannon_site,
  pielou_evenness    = evenness_site
)

print(site_diversity_no51)

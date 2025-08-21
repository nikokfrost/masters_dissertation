library(dplyr)
library(tidyr)
library(vegan)

# 0. Clean the site names (drop any stray spaces)
chryso_clean <- chryso_counts %>%
  mutate(site = trimws(as.character(site)))

# 1. Build a plot‐by‐morphospecies abundance matrix
comm_mat <- chryso_clean %>%
  mutate(plot_u = paste(site, plot, sep = "_")) %>%
  group_by(plot_u, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  ) %>%
  as.data.frame()

rownames(comm_mat) <- comm_mat$plot_u
comm_mat$plot_u   <- NULL
comm_mat          <- as.matrix(comm_mat)

# 2. Drop any plots with zero total abundance
comm_mat <- comm_mat[rowSums(comm_mat) > 0, , drop = FALSE]

# 3. Rarefy to the smallest plot total
min_n     <- min(rowSums(comm_mat))
cat("Rarefying to", min_n, "individuals per plot\n")
comm_rare <- rrarefy(comm_mat, sample = min_n)

# 4. Run NMDS (k = 2 dimensions)
set.seed(42)
nmds <- metaMDS(comm_rare, distance = "bray", k = 2, trymax = 50)
cat("NMDS stress:", round(nmds$stress, 3), "\n")

# 5. Extract a fresh scores_df
scores_df <- as.data.frame(scores(nmds, display = "sites")) %>%
  mutate(
    plot_u = rownames(.),
    site   = sub("_.*", "", plot_u),
    plot   = sub(".*_",  "", plot_u)
  )

# Preview
head(scores_df)


# 1. Compute plot counts per site
plot_counts <- scores_df %>%
  count(site, name = "n") %>%
  arrange(site)

# 2. Build a named vector of labels like “Murlen (n=7)”, “Dampa (n=4)”
site_labels <- paste0(plot_counts$site, " (n=", plot_counts$n, ")")
names(site_labels) <- plot_counts$site

# 3. Update the plot
ggplot(scores_df, aes(NMDS1, NMDS2, color = site, fill = site)) +
  geom_point(size = 3) +
  stat_ellipse(geom = "polygon", alpha = 0.2, color = NA) +
  geom_text(aes(label = plot), vjust = -0.5, size = 3, show.legend = FALSE) +
  
  scale_color_discrete(
    name   = "Site",
    labels = site_labels
  ) +
  scale_fill_discrete(
    name   = "Site",
    labels = site_labels
  ) +
  
  labs(
    x       = "NMDS1",
    y       = "NMDS2",
    caption = paste0("Stress: ", round(nmds$stress, 3))
  ) +
  
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.box      = "vertical",  # stack key and title nicely
    plot.caption    = element_text(hjust = 0.5)  # center the Stress line
  )

#Drop 51
# 1. Clean data: trim site names and remove species 51
chryso_clean <- chryso_counts %>%
  filter(combined_morphospecies_id != "51") %>%
  mutate(site = trimws(as.character(site)))

# 2. Build plot × morphospecies abundance matrix
comm_mat <- chryso_clean %>%
  mutate(plot_u = paste(site, plot, sep = "_")) %>%
  group_by(plot_u, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("plot_u") %>%
  as.matrix()

# 3. Drop empty plots
comm_mat <- comm_mat[rowSums(comm_mat) > 0, , drop = FALSE]

# 4. Rarefy to equal sampling depth
min_n     <- min(rowSums(comm_mat))
cat("Rarefying to", min_n, "individuals per plot\n")
comm_rare <- rrarefy(comm_mat, sample = min_n)

# 5. Run NMDS (Bray–Curtis, 2 dimensions)
set.seed(42)
nmds <- metaMDS(comm_rare,
                distance = "bray",
                k        = 2,
                trymax   = 100,
                trace    = FALSE)
cat("NMDS stress:", round(nmds$stress, 3), "\n")

# 6. Extract NMDS scores and rebuild a clean data frame
scores_df <- scores(nmds, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("plot_u") %>%
  mutate(
    site = sub("_.*", "", plot_u),
    plot = sub(".*_",  "", plot_u)
  )

# 7. Prepare legend labels with counts
plot_counts <- scores_df %>% count(site, name = "n")
site_labels <- setNames(
  paste0(plot_counts$site, " (n=", plot_counts$n, ")"),
  plot_counts$site
)

# 8. Plot NMDS with ggplot2
ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = site, fill = site)) +
  geom_point(size = 3) +
  stat_ellipse(geom = "polygon", alpha = 0.2, color = NA, show.legend = TRUE) +
  geom_text(aes(label = plot), vjust = -0.8, size = 3, show.legend = FALSE) +
  scale_color_discrete(name   = "Site", labels = site_labels) +
  scale_fill_discrete (name   = "Site", labels = site_labels) +
  labs(
    x       = "NMDS1",
    y       = "NMDS2",
    caption = paste0("Stress: ", round(nmds$stress, 3))
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.box      = "vertical",
    plot.caption    = element_text(hjust = 0.5)
  )

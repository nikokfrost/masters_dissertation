library(dplyr)
library(tidyr)
library(stringr)
library(vegan)
library(tibble)

# 0. Clean data, drop species 51 if desired
ch2 <- chryso_counts %>%
  mutate(
    site      = str_trim(site),
    abundance = replace_na(abundance, 0),
    date      = as.Date(date, "%d/%m/%Y"),
    day       = as.integer(date - min(date)) + 1
  )
# optional: ch2 <- filter(ch2, combined_morphospecies_id != "51")

# 1. Site-level community matrix
site_comm <- ch2 %>%
  group_by(site, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("site")

D_site <- vegdist(site_comm, method="bray")
summary(D_site)
# 2. Plot-level community matrix (across both sites)
plot_comm <- ch2 %>%
  mutate(plot_u = paste(site, plot, sep="_")) %>%   # unique plot IDs
  group_by(plot_u, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("plot_u")

D_plot <- vegdist(plot_comm, method="bray")
summary(D_plot)

# 3. Plot-within-site matrices
plot_within <- ch2 %>%
  group_by(site, plot, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  # split into one tibble per site
  group_split(site) %>%
  set_names(unique(ch2$site)) %>%
  map(~ {
    .x %>%
      # pivot so that each row is a plot, columns are species
      pivot_wider(
        id_cols     = "plot",
        names_from  = combined_morphospecies_id,
        values_from = abundance,
        values_fill = 0
      ) %>%
      # move plot into rownames and drop it from the data frame
      column_to_rownames("plot") %>%
      # now all columns are numeric species abundances
      vegdist(method = "bray")
  })

summary(plot_within$Dampa)
summary(plot_within$Murlen)

# 4. Day‐level community matrix
day_comm <- ch2 %>%
  group_by(day, combined_morphospecies_id) %>%
  summarize(abundance = sum(abundance, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(
    names_from  = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  ) %>%
  column_to_rownames("day")

D_day <- vegdist(day_comm, method="bray")
summary(D_day)



#Make a table now :)
# assume you already have:
#   D_site         : vegdist for sites
#   D_plot         : vegdist for plots
#   plot_within    : named list of vegdist per site
#   D_day          : vegdist for days

# helper to summarize a vegdist object
summarize_dist <- function(dist_obj) {
  v <- as.vector(dist_obj)
  tibble(
    n_pairs = length(v),
    min      = min(v),
    Q1       = quantile(v, 0.25),
    median   = median(v),
    mean     = mean(v),
    Q3       = quantile(v, 0.75),
    max      = max(v),
    sd       = sd(v)
  )
}

# 1) Site
sum_site <- summarize_dist(D_site) %>% mutate(level = "site")

# 2) Plot
sum_plot <- summarize_dist(D_plot) %>% mutate(level = "plot")

# 3) Day
sum_day  <- summarize_dist(D_day)  %>% mutate(level = "day")

# 4) Plot‐within‐site: one row per site
sum_within <- map_df(
  plot_within,
  ~ summarize_dist(.x),
  .id = "site"
) %>% mutate(level = "plot_within")

# 5) Combine into one table
summary_table <- bind_rows(
  sum_site,
  sum_plot,
  sum_day,
  sum_within
) %>%
  select(level, site = site, n_pairs, min, Q1, median, mean, Q3, max, sd)

# View
print(summary_table)


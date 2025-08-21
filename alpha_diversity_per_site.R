library(tidyverse)


library(tidyverse)
library(readxl)

# Clean and prepare
df <- df %>%
  mutate(across(c(family, morphospecies_id, site), as.character)) %>%
  distinct(family, morphospecies_id, site)

# Create species sets for each family-site combo
df_sets <- df %>%
  group_by(family, site) %>%
  summarise(species_set = list(unique(morphospecies_id)), .groups = "drop")

# Spread into wide format manually with left_join
murlen <- df_sets %>% filter(site == "Murlen") %>% select(family, Murlen = species_set)
dampa  <- df_sets %>% filter(site == "Dampa") %>% select(family, Dampa = species_set)

# Join together
family_spp_list <- full_join(murlen, dampa, by = "family") %>%
  mutate(
    Murlen = map(Murlen, ~ .x %||% character()),
    Dampa = map(Dampa, ~ .x %||% character())
  )

# Calculate shared, total, and per-site richness
summary_df <- family_spp_list %>%
  mutate(
    Murlen_n = map_int(Murlen, length),
    Dampa_n = map_int(Dampa, length),
    Shared = map2_int(Murlen, Dampa, ~ length(intersect(.x, .y))),
    Total = map2_int(Murlen, Dampa, ~ length(union(.x, .y)))
  ) %>%
  select(family, Murlen_n, Dampa_n, Shared, Total) %>%
  arrange(desc(Total))

# View result
print(summary_df)
getwd()
write.csv(summary_df, "C:/Users/nikok/OneDrive/Documents/Site100/family_turnover.csv")

# Optional: Plot shared vs total richness
ggplot(summary_df, aes(x = reorder(family, -Total))) +
  geom_col(aes(y = Total), fill = "grey80") +
  geom_col(aes(y = Shared), fill = "steelblue") +
  coord_flip() +
  labs(title = "Family-level Species Richness and Overlap",
       x = "Family", y = "Number of Morphospecies") +
  theme_minimal()


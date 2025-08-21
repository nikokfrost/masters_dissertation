# Load necessary package
library(dplyr)

# Assuming your data frame is called 'Global_all_families'

# 1. Calculate the ratio of species between Mizoram and Global for each family
final_comparison <- Global_all_families %>%
  mutate(
    # Calculate the ratio of species between Mizoram and Global
    Species_Ratio_Mizoram_Global = Mizoram / Global
  ) %>%
  # Optionally, filter out rows where either Mizoram or Global has 0 species count to avoid division by zero
  filter(Global > 0 & Mizoram > 0) %>%
  # Select only relevant columns (optional)
  select(Family, Global, Mizoram, Species_Ratio_Mizoram_Global)

# View the final comparison data
summary(final_comparison)
# Load necessary package for plotting
library(ggplot2)

# Plotting the species ratio
ggplot(final_comparison, aes(x = Family, y = Species_Ratio_Mizoram_Global)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(x = "Family", y = "Species Ratio (Mizoram / Global)", title = "Species Ratio per Family (Mizoram vs Global)") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

# Load necessary package
library(dplyr)

# Assuming your data frame is called 'Global_all_families'

# 1. Calculate the species ratio and filter the top 10 families with the highest ratio
top_10_families <- Global_all_families %>%
  mutate(
    # Calculate the ratio of species between Mizoram and Global
    Species_Ratio_Mizoram_Global = Mizoram / Global
  ) %>%
  # Filter out rows where either Mizoram or Global has 0 species count to avoid division by zero
  filter(Global > 0 & Mizoram > 0) %>%
  # Sort by the ratio in descending order and select the top 10 families
  arrange(desc(Species_Ratio_Mizoram_Global)) %>%
  slice_head(n = 10) %>%
  # Select only the relevant columns
  select(Family, Global, Mizoram, Species_Ratio_Mizoram_Global)

# View the top 10 families with the highest species ratio
print(top_10_families)

# Min-Max normalization of Species_Ratio_Mizoram_Global
final_comparison <- final_comparison %>%
  mutate(
    Species_Ratio_MinMax = (Species_Ratio_Mizoram_Global - min(Species_Ratio_Mizoram_Global, na.rm = TRUE)) / 
      (max(Species_Ratio_Mizoram_Global, na.rm = TRUE) - min(Species_Ratio_Mizoram_Global, na.rm = TRUE)),
    
    # Z-score normalization of Species_Ratio_Mizoram_Global
    Species_Ratio_Zscore = (Species_Ratio_Mizoram_Global - mean(Species_Ratio_Mizoram_Global, na.rm = TRUE)) / 
      sd(Species_Ratio_Mizoram_Global, na.rm = TRUE)
  )

# Load ggplot2 for plotting
library(ggplot2)

# Plotting the distribution of Min-Max normalized species ratios
ggplot(final_comparison, aes(x = Species_Ratio_MinMax)) +
  geom_histogram(binwidth = 0.05, fill = "steelblue", color = "black") +
  theme_minimal() +
  labs(x = "Normalized Species Ratio (Min-Max)", y = "Frequency", title = "Distribution of Species Ratios (Min-Max Normalized)")

# Plotting the distribution of Z-score normalized species ratios
ggplot(final_comparison, aes(x = Species_Ratio_Zscore)) +
  geom_histogram(binwidth = 0.5, fill = "lightcoral", color = "black") +
  theme_minimal() +
  labs(x = "Normalized Species Ratio (Z-score)", y = "Frequency", title = "Distribution of Species Ratios (Z-score Normalized)")

# Assuming your data frame is called 'Global_all_families'
# Reshape data into long format for easy plotting
richness_data <- Global_all_families %>%
  select(Family, Global, Mizoram) %>%
  pivot_longer(cols = c(Global, Mizoram), names_to = "Source", values_to = "Richness")

# Calculate Z-score for Global and Mizoram separately
richness_data <- richness_data %>%
  group_by(Source) %>%
  mutate(
    # Calculate Z-score normalization for each source (Global and Mizoram)
    Z_Score = (Richness - mean(Richness, na.rm = TRUE)) / sd(Richness, na.rm = TRUE)
  ) %>%
  ungroup()

# Plotting the Z-score normalized bar chart
ggplot(richness_data, aes(x = Family, y = Z_Score, fill = Source)) +
  geom_bar(stat = "identity", position = "dodge", color = "black") +
  theme_minimal() +
  labs(x = "Family", y = "Z-Score Normalized Species Count") +
  scale_fill_manual(values = c("Global" = "steelblue", "Mizoram" = "lightcoral")) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), # Rotate family names for better readability
        legend.title = element_blank())  # Remove legend title

# Calculate correlation between Global and Mizoram species counts
correlation <- cor(Global_all_families$Global, Global_all_families$Mizoram, use = "complete.obs")
print(paste("Correlation between Global and Mizoram species counts:", correlation))

# Plotting a scatter plot for the relationship between Global and Mizoram species counts
ggplot(Global_all_families, aes(x = Global, y = Mizoram)) +
  geom_point(color = "steelblue") +
  geom_smooth(method = "lm", color = "red") +
  theme_minimal() +
  labs(x = "Global Species Count", y = "Mizoram Species Count")


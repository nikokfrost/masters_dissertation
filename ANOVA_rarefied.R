library(dplyr)

# your plot‐level data
df <- plot_diversity

# the metrics you want to test
metrics <- c("total_abundance",
             "observed_richness",
             "rarefied_richness",
             "shannon_diversity",
             "pielou_evenness")

# function to pull out ANOVA summary stats
extract_aov <- function(var, data) {
  form <- as.formula(paste(var, "~ site"))
  aov_res <- aov(form, data = data)
  s <- summary(aov_res)[[1]]
  # first row is the treatment (site) effect
  tibble(
    metric  = var,
    Df      = s[1, "Df"],
    `Sum Sq`= s[1, "Sum Sq"],
    `Mean Sq`= s[1, "Mean Sq"],
    `F value`= s[1, "F value"],
    `Pr(>F)`  = s[1, "Pr(>F)"]
  )
}

# build the table
anova_table <- bind_rows(lapply(metrics, extract_aov, data = df))

# nicely print it
print(anova_table)

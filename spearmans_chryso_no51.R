library(dplyr)
library(ggplot2)
library(ggpubr)
library(stringr)
library(patchwork)
library(tibble)
library(tidyr)
# 1. Filter out morphospecies 51
chryso_counts_f <- chryso_counts %>%
  filter(combined_morphospecies_id != 51)

# 2. Rebuild the plot‐level summary
plot_df <- counts_per_trap %>%
  rename(total_abundance = TOTAL_NUMBER_BEETLES) %>%
  mutate(
    plot = str_extract(Name, "P\\d+"),
    site = recode(SITE, DT = "Dampa", MU = "Murlen", .default = SITE)
  ) %>%
  group_by(site, plot) %>%
  summarise(
    total_abundance = sum(total_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    chryso_counts_f %>%
      mutate(site = trimws(site)) %>%
      group_by(site, plot) %>%
      summarise(chryso_abundance = sum(abundance, na.rm = TRUE),
                .groups = "drop"),
    by = c("site","plot")
  ) %>%
  replace_na(list(chryso_abundance = 0)) %>%
  mutate(plot_id = paste(site, plot, sep = "_"))

# Remove rows 1, 2 and 14 from plot_df
plot_df <- plot_df[-c(1), ]

# 3. Spearman correlation (approximate)
cor_res <- cor.test(plot_df$chryso_abundance,
                    plot_df$total_abundance,
                    method = "spearman", exact = FALSE)
print(cor_res)

# 4. Linear model
lm_base <- lm(chryso_abundance ~ total_abundance, data = plot_df)
summary(lm_res)

library(sjPlot)

# create regression table
tab_model(
  lm_res,
  show.se = TRUE,      # show standard errors
  digits = 3,          # rounding
  string.pred = "Predictors",
  string.est = "Estimate",
  dv.labels = "Chrysomelid Abundance vs Total Abundance"
)

#add in trap as a random effect due to repeated sampling per trap
library(lubridate)
chryso_counts_f <- chryso_counts_f %>%
  mutate(
    # keep everything before the underscore (removes date)
    trap_base = str_remove(trap_id, "_.*$") %>%
      # then drop trailing digits (the replicate number)
      str_remove("\\d+$")
  )

# Helper: turn a trap_id like "DTP1HC1_12-05-2025" into "DTP1HC"
to_trap_base <- function(x) {
  x %>%
    str_remove("_.*$") %>%   # drop underscore + date
    str_remove("\\d+$")      # drop trailing replicate digit(s)
}

# --- 1) Chrysomelidae per trap_id (exclude morphospecies 51) ---
chryso_by_trap <- chryso_counts %>%
  filter(combined_morphospecies_id != 51) %>%
  mutate(
    trap_id   = trimws(trap_id),
    trap_base = to_trap_base(trap_id),
    site      = trimws(site),
    # parse date from the suffix of trap_id if you need it later
    date_chr  = str_extract(trap_id, "(?<=_)\\d{2}[-/]\\d{2}[-/]\\d{4}"),
    date      = suppressWarnings(dmy(date_chr)) %>% coalesce(suppressWarnings(mdy(date_chr)))
  ) %>%
  group_by(trap_id, trap_base, site, plot, trap_type, date) %>%
  summarise(chryso_abundance = sum(coalesce(abundance, 0L), na.rm = TRUE),
            .groups = "drop")

# --- 2) Total beetles per trap_id from counts_per_trap ---
# Assume 'Name' is the full trap string (same format as trap_id)
totals_by_trap <- counts_per_trap %>%
  rename(total_abundance = TOTAL_NUMBER_BEETLES) %>%
  mutate(
    trap_id   = trimws(Name),
    trap_base = to_trap_base(trap_id),
    site      = recode(trimws(SITE), DT = "Dampa", MU = "Murlen", .default = trimws(SITE)),
    date_chr  = str_extract(trap_id, "(?<=_)\\d{2}[-/]\\d{2}[-/]\\d{4}"),
    date      = suppressWarnings(dmy(date_chr)) %>% coalesce(suppressWarnings(mdy(date_chr)))
  ) %>%
  group_by(trap_id, trap_base, site, date) %>%
  summarise(total_abundance = sum(coalesce(total_abundance, 0L), na.rm = TRUE),
            .groups = "drop")

# --- 3) Join to get ONE ROW PER trap_id (with trap_base) ---
df_by_date <- totals_by_trap %>%
  # left join keeps all trap_id occurrences from totals; Chryso zeros will be NA -> 0
  left_join(
    chryso_by_trap %>%
      select(trap_id, trap_base, site, plot, trap_type, date, chryso_abundance),
    by = c("trap_id","trap_base","site","date")
  ) %>%
  # If a collection has no chrysomelids it should be zero, not NA
  mutate(
    chryso_abundance = replace_na(chryso_abundance, 0L)
  )

#remove total and ll trap
plot_df <- plot_df[-c(45, 46), ]

hist(plot_df$chryso_abundance, breaks = 30, main = "Chryso abundance")
hist(plot_df$total_abundance, breaks = 30, main = "Total abundance")
mean(plot_df$chryso_abundance); var(plot_df$chryso_abundance)
mean(plot_df$total_abundance); var(plot_df$total_abundance)

#make the model
library(glmmTMB)
df_by_date <- df_by_date %>%
  mutate(non_chryso = total_abundance - chryso_abundance)

cor(df_by_date$non_chryso, df_by_date$chryso_abundance, method="pearson")


m_nb <- glmmTMB(non_chryso ~ chryso_abundance + (1 | trap_base),
                family = nbinom2, data = df_by_date)
summary(m_nb)
#Chryso abundance is collinear with total abundance - oh no

m_bb <- glmmTMB(
  cbind(chryso_abundance, total_abundance - chryso_abundance) ~ 1,
  family = betabinomial,
  data   = df_by_date
)




# 5. Scatter + LM line
p1 <- ggplot(plot_df, aes(total_abundance, chryso_abundance)) +
  geom_point(alpha=0.7, size=2) +
  geom_smooth(method="lm", se=TRUE) +
  labs(
    title = sprintf("Spearman ρ = %.2f, p = %.3g", cor_res$estimate, cor_res$p.value),
    x = "Total beetles per plot",
    y = "Chrysomelidae per plot"
  ) +
  theme_minimal(base_size=14)

# 6. Proportion boxplot
plot_df <- plot_df %>%
  mutate(chryso_prop = chryso_abundance / total_abundance)

p2 <- ggplot(plot_df, aes(site, chryso_prop, fill = site)) +
  geom_boxplot(alpha=0.6) +
  stat_compare_means(method="wilcox.test", label="p.format") +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(
    y = "Chrysomelidae (% of total)"
  ) +
  theme_minimal(base_size=14) +
  theme(legend.position="none")

# 7. Display together
p1 | p2

#try a GLM
library(MASS)
glm <- glm.nb(total_abundance ~ chryso_abundance, data = plot_df)
summary(glm)

#check lm model
plot(lm_res)   # residual plots
shapiro.test(residuals(lm_res))


#Does the proportion that are Chrysomelids differ between sites?
glm_chryso <- glm(chryso_abundance ~ site, family = poisson,
    offset = log(total_abundance), data = plot_df)
summary(glm_chryso)






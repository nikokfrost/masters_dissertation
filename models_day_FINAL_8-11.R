library(dplyr)
library(stringr)
library(lubridate)
library(readr)

# --- Normaliser for trap IDs ---
normalize_trap <- function(x) {
  x %>%
    str_replace_all("\u00a0", " ") %>%
    str_replace_all("\\s+", " ") %>%
    str_trim() %>%
    str_replace_all("[\\p{Pd}/_]", "-") %>%
    str_remove(regex("[-_ ]?[0-9]{1,2}-[0-9]{1,2}-[0-9]{2,4}(?:[ T][0-9]{2}:[0-9]{2}(?::[0-9]{2})?)?\\s*$",
                     ignore_case = TRUE)) %>%
    str_remove(regex("[-_ ]?[0-9]{4}-[0-9]{1,2}-[0-9]{1,2}(?:[ T][0-9]{2}:[0-9]{2}(?::[0-9]{2})?)?\\s*$",
                     ignore_case = TRUE)) %>%
    str_trim()
}

# --- Safe Shannon function ---
safe_shannon <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (length(x) == 0) return(0)
  tot <- sum(x)
  if (!is.finite(tot) || tot == 0) return(0)
  p <- x / tot
  -sum(p * log(p))
}

# --- Clean chryso_counts ---
chryso_clean <- chryso_counts %>%
  mutate(
    site      = str_trim(site),
    plot_id   = paste(site, plot, sep = "_"),
    date      = dmy(str_replace_all(str_trim(date), "[\\p{Pd}/_]", "-")),
    trap_id   = str_replace_all(trap_id, "\\s+", " ") %>% str_trim(),
    # merge MUP5LT3 and MUP5LT4 into one ID
    trap_id   = if_else(str_detect(trap_id, "^MUP5LT3"), "MUP5LT3_4", trap_id),
    trap_id   = if_else(str_detect(trap_id, "^MUP5LT4"), "MUP5LT3_4", trap_id),
    base_trap = normalize_trap(trap_id),
    abundance = suppressWarnings(as.numeric(abundance))
  ) %>%
  # remove morphospecies 51
  filter(combined_morphospecies_id != 51 | is.na(combined_morphospecies_id))

# --- Clean counts_per_trap ---
counts_clean <- counts_per_trap %>%
  mutate(
    SITE        = str_trim(SITE),
    DATE        = dmy(str_replace_all(str_trim(DATE), "[\\p{Pd}/_]", "-")),
    Name        = str_replace_all(Name, "\\s+", " ") %>% str_trim(),
    # merge MUP5LT3 and MUP5LT4 in counts data too
    Name        = if_else(str_detect(Name, "^MUP5LT3"), "MUP5LT3_4", Name),
    Name        = if_else(str_detect(Name, "^MUP5LT4"), "MUP5LT3_4", Name),
    name_clean  = normalize_trap(Name)
  )

# --- Aggregate chrysomelid metrics — only traps with ≥1 morphospecies ---
chryso_metrics <- chryso_clean %>%
  group_by(site, plot_id, trap_id, base_trap, date) %>%
  filter(any(!is.na(combined_morphospecies_id))) %>%
  summarise(
    abundance_chryso = sum(abundance, na.rm = TRUE),
    richness_chryso  = n_distinct(
      combined_morphospecies_id[is.finite(abundance) & abundance > 0],
      na.rm = TRUE
    ),
    shannon_chryso   = safe_shannon(abundance),
    .groups = "drop"
  )

# --- Join with total beetles ---
result <- chryso_metrics %>%
  left_join(
    counts_clean %>% select(name_clean, SITE, DATE, TOTAL_NUMBER_BEETLES),
    by = c("base_trap" = "name_clean", "date" = "DATE")
  ) %>%
  rename(total_beetles_trap = TOTAL_NUMBER_BEETLES) %>%
  select(site, plot_id, trap_id, base_trap, date,
         abundance_chryso, richness_chryso, shannon_chryso,
         total_beetles_trap, SITE)

# --- Calculate days since first sampling date ---
first_date <- min(result$date, na.rm = TRUE)

result <- result %>%
  mutate(days_since_start = as.integer(difftime(date, first_date, units = "days")))

result <- result %>%
  mutate(
    trap_type = str_extract(toupper(base_trap), "(HC|SW|LT|MA|FI|PF|LL)"),
    trap_type = if_else(trap_type == "SW", "HC", trap_type)
  )

result <- result %>%
  mutate(
    trap_unit = str_remove(base_trap, "[0-9]+$"),  # remove trailing digits
    trap_unit = factor(trap_unit)
  )

result <- result %>%
  mutate(
    trap_unit = str_remove(trap_unit, "[-]?[0-9]+$"),  # remove optional dash + digits at end
    trap_unit = factor(trap_unit)
  )

# --- Packages ---
library(dplyr)
library(lme4)
library(glmmTMB)
library(performance)
library(emmeans)

# ============================================================
# Data prep helpers (base-R complete.cases, then dplyr mutate)
# ============================================================

vars_common <- c(
  "trap_type", "days_since_start", "total_beetles_trap",
  "site", "plot_id", "trap_id", "trap_unit"
)

# --- Richness data (Poisson GLMM) ---
rich_cols <- c("richness_chryso", vars_common)

dat_rich <- result[complete.cases(result[, rich_cols]), ] %>%
  mutate(
    trap_type              = factor(trap_type),
    site                   = factor(site),
    plot_id                = factor(plot_id),
    trap_unit                = factor(trap_unit),
    days_since_start       = as.numeric(days_since_start),
    total_beetles_trap     = as.numeric(total_beetles_trap),
    days_since_start_sc    = scale(days_since_start)[, 1],
    total_beetles_trap_sc  = scale(total_beetles_trap)[, 1]
  )



# --- Abundance data (NB GLMM) ---
abund_cols <- c("abundance_chryso", vars_common)

dat_abund <- result[complete.cases(result[, abund_cols]), ] %>%
  mutate(
    abundance_chryso       = as.integer(round(abundance_chryso)),
    trap_type              = factor(trap_type),
    site                   = factor(site),
    plot_id                = factor(plot_id),
    trap_unit                = factor(trap_unit),
    days_since_start       = as.numeric(days_since_start),
    total_beetles_trap     = as.numeric(total_beetles_trap),
    days_since_start_sc    = scale(days_since_start)[, 1],
    total_beetles_trap_sc  = scale(total_beetles_trap)[, 1]
  )

# --- Shannon data (Gaussian LMM) ---
shan_cols <- c("shannon_chryso", vars_common)

dat_shan <- result[
  is.finite(result$shannon_chryso) & complete.cases(result[, shan_cols]),
] %>%
  mutate(
    trap_type              = factor(trap_type),
    site                   = factor(site),
    plot_id                = factor(plot_id),
    trap_unit                = factor(trap_unit),
    days_since_start       = as.numeric(days_since_start),
    total_beetles_trap     = as.numeric(total_beetles_trap),
    days_since_start_sc    = scale(days_since_start)[, 1],
    total_beetles_trap_sc  = scale(total_beetles_trap)[, 1]
  )

result <- result %>%
  mutate(
    trap_unit = str_remove(trap_unit, "[-]?[0-9]+$"),
    trap_unit = factor(trap_unit),
    days_since_start = as.integer(difftime(date, min(date, na.rm = TRUE), units = "days")),
    total_beetles_trap = as.numeric(total_beetles_trap),
    days_since_start_sc = as.numeric(scale(days_since_start)),
    total_beetles_trap_sc = as.numeric(scale(total_beetles_trap))
  )


dat_rich <- result %>%
  filter(!is.na(richness_chryso), !is.na(days_since_start_sc), !is.na(total_beetles_trap_sc))

dat_abund <- result %>%
  filter(!is.na(abundance_chryso), !is.na(days_since_start_sc), !is.na(total_beetles_trap_sc))

dat_shan <- result %>%
  filter(!is.na(shannon_chryso), !is.na(days_since_start_sc), !is.na(total_beetles_trap_sc))

library(glmmTMB)
library(lme4)

# Richness – Negative Binomial (overdispersion-safe)
m_richness <- glmmTMB(
  richness_chryso ~ trap_type + days_since_start_sc + total_beetles_trap_sc +
    (1 | trap_unit) + (1 | site),
  family = nbinom2,
  data = dat_rich
)

summary(m_richness)
# Abundance – Negative Binomial
m_abundance <- glmmTMB(
  abundance_chryso ~ trap_type + days_since_start_sc + total_beetles_trap_sc +
    (1 | trap_unit) + (1 | site),
  family = nbinom2,
  data = dat_abund
)

# Shannon diversity – Gaussian LMM
m_shannon <- lmer(
  shannon_chryso ~ trap_type + days_since_start_sc + total_beetles_trap_sc +
    (1 | site),
  data = dat_shan
)

#now add total traps, and compare models if this increases fit
result <- result %>%
  # Remove trailing numbers/dashes for trap_unit
  mutate(
    trap_unit = str_remove(trap_id, "[-]?[0-9]+$"),
    trap_unit = factor(trap_unit)
  ) %>%
  # Days since first sampling
  mutate(
    days_since_start = as.integer(difftime(date, min(date, na.rm = TRUE), units = "days")),
    total_beetles_trap = as.numeric(total_beetles_trap),
    days_since_start_sc = as.numeric(scale(days_since_start)),
    total_beetles_trap_sc = as.numeric(scale(total_beetles_trap))
  ) %>%
  # Total traps sampled on that date (study-wide)
  group_by(date) %>%
  mutate(traps_total = n_distinct(trap_unit)) %>%
  ungroup() %>%
  mutate(traps_total_sc = as.numeric(scale(traps_total)))

dat_rich <- result %>%
  filter(!is.na(richness_chryso), !is.na(days_since_start_sc), 
         !is.na(total_beetles_trap_sc), !is.na(traps_total_sc))

dat_abund <- result %>%
  filter(!is.na(abundance_chryso), !is.na(days_since_start_sc), 
         !is.na(total_beetles_trap_sc), !is.na(traps_total_sc))

dat_shan <- result %>%
  filter(!is.na(shannon_chryso), !is.na(days_since_start_sc), 
         !is.na(total_beetles_trap_sc), !is.na(traps_total_sc))

# Richness – Negative Binomial
m_richness_effort <- glmmTMB(
  richness_chryso ~ trap_type + days_since_start_sc + traps_total_sc + total_beetles_trap_sc +
    (1 | trap_unit) + (1 | site),
  family = nbinom2,
  data = dat_rich
)

# Abundance – Negative Binomial
m_abundance_effort <- glmmTMB(
  abundance_chryso ~ trap_type + days_since_start_sc + traps_total_sc + total_beetles_trap_sc +
    (1 | trap_unit) + (1 | site),
  family = nbinom2,
  data = dat_abund
)

# Shannon – Gaussian
m_shannon_effort <- lmer(
  shannon_chryso ~ trap_type + days_since_start_sc + traps_total_sc + total_beetles_trap_sc +
    + (1 | site),
  data = dat_shan
)

library(performance)

compare_performance(m_richness, m_richness_effort)
compare_performance(m_abundance, m_abundance_effort)
compare_performance(m_shannon, m_shannon_effort)

#Old models are better, ditch the effort models

library(sjPlot)

tab_model(
  m_richness, m_abundance, m_shannon,
  dv.labels = c("Richness (NB)", "Abundance (NB)", "Shannon (Gaussian)"),
  show.ci = FALSE, show.se = TRUE, p.style = "numeric"
)

performance::check_outliers(m_richness)
performance::check_outliers(m_abundance)
performance::check_outliers(m_shannon)
performance::check_collinearity(m_richness)

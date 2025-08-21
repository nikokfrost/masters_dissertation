###AAAAH TRY AGAIN########## WE DID THE DAYS WRONG
library(dplyr)
library(tidyr)
library(lubridate)
library(iNEXT)
library(ggplot2)
library(purrr)
library(scales)

# 1) Chrysomelidae data (exclude morphospecies 51); harmonize site & date
chryso_f <- chryso_counts %>%
  mutate(
    site = trimws(site),
    date = dmy(date)                  # dd/mm/yyyy or dd-mm-yyyy
  ) %>%
  filter(!is.na(date),
         combined_morphospecies_id != 51)


# 2) FULL calendar day grid per site (first → last Chryso DAY), includes gaps
days_full <- chryso_f %>%
  distinct(site, date) %>%
  arrange(site, date) %>%
  group_by(site) %>%
  complete(date = seq(min(date), max(date), by = "day")) %>%
  ungroup()

# 3) Presence by site–day–species (0/1)
chry_day <- chryso_f %>%
  group_by(site, date, species = combined_morphospecies_id) %>%
  summarise(present = any(abundance > 0), .groups = "drop")

presence <- days_full %>%
  left_join(chry_day, by = c("site","date")) %>%
  mutate(present = replace_na(present, FALSE)) %>%
  pivot_wider(names_from = species, values_from = present, values_fill = FALSE)

# 4) incidence_freq vectors per site: c(T, f1, f2, ...)
inc_freq <- lapply(split(presence, presence$site), function(df) {
  mat <- as.matrix(df %>% select(-site, -date))
  if (ncol(mat) == 0) return(NULL)
  fk <- colSums(mat)              # days detected per species
  fk <- fk[fk > 0]                # drop never-seen spp
  c(nrow(mat), as.integer(fk))    # T first, then frequencies
})
inc_freq <- inc_freq[!vapply(inc_freq, is.null, logical(1))]

# Ensure you asked iNEXT to extrapolate beyond observed days
T_obs     <- vapply(inc_freq, `[[`, numeric(1), 1)
endpoints <- pmax(T_obs * 3, T_obs + 10)  # > T to force extrapolation
out <- iNEXT(inc_freq, datatype = "incidence_freq", endpoint = endpoints)

# Coverage vs DAYS (rarefaction = solid, extrapolation = dashed), no title
p <- ggiNEXT(out, type = 2, se = TRUE) +
  labs(x = "Number of days since first sampling", y = "Sample coverage") +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_blank())

# Format as % WITHOUT setting limits (so we don't drop lines)
p + scale_y_continuous(labels = scales::label_percent(accuracy = 1))

# Increase extrapolation window and recompute `out`
T_obs_full     <- vapply(inc_freq, `[[`, numeric(1), 1)
endpoints_full <- pmax(T_obs_full * 8, T_obs_full + 50)   # bigger than before
out_full <- iNEXT(inc_freq, datatype = "incidence_freq", endpoint = endpoints_full)

# Coverage vs DAYS (rarefaction = solid, extrapolation = dashed), no title
p2 <- ggiNEXT(out_full, type = 2, se = TRUE) +
  labs(x = "Number of days since first sampling", y = "Sample coverage") +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_blank())

# Format as % WITHOUT setting limits (so we don't drop lines)
p2 + scale_y_continuous(labels = scales::label_percent(accuracy = 1))

library(patchwork)

p/p2

# Flatten iNEXT estimates and normalize column names
iEst <- map_dfr(out$iNextEst, as.data.frame)
q_col   <- intersect(c("Order.q","q","order"), names(iEst))[1]; if (length(q_col)==0) q_col <- NA
cov_col <- intersect(c("SC","SC.hat","SC_hat","Coverage","coverage"), names(iEst))[1]
m_col   <- intersect(c("m","x","size","n","t"), names(iEst))[1]
methcol <- if ("Method" %in% names(iEst)) "Method" else if ("method" %in% names(iEst)) "method" else NA

stopifnot(!is.na(cov_col), !is.na(m_col))
df_cov <- iEst %>%
  { if (!is.na(methcol)) rename(., method = all_of(methcol)) else . } %>%
  mutate(
    coverage = .data[[cov_col]],
    m        = .data[[m_col]],
    q        = if (!is.na(q_col)) .data[[q_col]] else 0
  ) %>%
  filter(q == 0) %>%
  arrange(Assemblage, m) %>%
  group_by(Assemblage) %>%
  mutate(coverage_mon = cummax(coverage)) %>%
  ungroup()

# 1) See if each site even reaches 0.95
df_cov %>%
  group_by(Assemblage) %>%
  summarise(max_coverage = max(coverage_mon, na.rm = TRUE))

# 2) Grab the first m where coverage ≥ 0.95 (no interpolation)
target <- 0.95
reach95 <- df_cov %>%
  group_by(Assemblage) %>%
  summarise(
    day_95 = {
      idx <- which(coverage_mon >= target)
      if (length(idx)) m[min(idx)] else NA_real_
    },
    max_coverage = max(coverage_mon, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(site = Assemblage)

reach95


library(dplyr)
library(purrr)
library(ggplot2)

# 1) Flatten iNEXT estimates (from out_full) and standardize columns
iEst <- map_dfr(out_full$iNextEst, as.data.frame)

q_col   <- intersect(c("Order.q","q","order"), names(iEst))[1]; if (length(q_col)==0) q_col <- NA
cov_col <- intersect(c("SC","SC.hat","SC_hat","Coverage","coverage"), names(iEst))[1]
m_col   <- intersect(c("m","x","size","n","t"), names(iEst))[1]
methcol <- if ("Method" %in% names(iEst)) "Method" else if ("method" %in% names(iEst)) "method" else NA

stopifnot(!is.na(cov_col), !is.na(m_col))

df_cov <- iEst %>%
  { if (!is.na(methcol)) rename(., method = all_of(methcol)) else . } %>%
  mutate(
    coverage = .data[[cov_col]],
    m        = .data[[m_col]],
    q        = if (!is.na(q_col)) .data[[q_col]] else 0
  ) %>%
  filter(q == 0) %>%
  arrange(Assemblage, m) %>%
  group_by(Assemblage) %>%
  mutate(coverage_mon = cummax(coverage)) %>%   # ensure monotone
  ungroup()

# 2) Milestones per site
target <- 0.95
marks <- df_cov %>%
  group_by(Assemblage) %>%
  summarise(
    # earliest day reaching 95% (NA if never reaches)
    day_95  = { idx <- which(coverage_mon >= target); if (length(idx)) m[min(idx)] else NA_real_ },
    # earliest day of maximum coverage (plateau start)
    day_max = m[which(coverage_mon == max(coverage_mon, na.rm = TRUE))[1]],
    .groups = "drop"
  ) %>%
  rename(site = Assemblage)

# 3) Add vertical lines to your existing plot p2
p2 <- p2 +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  # dashed line = first day hitting 95% coverage (optional)
  geom_vline(data = subset(marks, !is.na(day_95)),
             aes(xintercept = day_95, color = site),
             linetype = "dashed", linewidth = 0.7, show.legend = FALSE) +
  theme(
  legend.position = "bottom",
  )
p2
p/p2

library(dplyr)
library(tidyr)
library(iNEXT)
library(ggplot2)

# Prepare abundance data per site
abund_data <- chryso_f %>%
  group_by(site, combined_morphospecies_id) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(
    names_from = combined_morphospecies_id,
    values_from = abundance,
    values_fill = 0
  )

# Convert to list of abundance vectors for iNEXT
abund_list <- split(abund_data[,-1], abund_data$site)  # list per site
abund_list <- lapply(abund_list, function(df) as.numeric(colSums(df))) 

# Run iNEXT for abundance data
out_abund <- iNEXT(abund_list, datatype = "abundance", q = 0, nboot = 300)

# Plot coverage vs number of individuals
p3 <- ggiNEXT(out_abund, type = 2) +  # type 3 = sample coverage
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Number of individuals sampled (Chrysomelidae)", y = "Sample coverage") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none",
  )

p2 <- ggiNEXT(out_full, type = 2, se = TRUE) +
  labs(x = "Number of days since first sampling", y = "Sample coverage") +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_blank())

p3/p2
#Now do Richness and Shannon curves

# If you only want q = 0 (richness):
p_richness_q0 <- ggiNEXT(out_abund, type = 1) +
  labs(
    x = "Cumulative number of individuals sampled",
    y = "Cumulative species richness",
    color = "Site", fill = "Site"
  ) +
  facet_wrap(~Order.q, scales = "free_y") +
  coord_cartesian(ylim = c(0, NA)) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none",
  )

# Species diversity (q = 1)
out_abund_q1 <- iNEXT(abund_list, datatype = "abundance", q = 1, nboot = 300)
p_diversity_q1 <- ggiNEXT(out_abund_q1, type = 1) +
  labs(
    x = "Cumulative number of individuals sampled",
    y = "Cumulative species diversity",
    color = "Site", fill = "Site"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom",
  )
        

# Show side-by-side
p_richness_q0 / p_diversity_q1

#find percent coverage
# Observed coverage & effort (days) from incidence model
obs_days <- out_full$DataInfo %>%
  dplyr::select(site = Assemblage, obs_days = T, obs_cov_days = SC)

# Observed coverage & effort (individuals) from abundance model
obs_inds <- out_abund$DataInfo %>%
  dplyr::select(site = Assemblage, obs_individuals = n, obs_cov_individuals = SC)

# Combine and format as percentages
obs_summary <- obs_days %>%
  dplyr::left_join(obs_inds, by = "site") %>%
  dplyr::mutate(
    obs_cov_days_pct         = 100 * obs_cov_days,
    obs_cov_individuals_pct  = 100 * obs_cov_individuals
  )

obs_summary


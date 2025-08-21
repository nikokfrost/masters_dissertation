library(dplyr)
library(stringr)
library(iNEXT)
library(ggplot2)
library(purrr)
library(scales)

# --- 0) Clean & merge totals into chryso data (strip trailing _DATE from Name) ---
counts_tot <- counts_per_trap %>%
  mutate(
    site    = recode(trimws(SITE), DT = "Dampa", MU = "Murlen", .default = trimws(SITE)),
    # drop a trailing separator + dd-mm-yyyy OR dd/mm/yyyy
    trap_id = gsub("[ _-]*\\d{2}[-/]\\d{2}[-/]\\d{4}$", "", Name),
    trap_id = trimws(trap_id)
  ) %>%
  select(trap_id, site, TOTAL_NUMBER_BEETLES)

# Exclude outlier morphospecies 51; trim site spaces
chryso_f <- chryso_counts %>%
  mutate(site = trimws(site)) %>%
  filter(combined_morphospecies_id != 51)

# Merge totals (not strictly needed for iNEXT, but you asked to attach them)
chryso_merged <- chryso_f %>%
  left_join(counts_tot, by = c("trap_id", "site"))

# --- 1) Build abundance vectors per site for iNEXT (counts per morphospecies) ---
ab_tbl <- chryso_merged %>%
  group_by(site, sp = combined_morphospecies_id) %>%
  summarise(n = sum(abundance, na.rm = TRUE), .groups = "drop")

ab_list <- split(ab_tbl$n, ab_tbl$site)          # list of numeric vectors (one per site)

# --- 2) Run iNEXT (datatype = 'abundance'); extrapolate beyond observed individuals ---
n_obs     <- vapply(ab_list, sum, numeric(1))
endpoints <- pmax(ceiling(n_obs * 2), n_obs + 100)   # safe extrapolation window

out_ab <- iNEXT(ab_list, datatype = "abundance", endpoint = endpoints)

# --- 3) Coverage vs number of specimens (rarefaction solid, extrap dashed), legend below ---
p_ab <- ggiNEXT(out_ab, type = 2, se = TRUE) +
  labs(x = "Number of specimens (Chrysomelidae)", y = "Sample coverage") +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_blank(),
    legend.position = "bottom",
    legend.box      = "horizontal"
  )

print(p_ab)

n_obs     <- vapply(ab_list, sum, numeric(1))
endpoints <- ceiling(n_obs * 5)            # was *2; go bigger
# or target Murlen specifically:
# endpoints[names(endpoints) == "Murlen"] <- ceiling(n_obs["Murlen"] * 8)

out_ab <- iNEXT(ab_list, datatype = "abundance", endpoint = endpoints)

p_ab <- ggiNEXT(out_ab, type = 2, se = TRUE) +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_blank(),
        legend.position = "bottom", legend.box = "horizontal")


# --- (Optional) Add vertical lines for first time each site reaches 95% coverage ---
# Find Murlen's max x (number of specimens) from the iNEXT grid (q = 0)
iEst_ab <- map_dfr(out_ab$iNextEst, as.data.frame)
m_col   <- intersect(c("m","x","size","n","t"), names(iEst_ab))[1]
q_col   <- intersect(c("Order.q","q","order"), names(iEst_ab))[1]; if (length(q_col)==0) q_col <- NA

max_m_murlen <- iEst_ab %>%
  mutate(m = .data[[m_col]], q = if (!is.na(q_col)) .data[[q_col]] else 0) %>%
  filter(Assemblage == "Murlen", q == 0) %>%
  summarise(max_m = max(m, na.rm = TRUE)) %>%
  pull(max_m)

# Redraw with a wider x scale (no data clipping)
p_ab +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  coord_cartesian(xlim = c(0, max_m_murlen * 1.05)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02)))


p_ab / p2

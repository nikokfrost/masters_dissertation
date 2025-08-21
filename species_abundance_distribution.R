library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)   # for rank-abundance ordering

# 1) Filter Chrysomelidae only and summarise abundance by site & morphospecies
chryso_sad <- chryso_counts %>%
  mutate(site = trimws(site)) %>%
  group_by(site, combined_morphospecies_id) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(site, desc(total_abundance))

# 2) Create rank within each site
chryso_sad <- chryso_sad %>%
  group_by(site) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# 3) Filter out species with 0 abundance
chryso_sad <- chryso_sad %>%
  filter(total_abundance > 0)

# 4) Plot
abund <- ggplot(chryso_sad, aes(x = rank, y = total_abundance + 1, color = site)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_log10() +
  labs(
    x = "Species rank",
    y = "Abundance (log scale)",
    title = "Species abundance distribution of Chrysomelidae by site"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

#Relative abundance curve
library(scales)

chryso_sad <- chryso_counts %>%
  mutate(site = trimws(site)) %>%
  group_by(site, combined_morphospecies_id) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(site) %>%
  mutate(
    rel_abundance = total_abundance / sum(total_abundance),
    # site-specific epsilon: half of the smallest nonzero rel abundance
    eps = 0.5 * min(rel_abundance[rel_abundance > 0], na.rm = TRUE),
    rel_abundance_adj = ifelse(rel_abundance > 0, rel_abundance, eps)
  ) %>%
  arrange(site, desc(rel_abundance_adj)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

rel_abund <- ggplot(chryso_sad, aes(rank, rel_abundance_adj, color = site)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_log10(labels = percent_format(accuracy = 0.1)) +
  labs(x = "Species rank", y = "Relative abundance (log scale, ε-adjusted)",
       title = "Relative species abundance (Chrysomelidae)") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")


library(patchwork)
rel_abund/abund

#Using vegan
library(dplyr)
library(tidyr)
library(lubridate)
library(vegan)

## 1) Clean data (yyyy-mm-dd) — dates are not required for RAD, but we’ll parse correctly
chryso_f <- chryso_counts %>%
  mutate(
    site = trimws(site),
    date = suppressWarnings(ymd(date))   # <-- yyyy-mm-dd
  ) %>%
  filter(!is.na(site)) %>%               # keep all rows; dates not used further
  filter(combined_morphospecies_id != 51)  # drop morphospecies 51 if desired

# Step 1: Inspect after summarising
library(tibble)

comm_raw <- chryso_f %>%
  group_by(site, species = as.character(combined_morphospecies_id)) %>%
  summarise(abundance = sum(as.integer(round(abundance))), .groups = "drop")

comm_wide <- comm_raw %>%
  tidyr::pivot_wider(
    names_from = species,
    values_from = abundance,
    values_fill = 0
  )

print(as_tibble(comm_raw), n = 20)
print(as_tibble(comm_wide), n = 20)

## 1) Turn your tibble -> site × species matrix
comm <- as.data.frame(comm_wide)
row.names(comm) <- comm$site
comm$site <- NULL
# -- Make sure the community matrix is purely numeric counts
comm <- as.data.frame(comm, stringsAsFactors = FALSE)

# coerce every column to numeric, keep names
comm_num <- as.data.frame(lapply(comm, function(x) suppressWarnings(as.numeric(x))))
names(comm_num) <- names(comm)

# replace any NAs with 0
comm_num[is.na(comm_num)] <- 0

# drop all-zero species columns (safe, NA-proof)
nz_cols <- which(colSums(comm_num, na.rm = TRUE) > 0)
comm_num <- if (length(nz_cols)) comm_num[, nz_cols, drop = FALSE] else comm_num

# keep sites with ≥ 2 species present
keep_rows <- which(rowSums(comm_num > 0, na.rm = TRUE) >= 2)
comm_num  <- if (length(keep_rows)) comm_num[keep_rows, , drop = FALSE] else comm_num

# final sanity
stopifnot(nrow(comm_num) >= 1, ncol(comm_num) >= 2)

# ---- Fit and plot with vegan ----
if (nrow(comm_num) == 1L) {
  fit <- radfit(as.numeric(comm_num[1, ]))
  names(fit$y) <- colnames(comm_num)
  plot(fit, xlab = "Rank", ylab = "Abundance (log scale)",
       main = paste("RAD (Whittaker) —", row.names(comm)[1]))
  print(sapply(fit$models, AIC)[order(sapply(fit$models, AIC))])
} else {
  fit <- radfit(as.matrix(comm_num))
  plot(fit)  # or: radlattice(fit, which = "AIC")
  best <- sapply(fit, function(f) {
    aics <- sapply(f$models, AIC); names(which.min(aics))
  })
  print(best)
}

site_names <- rownames(comm_num)
best_models <- sapply(fit, function(f) {
  aics <- sapply(f$models, AIC)
  names(which.min(aics))
})
setNames(best_models, site_names)

aic_table <- lapply(fit, function(f) {
  aics <- sapply(f$models, AIC)
  daic <- aics - min(aics)
  w    <- exp(-0.5*daic) / sum(exp(-0.5*daic))
  data.frame(model = names(aics), AIC = aics, dAIC = daic, weight = w,
             row.names = NULL)
})
aic_table  # list: one small table per site

params <- lapply(fit, function(f) {
  lapply(f$models, function(m) {
    if (!inherits(m, "try-error") && !is.null(m$coefficients)) {
      coef(m)
    } else {
      NA
    }
  })
})

params

plot(fit)

library(dplyr)
library(tidyr)
library(vegan)

# 1) Build site × species count matrix (integers)
comm_wide <- chryso_counts %>%
  mutate(site = trimws(site)) %>%
  filter(combined_morphospecies_id != 51) %>%   # <-- Drop morphospecies 51
  group_by(site, species = as.character(combined_morphospecies_id)) %>%
  summarise(abundance = sum(as.integer(round(abundance))), .groups = "drop") %>%
  pivot_wider(names_from = species, values_from = abundance, values_fill = 0)


comm <- as.data.frame(comm_wide)
row.names(comm) <- comm$site
comm$site <- NULL

# Coerce numeric, replace NAs with 0, drop all-zero species, keep sites with ≥2 spp
comm[] <- lapply(comm, function(x) as.numeric(x))
comm[is.na(comm)] <- 0
if (ncol(comm) > 0) comm <- comm[, colSums(comm) > 0, drop = FALSE]
if (nrow(comm) > 0) comm <- comm[rowSums(comm > 0) >= 2, , drop = FALSE]

stopifnot(nrow(comm) >= 1, ncol(comm) >= 2)

# 2) Fit RAD models for all sites and plot (vegan uses lattice panels with site labels)
fit <- radfit(as.matrix(comm))   # class "radfit.frame"
plot(fit)                        # Whittaker plots per site with fitted models overlaid

plot(fit, legend = FALSE)  # suppress default legend
legend(
  "bottom",
  legend = c("Zipf", "Mandelbrot"),
  col = c(4, 5),  # match colours in your fit
  lty = 1,
  horiz = TRUE,
  bty = "n",
  inset = c(0, -0.15),  # push below plot
  xpd = TRUE            # allow drawing outside plot area
)




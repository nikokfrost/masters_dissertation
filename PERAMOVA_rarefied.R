library(dplyr)
library(tidyr)
library(vegan)

# helper to build, rarefy, and run PERMANOVA
run_permanova <- function(df_counts, drop_species = NULL) {
  # optionally drop one morphospecies
  if (!is.null(drop_species)) {
    df_counts <- df_counts %>%
      filter(combined_morphospecies_id != drop_species)
  }
  
  # make plot labels unique
  df2 <- df_counts %>%
    mutate(plot_u = paste(site, plot, sep = "_"))
  
  # 1) Plot‐level abundance
  plot_abund <- df2 %>%
    group_by(plot_u, combined_morphospecies_id) %>%
    summarize(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from  = combined_morphospecies_id,
                values_from = abundance,
                values_fill = 0)
  
  comm_mat <- plot_abund %>%
    column_to_rownames("plot_u") %>%
    as.matrix()
  
  # drop any all‐zero plots
  comm_mat <- comm_mat[rowSums(comm_mat) > 0, , drop = FALSE]
  
  # 2) Rarefy to smallest sample size
  min_n <- min(rowSums(comm_mat))
  cat("Rarefying to", min_n,
      "indivs per plot (drop_species =", drop_species, ")\n")
  comm_rare <- rrarefy(comm_mat, sample = min_n)
  
  # 3) Bray–Curtis distance
  dist_comm <- vegdist(comm_rare, method = "bray")
  
  # 4) PERMANOVA
  # build a data frame of site labels for adonis
  meta <- data.frame(
    plot = rownames(comm_rare),
    site = sub("_.*", "", rownames(comm_rare)),
    row.names = rownames(comm_rare)
  )
  
  ad <- adonis2(dist_comm ~ site, data = meta, permutations = 999)
  return(ad)
}

# run including morphospecies 51
permanova_incl <- run_permanova(chryso_counts, drop_species = NULL)
print(permanova_incl)

# run excluding morphospecies 51
permanova_excl <- run_permanova(chryso_counts, drop_species = "51")
print(permanova_excl)

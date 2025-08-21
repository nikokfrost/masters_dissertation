library(dplyr)
library(tidyr)
library(vegan)

# helper to build a rarefied Bray–Curtis distance matrix
make_dist <- function(df_counts, drop_sp = NULL) {
  # 1) optionally drop a species
  if (!is.null(drop_sp)) {
    df_counts <- df_counts %>% 
      filter(combined_morphospecies_id != drop_sp)
  }
  
  # 2) unique plot labels
  df2 <- df_counts %>% 
    mutate(plot_u = paste(site, plot, sep = "_"))
  
  # 3) build plot × species abundance matrix
  comm <- df2 %>%
    group_by(plot_u, combined_morphospecies_id) %>%
    summarize(abundance = sum(abundance, na.rm=TRUE), .groups="drop") %>%
    pivot_wider(names_from  = combined_morphospecies_id,
                values_from = abundance,
                values_fill = 0) %>%
    column_to_rownames("plot_u") %>%
    as.matrix()
  
  # 4) drop any zero‐abundance rows
  comm <- comm[rowSums(comm) > 0, , drop=FALSE]
  
  # 5) rarefy to the smallest plot total
  min_n <- min(rowSums(comm))
  comm_rare <- rrarefy(comm, sample = min_n)
  
  # 6) Bray–Curtis distance
  vegdist(comm_rare, method = "bray")
}

# build the distance matrices
dist_incl <- make_dist(chryso_counts, drop_sp = NULL)  # including 51
dist_excl <- make_dist(chryso_counts, drop_sp = "51")  # excluding 51

# now you can do:
# mantel(dist_incl, dist_excl, method="pearson", permutations=999)
# or
# nmds_incl <- metaMDS(...); nmds_excl <- metaMDS(...); protest(...)

library(dplyr)
library(tidyr)
library(vegan)

# assume you already have
# dist_incl  : vegdist matrix including morpho 51
# dist_excl  : vegdist matrix excluding morpho 51

# run Mantel
m_diff <- mantel(dist_incl, dist_excl,
                 method       = "pearson",
                 permutations = 999)

cat("Mantel r (incl vs excl 51) =", round(m_diff$statistic,3),
    " p-value =", m_diff$signif, "\n")



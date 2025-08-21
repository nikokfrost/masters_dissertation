# 1. Compute Jaccard and Sørensen for each family
res$Jaccard  <- with(res, Turnover / (Dampa + Murlen - Turnover))
res$Sorensen <- with(res, 2 * Turnover / (Dampa + Murlen))

# 2. (Optional) Compute dissimilarity analogues
res$Jaccard_diss  <- 1 - res$Jaccard
res$Sorensen_diss <- 1 - res$Sorensen

# 3. View the updated table
res2 <- res[, c("Family","Dampa","Murlen","Turnover","Jaccard","Sorensen")]
head(res2, 10)

# highest similarity → lowest turnover
sim_rank <- res2[order(res2$Jaccard, decreasing = TRUE), ]
head(sim_rank, 10)

library(ggplot2)
library(patchwork)

# 1. Subset to significant families
sig <- subset(res2, Family %in% sig_families$Family)

# 2. Jaccard plot
p_jac <- ggplot(sig, aes(
  x = reorder(Family, Jaccard),
  y = Jaccard
)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Jaccard Similarity",
    x     = NULL,
    y     = "Jaccard"
  ) +
  theme_minimal(base_size = 12)

# 3. Sørensen plot
p_sor <- ggplot(sig, aes(
  x = reorder(Family, Sorensen),
  y = Sorensen
)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Sørensen Similarity",
    x     = NULL,
    y     = "Sørensen"
  ) +
  theme_minimal(base_size = 12)

# 4. Combine side by side
(p_jac | p_sor) + 
  plot_layout(ncol = 2, widths = c(1, 1)) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 16))
  )


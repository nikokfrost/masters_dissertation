# 1. Identify and remove families with missing or zero Global count
df_clean <- subset(df, Global > 0)

# (Optional) Report which families were dropped
dropped <- subset(df, Global == 0, select = "Family")
message("Dropped families with no global data:\n", paste(dropped$Family, collapse = ", "))

# 2. Recompute the hypergeometric test on the cleaned data
df_clean$overlap_p <- with(df_clean,
                           phyper(Turnover - 1,    # ≥ Turnover shared species
                                  Dampa,           # successes in pool
                                  Global - Dampa,  # failures in pool
                                  Murlen,          # draws from pool
                                  lower.tail = FALSE)
)

# 3. FDR‐adjust those p-values
df_clean$overlap_padj <- p.adjust(df_clean$overlap_p, method = "fdr")

# 4. Flag significant families
df_clean$signif <- df_clean$overlap_padj < 0.05

# 5. View the results, sorted by adjusted p
res <- df_clean[order(df_clean$overlap_padj), 
                c("Family","Dampa","Murlen","Turnover","Global",
                  "overlap_p","overlap_padj","signif")]
print(res)

library(ggplot2)

# assume `res` is your sorted df_clean with columns Family, overlap_padj, signif
library(ggplot2)

# 1. Subset to significant families
sig_families <- subset(res, signif == TRUE)

# 2. Create the bar‐plot
ggplot(sig_families, aes(
  x = reorder(Family, -overlap_padj),
  y = -log10(overlap_padj)
)) +
  geom_col(fill = "steelblue", width = 0.8) +
  coord_flip() +
  labs(
    x = "Beetle Family",
    y = expression(-log[10](adjusted~p)),
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.title.y = element_blank())


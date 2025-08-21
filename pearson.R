# If the column is called "Family", rename it to lowercase for consistency:
library(dplyr)
df <- Global_all_families %>%
  rename(family = Family)

# Now df$family will exist:
head(df$family)


# 1. Define your contexts
contexts <- c("Murlen","Dampa","Mizoram")

# 2. Sanity check
stopifnot(all(contexts %in% names(Global_all_families)),
          "Family" %in% names(Global_all_families))

df <- Global_all_families

# 3. Extract just the species‐count matrix
mat <- as.matrix(df[, contexts])
#    rows = families, cols = Murlen, Dampa, Mizoram

# 4. Compute column sums (grand totals per context)
totals <- colSums(mat, na.rm = TRUE)

# 5. Prepare vector for leave-one-out r’s
n    <- nrow(mat)
leave1out_r <- numeric(n)

# 6. Loop over each family
for(i in seq_len(n)) {
  x <- mat[i, ]           # [Murlen_i, Dampa_i, Mizoram_i]
  y <- totals - x         # [T_Murlen - Murlen_i, …]
  leave1out_r[i] <- cor(x, y, method = "pearson")
}

# 7. Assemble results
results <- data.frame(
  family                = df$Family,
  leave1out_correlation = leave1out_r
)

print(results)
results <- as.data.frame(results)

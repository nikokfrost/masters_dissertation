library(dplyr)
library(ggplot2)
library(forcats)

df <- Global_all_families

# 1) Simple proportion table (Mizoram to Global)
prop_tbl <- df %>%
  filter(Global > 0) %>%
  transmute(
    Family,
    prop_Mizoram = Mizoram / Global
  )

# 2) Log2 deviation of shares (Mizoram vs Global)
pc <- 0.5  # tiny pseudocount to avoid log(0)

miz <- df %>%
  filter(Global > 0) %>%
  mutate(
    share_Global  = (Global  + pc) / sum(Global  + pc),
    share_Mizoram = (Mizoram + pc) / sum(Mizoram + pc),
    log2_dev      = log2(share_Mizoram / share_Global)
  ) %>%
  select(Family, log2_dev)

# 3) Plot only the extremes (top/bottom K)
top_k <- 15
extremes <- bind_rows(
  miz %>% slice_max(log2_dev, n = top_k, with_ties = FALSE) %>% mutate(Direction = "Over-represented"),
  miz %>% slice_min(log2_dev, n = top_k, with_ties = FALSE) %>% mutate(Direction = "Under-represented")
) %>%
  arrange(log2_dev) %>%
  mutate(Family = fct_reorder(Family, log2_dev))

# Lollipop plot
ggplot(extremes, aes(x = log2_dev, y = Family, color = Direction)) +
  geom_segment(aes(x = 0, xend = log2_dev, yend = Family), linewidth = 0.7) +
  geom_point(size = 2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("Under-represented" = "grey60",
                                "Over-represented"  = "steelblue")) +
  labs(
    x = "log2(Mizoram share / Global share)",
    y = NULL,
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

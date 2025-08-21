# =========================
# Over/Underrepresentation using Mizoram:Global ratio
# =========================
analyze_representation_ratio <- function(
    Global_all_families,
    collapse_min_expected = 5,   # collapse families with expected < this for chi-square
    B = 100000,                  # Monte Carlo reps for Fisher/Chi-square
    top_n = 10,
    make_plots = TRUE,
    export_prefix = NULL         # e.g., "mizoram_rep"; leaves files if NULL
) {
  stopifnot(all(c("Family","Global","Murlen","Dampa","Mizoram") %in% names(Global_all_families)))
  suppressPackageStartupMessages({
    library(dplyr); library(ggplot2); library(tidyr); library(patchwork)
  })
  
  # --- 1) Base metrics
  df <- Global_all_families %>%
    mutate(
      prop_global  = Global  / sum(Global,  na.rm = TRUE),
      prop_mizoram = Mizoram / sum(Mizoram, na.rm = TRUE),
      rep_ratio    = if_else(prop_global > 0, prop_mizoram / prop_global, NA_real_),   # key effect size
      log2_rep     = if_else(!is.na(rep_ratio) & rep_ratio > 0, log2(rep_ratio), NA_real_)
    )
  
  # Expected Mizoram counts under global composition
  total_mizo <- sum(df$Mizoram, na.rm = TRUE)
  df <- df %>%
    mutate(
      exp_mizo = prop_global * total_mizo,
      pearson_resid = if_else(exp_mizo > 0,
                              (Mizoram - exp_mizo) / sqrt(exp_mizo),
                              NA_real_)
    )
  
  # --- 2) Global tests
  # Fisher (2×N): robust to zeros/small cells
  contingency <- rbind(Global = df$Global, Mizoram = df$Mizoram)
  fisher_global <- tryCatch(
    fisher.test(contingency, simulate.p.value = TRUE, B = B),
    error = function(e) e
  )
  
  # Chi-square with collapsing rare/zero families to "Other"
  need_collapse <- any(df$prop_global == 0 | df$Mizoram == 0 | df$exp_mizo < collapse_min_expected)
  df_chi <- if (need_collapse) {
    df %>%
      mutate(group = if_else(prop_global == 0 | Mizoram == 0 | exp_mizo < collapse_min_expected, "Other", Family)) %>%
      group_by(group) %>%
      summarise(Mizoram = sum(Mizoram), Global = sum(Global), .groups = "drop") %>%
      mutate(prop_global = Global / sum(Global))
  } else {
    df %>% transmute(group = Family, Mizoram, Global, prop_global)
  }
  chi_note <- if (need_collapse) "Chi-square run after collapsing rare/zero families into 'Other'." else "Chi-square run on original families (no collapse)."
  
  chisq_global <- tryCatch(
    chisq.test(x = df_chi$Mizoram, p = df_chi$prop_global, simulate.p.value = TRUE, B = B),
    warning = function(w) w, error = function(e) e
  )
  
  # --- 3) Per-family exact tests (binomial vs. global share), FDR
  per_family <- df %>%
    rowwise() %>%
    mutate(
      p_binom = tryCatch(binom.test(Mizoram, total_mizo, p = prop_global)$p.value, error = function(e) NA_real_),
      direction = case_when(
        is.na(rep_ratio) ~ "Undefined",
        rep_ratio > 1    ~ "Overrepresented",
        rep_ratio < 1    ~ "Underrepresented",
        TRUE             ~ "Equal"
      )
    ) %>%
    ungroup() %>%
    mutate(p_adj = p.adjust(p_binom, method = "BH")) %>%
    select(Family, Global, Mizoram, prop_global, prop_mizoram,
           rep_ratio, log2_rep, exp_mizo, pearson_resid,
           p_binom, p_adj, direction)
  
  # Counts of significant families
  n_over  <- per_family %>% filter(direction=="Overrepresented",  !is.na(p_adj), p_adj < 0.05) %>% nrow()
  n_under <- per_family %>% filter(direction=="Underrepresented", !is.na(p_adj), p_adj < 0.05) %>% nrow()
  n_tested <- per_family %>% filter(!is.na(rep_ratio)) %>% nrow()
  
  # --- 4) Plots: side-by-side using log2(rep_ratio)
  plots <- list()
  if (make_plots) {
    # Underrepresented: smallest ratios (can include zeros -> log2 NA)
    plot_under <- per_family %>%
      arrange(rep_ratio) %>%
      slice_head(n = top_n) %>%
      mutate(sig_label = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""),
             y_plot = log2_rep)  # may be NA for rep_ratio=0 (Mizoram=0)
    
    p_under <- ggplot(plot_under, aes(x = reorder(Family, y_plot), y = y_plot)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_col(fill = "orange") +
      geom_text(aes(label = sig_label),
                nudge_y = 0.05 * max(abs(per_family$log2_rep), na.rm = TRUE),
                vjust = -0.2, size = 5) +
      coord_flip() +
      labs(
        title = paste0("A"),
        x = "Family", y = "log2(Mizoram/Global proportion ratio)"
      ) +
      theme_minimal()
    
    # Overrepresented: largest ratios
    plot_over <- per_family %>%
      arrange(desc(rep_ratio)) %>%
      slice_head(n = top_n) %>%
      mutate(sig_label = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))
    
    p_over <- ggplot(plot_over, aes(x = reorder(Family, -log2_rep), y = log2_rep)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_col(fill = "lightgreen") +
      geom_text(aes(label = sig_label),
                nudge_y = 0.05 * max(abs(per_family$log2_rep), na.rm = TRUE),
                vjust = -0.2, size = 5) +
      coord_flip() +
      labs(
        title = paste0("B"),
        x = "Family", y = "log2(Mizoram/Global proportion ratio)"
      ) +
      theme_minimal()
    
    combined <- p_under + p_over + plot_layout(ncol = 2, widths = c(1, 1))
    plots$under <- p_under
    plots$over  <- p_over
    plots$combined <- combined
    
    print(combined)
    
    if (!is.null(export_prefix)) {
      ggsave(paste0(export_prefix, "_over_under_log2ratio.png"),
             combined, width = 12, height = 6, dpi = 300)
    }
  }
  
  # --- 5) Global stats summary table
  stats_table <- tibble::tibble(
    Test = c("Fisher's exact (2×N, simulated)",
             paste0("Chi-square (", chi_note, ")")),
    Statistic = c(
      NA,  # Fisher 2×N has no numeric statistic
      ifelse(inherits(chisq_global, "htest"),
             round(as.numeric(chisq_global$statistic), 3), NA)
    ),
    DF = c(
      NA,
      ifelse(inherits(chisq_global, "htest"),
             as.numeric(chisq_global$parameter), NA)
    ),
    P_value = c(
      ifelse(inherits(fisher_global, "htest"),
             signif(fisher_global$p.value, 6), NA),
      ifelse(inherits(chisq_global, "htest"),
             signif(chisq_global$p.value, 6), NA)
    ),
    n_families_tested = c(n_tested, n_tested),
    n_sig_over  = c(n_over,  n_over),
    n_sig_under = c(n_under, n_under),
    pct_sig_over  = round(100 * n_over  / n_families_tested, 1),
    pct_sig_under = round(100 * n_under / n_families_tested, 1)
  )
  
  if (!is.null(export_prefix)) {
    write.csv(per_family,  paste0(export_prefix, "_per_family_results.csv"), row.names = FALSE)
    write.csv(stats_table, paste0(export_prefix, "_global_tests_summary.csv"), row.names = FALSE)
  }
  
  # --- 6) Console summary
  message("\n=== Global Tests ===")
  if (inherits(fisher_global, "htest")) {
    message(sprintf("Fisher (2×N, simulated, B=%d): p = %.6g", B, fisher_global$p.value))
  } else {
    message("Fisher test failed: ", conditionMessage(fisher_global))
  }
  if (inherits(chisq_global, "htest")) {
    message(sprintf("%s p = %.6g", chi_note, chisq_global$p.value))
  } else if (inherits(chisq_global, "warning")) {
    message(chi_note, " Warning: ", conditionMessage(chisq_global))
  } else {
    message("Chi-square failed: ", conditionMessage(chisq_global))
  }
  
  list(
    globals = list(
      fisher = fisher_global,
      chisq  = chisq_global,
      chi_note = chi_note,
      collapsed_table = df_chi
    ),
    per_family = per_family,
    plots = plots,
    stats_table = stats_table
  )
}

# ===== Usage =====
# Run the analysis (set export_prefix to save PNG/CSV files)
res <- analyze_representation_ratio(Global_all_families, top_n = 10, export_prefix = "mizoram_rep")

library(patchwork)

# Get the two plots from res
p_under <- res$plots$under +
  labs(x = NULL, y = NULL) +                # remove individual axis labels
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank())

p_over <- res$plots$over +
  labs(x = NULL, y = NULL) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank())

# Combine and add shared axis labels
combined <- p_under + p_over +
  plot_layout(ncol = 2, widths = c(1, 1)) &
  theme_minimal() &
  plot_annotation(
    caption = "Effect size = log2(Mizoram share / Global share)\n* = FDR q < 0.05"
  )

# Add shared axis labels by using patchwork's annotation
combined <- combined &
  theme(plot.margin = margin(5, 5, 5, 5)) # tighter layout

# Draw figure and manually add labels with gridtext if needed
print(combined)

analyze_site_representation_bysite <- function(
    Global_all_families,
    site_col = c("Murlen", "Dampa"),
    collapse_min_expected = 5,   # collapse small/zero expected counts for chi-square
    B = 100000,                  # Monte Carlo reps for Fisher/Chi-square
    top_n = 10,
    export_prefix = NULL         # e.g., "murlen_rep"; if NULL, no files are written
) {
  site_col <- match.arg(site_col)
  stopifnot(all(c("Family", "Global", site_col) %in% names(Global_all_families)))
  
  suppressPackageStartupMessages({
    library(dplyr); library(ggplot2); library(patchwork); library(rlang)
  })
  
  # --- 1) Build site-specific df (treat chosen site as "SiteCount")
  df <- Global_all_families %>%
    mutate(
      SiteCount   = .data[[site_col]],
      Global      = as.numeric(Global),
      SiteCount   = as.numeric(SiteCount),
      prop_global = Global    / sum(Global,    na.rm = TRUE),
      prop_site   = SiteCount / sum(SiteCount, na.rm = TRUE),
      rep_ratio   = if_else(prop_global > 0, prop_site / prop_global, NA_real_),
      log2_rep    = if_else(!is.na(rep_ratio) & rep_ratio > 0, log2(rep_ratio), NA_real_)
    )
  
  # Expected site counts under global composition
  total_site <- sum(df$SiteCount, na.rm = TRUE)
  df <- df %>%
    mutate(
      exp_site      = prop_global * total_site,
      pearson_resid = if_else(exp_site > 0,
                              (SiteCount - exp_site) / sqrt(exp_site),
                              NA_real_)
    )
  
  # --- 2) Global tests
  contingency <- rbind(Global = df$Global, Site = df$SiteCount)
  
  fisher_global <- tryCatch(
    fisher.test(contingency, simulate.p.value = TRUE, B = B),
    error = function(e) e
  )
  
  need_collapse <- any(df$prop_global == 0 | df$SiteCount == 0 | df$exp_site < collapse_min_expected)
  df_chi <- if (need_collapse) {
    df %>%
      mutate(group = if_else(prop_global == 0 | SiteCount == 0 | exp_site < collapse_min_expected,
                             "Other", Family)) %>%
      group_by(group) %>%
      summarise(Site = sum(SiteCount), Global = sum(Global), .groups = "drop") %>%
      mutate(prop_global = Global / sum(Global))
  } else {
    df %>% transmute(group = Family, Site = SiteCount, Global, prop_global)
  }
  chi_note <- if (need_collapse) "Chi-square run after collapsing rare/zero families into 'Other'."
  else "Chi-square run on original families (no collapse)."
  
  chisq_global <- tryCatch(
    chisq.test(x = df_chi$Site, p = df_chi$prop_global, simulate.p.value = TRUE, B = B),
    warning = function(w) w, error = function(e) e
  )
  
  # --- 3) Per-family tests (binomial vs global share) + FDR
  per_family <- df %>%
    rowwise() %>%
    mutate(
      p_binom = tryCatch(binom.test(SiteCount, total_site, p = prop_global)$p.value,
                         error = function(e) NA_real_)
    ) %>%
    ungroup() %>%
    mutate(
      p_adj = p.adjust(p_binom, method = "BH"),
      direction = case_when(
        is.na(rep_ratio) ~ "Undefined",
        rep_ratio > 1    ~ "Overrepresented",
        rep_ratio < 1    ~ "Underrepresented",
        TRUE             ~ "Equal"
      )
    ) %>%
    select(Family, Global, SiteCount, prop_global, prop_site,
           rep_ratio, log2_rep, exp_site, pearson_resid,
           p_binom, p_adj, direction)
  
  n_over   <- per_family %>% filter(direction=="Overrepresented",  !is.na(p_adj), p_adj < 0.05) %>% nrow()
  n_under  <- per_family %>% filter(direction=="Underrepresented", !is.na(p_adj), p_adj < 0.05) %>% nrow()
  n_tested <- per_family %>% filter(!is.na(rep_ratio)) %>% nrow()
  
  # --- 4) Plots (log2 ratios; under: finite < 0; over: finite > 0)
  pastel_orange <- "#FDBF6F"
  pastel_green  <- "#B2DF8A"
  
  # UNDER
  plot_under <- per_family %>%
    filter(is.finite(log2_rep), log2_rep < 0) %>%
    arrange(rep_ratio) %>%
    slice_head(n = top_n) %>%
    mutate(sig_label = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))
  
  max_abs_under <- if (nrow(plot_under) > 0) max(abs(plot_under$log2_rep), na.rm = TRUE) else 1
  if (!is.finite(max_abs_under) || max_abs_under == 0) max_abs_under <- 1
  
  p_under <- ggplot(plot_under, aes(x = reorder(Family, log2_rep), y = log2_rep)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_col(fill = pastel_orange) +
    geom_text(aes(label = sig_label),
              nudge_y = 0.05 * max_abs_under, vjust = -0.2, size = 5) +
    coord_flip() +
    labs(
      title = paste0("Top ", top_n, " Underrepresented Families (", site_col, ")"),
      subtitle = "Effect size = log₂(Site share / Global share); dashed line = 0",
      x = "Family", y = "log₂(Site / Global proportion ratio)"
    ) +
    theme_minimal()
  
  # OVER
  plot_over <- per_family %>%
    filter(is.finite(log2_rep), log2_rep > 0) %>%
    arrange(desc(rep_ratio)) %>%
    slice_head(n = top_n) %>%
    mutate(sig_label = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))
  
  max_abs_over <- if (nrow(plot_over) > 0) max(abs(plot_over$log2_rep), na.rm = TRUE) else 1
  if (!is.finite(max_abs_over) || max_abs_over == 0) max_abs_over <- 1
  
  p_over <- ggplot(plot_over, aes(x = reorder(Family, -log2_rep), y = log2_rep)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_col(fill = pastel_green) +
    geom_text(aes(label = sig_label),
              nudge_y = 0.05 * max_abs_over, vjust = -0.2, size = 5) +
    coord_flip() +
    labs(
      title = paste0("Top ", top_n, " Overrepresented Families (", site_col, ")"),
      subtitle = "Effect size = log₂(Site share / Global share); dashed line = 0",
      x = "Family", y = "log₂(Site / Global proportion ratio)"
    ) +
    theme_minimal()
  
  combined <- p_under + p_over + plot_layout(ncol = 2)
  
  # --- 5) Global stats summary table
  stats_table <- tibble::tibble(
    Site = site_col,
    Test = c("Fisher's exact (2×N, simulated)",
             paste0("Chi-square (", chi_note, ")")),
    Statistic = c(
      NA,
      ifelse(inherits(chisq_global, "htest"),
             round(as.numeric(chisq_global$statistic), 3), NA)
    ),
    DF = c(
      NA,
      ifelse(inherits(chisq_global, "htest"),
             as.numeric(chisq_global$parameter), NA)
    ),
    P_value = c(
      ifelse(inherits(fisher_global, "htest"),
             signif(fisher_global$p.value, 6), NA),
      ifelse(inherits(chisq_global, "htest"),
             signif(chisq_global$p.value, 6), NA)
    ),
    n_families_tested = c(n_tested, n_tested),
    n_sig_over  = c(n_over,  n_over),
    n_sig_under = c(n_under, n_under),
    pct_sig_over  = round(100 * n_over  / n_families_tested, 1),
    pct_sig_under = round(100 * n_under / n_families_tested, 1)
  )
  
  # --- 6) Optional exports
  if (!is.null(export_prefix)) {
    ggsave(paste0(export_prefix, "_over_under_log2ratio_", site_col, ".png"),
           combined, width = 12, height = 6, dpi = 300)
    write.csv(per_family,  paste0(export_prefix, "_per_family_results_", site_col, ".csv"), row.names = FALSE)
    write.csv(stats_table, paste0(export_prefix, "_global_tests_summary_", site_col, ".csv"), row.names = FALSE)
  }
  
  # --- 7) Console summary
  message("\n=== Global Tests (", site_col, ") ===")
  if (inherits(fisher_global, "htest")) {
    message(sprintf("Fisher (2×N, simulated, B=%d): p = %.6g", B, fisher_global$p.value))
  } else {
    message("Fisher test failed: ", conditionMessage(fisher_global))
  }
  if (inherits(chisq_global, "htest")) {
    message(sprintf("%s p = %.6g", chi_note, chisq_global$p.value))
  } else if (inherits(chisq_global, "warning")) {
    message(chi_note, " Warning: ", conditionMessage(chisq_global))
  } else {
    message("Chi-square failed: ", conditionMessage(chisq_global))
  }
  
  list(
    site = site_col,
    globals = list(
      fisher = fisher_global,
      chisq  = chisq_global,
      chi_note = chi_note,
      collapsed_table = df_chi
    ),
    per_family = per_family,
    plots = list(under = p_under, over = p_over, combined = combined),
    stats_table = stats_table
  )
}

# Murlen
res_murlen <- analyze_site_representation_bysite(Global_all_families, site_col = "Murlen",
                                                 top_n = 10, export_prefix = "site_rep")

# Dampa
res_dampa  <- analyze_site_representation_bysite(Global_all_families, site_col = "Dampa",
                                                 top_n = 10, export_prefix = "site_rep")

# View outputs
res_murlen$plots$combined
res_dampa$plots$combined
res_murlen$stats_table
head(res_murlen$per_family)

library(patchwork)
#plot sites together, FINAL
library(cowplot)

# Horizontal axis cap for log2 fold-change
cap <- 4  # ~16×. Adjust if you like.

# Helper to build horizontal under/over panels for a result object
mk_panels <- function(res, site_label, top_n = 10, cap = 4) {
  pf <- res$per_family
  
  under <- pf %>%
    filter(is.finite(log2_rep), log2_rep < 0) %>%
    arrange(rep_ratio) %>%
    slice_head(n = top_n) %>%
    mutate(sig = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))
  
  over <- pf %>%
    filter(is.finite(log2_rep), log2_rep > 0) %>%
    arrange(desc(rep_ratio)) %>%
    slice_head(n = top_n) %>%
    mutate(sig = if_else(!is.na(p_adj) & p_adj < 0.05, "*", ""))
  
  nudg_under <- if (nrow(under)) 0.05 * max(abs(under$log2_rep), na.rm = TRUE) else 0.2
  nudg_over  <- if (nrow(over))  0.05 * max(abs(over$log2_rep),  na.rm = TRUE) else 0.2
  
  # UNDER: horizontal bars, clamp [-cap, 0]
  p_under <- ggplot(under, aes(x = log2_rep, y = reorder(Family, log2_rep))) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_col(fill = "#FDBF6F") +
    geom_text(
      aes(x = log2_rep / 2, label = sig),  # <- position text at mid-bar
      hjust = 0.5, vjust = 0.5, size = 5
    ) +
    coord_cartesian(xlim = c(-cap, 0)) +
    labs(x = NULL, y = NULL) + theme_minimal()
  
  # OVER: star inside the bar (halfway to 0)
  p_over <- ggplot(over, aes(x = log2_rep, y = reorder(Family, -log2_rep))) +
    geom_vline(xintercept = -0.01, linetype = "dashed") +
    geom_col(fill = "#B2DF8A") +
    geom_text(
      aes(x = log2_rep / 2, label = sig),
      hjust = 0.5, vjust = 0.5, size = 5
    ) +
    coord_cartesian(xlim = c(0, cap)) +
    labs(x = NULL, y = NULL) + theme_minimal()
  
  row_lab <- ggdraw() + draw_label(site_label, fontface = "bold", angle = 90, size = 12)
  list(under = p_under, over = p_over, row_lab = row_lab)
}

# Build panels for all three
mu <- mk_panels(res_murlen,  "Murlen",  top_n = 10, cap = cap)
da <- mk_panels(res_dampa,   "Dampa",   top_n = 10, cap = cap)
mi <- mk_panels(res, "Mizoram", top_n = 10, cap = cap)

# Grid: 3 rows (Murlen, Dampa, Mizoram), each with Under | Over
grid <- (mu$under | mu$over) /
  (da$under | da$over) /
  (mi$under | mi$over)

# Row labels on the left
left_labels <- plot_grid(mu$row_lab, da$row_lab, mi$row_lab, ncol = 1, rel_heights = c(1, 1, 1))
grid_with_rows <- plot_grid(left_labels, grid, ncol = 2, rel_widths = c(0.06, 1))

# Shared axis labels
final_plot <- ggdraw(grid_with_rows) +
  draw_label("log2(Site / Global proportion ratio)", x = 0.55, y = -0.01, vjust = 0.5, size = 14) +
  theme(plot.margin = margin(20, 20, 50, 20))

# Add the small legend for FDR significance
fdr_legend <- ggdraw() + draw_label("* = FDR-adjusted p < 0.05", x = 0.45, y = 1.7, hjust = 0, vjust = 0.5, size = 12)

final_plot_with_legend <- plot_grid(final_plot, fdr_legend, ncol = 1, rel_heights = c(1, 0.05))

final_plot_with_legend

library(tibble)
#Compare differences in composition between Murlen and Dampa
# Make contingency table: rows = site, columns = family
contingency_MD <- Global_all_families %>%
  select(Family, Murlen, Dampa) %>%
  column_to_rownames("Family") %>%
  t()  # transpose so sites are rows

# Fisher's exact test
fisher_md <- fisher.test(contingency_MD, simulate.p.value = TRUE, B = 100000)
fisher_md

# Chi-square test with collapsing if needed
prop_murlen <- Global_all_families$Murlen / sum(Global_all_families$Murlen, na.rm = TRUE)
prop_dampa  <- Global_all_families$Dampa  / sum(Global_all_families$Dampa,  na.rm = TRUE)

# Expected counts under same composition
exp_murlen <- prop_dampa  * sum(Global_all_families$Murlen, na.rm = TRUE)
exp_dampa  <- prop_murlen * sum(Global_all_families$Dampa,  na.rm = TRUE)

# Combine into a matrix for chi-square
chisq_md <- chisq.test(contingency_MD, simulate.p.value = TRUE, B = 100000)
chisq_md

#Find the Middle

pf_mizoram <- res$per_family

# Families with "correct" proportions for Mizoram
correct_families_mizo <- pf_mizoram %>%
  filter(!is.na(log2_rep),
         p_adj >= 0.05) %>%        # not significant after FDR
  arrange(abs(log2_rep))          # closest to zero first

# Count total
n_correct_mizo <- nrow(correct_families_mizo)
n_correct_mizo

# Get the 10 middle ones
mid_index_mizo <- floor(n_correct_mizo / 2) - 4
ten_middle_mizo <- correct_families_mizo %>%
  slice(mid_index_mizo:(mid_index_mizo + 9))

ten_middle_mizo


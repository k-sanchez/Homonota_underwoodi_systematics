library(tidyverse)

# Load MCMC outputs
msc <- read.table("~/proj/Hund_spnov/analisis/bpp/A00_msc/out_comb.mcmc.txt", header = TRUE)
mscm <- read.table("~/proj/Hund_spnov/analisis/bpp/A00_mscm/out_comb.mcmc.txt", header = TRUE)

# Add model labels
msc$model <- "MSC"
mscm$model <- "MSC-M"

# Combine and reshape
df_combined <- bind_rows(msc, mscm) %>%
  pivot_longer(cols = -c(Gen, model, lnL),
               names_to = "parameter",
               values_to = "value") %>%
  filter(is.finite(value)) %>%
  mutate(group = case_when(
    str_starts(parameter, "theta") ~ "theta",
    str_starts(parameter, "tau") ~ "tau",
    str_starts(parameter, "W") ~ "W",
    TRUE ~ "other"
  ))

# Clean W group: keep only MSC-M values for W parameters
df_combined <- df_combined %>%
  filter(!(group == "W" & model == "MSC"))

# Wilcoxon tests only for shared parameters (theta and tau)
test_results <- df_combined %>%
  filter(group != "W") %>%
  group_by(parameter) %>%
  summarise(p_value = tryCatch(
    wilcox.test(value ~ model)$p.value,
    error = function(e) NA_real_
  ), .groups = "drop") %>%
  mutate(label = case_when(
    is.na(p_value) ~ "",
    p_value < 0.001 ~ "***",
    p_value < 0.01 ~ "**",
    p_value < 0.05 ~ "*",
    TRUE ~ "ns"
  ))

# y-position for stat labels
y_pos <- df_combined %>%
  group_by(parameter) %>%
  summarise(y_pos = max(value, na.rm = TRUE) * 1.05, .groups = "drop")

# Merge annotations
test_results_annot <- test_results %>%
  left_join(y_pos, by = "parameter")

# Plot
ggplot(df_combined, aes(x = model, y = value, fill = model)) +
  geom_violin(alpha = 0.7, width = 0.8) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  geom_text(data = test_results_annot,
            aes(x = 1.5, y = y_pos, label = label),
            inherit.aes = FALSE,
            size = 4) +
  facet_wrap(~parameter, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("MSC" = "#377eb8", "MSC-M" = "#e41a1c")) +
  labs(x = NULL, y = "Posterior Value") +
  theme_classic(base_family = "CMU Sans Serif") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(size = 9)
  )

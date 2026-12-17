# ============================================================
#  Morphometric analysis of traditional measurements
#  - Univariate ANOVA per trait (Site * Sex, Species, Species * Sex)
#  - Diagnostic plots (residuals, QQ, scale-location, hist)
#  - MANOVA (Wilks) for Site * Sex, Species, and Species * Sex
#  - PCA (log10 traits, scaled)
#  - CVA (canonical variate analysis) on Site x Sex groups
#  - Site x Sex interaction plots
# ============================================================
if (
  interactive() &&
  requireNamespace("rstudioapi", quietly = TRUE) &&
  rstudioapi::isAvailable()
) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}



library(readxl)
library(tidyverse)
library(car)      # Anova(), leveneTest(), Manova()
library(MASS)     # lda() for CVA
library(broom)    # augment() / tidy()
library(patchwork) # multi-panel diagnostic plots
library(emmeans)
library(multcomp)
library(ggbeeswarm)

# ------------------------------------------------------------
# 1. Read and tidy the data
# ------------------------------------------------------------
trait_cols <- c("FMSH", "FW", "ICW", "SW", "3PL", "PL")

morph <- read_excel("../data/trad_morphometrics.xlsx",
                    sheet = "Morphometrics Tidy") %>%
  # Strip the " (cm)" suffix from column names -> FMSH, FW, ..., 3PL, PL
  rename_with(~ str_remove(.x, "\\s*\\(cm\\)$")) %>%
  mutate(
    Site = factor(Site),
    Sex  = factor(Sex, levels = c("Male", "Female")),
    Species = str_sub(Specimen_ID, 4,4),
    Species = case_when(
      Species == "T" ~ "tranquebarica",
      Species == "S" ~ "serrata",
      Species == "O" ~ "olivacea",
      Species == "U" ~ "unknown"
    ),
    across(all_of(trait_cols), as.numeric)
  ) %>%
  # OPTIONAL: drop the two specimens flagged "para"
  # filter(is.na(Notes) | Notes != "para") %>%
  # log10-transform (standard in morphometrics: reduces size allometry
  # and stabilises variance across body sizes)
  mutate(across(all_of(trait_cols), ~ log10(.x), .names = "log_{.col}"))

log_cols <- paste0("log_", trait_cols)   # log_FMSH ... log_3PL, log_PL

# ------------------------------------------------------------
# Multivariate ANOVA (MANOVA) on log10 traits
# ------------------------------------------------------------
#note: measurements are log transformed to fit the assumptions of the model

lm_multi <- lm(cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~
                 Site * Sex,
               data = morph)

# Wilks' lambda via stats::manova
manova_results_site_sex <- summary(manova(cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~
                 Site * Sex, data = morph),
        test = "Wilks")

manova_results_tbl <- manova_results_site_sex$stats %>%
  as.data.frame() %>%
  mutate(
    sig = case_when(
      `Pr(>F)` < 0.001 ~ "***",
      `Pr(>F)` < 0.01  ~ "**",
      `Pr(>F)` < 0.05  ~ "*",
      `Pr(>F)` < 0.1   ~ ".",
      TRUE             ~ ""
    )
  )

lm_multi <- lm(cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~
                 Species * Sex,
               data = morph)

# Wilks' lambda via stats::manova
manova_results_sp_sex <- summary(manova(cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~
                                   Species * Sex, data = morph),
                          test = "Wilks")

manova_results_sp_sex_tbl <- manova_results_sp_sex$stats %>%
  as.data.frame() %>%
  mutate(
    sig = case_when(
      `Pr(>F)` < 0.001 ~ "***",
      `Pr(>F)` < 0.01  ~ "**",
      `Pr(>F)` < 0.05  ~ "*",
      `Pr(>F)` < 0.1   ~ ".",
      TRUE             ~ ""
    )
  )

manova_results_species <- summary(
  manova(
    cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~ Species,
    data = morph
  ),
  test = "Wilks"
)

manova_results_species_tbl <- manova_results_species$stats %>%
  as.data.frame() %>%
  mutate(
    sig = case_when(
      `Pr(>F)` < 0.001 ~ "***",
      `Pr(>F)` < 0.01 ~ "**",
      `Pr(>F)` < 0.05 ~ "*",
      `Pr(>F)` < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

manova_results <- summary(manova(cbind(log_FMSH, log_FW, log_ICW, log_SW, log_3PL, log_PL) ~
                                   Site * Sex, data = morph),
                          test = "Wilks")

manova_results_tbl <- manova_results$stats %>%
  as.data.frame() %>%
  mutate(
    sig = case_when(
      `Pr(>F)` < 0.001 ~ "***",
      `Pr(>F)` < 0.01  ~ "**",
      `Pr(>F)` < 0.05  ~ "*",
      `Pr(>F)` < 0.1   ~ ".",
      TRUE             ~ ""
    )
  )

write_csv(manova_results_tbl, "../results/trad_morph_results.csv")
write_csv(manova_results_species_tbl, "../results/trad_morph_species_manova.csv")
write_csv(manova_results_sp_sex_tbl, "../results/trad_morph_species_sex_manova.csv")

# Diagnostic plots

# Multivariate residual spread check (boxplots of residuals per trait)
resid_long <- residuals(lm_multi) %>%
  as_tibble() %>%
  pivot_longer(everything(), names_to = "Trait", values_to = "Resid")

ggplot(resid_long, aes(Trait, Resid)) +
  geom_boxplot(fill = "grey85") +
  geom_hline(yintercept = 0, linetype = 2, colour = "red") +
  labs(title = "MANOVA residuals by trait") + theme_bw()

# Mahalanobis distances (multivariate outlier screen)
md <- mahalanobis(morph %>% dplyr::select(all_of(log_cols)),
                  center = colMeans(morph %>% dplyr::select(all_of(log_cols))),
                  cov    = cov(morph %>% dplyr::select(all_of(log_cols))))
cutoff <- qchisq(0.975, df = length(log_cols))

morph %>%
  mutate(Mahal = md, outlier = Mahal > cutoff) %>%
  ggplot(aes(Specimen_ID, Mahal, colour = outlier)) +
  geom_point() +
  geom_hline(yintercept = cutoff, linetype = 2, colour = "red") +
  coord_flip() +
  labs(title = "Mahalanobis distance (dashed = chi-square 97.5% cutoff)",
       y = "Distance") + theme_bw()

# ------------------------------------------------------------
# 5. PCA on log10 traits (centred and scaled)
# ------------------------------------------------------------
pca_fit <- morph %>%
  dplyr::select(all_of(log_cols)) %>%
  prcomp(center = TRUE, scale. = TRUE)

pca_var <- tibble(PC   = paste0("PC", seq_along(pca_fit$sdev)),
                  Prop = pca_fit$sdev^2 / sum(pca_fit$sdev^2),
                  Cum  = cumsum(pca_fit$sdev^2 / sum(pca_fit$sdev^2)))

# Scree plot
ggplot(pca_var, aes(PC, Prop)) +
  geom_col(fill = "steelblue") +
  geom_line(aes(y = Cum, group = 1), colour = "red") +
  geom_point(aes(y = Cum), colour = "red") +
  labs(title = "PCA scree plot", y = "Proportion of variance") +
  theme_bw()

# Scores
pca_scores <- pca_fit$x %>%
  as_tibble() %>%
  bind_cols(morph %>% dplyr::select(Site, Sex, Specimen_ID)) %>%
  mutate(Group = interaction(Site, Sex))

# PC1 vs PC2 coloured by Site, shaped by Sex, ellipses per Site x Sex
pca <- ggplot(pca_scores, aes(PC1, PC2, colour = Site, shape = Sex)) +
  geom_point(size = 2.5, alpha = .8) +
  stat_ellipse(aes(group = Group), level = .68, linewidth = .4) +
  labs(title = "PCA of log10 traits (68% ellipses = Site x Sex groups)") +
  theme_bw()

pca

ggsave("../plots/traditional/trad_morph_pca.jpg",
       pca,
       width = 8,
       height = 6,
       units = "in",
       dpi = 600)

# Loadings biplot (arrows)
loadings <- pca_fit$rotation %>%
  as.data.frame() %>%
  rownames_to_column("Trait") %>%
  as_tibble()

arrow_scale <- 3   # tune for visual spread

pca_biplot <- ggplot() +
  geom_point(data = pca_scores, aes(PC1, PC2, colour = Site, shape = Sex),
             alpha = .7, size = 2.5) +
  geom_segment(data = loadings,
               aes(x = 0, y = 0, xend = PC1 * arrow_scale, yend = PC2 * arrow_scale),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey30") +
  geom_text(data = loadings,
            aes(PC1 * arrow_scale * 1.1, PC2 * arrow_scale * 1.1, label = Trait),
            size = 3.2) +
  labs(title = "PCA biplot (loadings scaled)") + theme_bw()

pca_biplot

ggsave("../plots/traditional/trad_morph_pca_biplot.jpg",
       pca_biplot,
       width = 8,
       height = 10,
       units = "in",
       dpi = 600)

# ------------------------------------------------------------
# 6. CVA (canonical variate analysis) on Site x Sex groups
# ------------------------------------------------------------
cva_data <- morph %>%
  mutate(Group = interaction(Site, Sex, sep = "_"))

cva_fit <- MASS::lda(Group ~ .,
                     data = cva_data %>% dplyr::select(Group, all_of(log_cols)))

cva_pred    <- predict(cva_fit)
cva_trace   <- cva_fit$svd^2 / sum(cva_fit$svd^2)

cva_scores <- as_tibble(cva_pred$x) %>%
  bind_cols(cva_data %>% dplyr::select(Group, Site, Sex, Specimen_ID))

# LD1 vs LD2: Site x Sex interaction groups
ggplot(cva_scores, aes(LD1, LD2, colour = Site, shape = Sex)) +
  geom_point(size = 2.5, alpha = .85) +
  stat_ellipse(aes(group = Group, colour = Site), level = .68, linewidth = .4) +
  labs(title = "CVA on Site x Sex groups (log10 traits)",
       subtitle = paste0("LD1 trace = ", round(cva_trace[1] * 100, 1), "%, ",
                         "LD2 trace = ", round(cva_trace[2] * 100, 1), "%")) +
  theme_bw()


# ------------------------------------------------------------
# 8. Descriptive summary (raw units) per Site x Sex
# ------------------------------------------------------------
morph %>%
  group_by(Site, Sex) %>%
  summarise(n = n(),
            across(all_of(trait_cols), list(mean = mean, sd = sd)),
            .groups = "drop") %>%
  print(n = Inf)

# ------------------------------------------------------------
# 9. Per-dimension analysis and plots (adapted from
#    analyze_body_dimensions.R)
# ------------------------------------------------------------
plot_trad_dimension <- function(
  emmean_tbl,
  raw_data,
  metric,
  x_var = "Site",
  color_var = "Sex",
  include_raw = TRUE
) {
  emmeans_data <- as_tibble(emmean_tbl) %>%
    mutate(.group = str_trim(.group))
  dodge <- position_dodge(width = 0.65)

  plot <- ggplot()

  if (include_raw) {
    raw_layer <- if (is.null(color_var)) {
      ggbeeswarm::geom_beeswarm(
        data = raw_data,
        aes(x = .data[[x_var]], y = value),
        alpha = 0.4,
        size = 1,
        show.legend = FALSE
      )
    } else {
      ggbeeswarm::geom_beeswarm(
        data = raw_data,
        aes(
          x = .data[[x_var]],
          y = value,
          colour = .data[[color_var]],
          group = .data[[color_var]]
        ),
        dodge.width = 0.65,
        alpha = 0.4,
        size = 1,
        show.legend = FALSE
      )
    }
    plot <- plot + raw_layer
  }

  if (is.null(color_var)) {
    plot <- plot +
      geom_errorbar(
        data = emmeans_data,
        aes(x = .data[[x_var]], ymin = lower.CL, ymax = upper.CL),
        width = 0.2
      ) +
      geom_point(
        data = emmeans_data,
        aes(x = .data[[x_var]], y = emmean),
        size = 2.5
      ) +
      geom_text(
        data = emmeans_data,
        aes(x = .data[[x_var]], y = upper.CL, label = .group),
        vjust = -0.5
      )
  } else {
    plot <- plot +
      geom_errorbar(
        data = emmeans_data,
        aes(
          x = .data[[x_var]],
          ymin = lower.CL,
          ymax = upper.CL,
          colour = .data[[color_var]],
          group = .data[[color_var]]
        ),
        width = 0.2,
        position = dodge
      ) +
      geom_point(
        data = emmeans_data,
        aes(
          x = .data[[x_var]],
          y = emmean,
          colour = .data[[color_var]],
          group = .data[[color_var]]
        ),
        size = 2.5,
        position = dodge
      ) +
      geom_text(
        data = emmeans_data,
        aes(
          x = .data[[x_var]],
          y = upper.CL,
          label = .group,
          group = .data[[color_var]]
        ),
        vjust = -0.5,
        position = dodge
      )
  }

  plot +
    labs(
      title = str_replace_all(metric, "_", " ") %>% str_to_title(),
      x = NULL,
      y = "Measurement (cm)",
      colour = if (is.null(color_var)) NULL else stringr::str_to_title(color_var)
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

plot_trad_dimension_diagnostics <- function(model, metric) {
  diagnostic_data <- tibble(
    .fitted = stats::fitted(model),
    .resid = stats::residuals(model),
    .std.resid = stats::rstandard(model)
  )

  residual_fit <- ggplot(diagnostic_data, aes(.fitted, .resid)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = 2, colour = "red") +
    labs(title = "Residuals vs fitted", x = "Fitted", y = "Residual") +
    theme_bw()

  normal_qq <- ggplot(diagnostic_data, aes(sample = .std.resid)) +
    stat_qq() +
    stat_qq_line() +
    labs(title = "Normal Q-Q", x = "Theoretical quantiles", y = "Standardized residual") +
    theme_bw()

  scale_location <- ggplot(diagnostic_data, aes(.fitted, sqrt(abs(.std.resid)))) +
    geom_point(alpha = 0.7) +
    labs(title = "Scale-location", x = "Fitted", y = "Sqrt absolute standardized residual") +
    theme_bw()

  residual_histogram <- ggplot(diagnostic_data, aes(.resid)) +
    geom_histogram(bins = 15, fill = "grey80", colour = "white") +
    labs(title = "Residual distribution", x = "Residual", y = "Count") +
    theme_bw()

  (residual_fit | normal_qq) /
    (scale_location | residual_histogram) +
    plot_annotation(
      title = str_replace_all(metric, "_", " ") %>% str_to_title()
    )
}

trad_dimensions_long <- morph %>%
  dplyr::select(Site, Sex, Species, Specimen_ID, all_of(trait_cols)) %>%
  pivot_longer(
    cols = all_of(trait_cols),
    names_to = "metric",
    values_to = "value"
  ) %>%
  filter(is.finite(value))

analyzed_trad_dimensions <- trad_dimensions_long %>%
  group_by(metric) %>%
  nest() %>%
  mutate(
    model = map(data, ~ aov(value ~ Site * Sex, data = .x)),
    emmeans = map(
      model,
      ~ multcomp::cld(
        emmeans::emmeans(.x, ~ Site * Sex),
        Letters = LETTERS
      )
    ),
    anova_table = map(model, broom::tidy),
    species_model = map(data, ~ aov(value ~ Species, data = .x)),
    species_anova_table = map(species_model, broom::tidy),
    species_emmeans = map(
      species_model,
      ~ multcomp::cld(
        emmeans::emmeans(.x, ~ Species),
        Letters = LETTERS
      )
    ),
    species_sex_model = map(data, ~ aov(value ~ Species * Sex, data = .x)),
    species_sex_anova_table = map(species_sex_model, broom::tidy),
    species_sex_emmeans = map(
      species_sex_model,
      ~ multcomp::cld(
        emmeans::emmeans(.x, ~ Species * Sex),
        Letters = LETTERS
      )
    ),
    diagnostics = map2(model, metric, plot_trad_dimension_diagnostics),
    species_diagnostics = map2(
      species_model,
      metric,
      plot_trad_dimension_diagnostics
    ),
    species_sex_diagnostics = map2(
      species_sex_model,
      metric,
      plot_trad_dimension_diagnostics
    ),
    plot_with_raw = pmap(
      list(emmeans, data, metric),
      ~ plot_trad_dimension(..1, ..2, ..3, include_raw = TRUE)
    ),
    plot_no_raw = pmap(
      list(emmeans, data, metric),
      ~ plot_trad_dimension(..1, ..2, ..3, include_raw = FALSE)
    ),
    species_plot_with_raw = pmap(
      list(species_emmeans, data, metric),
      ~ plot_trad_dimension(
        ..1, ..2, ..3,
        x_var = "Species",
        color_var = NULL,
        include_raw = TRUE
      )
    ),
    species_plot_no_raw = pmap(
      list(species_emmeans, data, metric),
      ~ plot_trad_dimension(
        ..1, ..2, ..3,
        x_var = "Species",
        color_var = NULL,
        include_raw = FALSE
      )
    ),
    species_sex_plot_with_raw = pmap(
      list(species_sex_emmeans, data, metric),
      ~ plot_trad_dimension(
        ..1, ..2, ..3,
        x_var = "Species",
        color_var = "Sex",
        include_raw = TRUE
      )
    ),
    species_sex_plot_no_raw = pmap(
      list(species_sex_emmeans, data, metric),
      ~ plot_trad_dimension(
        ..1, ..2, ..3,
        x_var = "Species",
        color_var = "Sex",
        include_raw = FALSE
      )
    )
  ) %>%
  ungroup()

trad_dimensions_anova_table <- analyzed_trad_dimensions %>%
  dplyr::select(metric, anova_table) %>%
  unnest(anova_table) %>%
  filter(term != "Residuals") %>%
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      p.value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

trad_dimensions_emmeans <- analyzed_trad_dimensions %>%
  dplyr::select(metric, emmeans) %>%
  unnest(emmeans) %>%
  mutate(.group = str_trim(.group))

trad_dimensions_species_anova <- analyzed_trad_dimensions %>%
  dplyr::select(metric, species_anova_table) %>%
  unnest(species_anova_table) %>%
  filter(term != "Residuals") %>%
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      p.value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

trad_dimensions_species_emmeans <- analyzed_trad_dimensions %>%
  dplyr::select(metric, species_emmeans) %>%
  unnest(species_emmeans) %>%
  mutate(.group = str_trim(.group))

trad_dimensions_species_sex_anova <- analyzed_trad_dimensions %>%
  dplyr::select(metric, species_sex_anova_table) %>%
  unnest(species_sex_anova_table) %>%
  filter(term != "Residuals") %>%
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      p.value < 0.1 ~ ".",
      TRUE ~ ""
    )
  )

trad_dimensions_species_sex_emmeans <- analyzed_trad_dimensions %>%
  dplyr::select(metric, species_sex_emmeans) %>%
  unnest(species_sex_emmeans) %>%
  mutate(.group = str_trim(.group))

overall_dimension_means <- trad_dimensions_long %>%
  group_by(metric) %>%
  summarise(
    overall_mean = mean(value),
    n_total = n(),
    .groups = "drop"
  )

trad_dimensions_vs_overall <- trad_dimensions_emmeans %>%
  left_join(overall_dimension_means, by = "metric") %>%
  mutate(
    diff_from_overall = emmean - overall_mean,
    pct_diff = diff_from_overall / overall_mean * 100,
    pct_diff_lower = (lower.CL - overall_mean) / overall_mean * 100,
    pct_diff_upper = (upper.CL - overall_mean) / overall_mean * 100
  ) %>%
  relocate(metric, Site, Sex, overall_mean, n_total)

trad_dimension_raw_pct <- trad_dimensions_long %>%
  left_join(overall_dimension_means, by = "metric") %>%
  mutate(pct_diff = (value - overall_mean) / overall_mean * 100)

trad_dimensions_pct_diff_plot <- ggplot(
  trad_dimensions_vs_overall,
  aes(x = Site, y = pct_diff, fill = Sex)
) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_point(
    data = trad_dimension_raw_pct,
    aes(x = Site, y = pct_diff, group = Sex),
    colour = "grey20",
    size = 0.8,
    alpha = 0.25,
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_errorbar(
    aes(ymin = pct_diff_lower, ymax = pct_diff_upper, group = Sex),
    width = 0.2,
    position = position_dodge(0.8)
  ) +
  geom_text(
    aes(y = pct_diff_upper, label = .group, group = Sex),
    vjust = -0.5,
    position = position_dodge(0.8)
  ) +
  geom_hline(yintercept = 0, linetype = 2) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  labs(
    title = "Traditional dimensions relative to their overall means",
    x = NULL,
    y = "Percent difference from overall mean (%)",
    fill = "Sex"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

write_csv(trad_dimensions_anova_table, "../results/trad_dimensions_anova.csv")
write_csv(trad_dimensions_emmeans, "../results/trad_dimensions_emmeans.csv")
write_csv(trad_dimensions_species_anova, "../results/trad_dimensions_species_anova.csv")
write_csv(trad_dimensions_species_emmeans, "../results/trad_dimensions_species_emmeans.csv")
write_csv(trad_dimensions_species_sex_anova, "../results/trad_dimensions_species_sex_anova.csv")
write_csv(trad_dimensions_species_sex_emmeans, "../results/trad_dimensions_species_sex_emmeans.csv")
write_csv(trad_dimensions_vs_overall, "../results/trad_dimensions_vs_overall_mean.csv")

qc_output_dir <- "../plots/traditional/qc"
dir.create(qc_output_dir, recursive = TRUE, showWarnings = FALSE)

trad_dimensions_with_raw <- analyzed_trad_dimensions$plot_with_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")
trad_dimensions_no_raw <- analyzed_trad_dimensions$plot_no_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")
trad_dimensions_species_with_raw <- analyzed_trad_dimensions$species_plot_with_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")
trad_dimensions_species_no_raw <- analyzed_trad_dimensions$species_plot_no_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")
trad_dimensions_species_sex_with_raw <- analyzed_trad_dimensions$species_sex_plot_with_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")
trad_dimensions_species_sex_no_raw <- analyzed_trad_dimensions$species_sex_plot_no_raw %>%
  wrap_plots(ncol = 3) +
  plot_annotation(tag_levels = "A")

ggsave(
  "../plots/traditional/trad_dimensions_with_raw.png",
  plot = trad_dimensions_with_raw,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_no_raw.png",
  plot = trad_dimensions_no_raw,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_pct_diff_overall.png",
  plot = trad_dimensions_pct_diff_plot,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_species_with_raw.png",
  plot = trad_dimensions_species_with_raw,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_species_no_raw.png",
  plot = trad_dimensions_species_no_raw,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_species_sex_with_raw.png",
  plot = trad_dimensions_species_sex_with_raw,
  height = 8,
  width = 12,
  dpi = 300
)
ggsave(
  "../plots/traditional/trad_dimensions_species_sex_no_raw.png",
  plot = trad_dimensions_species_sex_no_raw,
  height = 8,
  width = 12,
  dpi = 300
)

walk2(
  analyzed_trad_dimensions$metric,
  analyzed_trad_dimensions$diagnostics,
  ~ ggsave(
    file.path(qc_output_dir, paste0("trad_dimensions_qc_", .x, ".png")),
    plot = .y,
    height = 8,
    width = 10,
    dpi = 300
  )
)

walk2(
  analyzed_trad_dimensions$metric,
  analyzed_trad_dimensions$species_diagnostics,
  ~ ggsave(
    file.path(qc_output_dir, paste0("trad_dimensions_species_qc_", .x, ".png")),
    plot = .y,
    height = 8,
    width = 10,
    dpi = 300
  )
)

walk2(
  analyzed_trad_dimensions$metric,
  analyzed_trad_dimensions$species_sex_diagnostics,
  ~ ggsave(
    file.path(qc_output_dir, paste0("trad_dimensions_species_sex_qc_", .x, ".png")),
    plot = .y,
    height = 8,
    width = 10,
    dpi = 300
  )
)

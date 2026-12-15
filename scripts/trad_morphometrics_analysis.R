# ============================================================
#  Morphometric analysis of traditional measurements
#  - Univariate ANOVA per trait (Site * Sex)
#  - Diagnostic plots (residuals, QQ, scale-location, hist)
#  - MANOVA (Pillai / Wilks) for the multivariate interaction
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

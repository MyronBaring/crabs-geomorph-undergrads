#### Initialize ####
if (
  interactive() &&
  requireNamespace("rstudioapi", quietly = TRUE) &&
  rstudioapi::isAvailable()
) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Install once, if needed:
# install.packages("geomorph")

pacman::p_load(
  geomorph,
  tidyverse,
  janitor,
  patchwork,
  ggrepel,
  dplyr,
  sf,
  Morpho
)

source("gm_functions.R")


#### User defined variables ####

site_colors <- c(
  bais = "red",
  bayawan = "blue"
)

site_labels <- c(
  bais = "Bais",
  bayawan = "Bayawan"
)

#input file paths

fit_allom_cache <- "../data_processed/cache/fit_allom_cache.rds"

fit_allom_group_cache <- "../data_processed/cache/fit_allom_group_cache.rds"

residual_tests_cache <- "../data_processed/cache/residual_tests_cache.rds"


#output file paths

path_pca_resid_results <- "../data_processed/pca_resid_results.rds"

path_spec_meta <- "../data_processed/specimen_metadata_external.rds"

path_coords_ext <- "../data_processed/coords_array_external.rds"

path_raw_coords_ext <- "../data_processed/raw_coords_array_external.rds"

path_gdf_ext <- "../data_processed/geomorph_data_frame_external.rds"


#### Get Data ####
# Path to your file (adjust if needed)

tps_files <-
  list(
    list.files(
      path = "../data/tps-files/",
      full.names = TRUE
    )
  ) %>%
  unlist() %>%
  normalizePath()

#### 1. Set up and read the TPS file ####
# Your tpsDig file uses IMAGE= lines (no ID=), so:
# Y <- readland.tps(tps_file,
#                   specID    = "imageID",  # use the IMAGE= names as specimen names
#                   negNA     = TRUE,       # treat negative coords as missing if present
#                   readcurves = FALSE)     # no CURVES= blocks in your file
# dim(Y)


Y_list <- 
  tps_files %>%
  purrr::map(
    function(file) {
      Yi <- readland.tps(
        file,
        specID    = "imageID",
 #       negNA     = TRUE,
        readcurves = FALSE
      )
      # browser()
      # prepend TPS filename to specimen names so you keep file info
     dimnames(Yi)[[3]] <- paste0(basename(file), ":", dimnames(Yi)[[3]])
      
      Yi
    }
  )

Y <- abind::abind(Y_list, along = 3)

Y <- Y[1:58, , ] 

if (any(is.na(Y))) {
  Y <- estimate.missing(Y, method = "TPS")
}

dim(Y)

# outliers <- c(
# 
#               )
# 
# duplicates <- c(
# 
# )

# Y <- Y[ , , !grepl(paste(c(outliers, duplicates), collapse = "|"), dimnames(Y)[[3]])] #remove outlier (Sde-C-0279-E)
 
 # dim(Y)

#### 2. Generalized Procrustes Analysis (GPA) ####
Y.gpa <- 
  gpagen(
    Y,
    print.progress = TRUE,  # echo iteration progress
    ProcD = FALSE
  )          # just do GPA, no ANOVA here

str(Y.gpa)

#### 3. Outline: Landmark Connections ####

# landmark connections as edges
# outline_edges <-
#   tribble(
#     ~from, ~to,
#     1, 23,
#     23, 16,
#     16, 2,
#     2, 3,
#     3, 4,
#     4, 5,
#     5, 6,
#     6, 7,
#     7, 8,
#     8, 24,
#     24, 25,
#     25, 26,
#     26, 17,
#     17, 1,
#     15, 18
#   )

outline_edges <- tibble(
  from = 1:57,
  to = 2:58
)

#### 4. Turn GPA coordinates into a tidy tibble ####

coords_tbl <- gm_step4_tidy_coords_external(Y.gpa$coords)

coords_tbl

site_count <- coords_tbl %>%
  select(site,
         specimen) %>%
  distinct() %>%
  group_by(site) %>%
  summarize(
    site_count = n(),
    .groups = "drop"
  )

site_count

sex_count <- coords_tbl %>%
  select(
    site,
    sex,
    specimen
  ) %>%
  filter(
    !sex == "unknown"
  ) %>%
  distinct() %>%
  group_by(site, sex) %>%
  summarize(
    sex_count = n(),
    .groups = "drop"
  )

sex_count

#### 5. Mean shape + all specimens with ggplot ####

mean_shape_results <- gm_step5_mean_shape_plot_external(coords_tbl, outline_edges)
mean_shape_tbl <- mean_shape_results$mean_shape_tbl
outline_mean_tbl <- mean_shape_results$outline_mean_tbl
mean_shape_plot <- mean_shape_results$plot
mean_shape_plot

#### 6. Mean shape by era x site with ggplot ####

mean_shape_era_site_results <- gm_step6_mean_shape_by_group_external(coords_tbl, outline_edges)
mean_shape_tbl_era_site <- mean_shape_era_site_results$mean_shape_tbl
outline_mean_tbl_era_site <- mean_shape_era_site_results$outline_mean_tbl
mean_shape_plot_era_site <- mean_shape_era_site_results$plot
mean_shape_plot_era_site

mean_shape_era_site_results_unfaceted <- gm_step6_mean_shape_by_group_external_unfaceted(coords_tbl, outline_edges)
mean_shape_tbl_era_site_unfaceted <- mean_shape_era_site_results_unfaceted$mean_shape_tbl
outline_mean_tbl_era_site_unfaceted <- mean_shape_era_site_results_unfaceted$outline_mean_tbl
mean_shape_plot_era_site_unfaceted <- mean_shape_era_site_results_unfaceted$plot
mean_shape_plot_era_site_unfaceted

mean_shape_sex_results <- gm_step6_mean_shape_by_group_sex(coords_tbl, outline_edges)
mean_shape_tbl_sex <- mean_shape_sex_results$mean_shape_tbl
outline_mean_tbl_sex <- mean_shape_sex_results$outline_mean_tbl
mean_shape_plot_sex <- mean_shape_sex_results$plot
mean_shape_plot_sex

#### 7. PCA with gm.prcomp + tidyverse ####

pca_results <- gm_step7_pca_external(Y.gpa$coords, gm_parse_specimen_external)
pca <- pca_results$pca
scores_tbl <- pca_results$scores_tbl
plot_pca <- pca_results$plot_pca
plot_pca_34 <- pca_results$plot_pca_34

#### 8. Make Shapes at Ends of PC Axes####

shape_pc_plots <- gm_step8_pc_end_shapes_external(
  pca = pca,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl,
  outline_mean_tbl = outline_mean_tbl
)

#### 9. Corner shapes in PC1–PC2 space ####

shape_corner_plots <- gm_step9_corner_shapes_external(
  pca = pca,
  consensus_mat = Y.gpa$consensus,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl,
  outline_mean_tbl = outline_mean_tbl
)

#### 10. Arrange shapes around the PCA plot ####

pca_layouts <- gm_step10_arrange_pca_shapes(
  plot_pca = plot_pca,
  shapes_pc = shape_pc_plots,
  corner_shapes = shape_corner_plots
)

#### 11.1. Allometric effect on shape: Build a geomorph data frame  ####

geomorph_inputs <- gm_step11_1_geomorph_df_external(
  coords_array = Y.gpa$coords,
  Csize = Y.gpa$Csize,
  coords_tbl = coords_tbl
)

gdf <- geomorph_inputs$gdf
specimen_order <- geomorph_inputs$specimen_order
spec_meta <- geomorph_inputs$spec_meta

#### 11.3. Test for overall allometry: shape ~ log(size) ####

if(file.exists(fit_allom_cache)){
  fit_allom <- read_rds(fit_allom_cache)
} else{
  fit_allom <- gm_step11_3_test_allometry(gdf)
  write_rds(fit_allom, fit_allom_cache)
}

summary(fit_allom)
save_output(fit_allom, "fit_allom", "csv")

#### 11.4. Does allometry differ by site and sex? ####

if(file.exists(fit_allom_group_cache)){
  fit_allom_group <- read_rds(fit_allom_group_cache)
} else {
  fit_allom_group <- gm_step11_4_test_allometry_by_group_external(gdf)
  write_rds(fit_allom_group, fit_allom_group_cache)
}

summary(fit_allom_group$fit_allom_full)
save_output(fit_allom_group$fit_allom_full, "fit_allom_group", "csv")


# Final model for size correction is built with significant interactions in mind.


#### 11.6. Visualizing the allometric pattern ####

allometry_outputs <- gm_step11_6_allometry_plot(fit_allom_group$fit_allom_full, gdf, title = NULL)
reg_scores <- allometry_outputs$reg_scores
allom_df <- allometry_outputs$allom_df
allometry_plot <- allometry_outputs$plot
allometry_plot_site <- allometry_outputs$plot_site

save_output(allometry_plot, "allometry_plot", "png", width = 3500, height = 2600)
save_output(allometry_plot_site, "allometry_plot_site", "png", width = 3500, height = 2600)

#### 11.7 size-corrected shapes (at mean size) ####

shape_size_adjusted <- gm_step11_7_size_corrected_shapes(fit_allom_group$fit_allom_full, Y.gpa$coords)

#### 11.8 Test era and site on size-corrected shapes ####

if(file.exists(residual_tests_cache)){
  residual_tests <- read_rds(residual_tests_cache)
}else {
  residual_tests <- gm_step11_8_test_residual_shapes_external(shape_size_adjusted, spec_meta)
  write_rds(residual_tests, residual_tests_cache)
}

gdf_resid <- residual_tests$gdf_resid
fit_resid_site <- residual_tests$fit_resid_site
fit_resid_sex <- residual_tests$fit_resid_sex
fit_resid_category <- residual_tests$fit_resid_category
fit_resid_site_sex <- residual_tests$fit_resid_site_sex
fit_resid_site_category <- residual_tests$fit_resid_site_category
fit_resid_sex_category <- residual_tests$fit_resid_sex_category
fit_resid_site_sex_category_add <- residual_tests$fit_resid_sex_category
fit_resid_full <- residual_tests$fit_resid_full

save_output(fit_resid_site, "site_resid", "csv")
save_output(fit_resid_sex, "sex_resid", "csv")
save_output(fit_resid_category, "category_resid", "csv")
save_output(fit_resid_site_sex_category_add, "site_sex_category_add", "csv")
save_output(fit_resid_full, "full_resid", "csv")



#### Pairwise Analyses ####

#Note: Functions may take a long time to finish. These can be safely silenced out if analysis has already been done since results are saved as csvs
#pairwise analysis (site and sex)

# pairwise_site_sex <- gm_step11_9_pairwise_analysis_site_sex(fit_resid_site_sex, spec_meta)
# 
# save_output(pairwise_site_sex$pairwise_test, "site_sex_resid_pairwise_stdist", "csv", "external", test.type = "stdist", p.adj = "holm")
# save_output(pairwise_site_sex$pairwise_test, "site_sex_resid_pairwise_var", "csv", "external", test.type = "var", p.adj = "holm")

#pairwise analysis (site)

# pairwise_site <- gm_step11_9_pairwise_analysis_site(fit_resid_site_sex, fit_resid_sex, spec_meta = spec_meta)
# 
# save_output(pairwise_site$pairwise_test, "site_resid_pairwise_stdist", "csv", "external", test.type = "stdist", p.adj = "holm")
# save_output(pairwise_site$pairwise_test, "site_resid_pairwise_var", "csv", "external", test.type = "var", p.adj = "holm")

#pairwise analysis (sex)

# pairwise_sex <- gm_step11_9_pairwise_analysis_sex(fit_resid_site_sex, fit_resid_site, spec_meta)
# 
# save_output(pairwise_sex$pairwise_test, "sex_resid_pairwise_stdist", "csv", "external", test.type = "stdist", p.adj = "holm")
# save_output(pairwise_sex$pairwise_test, "sex_resid_pairwise_var", "csv", "external", test.type = "var", p.adj = "holm")

#pairwise analysis (population)

# pairwise_pop <- gm_step11_9_pairwise_analysis_pop(fit_resid_population, spec_meta)
# 
# save_output(pairwise_pop$pairwise_test, "pop_resid_pairwise_stdist", "csv", "external", test.type = "stdist", p.adj = "holm")
# save_output(pairwise_pop$pairwise_test, "pop_resid_pairwise_var", "csv", "external", test.type = "var", p.adj = "holm")

#NOTE: this pairwise analysis does not have a null model

#how much does sex explain shape within each site?

# pairwise_procDlm <- gm_step11_9_procrustes_per_site()
# 
# save_output(pairwise_procDlm$site_sex_interaction, "site_sex_resid_pairwise_grouped", "csv", "external")

#### Repeat steps 4–10 using size-corrected shapes ####

coords_tbl_resid <- gm_step4_tidy_coords_external(shape_size_adjusted)

mean_shape_results_resid <- gm_step5_mean_shape_plot_external(
  coords_tbl_resid,
  outline_edges,
  title = "Mean shape (size-corrected, red) with all aligned specimens"
)
mean_shape_tbl_resid <- mean_shape_results_resid$mean_shape_tbl
outline_mean_tbl_resid <- mean_shape_results_resid$outline_mean_tbl
mean_shape_plot_resid <- mean_shape_results_resid$plot
mean_shape_plot_resid

mean_shape_era_site_results_resid <- gm_step6_mean_shape_by_group_external(coords_tbl_resid, outline_edges)
mean_shape_tbl_era_site_resid <- mean_shape_era_site_results_resid$mean_shape_tbl
outline_mean_tbl_era_site_resid <- mean_shape_era_site_results_resid$outline_mean_tbl
mean_shape_plot_era_site_resid <- mean_shape_era_site_results_resid$plot
mean_shape_plot_era_site_resid

mean_shape_sex_results_resid <- gm_step6_mean_shape_by_group_sex(coords_tbl_resid, outline_edges)
mean_shape_tbl_sex_resid <- mean_shape_sex_results_resid$mean_shape_tbl
outline_mean_tbl_sex_resid <- mean_shape_sex_results_resid$outline_mean_tbl
mean_shape_plot_sex_resid <- mean_shape_sex_results_resid$plot
mean_shape_plot_sex_resid

mean_shape_era_site_results_resid_unfaceted <- gm_step6_mean_shape_by_group_external_unfaceted(coords_tbl_resid, outline_edges,
                                                                                               linewidth = 1,
                                                                                               linealpha = 0.5)
mean_shape_tbl_era_site_resid_unfaceted <- mean_shape_era_site_results_resid_unfaceted$mean_shape_tbl
outline_mean_tbl_era_site_resid_unfaceted <- mean_shape_era_site_results_resid_unfaceted$outline_mean_tbl
mean_shape_plot_era_site_resid_unfaceted <- mean_shape_era_site_results_resid_unfaceted$plot
mean_shape_plot_era_site_resid_unfaceted

mean_shape_sex_results_resid_unfaceted <- gm_step6_mean_shape_by_group_sex_unfaceted(coords_tbl_resid, outline_edges,
                                                                                     linewidth = 1,
                                                                                     linealpha = 0.5)
mean_shape_tbl_sex_resid_unfaceted <- mean_shape_sex_results_resid_unfaceted$mean_shape_tbl
outline_mean_tbl_sex_resid_unfaceted <- mean_shape_sex_results_resid_unfaceted$outline_mean_tbl
mean_shape_plot_sex_resid_unfaceted <- mean_shape_sex_results_resid_unfaceted$plot
mean_shape_plot_sex_resid_unfaceted



# mean_shape_site_pairwise <- gm_step6_mean_shape_pairwise_comparison(coords_tbl_resid, outline_edges,
#                                                                     linewidth = 1,
#                                                                     linealpha = 0.5)
# lapply(names(mean_shape_site_pairwise), function(nm) {
#   save_output(
#     object      = mean_shape_site_pairwise[[nm]],
#     filename    = paste0("pairwise_", nm),
#     type        = "png",
#     width       = 4800,
#     height      = 2000
#   )
# })

save_output(mean_shape_plot_era_site_resid, "mean_shape_site", "png", "external", width = 4800, height = 2000)
save_output(mean_shape_plot_sex_resid, "mean_shape_sex", "png", "external", width = 4800, height = 1200)

save_output(mean_shape_plot_era_site_resid_unfaceted, "mean_shape_site_overlay", "png", "external", width = 4800, height = 1500)
save_output(mean_shape_plot_sex_resid_unfaceted, "mean_shape_sex_overlay","png", "external", width = 4800, height = 1500)

pca_results_resid <- gm_step7_pca_external(
  shape_size_adjusted,
  gm_parse_specimen_external,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid <- pca_results_resid$pca
scores_tbl_resid <- pca_results_resid$scores_tbl
plot_pca_resid <- pca_results_resid$plot_pca
plot_pca_resid_34 <- pca_results_resid$plot_pca_34

shape_pc_plots_resid <- gm_step8_pc_end_shapes_external(
  pca = pca_resid,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid <- gm_step9_corner_shapes_external(
  pca = pca_resid,
  consensus_mat = consensus_resid,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

pca_layouts_resid <- gm_step10_arrange_pca_shapes(
  plot_pca = plot_pca_resid,
  shapes_pc = shape_pc_plots_resid,
  corner_shapes = shape_corner_plots_resid
)
pca_layouts_resid

save_output(plot_pca_resid, "pca_site", "png", "external", width = 3500, height = 3000)
save_output(pca_layouts_resid$full_layout, "pca_full_site", "png", "external", width = 5000, height = 3000)
#PCA with sex

pca_results_resid_sex <- gm_step7_pca_external_sex(
  shape_size_adjusted,
  gm_parse_specimen_external,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid_sex <- pca_results_resid_sex$pca
scores_tbl_resid_sex <- pca_results_resid_sex$scores_tbl
plot_pca_resid_sex <- pca_results_resid_sex$plot_pca
plot_pca_resid_34_sex <- pca_results_resid_sex$plot_pca_34

shape_pc_plots_resid_sex <- gm_step8_pc_end_shapes_external(
  pca = pca_resid_sex,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid_sex <- gm_step9_corner_shapes_external(
  pca = pca_resid_sex,
  consensus_mat = consensus_resid,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

pca_layouts_resid_sex <- gm_step10_arrange_pca_shapes(
  plot_pca = plot_pca_resid_sex,
  shapes_pc = shape_pc_plots_resid_sex,
  corner_shapes = shape_corner_plots_resid_sex
)
pca_layouts_resid_sex

save_output(plot_pca_resid_sex, "pca_big_sex", "png", "external", width = 3500, height = 3000)
save_output(pca_layouts_resid_sex$full_layout, "pca_full_sex", "png", "external", width = 5000, height = 3000)

#### PCA with site and sex ####

pca_results_resid_sex_site <- gm_step7_pca_external_sex_site(
  shape_size_adjusted,
  gm_parse_specimen_external,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid_sex_site <- pca_results_resid_sex_site$pca
scores_tbl_resid_sex_site <- pca_results_resid_sex_site$scores_tbl
plot_pca_resid_sex_site <- pca_results_resid_sex_site$plot_pca
plot_pca_resid_34_sex_site <- pca_results_resid_sex_site$plot_pca_34

shape_pc_plots_resid_sex_site <- gm_step8_pc_end_shapes_external(
  pca = pca_resid_sex_site,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid_sex_site <- gm_step9_corner_shapes_external(
  pca = pca_resid_sex_site,
  consensus_mat = consensus_resid,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

pca_layouts_resid_sex_site <- gm_step10_arrange_pca_shapes(
  plot_pca = plot_pca_resid_sex_site,
  shapes_pc = shape_pc_plots_resid_sex_site,
  corner_shapes = shape_corner_plots_resid_sex_site
)
pca_layouts_resid_sex_site

save_output(plot_pca_resid_sex_site, "pca_big_sex_site", "png", "external", width = 3500, height = 3000)
save_output(pca_layouts_resid_sex_site$full_layout, "pca_full_sex_site", "png", "external", width = 5000, height = 3000)
save_output(pca_layouts_resid_sex_site$shapes_only, "pca_full_sex_site_shapes", "png", "external", width = 5000, height = 3000)

#### PCA with category and category interactions ####

pca_group_specs <- list(
  category = "category",
  site_category = c("site", "category"),
  sex_category = c("sex", "category")
)

pca_results_resid_category <- lapply(names(pca_group_specs), function(group_name) {
  gm_step7_pca_external_category(
    shape_size_adjusted,
    spec_meta,
    group_vars = pca_group_specs[[group_name]],
    title = paste("PCA of size-corrected shape by", gsub("_", " and ", group_name))
  )
})
names(pca_results_resid_category) <- names(pca_group_specs)

for (group_name in names(pca_results_resid_category)) {
  pca_result <- pca_results_resid_category[[group_name]]
  group_suffix <- paste0("_", group_name)

  shape_pc_plots <- gm_step8_pc_end_shapes_external(
    pca = pca_result$pca,
    outline_edges = outline_edges,
    mean_shape_tbl = mean_shape_tbl_resid,
    outline_mean_tbl = outline_mean_tbl_resid
  )

  shape_corner_plots <- gm_step9_corner_shapes_external(
    pca = pca_result$pca,
    consensus_mat = consensus_resid,
    outline_edges = outline_edges,
    mean_shape_tbl = mean_shape_tbl_resid,
    outline_mean_tbl = outline_mean_tbl_resid
  )

  pca_layout <- gm_step10_arrange_pca_shapes(
    plot_pca = pca_result$plot_pca,
    shapes_pc = shape_pc_plots,
    corner_shapes = shape_corner_plots
  )
  pca_results_resid_category[[group_name]]$layout <- pca_layout

  save_output(
    pca_result$plot_pca,
    paste0("pca_big", group_suffix),
    "png", "external", width = 3500, height = 3000
  )
  save_output(
    pca_layout$full_layout,
    paste0("pca_full", group_suffix),
    "png", "external", width = 5000, height = 3000
  )
  save_output(
    pca_result$plot_pca_34,
    paste0("pca_34", group_suffix),
    "png", "external", width = 3500, height = 3000
  )
  save_output(
    pca_result$plot_pca_56,
    paste0("pca_56", group_suffix),
    "png", "external", width = 3500, height = 3000
  )
}


#### CVA with residuals ####

cva_results_resid_site <- gm_step12_cva_site(
  shape_size_adjusted,
  spec_meta
)

cva_site <- cva_results_resid_site$cva
cva_plot_site <- cva_results_resid_site$plot
cva_scores_site <- cva_results_resid_site$scores_tbl



cva_accuracy <- gm_step12_1_cva_classify(
  cva_site,
  shape_size_adjusted,
  spec_meta,
  dimnames(shape_size_adjusted)[[3]]
)

cva_accuracy

# Make shapes at ends of CVA axes #

shape_cv_plots <- gm_step13_cva_end_shapes(
  shape_resid = shape_size_adjusted,
  cva_fit = cva_results_resid_site$cva,
  outline_edges = outline_edges
)

# Corner shapes in CVA CV1–CV2 space 

shape_cv_corner_plots <- gm_step14_cva_corner_shapes(
  shape_resid = shape_size_adjusted,
  cva_fit = cva_results_resid_site$cva,
  outline_edges = outline_edges
)

# Arrange shapes around the CVA plot

cva_layouts <- gm_step15_arrange_cva_shapes(
  plot_cva = cva_results_resid_site$plot,
  shapes_cv = shape_cv_plots,
  corner_shapes = shape_cv_corner_plots
)

cva_layouts


save_output(cva_results_resid_site$plot, "cva_big_site", "png", "external", width = 3500, height = 3000)
save_output(cva_layouts$full_layout, "cva_full_site", "png", "external", width = 5000, height = 3000)
save_output(cva_layouts$shapes_only, "cva_site_shapes", "png", "external", width = 5000, height = 3000)

#### CVA with category and category interactions ####

cva_group_specs <- list(
  category = "category",
  site_category = c("site", "category"),
  sex_category = c("sex", "category")
)

cva_results_resid_category <- lapply(names(cva_group_specs), function(group_name) {
  gm_step12_cva_category(
    shape_size_adjusted,
    spec_meta,
    group_vars = cva_group_specs[[group_name]],
    title = paste("CVA of size-corrected shape by", gsub("_", " and ", group_name))
  )
})
names(cva_results_resid_category) <- names(cva_group_specs)

for (group_name in names(cva_results_resid_category)) {
  cva_result <- cva_results_resid_category[[group_name]]
  group_suffix <- paste0("_", group_name)

  shape_cv_plots <- gm_step13_cva_end_shapes(
    shape_resid = cva_result$shape_resid,
    cva_fit = cva_result$cva,
    outline_edges = outline_edges
  )
  shape_cv_corner_plots <- gm_step14_cva_corner_shapes(
    shape_resid = cva_result$shape_resid,
    cva_fit = cva_result$cva,
    outline_edges = outline_edges
  )
  cva_layout <- gm_step15_arrange_cva_shapes(
    plot_cva = cva_result$plot,
    shapes_cv = shape_cv_plots,
    corner_shapes = shape_cv_corner_plots
  )
  cva_results_resid_category[[group_name]]$layout <- cva_layout

  save_output(
    cva_result$plot,
    paste0("cva_big", group_suffix),
    "png", "external", width = 3500, height = 3000
  )
  save_output(
    cva_layout$full_layout,
    paste0("cva_full", group_suffix),
    "png", "external", width = 5000, height = 3000
  )
  save_output(
    cva_layout$shapes_only,
    paste0("cva_shapes", group_suffix),
    "png", "external", width = 5000, height = 3000
  )
}

#### Save objects ####

write_rds(
  pca_results_resid,
  file = path_pca_resid_results
)

write_rds(
  spec_meta,
  file = path_spec_meta
)

write_rds(
  shape_size_adjusted,
  file = path_coords_ext
)

write_rds(
  Y,
  file = path_raw_coords_ext
)

write_rds(
  gdf,
  file = path_gdf_ext
)

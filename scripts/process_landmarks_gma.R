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
  bais = "yellow",
  bayawan = "green"
)

site_labels <- c(
  bais = "Bais",
  bayawan = "Bayawan"
)

species_labels <- c(
  serrata = "Scylla serrata",
  tranquebarica = "Scylla tranquebarica",
  olivacea = "Scylla olivacea",
  unknown = "Unknown"
)

species_colors <- c(
  serrata = "orange",
  tranquebarica = "forestgreen",
  olivacea = "skyblue",
  unknown = "violet"
)

sex_colors <- c(
  male = "blue",
  female = "red"
)

sex_labels <- c(
  male = "Male",
  female = "Female"
)
#input file paths

fit_allom_cache <- "../data_processed/cache/fit_allom_cache.rds"

fit_allom_group_cache <- "../data_processed/cache/fit_allom_group_cache.rds"

residual_tests_cache <- "../data_processed/cache/residual_tests_species_cache.rds"


#output file paths

path_pca_resid_results <- "../data_processed/pca_resid_results.rds"

path_spec_meta <- "../data_processed/specimen_metadata.rds"

path_coords <- "../data_processed/coords_array.rds"

path_raw_coords <- "../data_processed/raw_coords_array.rds"

path_gdf <- "../data_processed/geomorph_data_frame.rds"


#### Get Data ####
# Path to your file (adjust if needed)

tps_files <-
  list(
    list.files(
      path = "../data/tps-files/", # this is where the files are supposed to be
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

# duplicates <- c(
# 
# )

# Y <- Y[ , , !grepl(paste(c(outliers, duplicates), collapse = "|"), dimnames(Y)[[3]])] #remove outlier (Sde-C-0279-E)
 
 dim(Y)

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

coords_tbl <- gm_step4_tidy_coords(Y.gpa$coords)

coords_tbl

site_count <- coords_tbl %>%
  dplyr::select(site,
         specimen) %>%
  distinct() %>%
  group_by(site) %>%
  summarize(
    site_count = n(),
    .groups = "drop"
  )

site_count

sex_count <- coords_tbl %>%
  dplyr::select(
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

species_count <- coords_tbl %>%
  dplyr::select(site, species, specimen, sex) %>%
  distinct() %>%
  group_by(site, species, sex) %>%
  summarize(
    species_count = n(),
    .groups = "drop"
  )

species_count

#### 5. Mean shape + all specimens with ggplot ####

mean_shape_results <- gm_step5_mean_shape_plot(coords_tbl, outline_edges)
mean_shape_tbl <- mean_shape_results$mean_shape_tbl
outline_mean_tbl <- mean_shape_results$outline_mean_tbl
mean_shape_plot <- mean_shape_results$plot
mean_shape_plot

#### 6. Mean shapes by group with ggplot ####

mean_shape_group_specs <- list(
  site = "site",
  sex = "sex",
  species = "species",
  sex_species = c("sex", "species")
)

mean_shape_results_by_group <- lapply(names(mean_shape_group_specs), function(group_name) {
  gm_step6_mean_shape_by_group(
    coords_tbl,
    group = mean_shape_group_specs[[group_name]],
    outline_edges = outline_edges,
    facet_by = if (identical(group_name, "sex_species")) "species" else NULL,
    color_by = if (identical(group_name, "sex_species")) "sex" else NULL
  )
})
names(mean_shape_results_by_group) <- names(mean_shape_group_specs)

mean_shape_results_by_group_unfaceted <- lapply(names(mean_shape_group_specs), function(group_name) {
  gm_step6_mean_shape_by_group_unfaceted(
    coords_tbl,
    group = mean_shape_group_specs[[group_name]],
    outline_edges = outline_edges
  )
})
names(mean_shape_results_by_group_unfaceted) <- names(mean_shape_group_specs)

purrr::walk(names(mean_shape_results_by_group), function(group_name) {
  print(mean_shape_results_by_group[[group_name]]$plot)
  print(mean_shape_results_by_group_unfaceted[[group_name]]$plot)
})

#### 7. PCA with gm.prcomp + tidyverse ####

pca_results <- gm_step7_pca(Y.gpa$coords, gm_parse_specimen)
pca <- pca_results$pca
scores_tbl <- pca_results$scores_tbl
plot_pca <- pca_results$plot_pca
plot_pca_34 <- pca_results$plot_pca_34

plot_pca

#### 8. Make Shapes at Ends of PC Axes####

shape_pc_plots <- gm_step8_pc_end_shapes(
  pca = pca,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl,
  outline_mean_tbl = outline_mean_tbl
)

#### 9. Corner shapes in PC1–PC2 space ####

shape_corner_plots <- gm_step9_corner_shapes(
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

geomorph_inputs <- gm_step11_1_geomorph_df(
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

#### 11.4. Does allometry differ by site, sex, and species? ####

if(file.exists(fit_allom_group_cache)){
  fit_allom_group <- read_rds(fit_allom_group_cache)
} else {
  fit_allom_group <- gm_step11_4_test_allometry_by_group(gdf)
  write_rds(fit_allom_group, fit_allom_group_cache)
}

summary(fit_allom_group$fit_allom_full)
summary(fit_allom_group$fit_allom_site)
summary(fit_allom_group$fit_allom_sex)
summary(fit_allom_group$fit_allom_species)
summary(fit_allom_group$fit_allom_sex_species)
save_output(fit_allom_group$fit_allom_full, "fit_allom_group", "csv")


#### 11.6. Visualizing the allometric pattern ####

allometry_outputs <- gm_step11_6_allometry_plot(fit_allom_group$fit_allom_full, gdf, title = NULL)
reg_scores <- allometry_outputs$reg_scores
allom_df <- allometry_outputs$allom_df
allometry_plot <- allometry_outputs$plot
allometry_plot_site <- allometry_outputs$plot_site
allometry_plot_species <- allometry_outputs$plot_species
allometry_plot_sex <- allometry_outputs$plot_sex

allometry_plot
allometry_plot_site
allometry_plot_species
allometry_plot_sex

save_output(allometry_plot, "allometry_plot", "png", width = 3500, height = 2600)
save_output(allometry_plot_site, "allometry_plot_site", "png", width = 3500, height = 2600)

#### 11.7 size-corrected shapes (at mean size) ####

shape_size_adjusted <- gm_step11_7_size_corrected_shapes(
  coords_array = Y.gpa$coords,
  gdf          = gdf,
  mode = "auto"
  )

# Tests for within-group allometry (log(Csize) entered last after species, sex and site) and,
#if significant (or forced via `mode`), subtracts only the common-slope size effect from the Procrustes coordinates 
#so group differences are preserved. If allometry is not significant, 
#it returns the original shapes unchanged, with attributes recording whether correction was applied,
#the allometry P-value, and the fitted test model.

#### 11.8 Test site, sex, and species on size-corrected shapes ####

if(file.exists(residual_tests_cache)){
  residual_tests <- read_rds(residual_tests_cache)
}else {
  residual_tests <- gm_step11_8_test_residual_shapes(shape_size_adjusted, spec_meta)
  write_rds(residual_tests, residual_tests_cache)
}

gdf_resid <- residual_tests$gdf_resid
fit_resid_site <- residual_tests$fit_resid_site
fit_resid_sex <- residual_tests$fit_resid_sex
fit_resid_species <- residual_tests$fit_resid_species
fit_resid_site_sex <- residual_tests$fit_resid_site_sex
fit_resid_site_species <- residual_tests$fit_resid_site_species
fit_resid_sex_species <- residual_tests$fit_resid_sex_species
fit_resid_site_sex_species_add <- residual_tests$fit_resid_site_sex_species_add
fit_resid_full <- residual_tests$fit_resid_full


summary(fit_resid_full)
summary(fit_resid_species)

save_output(fit_resid_site, "site_resid", "csv")
save_output(fit_resid_sex, "sex_resid", "csv")
save_output(fit_resid_species, "species_resid", "csv")
save_output(fit_resid_site_sex_species_add, "site_sex_species_add", "csv")
save_output(fit_resid_site_species, "site_species_resid", "csv")
save_output(fit_resid_sex_species, "sex_species_resid", "csv")
save_output(fit_resid_full, "full_resid", "csv")



#### Pairwise Analyses ####

# site x sex (interaction groups)
pw_site_sex <- gm_step11_9_pairwise_analysis(
  fit_resid_site_sex, spec_meta, c("site", "sex"))

summary(pw_site_sex$pairwise_test)



# species
pw_species <- gm_step11_9_pairwise_analysis(
  fit_resid_species, spec_meta, "species")

summary(pw_species$pairwise_test)

save_output()

#### Repeat steps 4–10 using size-corrected shapes ####

coords_tbl_resid <- gm_step4_tidy_coords(shape_size_adjusted)

mean_shape_results_resid <- gm_step5_mean_shape_plot(
  coords_tbl_resid,
  outline_edges,
  title = "Mean shape (size-corrected, red) with all aligned specimens"
)
mean_shape_tbl_resid <- mean_shape_results_resid$mean_shape_tbl
outline_mean_tbl_resid <- mean_shape_results_resid$outline_mean_tbl
mean_shape_plot_resid <- mean_shape_results_resid$plot
mean_shape_plot_resid

mean_shape_results_resid_by_group <- lapply(names(mean_shape_group_specs), function(group_name) {
  gm_step6_mean_shape_by_group(
    coords_tbl_resid,
    group = mean_shape_group_specs[[group_name]],
    outline_edges = outline_edges,
    facet_by = if (identical(group_name, "sex_species")) "species" else NULL,
    color_by = if (identical(group_name, "sex_species")) "sex" else NULL
  )
})
names(mean_shape_results_resid_by_group) <- names(mean_shape_group_specs)

mean_shape_results_resid_by_group_unfaceted <- lapply(names(mean_shape_group_specs), function(group_name) {
  gm_step6_mean_shape_by_group_unfaceted(
    coords_tbl_resid,
    group = mean_shape_group_specs[[group_name]],
    outline_edges = outline_edges,
    linewidth = 1,
    linealpha = 0.5
  )
})
names(mean_shape_results_resid_by_group_unfaceted) <- names(mean_shape_group_specs)

purrr::walk(names(mean_shape_group_specs), function(group_name) {
  save_output(
    mean_shape_results_resid_by_group[[group_name]]$plot,
    paste0("mean_shape_", group_name),
    "png", width = 4800, height = 2000
  )
  save_output(
    mean_shape_results_resid_by_group_unfaceted[[group_name]]$plot,
    paste0("mean_shape_", group_name, "_overlay"),
    "png", width = 4800, height = 1500
  )
})

pca_results_resid <- gm_step7_pca(
  shape_size_adjusted,
  gm_parse_specimen,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid <- pca_results_resid$pca
scores_tbl_resid <- pca_results_resid$scores_tbl
plot_pca_resid <- pca_results_resid$plot_pca
plot_pca_resid_34 <- pca_results_resid$plot_pca_34

shape_pc_plots_resid <- gm_step8_pc_end_shapes(
  pca = pca_resid,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid <- gm_step9_corner_shapes(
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

save_output(plot_pca_resid, "pca_site", "png", width = 3500, height = 3000)
save_output(pca_layouts_resid$full_layout, "pca_full_site", "png", width = 5000, height = 3000)
#PCA with sex

pca_results_resid_sex <- gm_step7_pca_sex(
  shape_size_adjusted,
  gm_parse_specimen,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid_sex <- pca_results_resid_sex$pca
scores_tbl_resid_sex <- pca_results_resid_sex$scores_tbl
plot_pca_resid_sex <- pca_results_resid_sex$plot_pca
plot_pca_resid_34_sex <- pca_results_resid_sex$plot_pca_34

shape_pc_plots_resid_sex <- gm_step8_pc_end_shapes(
  pca = pca_resid_sex,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid_sex <- gm_step9_corner_shapes(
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

save_output(plot_pca_resid_sex, "pca_big_sex", "png", width = 3500, height = 3000)
save_output(pca_layouts_resid_sex$full_layout, "pca_full_sex", "png", width = 5000, height = 3000)

#### PCA with site and sex ####

pca_results_resid_sex_site <- gm_step7_pca_sex_site(
  shape_size_adjusted,
  gm_parse_specimen,
  title = "PCA of size corrected fish shape (PC1 vs PC2)"
)
pca_resid_sex_site <- pca_results_resid_sex_site$pca
scores_tbl_resid_sex_site <- pca_results_resid_sex_site$scores_tbl
plot_pca_resid_sex_site <- pca_results_resid_sex_site$plot_pca
plot_pca_resid_34_sex_site <- pca_results_resid_sex_site$plot_pca_34

shape_pc_plots_resid_sex_site <- gm_step8_pc_end_shapes(
  pca = pca_resid_sex_site,
  outline_edges = outline_edges,
  mean_shape_tbl = mean_shape_tbl_resid,
  outline_mean_tbl = outline_mean_tbl_resid
)

consensus_resid <- geomorph::mshape(shape_size_adjusted)

shape_corner_plots_resid_sex_site <- gm_step9_corner_shapes(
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

save_output(plot_pca_resid_sex_site, "pca_big_sex_site", "png", width = 3500, height = 3000)
save_output(pca_layouts_resid_sex_site$full_layout, "pca_full_sex_site", "png", width = 5000, height = 3000)
save_output(pca_layouts_resid_sex_site$shapes_only, "pca_full_sex_site_shapes", "png", width = 5000, height = 3000)

#### PCA with species and species interactions ####

pca_species_group_specs <- list(
  species_sex = c("species", "sex"),
  species_site = c("species", "site"),
  site_sex = c("site", "sex")
)

pca_results_resid_species <- lapply(names(pca_species_group_specs), function(group_name) {
  gm_step7_pca_species(
    shape_size_adjusted,
    spec_meta,
    group_vars = pca_species_group_specs[[group_name]],
    title = paste("PCA of size-corrected shape by", gsub("_", " and ", group_name))
  )
})
names(pca_results_resid_species) <- names(pca_species_group_specs)

for (group_name in names(pca_results_resid_species)) {
  pca_result <- pca_results_resid_species[[group_name]]
  group_suffix <- paste0("_", group_name)

  shape_pc_plots <- gm_step8_pc_end_shapes(
    pca = pca_result$pca,
    outline_edges = outline_edges,
    mean_shape_tbl = mean_shape_tbl_resid,
    outline_mean_tbl = outline_mean_tbl_resid
  )

  shape_corner_plots <- gm_step9_corner_shapes(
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
  pca_results_resid_species[[group_name]]$layout <- pca_layout

  save_output(
    pca_result$plot_pca,
    paste0("pca_big", group_suffix),
    "png", width = 3500, height = 3000
  )
  save_output(
    pca_layout$full_layout,
    paste0("pca_full", group_suffix),
    "png", width = 5000, height = 3000
  )
  save_output(
    pca_result$plot_pca_34,
    paste0("pca_34", group_suffix),
    "png", width = 3500, height = 3000
  )
#   save_output(
#     pca_result$plot_pca_56,
#     paste0("pca_56", group_suffix),
#     "png", width = 3500, height = 3000
#   )
}

#### CVA with interactions ####

cva_species_group_specs <- list(
  species_sex = c("species", "sex"),
  species_site = c("species", "site"),
  site_sex = c("site", "sex")
)

cva_results_resid_species <- lapply(names(cva_species_group_specs), function(group_name) {
  gm_step12_cva_species(
    shape_size_adjusted,
    spec_meta,
    group_vars = cva_species_group_specs[[group_name]],
    title = paste("CVA of size-corrected shape by", gsub("_", " and ", group_name))
  )
})
names(cva_results_resid_species) <- names(cva_species_group_specs)

for (group_name in names(cva_results_resid_species)) {
  cva_result <- cva_results_resid_species[[group_name]]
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
  cva_results_resid_species[[group_name]]$layout <- cva_layout

  save_output(
    cva_result$plot,
    paste0("cva_big", group_suffix),
    "png", width = 3500, height = 3000
  )
  save_output(
    cva_layout$full_layout,
    paste0("cva_full", group_suffix),
    "png", width = 5000, height = 3000
  )
  # save_output(
  #   cva_layout$shapes_only,
  #   paste0("cva_shapes", group_suffix),
  #   "png", width = 5000, height = 3000
  # )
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
  file = path_coords
)

write_rds(
  Y,
  file = path_raw_coords
)

write_rds(
  gdf,
  file = path_gdf
)

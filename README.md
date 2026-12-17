# Crab geometric-morphometric analysis

This repository contains an R workflow for comparing external crab shape from
landmark coordinates. It is intended as a learning resource: the main script
shows the order of the analysis, while `scripts/gm_functions.R` contains helper
functions that keep repeated steps reusable.

## Repository map

- `data/tps-files/` — raw TPS landmark files for the geometric-morphometric analysis.
- `data/Crabs Undergrad Thesis Data - Bayawan City.csv` — specimen metadata source used during landmark processing.
- `data/trad_morphometrics.xlsx` — traditional linear measurements.
- `scripts/process_landmarks_gma.R` — main geometric-morphometric workflow.
- `scripts/gm_functions.R` — geometric-morphometric helper functions used by the main workflow.
- `scripts/trad_morphometrics_analysis.R` — traditional-morphometrics workflow.
- `scripts/measure_landmark_lengths.R` — extracts selected distances from processed coordinates.
- `scripts/measure_lengths_functions.R` — helper functions for landmark-distance calculation.
- `data_processed/` — saved coordinate arrays, metadata, model objects, and caches.
- `results/` — exported statistical tables as CSV files.
- `plots/` — exported geometric and traditional-morphometric figures.

## Scripts: purpose and order

Run the scripts from the `scripts/` directory, or open them in RStudio and let
their working-directory check run. Paths in these scripts are relative to
`scripts/`.

| Script | Purpose | Typical inputs | Main outputs |
|---|---|---|---|
| `process_landmarks_gma.R` | Reads TPS landmark files, runs GPA, tests allometry and group effects, and creates PCA, mean-shape, and CVA figures. | `data/tps-files/*.tps` | R objects in `data_processed/`, CSV tables in `results/`, and PNG plots in `plots/geometric_morphometrics/` |
| `gm_functions.R` | Contains reusable functions sourced by `process_landmarks_gma.R`, including specimen parsing, coordinate tidying, GPA summaries, PCA/CVA, allometry tests, and plot/export helpers. | Objects produced by the main workflow | Tables and `ggplot` objects returned to the main script |
| `trad_morphometrics_analysis.R` | Analyzes linear measurements with MANOVA, ANOVA/estimated marginal means, PCA, CVA, residual diagnostics, and species/sex comparisons. | `data/trad_morphometrics.xlsx` | CSV tables in `results/` and JPEG/PNG plots in `plots/traditional/` |
| `measure_landmark_lengths.R` | Measures user-selected Euclidean distances in the processed coordinate array. | `data_processed/coords_array.rds` and `specimen_metadata.rds` | `data_processed/random_landmark_distances.csv` |
| `measure_lengths_functions.R` | Provides the distance-calculation helpers called by `measure_landmark_lengths.R`. | Landmark-pair table and a GPA-aligned 3D coordinate array | A specimen-by-distance table |

The recommended order is:

1. Run `process_landmarks_gma.R`.
2. Run `trad_morphometrics_analysis.R` independently if traditional measurements are needed.
3. Run `measure_landmark_lengths.R` after the geometric-morphometric script has created `coords_array.rds` and `specimen_metadata.rds`.

## Run the analysis

You will need R and the packages listed near the top of
`scripts/process_landmarks_gma.R`: `geomorph`, `tidyverse`, `janitor`,
`patchwork`, `ggrepel`, `dplyr`, `sf`, and `Morpho`. The script uses `pacman`
to load (and, if needed, install) those packages. If `pacman` is not installed,
install it once in the R console with `install.packages("pacman")`.

Open `scripts/process_landmarks_gma.R` in RStudio and run it from top to
bottom. When opened in RStudio, the script attempts to set the working
directory to its own folder. Otherwise, set the working directory to
`scripts/` before running it: the script's input and output paths are relative
to that folder, and it sources `gm_functions.R` from there. Keep the
repository's folder structure intact. The first run may take a while because
the statistical tests use permutation iterations.

## What the analysis does

The script is organized into these stages:

1. **Load packages and inputs.** Finds every `.tps` file in
   `data/tps-files/`, reads the landmark coordinates, and combines specimens
   into one array. Specimen names are used to recover site, sex, and category.
2. **Prepare coordinates.** The current script keeps landmarks 1–58, estimates
   missing coordinates if any are present, then runs Generalized Procrustes
   Analysis (GPA) with `geomorph::gpagen()`. GPA aligns specimens so that
   translation, rotation, and scale do not dominate shape comparisons.
3. **Connect landmarks and tidy the data.** Creates an outline by connecting
   each landmark to the next (1–2, 2–3, ..., 57–58), then reshapes GPA
   coordinates into a table for plotting and grouping.
4. **Describe average shape.** Draws the overall mean shape and compares mean
   shapes by site and sex. These plots help visualize group differences; they
   do not test whether differences are statistically significant.
5. **Explore shape variation with PCA.** Principal component analysis (PCA)
   summarizes the main directions of shape variation. The script plots
   specimens by principal component scores and shows shapes at the ends and
   corners of the first two axes.
6. **Test and adjust for size (allometry).** Builds a `geomorph.data.frame`,
   tests how shape changes with log centroid size and whether that relationship
   differs by site or sex, plots the relationship, and predicts shapes at a
   reference size. These size-adjusted shapes are then used in subsequent
   comparisons.
7. **Compare size-adjusted shapes.** Runs Procrustes ANOVA models for site,
   sex, category, and selected interactions. Optional pairwise comparisons
   are present but commented out because they can take longer.
8. **Repeat visualizations and ordinations.** Repeats mean-shape and PCA plots
   with size-adjusted shapes; also runs Canonical Variate Analysis (CVA) for
   specified groups. PCA is exploratory; CVA uses the group labels to find
   axes that separate groups. A classification helper is also called for the
   site CVA.
9. **Save outputs.** Writes selected model objects as `.rds` files and uses
   `save_output()` to export plots and statistical tables.

The script's section numbers skip some numbers because it reflects an evolving
analysis. Follow the operations in the script rather than assuming every
numbered step is present.

## Traditional morphometrics analysis

This separate workflow analyzes the measurements in
`data/trad_morphometrics.xlsx`. It reads the `Morphometrics Tidy` sheet, applies
log10 transforms to the selected measurements, tests the Site-by-Sex effects
with a multivariate analysis of variance (MANOVA), and explores the data with
PCA and CVA. It also makes residual and multivariate-outlier diagnostic plots
and prints a descriptive summary in the R console.

The script uses `readxl`, `tidyverse`, `car`, `MASS`, `broom`, and `patchwork`.
Install any missing packages from the R console with
`install.packages("package_name")`. Open
`scripts/trad_morphometrics_analysis.R` in RStudio and run it from top to
bottom. It attempts to set the working directory to `scripts/` when opened in
RStudio; otherwise, set the working directory to `scripts/` first. The input
and output paths are relative to that folder, so keep the repository structure
intact.

### Experiment with the traditional measurements

Make a copy of the script before experimenting so you can compare your changes
with the original analysis.

- **Choose which traits to analyze.** Edit `trait_cols` near the top of the
  script. Its values must match the spreadsheet column names after the script
  removes the ` (cm)` suffix (for example, `FMSH`, `FW`, or `ICW`). The script
  creates `log_cols` from this vector, and PCA uses those columns. The MANOVA
  response list is written out explicitly in two `cbind(...)` expressions
  (the `lm_multi` fit and the `manova()` call), so update both lists when
  adding or removing traits. Keep at least two traits for the multivariate
  analyses.
- **Try excluding specimens.** A commented-out `filter()` line shows how to
  remove specimens marked `"para"` in `Notes`. Change or uncomment this filter
  to explore other subsets, and check that each selected trait has valid,
  positive measurements before the log10 transformation.
- **Change the terms being compared.** The MANOVA formula currently uses
  `Site * Sex`, which tests both main effects and their interaction. Replace
  `*` with `+` to test only additive effects. Make the same formula change in
  both the `lm_multi` fit and the `manova()` call so the diagnostics and test
  use the same terms. You can also change the factors in the formula if the
  spreadsheet contains other suitable grouping columns; make sure the columns
  are converted to factors in the data-preparation step.
- **Explore transformations and scaling.** The script adds `log_` columns
  with `log10()` before analysis. You can try analyzing raw measurements
  instead, but update the MANOVA, PCA, and CVA inputs consistently. PCA centers
  and scales each log-transformed trait with `prcomp(center = TRUE,
  scale. = TRUE)`; try `scale. = FALSE` to see how the results change when
  traits are not standardized.
- **Adjust plots.** Change the `level` value in `stat_ellipse()` to alter the
  ellipse level, or edit the color, shape, and point-size settings in the
  relevant `ggplot()` calls. `arrow_scale` changes the size of the trait
  loading arrows in the PCA biplot.

After running the script, the MANOVA table is written to
`results/trad_morph_results.csv`; the PCA score plot and biplot are written to
`plots/traditional/`. The script also builds diagnostic and CVA plots, but only
the two PCA plots are explicitly saved as files. Compare changed analyses with
the original, and interpret results in light of which measurements and
specimens you included.

## Understanding `results/`

The CSV tables contain the numerical products of the two analysis workflows.
The leading underscore on some geometric-morphometric filenames is produced
by the export helper and is not part of the statistical meaning.

### Geometric morphometrics

- `_fit_allom.csv` — Procrustes ANOVA for shape versus log centroid size.
  It reports whether size explains a significant proportion of shape
  variation. The `Pr(>F)` significance is permutation-based, and `Rsq`
  gives the proportion of explained Procrustes variation.
- `_fit_allom_group.csv` — allometry and group effects for the fitted
  full allometry model. Inspect `log(Csize)`, `sex`, and `site` terms and
  compare with the group-specific models printed in the R console.
- `_site_resid.csv`, `_sex_resid.csv`, `_species_resid.csv`, `_category_resid.csv`
  — shape differences among groups after size correction, tested one factor at
  a time. Significant terms indicate differences in residual shape, not
  differences in centroid size.
- `_site_sex_species_add.csv`, `_site_species_resid.csv`,
  `_sex_species_resid.csv`, `_full_resid.csv` — additive or interaction models
  for combinations of site, sex, and species. A `sex:species`, `site:species`,
  or other interaction term is evidence that shape differences between levels
  of one factor depend on the other factor.
- `_site_sex_category_add.csv` — additive sex/category model including their
  interaction.

For every geometric-morphometric table, `Df` is degrees of freedom, `SS` and
`MS` are sums and mean sums of squares, `Rsq` is explained variation, `F` is the
test statistic, `Z` is the effect-size statistic, and `Pr(>F)` is the
permutation p-value. `Signif` contains conventional significance symbols:
`***` below 0.001, `**` below 0.01, `*` below 0.05, and blank otherwise.

### Traditional morphometrics

- `trad_morph_results.csv` — Wilks' lambda MANOVA for `Site * Sex` across the
  six log10 traits.
- `trad_morph_species_manova.csv` — Wilks' lambda MANOVA for species differences.
- `trad_morph_species_sex_manova.csv` — Wilks' lambda MANOVA for species, sex,
  and their interaction.
- `trad_dimensions_anova.csv` — univariate `Site * Sex` ANOVA results for each
  linear trait.
- `trad_dimensions_species_anova.csv` — species ANOVA results for each trait.
- `trad_dimensions_species_sex_anova.csv` — species, sex, and interaction
  ANOVA results for each trait.
- `trad_dimensions_emmeans.csv` and the species variants — estimated marginal
  means and confidence limits for each factor combination. `.group` labels mark
  the compact-letter display; groups sharing a letter do not differ under the
  output model's multiple-comparison grouping.
- `trad_dimensions_vs_overall_mean.csv` — each site/sex estimated mean compared
  with the overall mean, including absolute and percentage differences and
  confidence limits.

In the MANOVA CSV files, `Wilks` is the test statistic, `approx F` is the
approximate F statistic, `num Df` and `den Df` are numerator and denominator
degrees of freedom, and `Pr(>F)` is the p-value. In ANOVA CSV files, the `sig`
column and p-value have the same practical interpretation: a small p-value
supports an effect of the listed factor or interaction.

## Understanding `plots/`

### `plots/geometric_morphometrics/allometry/`

- `_allometry_plot.png` — specimen regression scores against log centroid size
  for the overall allometry model.
- `_allometry_plot_site.png` — the same relationship with site groups separated
  or highlighted. Use this to judge whether group slopes and intercept patterns
  appear different; formal slope differences come from the allometry models,
  not the plot alone.

### `plots/geometric_morphometrics/mean-shapes/`

The `*_mean_shape_*` plots show consensus landmark outlines averaged within
the named grouping. Faceted plots compare groups side by side; `_overlay`
plots place the outlines together. Differences in outline position or curvature
visualize shape differences, while the fitted residual tables test whether
those differences are statistically supported.

### `plots/geometric_morphometrics/pca-cva/`

- `_pca_big_*.png` — PCA score plots for PC1–PC2, grouped by sex, site, species,
  or their interactions.
- `_pca_full_*.png` — PCA scores combined with shapes at PC extremes or corners,
  making the direction of shape change easier to interpret.
- `_pca_34_*.png` — PC3–PC4 score plots.
- `_pca_full_*_shapes.png` — shape-only panel for the corresponding PCA layout.
- `_cva_big_*.png` — CVA score plots for predefined combinations of species,
  site, and sex.
- `_cva_full_*.png` — CVA scores combined with shape-change panels.

PCA finds unsupervised axes of maximum shape variation: separation in a PCA
plot does not by itself prove a significant group effect. CVA is supervised
and maximizes separation among predefined groups, so apparent separation may
be stronger than the PCA evidence and should be evaluated with the ANOVA
tables and group sample sizes.

### `plots/traditional/`

- `trad_morph_pca.jpg` — PCA score plot for the log10 transformed traditional
  traits, scaled for equal contribution. Ellipses summarize 68% site-by-sex
  groups.
- `trad_morph_pca_biplot.jpg` — PCA scores plus trait-loading arrows. Arrows
  near each other indicate correlated loading directions; long arrows
  contribute more strongly to the displayed PCs.
- `trad_dimensions_*.png` — estimated trait means for site/sex/species
  models. `_with_raw` panels include raw measurements, `_no_raw` panels show
  model summaries only, and `_pct_diff_overall` shows percentage differences
  from the overall mean.
- `trad_dimensions_qc_*.png`, `trad_dimensions_species_qc_*.png`, and
  `trad_dimensions_species_sex_qc_*.png` — residual diagnostic panels for
  individual traits under the corresponding ANOVA models.

## Saved R objects

`data_processed/` contains the intermediate values used by later steps:

- `raw_coords_array.rds` — original landmark coordinates after reading/cleanup.
- `coords_array.rds` — size-corrected, processed coordinate array used by
  downstream plots and `measure_landmark_lengths.R`.
- `specimen_metadata.rds` — specimen, site, sex, species, and category metadata
  aligned with the coordinate array.
- `geomorph_data_frame.rds` — coordinates and factors formatted for
  `geomorph` statistical models.
- `pca_resid_results.rds` — saved PCA result for size-corrected shape.
- `cache/*.rds` — cached allometry and residual test objects. If inputs or
  permutation settings change, remove only the relevant cache file before
  rerunning that section.

## Helper functions: what they do

Most helpers return a **list** containing several related results. For example,
the mean-shape helpers return data tables and a `plot`; the PCA helper returns
the PCA model, score table, and plots. Access a result with `$`, as in
`mean_shape_results$plot`.

### Input, grouping, and mean shapes

- `gm_parse_specimen_external()` extracts site, sex, and category from specimen
  names. The current naming convention expects `BS` or `BY` after a colon for
  site and `F` or `M` for sex. If your IDs use another convention, update the
  patterns and labels in this function before analyzing them.
- `gm_outline_edges_external()` returns a set of landmark connections used as
  a default outline by some helpers.
- `gm_step4_tidy_coords_external()` reshapes the coordinate array into a
  landmark table and applies the specimen-name parser.
- `gm_step5_mean_shape_plot_external()` calculates and plots the overall mean
  shape.
- `gm_step6_mean_shape_by_group_external()` and
  `gm_step6_mean_shape_by_group_sex()` calculate and plot mean shapes by site
  and sex. The `_unfaceted` versions overlay groups in one plot and allow
  `linewidth` and `linealpha` adjustments. `gm_step6_mean_shape_pairwise_comparison()`
  makes separate overlay plots for each pair of groups.

### PCA and shape visualization

- `gm_step7_pca_external()` runs PCA and creates score plots; the `_sex` and
  `_sex_site` versions change the grouping shown in those plots.
- `gm_step7_pca_external_category()` supports one or more grouping variables,
  such as category or site plus category. It checks specimen metadata and
  returns PCA plots for PC1–PC2, PC3–PC4, and PC5–PC6 when those components
  exist.
- Other variants (`_head`, `_body`, `_mouth`, `_pop`, and `_pop_sex`) are
  available for analyses with the corresponding metadata fields; they are not
  used in the main workflow shown here.
- `gm_step8_pc_end_shapes_external()` draws shapes at the low and high ends of
  PC1 and PC2. `gm_step9_corner_shapes_external()` combines those directions
  to show four PC1/PC2 corner shapes. `gm_step10_arrange_pca_shapes()` arranges
  the plots around the PCA plot.
- `gm_make_shape_tbl_external()`, `gm_make_outline_tbl()`, and
  `gm_shape_plot_external()` are lower-level helpers for converting and
  drawing shapes.

### Size correction and statistical tests

- `gm_step11_1_geomorph_df_external()` aligns the metadata with the coordinate
  array and bundles coordinates, centroid size, site, sex, and category for
  `geomorph` models.
- `gm_step11_3_test_allometry()` tests the overall relationship between shape
  and log centroid size. `gm_step11_4_test_allometry_by_group_external()`
  tests whether the relationship differs by site and/or sex.
- `gm_step11_6_allometry_plot()` returns regression scores, a plotting table,
  and plots. `gm_step11_7_size_corrected_shapes()` predicts shapes at the
  average log centroid size by default; it also accepts a custom
  `reference_logCsize`.
- `gm_step11_8_test_residual_shapes_external()` runs the site, sex, category,
  and interaction Procrustes models on adjusted shapes.
- `gm_step11_9_pairwise_analysis_site_sex()`, `_site()`, and `_sex()` run
  optional pairwise comparisons. `gm_step11_9_procrustes_per_site()` tests the
  sex effect separately within each site.
- `gm_step11_2_*` and `gm_step11_5.*` helpers are for artifact-related or
  alternative allometry models; they are not part of the current main run.

### CVA and exporting

- `gm_step12_cva_site()`, `gm_step12_cva_category()`, and the `_pop` and
  `_pop_sex` variants run CVA and return scores and plots. The category
  version accepts one or multiple grouping variables.
- `gm_step12_1_cva_classify()` summarizes classification performance for a
  fitted CVA.
- `gm_step13_cva_end_shapes()`, `gm_step14_cva_corner_shapes()`, and
  `gm_step15_arrange_cva_shapes()` visualize and arrange shapes associated with
  CV axes.
- `save_output(object, filename, type, width, height, ...)` exports CSV tables
  or PNG plots. CSV files go to `results/`; PNG files go to the matching
  subfolder under `plots/geometric_morphometrics/`. For pairwise CSV
  output, `test.type` selects the comparison statistic and `p.adj` selects a
  multiple-testing correction method.

## Making common tweaks

Make changes in the **User defined variables** section of the main script or
pass arguments to a helper. Keep specimen order and metadata matched whenever
you change or filter the data.

### Change which specimens or landmarks are analyzed

- To use a different input folder, change the `path` in the `list.files()`
  call under **Get Data**.
- The line `Y <- Y[1:58, , ]` selects landmarks 1 through 58. Change this
  range only when it matches the landmark scheme in every TPS file.
- The current script defines `outline_edges` separately as sequential
  connections from 1 to 58. Edit this tibble if the landmark outline should
  connect in a different order. Passing `outline_edges` to the plotting
  helpers overrides their default outline.
- To exclude a specimen, filter the coordinate array and metadata together,
  before modeling. Do not remove specimens from only one of them.

### Change groupings or plot appearance

`site_colors` and `site_labels` near the top of the main script control the
site colors and displayed names in plots that use those settings. For a
different grouping, change the `group_vars` argument or the grouping list in
the PCA/CVA sections. For example:

```r
gm_step7_pca_external_category(
  shape_size_adjusted,
  spec_meta,
  group_vars = c("site", "category"),
  title = "PCA by site and category"
)
```

In the PCA and CVA helpers, set `show_labels = TRUE` to label each plotted
specimen with its specimen ID; the default, `FALSE`, leaves labels off. For
example, add `show_labels = TRUE` to a call such as
`gm_step7_pca_external_category(...)`. Common plot tweaks also include
`title`, `ellipse_level` (the confidence level used for plotted ellipses),
`linewidth`, and `linealpha`, where available. To change point size,
transparency, axis labels, or theme, edit the corresponding `geom_point()`,
`labs()`, or `theme_*()` call inside `gm_functions.R`.

### Change the statistical analysis

- `iter` controls the number of permutation iterations in allometry and
  residual-shape test helpers. The current default is 9,999. A smaller value
  can be useful for a quick test run; use an appropriately large value for
  final results.
- To use a different size reference, pass a value on the log-size scale:

  ```r
  shape_size_adjusted <- gm_step11_7_size_corrected_shapes(
    fit_allom_group$fit_allom_full,
    Y.gpa$coords,
    reference_logCsize = log(centroid_size_reference)
  )
  ```

- To change which effects are tested, edit the model formulas (the expressions
  following `coords ~`) inside the relevant helper. For example, `site * sex`
  includes both main effects and their interaction; `site + sex` includes only
  additive main effects. Consult your instructor before interpreting a changed
  model as equivalent to the original analysis.
- Pairwise analysis calls are commented out in the script. Uncomment the
  relevant call and its `save_output()` lines to run and export one.

### Update saved results and caches

`save_output()` takes a filename without the leading underscore or extension;
it creates the appropriate output subfolder when needed. For example,
`save_output(plot, "my_pca", "png", width = 1600, height = 1200)` saves a PNG.

The allometry and residual test sections read cached `.rds` results when those
files exist. If you change input data, model formulas, or permutation settings,
the cached results may no longer match the analysis. Remove or rename the
corresponding specific cache file in `data_processed/cache/` before rerunning
that section so it recalculates the model. The script writes fresh results to
the cache and output paths; keep a copy of any results you need to preserve.

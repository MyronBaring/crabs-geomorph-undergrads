# Crab geometric-morphometric analysis

This repository contains an R workflow for comparing external crab shape from
landmark coordinates. It is intended as a learning resource: the main script
shows the order of the analysis, while `scripts/gm_functions.R` contains helper
functions that keep repeated steps reusable.

## Repository map

- `data/tps-files/` — raw TPS landmark files used by the script.
- `data/` — other input data, including the specimen metadata CSV.
- `scripts/process_landmarks_external.R` — the end-to-end analysis.
- `scripts/gm_functions.R` — helper functions called by the analysis.
- `data_processed/` — saved R objects and model caches.
- `results/` — statistical results exported as CSV files.
- `plots/1-external-photo-morphometrics/` — plots exported as PNG files.

## Run the analysis

You will need R and the packages listed near the top of
`scripts/process_landmarks_external.R`: `geomorph`, `tidyverse`, `janitor`,
`patchwork`, `ggrepel`, `dplyr`, `sf`, and `Morpho`. The script uses `pacman`
to load (and, if needed, install) those packages. If `pacman` is not installed,
install it once in the R console with `install.packages("pacman")`.

Open `scripts/process_landmarks_external.R` in RStudio and run it from top to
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
  subfolder under `plots/1-external-photo-morphometrics/`. For pairwise CSV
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

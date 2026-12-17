# ==============================================================================
# landmark_lengths.R
#
# Computes linear (Euclidean) distances between user-specified pairs of
# landmarks, for a set of specimens that have already been superimposed
# via Generalized Procrustes Analysis (GPA) using geomorph::gpagen().
#
# Output: an n (specimens) x m (landmark-pair distances) numeric matrix.
#
# Dependencies: tidyverse, geomorph
# ==============================================================================

library(tidyverse)
library(geomorph)

# ------------------------------------------------------------------------
# 1. lm_distance()
#    Core function: Euclidean distance between TWO landmarks, for a
#    SINGLE specimen's coordinate matrix.
# ------------------------------------------------------------------------
#' Euclidean distance between two landmarks
#'
#' @param coords_matrix a p x k matrix (or data frame) of landmark
#'   coordinates for one specimen (p = landmarks, k = 2 or 3 dimensions)
#' @param lm1 integer. Row number (landmark ID) of the first landmark
#' @param lm2 integer. Row number (landmark ID) of the second landmark
#'
#' @return a single numeric value: the straight-line distance between
#'   landmark lm1 and landmark lm2
lm_distance <- function(coords_matrix, lm1, lm2) {
  
  stopifnot(is.matrix(coords_matrix) || is.data.frame(coords_matrix))
  
  p <- nrow(coords_matrix)
  if (any(c(lm1, lm2) < 1) || any(c(lm1, lm2) > p)) {
    stop("Landmark index out of range for this specimen's coordinate matrix.")
  }
  
  p1 <- as.numeric(coords_matrix[lm1, ])
  p2 <- as.numeric(coords_matrix[lm2, ])
  
  sqrt(sum((p1 - p2)^2))
}

# ------------------------------------------------------------------------
# 2. distance_across_specimens()
#    Applies lm_distance() to ONE landmark pair across ALL specimens
#    in a p x k x n GPA-aligned array.
# ------------------------------------------------------------------------
#' Compute one interlandmark distance for every specimen
#'
#' @param gpa_array a p x k x n array of Procrustes-aligned coordinates
#'   (e.g. the $coords element returned by geomorph::gpagen())
#' @param lm1 integer, landmark 1
#' @param lm2 integer, landmark 2
#'
#' @return a named numeric vector of length n (one distance per specimen),
#'   names taken from the array's specimen (3rd) dimension
distance_across_specimens <- function(gpa_array, lm1, lm2) {
  
  n <- dim(gpa_array)[3]
  specimen_names <- dimnames(gpa_array)[[3]]
  if (is.null(specimen_names)) specimen_names <- paste0("specimen_", seq_len(n))
  
  purrr::map_dbl(seq_len(n), function(i) {
    lm_distance(gpa_array[, , i], lm1, lm2)
  }) %>%
    rlang::set_names(specimen_names)
}

# ------------------------------------------------------------------------
# 3. get_landmark_lengths()
#    Main function: builds the specimen x distance MATRIX for any
#    number of landmark pairs in one call.
# ------------------------------------------------------------------------
#' Build a specimen-by-distance matrix for a set of landmark pairs
#'
#' @param gpa_object either (a) the list returned by geomorph::gpagen()
#'   (its $coords element is used), or (b) a raw p x k x n array of
#'   already Procrustes-aligned coordinates
#' @param landmark_pairs a two-column matrix/data.frame, OR a list of
#'   length-2 numeric vectors, giving the landmark pairs to measure.
#'   Each row / list element is one pair: (landmark 1, landmark 2)
#' @param pair_names optional character vector naming each distance
#'   column. Defaults to "LM<lm1>_LM<lm2>"
#'
#' @return an n x m numeric matrix. Rows = specimens (in the same order
#'   as the input GPA data), columns = requested interlandmark distances
get_landmark_lengths <- function(gpa_object, landmark_pairs, pair_names = NULL, spec_meta) {
  
  # --- Accept either a gpagen() output list or a raw 3D array ---------
  gpa_array <- if (is.list(gpa_object) && "coords" %in% names(gpa_object)) {
    gpa_object$coords
  } else {
    gpa_object
  }
  
  if (length(dim(gpa_array)) != 3) {
    stop("gpa_object must be a p x k x n array, or a gpagen() list containing $coords.")
  }
  
  # --- Standardize landmark_pairs into a two-column tibble -------------
  if (is.list(landmark_pairs) && !is.data.frame(landmark_pairs)) {
    landmark_pairs <- do.call(rbind, landmark_pairs)
  }
  
  pairs_df <- as.data.frame(landmark_pairs) %>%
    rlang::set_names(c("lm1", "lm2")) %>%
    tibble::as_tibble()
  
  if (is.null(pair_names)) {
    pair_names <- paste0("LM", pairs_df$lm1, "_LM", pairs_df$lm2)
  }
  if (length(pair_names) != nrow(pairs_df)) {
    stop("pair_names must have the same length as the number of landmark pairs.")
  }
  
  # --- geomorph wrangling step: use two.d.array() purely to get the ----
  # --- canonical specimen names/order straight from geomorph -----------
  flat_coords <- geomorph::two.d.array(gpa_array)
  specimen_order <- rownames(flat_coords)
  
  # --- Compute each pair's distances, one tibble column per pair -------
  dist_list <- purrr::pmap(
    list(pairs_df$lm1, pairs_df$lm2, pair_names),
    function(lm1, lm2, nm) {
      distance_across_specimens(gpa_array, lm1, lm2) %>%
        tibble::enframe(name = "specimen", value = nm)
    }
  )
  
  result_df <- purrr::reduce(dist_list, dplyr::full_join, by = "specimen")
  
  # --- Keep specimen order consistent with geomorph's own ordering -----
  if (!is.null(specimen_order)) {
    result_df <- result_df %>%
      dplyr::arrange(match(specimen, specimen_order))
  }
# browser()
  # --- Return as a base matrix, specimens as rownames -------------------
  obj_name <- deparse(substitute(gpa_object))
  
   if(grepl("xray", obj_name)){
    df<- result_df %>%
      mutate(
        specimen = str_trim(specimen),
        individual_id = str_sub(specimen, start = -8)
      ) %>%
      left_join(
        spec_meta,
        by = "individual_id"
      )
  } else {
    df<- result_df %>%
      left_join(
        spec_meta,
        by = "specimen"
      )
  }
  

# browser()
}


save_output <- 
  function(object, 
           filename,
           type,
           script_name,
           width,
           height,           
           test.type = NULL,
           p.adj = NULL
  ) {
    # Decide folder based on type and filename patterns
    if (type == "csv") {
      # Route to appropriate subdirectory based on filename patterns
      if (grepl("allometry", filename, ignore.case = TRUE)) {
        subdir <- "allometry"
      } else if (grepl("pairwise", filename, ignore.case = TRUE)) {
        subdir <- "pairwise-comparisons"
      } else {
        subdir <- "."
      }
      
      out_path <- file.path("../results/1-external-photo-morphometrics", subdir, 
                            paste0(script_name, "_", filename, ".csv"))
      dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
      
      # Handle pairwise (RRPP) objects
      if (inherits(object, "pairwise")) {
        object <- summary.pairwise(object, test.type = test.type)$summary.table %>%
          tibble::rownames_to_column("Comparison") %>%
          dplyr::mutate(`Pr > d` = p.adjust(`Pr > d`, method = p.adj)
          )
        
      } 
      if (inherits(object, "procD.lm") || inherits(object, "summary.procD.lm")) { 
        object <- summary(object)$table %>%
          as.data.frame() %>% 
          tibble::rownames_to_column("Term") 
      }
      
      if ("Pr(>F)" %in% colnames(object)) { 
        object <- object %>% 
          dplyr::mutate( Signif = dplyr::case_when( 
            is.na(`Pr(>F)`) ~ "", 
            `Pr(>F)` < 0.001 ~ "***", 
            `Pr(>F)` < 0.01 ~ "**", 
            `Pr(>F)` < 0.05 ~ "*", 
            TRUE ~ "" ) 
          ) 
      }
      
      if ("Pr > d" %in% colnames(object)) { 
        object <- object %>% 
          dplyr::mutate( Signif = dplyr::case_when( 
            is.na(`Pr > d`) ~ "", 
            `Pr > d` < 0.001 ~ "***", 
            `Pr > d` < 0.01 ~ "**", 
            `Pr > d` < 0.05 ~ "*", 
            TRUE ~ "" ),
            `adjustment method` = p.adj
          ) 
      }
      write.csv(object, out_path, row.names = FALSE)
      
    } else if (type == "png") {
      # Route to appropriate subdirectory based on filename patterns
      if (grepl("pca|cva", filename, ignore.case = TRUE)) {
        subdir <- "pca-cva"
      } else if (grepl("mean_shape", filename, ignore.case = TRUE)) {
        subdir <- "mean-shapes"
      } else if (grepl("allometry", filename, ignore.case = TRUE)) {
        subdir <- "allometry"
      } else if (grepl("envfit", filename, ignore.case = TRUE)) {
        subdir <- "envfit"
      } else if (grepl("pairwise", filename, ignore.case = TRUE)) {
        subdir <- "pairwise"
      } else {
        subdir <- "."
      }
      
      out_path <- file.path("../plots/1-external-photo-morphometrics", subdir, 
                            paste0(script_name, "_", filename, ".png"))
      dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
      
      ggsave(filename = out_path,
             plot = object,
             width = width,
             height = height,
             units = "px",
             dpi = 400,
             bg = "white"
      )
      
    } else {
      stop("Unsupported type. Use 'csv' or 'png'.")
    }
  }
# ==============================================================================
# Example usage (uses geomorph's built-in "plethodon" salamander dataset)
# ==============================================================================
# library(geomorph)
# data(plethodon)
# Y.gpa <- gpagen(plethodon$land)          # GPA-align the raw landmarks
#
# # Specify landmark pairs as a two-column matrix: col 1 = lm1, col 2 = lm2
# pairs_to_measure <- matrix(
#   c(1, 5,
#     2, 8,
#     3, 10),
#   ncol = 2, byrow = TRUE
# )
#
# lengths_matrix <- get_landmark_lengths(
#   gpa_object     = Y.gpa,                 # or Y.gpa$coords
#   landmark_pairs = pairs_to_measure,
#   pair_names     = c("dist_1_5", "dist_2_8", "dist_3_10")
# )
#
# lengths_matrix
# #>             dist_1_5  dist_2_8  dist_3_10
# #> specimen_1  0.0431    0.0219    0.0587
# #> specimen_2  0.0455    0.0202    0.0561
# #> ...


scale_xray_by_year <- function(arr,
                               scale_24 = x_ray_scale_2024,
                               scale_25 = x_ray_scale_2025,
                               default_year = 2025L,   # e.g. 2025L for ambiguous names
                               verify = TRUE) {
  
  stopifnot(length(dim(arr)) == 3L, !is.null(dimnames(arr)[[3]]))
  
  dim_names <- dimnames(arr)[[3]]
  site_year <- sub("_.*$", "", dim_names)
  
  # infer year from the suffix if present, else fall back to default_year
  yr <- ifelse(grepl("24$", site_year), 2024L,
               ifelse(grepl("25$", site_year), 2025L,
                      ifelse(!is.na(default_year),   default_year, NA_integer_)))
  
  if (anyNA(yr)) {
    bad <- unique(site_year[is.na(yr)])
    stop("No year suffix and no default_year for: ", paste(bad, collapse = ", "))
  }
  
  scales <- ifelse(yr == 2024L, scale_24, scale_25)
  
  out <- sweep(arr, 3, scales, "*")
  
  if (verify) {
    message("Scaled ", dim(arr)[3], " slices:")
    print(table(site_year, yr = yr, scale = round(scales, 6)))
  }
  out
}
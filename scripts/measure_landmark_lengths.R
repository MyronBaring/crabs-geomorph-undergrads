#### User-defined variables ####
# Landmark indices are one-based; each row defines one measured distance.
landmarks_to_measure <- tibble::tibble(
  from = c(29L, 29L, 29L, 29L, 33L, 33L, 33L, 38L, 38L, 45L),
  to   = c(33L, 38L, 45L, 57L, 38L, 45L, 57L, 45L, 57L, 57L)
)

#NOTE: Use the two and from table above to select which landmarks are to be measured

#### Read processed coordinates and measure selected landmark distances ####

repo_root <- if (file.exists(file.path("scripts", "measure_lengths_functions.R"))) {
  "."
} else if (file.exists("measure_lengths_functions.R")) {
  ".."
} else {
  stop("Run this script from the repository root or the scripts directory.")
}

source(file.path(repo_root, "scripts", "measure_lengths_functions.R"))

coords_path <- file.path(repo_root, "data_processed", "coords_array.rds")
metadata_path <- file.path(repo_root, "data_processed", "specimen_metadata.rds")
output_csv <- file.path(repo_root, "data_processed", "measured_landmark_distances.csv")

if (!file.exists(coords_path)) {
  stop("Processed coordinate array not found: ", coords_path)
}
if (!file.exists(metadata_path)) {
  stop("Specimen metadata not found: ", metadata_path)
}

coords_array <- readRDS(coords_path)
spec_meta <- readRDS(metadata_path)
if (!is.array(coords_array) || length(dim(coords_array)) != 3L) {
  stop("coords_array.rds must contain a 3D landmark coordinate array.")
}
specimen_names <- dimnames(coords_array)[[3]]
if (is.null(specimen_names) || anyDuplicated(specimen_names)) {
  stop("coords_array.rds must have unique specimen names.")
}
if (!all(c("specimen", "site", "sex", "species") %in% names(spec_meta)) ||
    anyDuplicated(as.character(spec_meta$specimen))) {
  stop("specimen_metadata.rds must have unique 'specimen' rows and 'site', 'sex', and 'species' columns.")
}
spec_meta <- spec_meta %>%
  dplyr::mutate(specimen = as.character(specimen)) %>%
  dplyr::slice(match(specimen_names, specimen))
if (anyNA(spec_meta$specimen) || anyNA(spec_meta$species)) {
  stop("Some coords_array specimens are missing specimen or species metadata.")
}

if (!inherits(landmarks_to_measure, "tbl_df") ||
    !identical(names(landmarks_to_measure), c("from", "to")) ||
    nrow(landmarks_to_measure) == 0L) {
  stop("landmarks_to_measure must be a non-empty tibble with columns 'from' and 'to'.")
}

from <- landmarks_to_measure$from
to <- landmarks_to_measure$to
all_landmark_indices <- c(from, to)
if (!is.numeric(from) ||
    !is.numeric(to) ||
    anyNA(all_landmark_indices) ||
    any(!is.finite(all_landmark_indices)) ||
    any(all_landmark_indices != as.integer(all_landmark_indices)) ||
    any(all_landmark_indices < 1L | all_landmark_indices > dim(coords_array)[1]) ||
    any(from == to)) {
  stop("Each 'from' and 'to' value must be a valid, distinct landmark index.")
}
pair_keys <- paste(pmin(from, to), pmax(from, to), sep = "_")
if (anyDuplicated(pair_keys)) {
  stop("landmarks_to_measure must not contain duplicate landmark pairs.")
}

landmark_pairs <- as.matrix(landmarks_to_measure)
pair_names <- sprintf("lm_%02d_to_lm_%02d", from, to)

landmark_distances <- get_landmark_lengths(
  gpa_object = coords_array,
  landmark_pairs = landmark_pairs,
  pair_names = pair_names,
  spec_meta = spec_meta
) %>%
  dplyr::select(specimen, site, sex, species, dplyr::all_of(pair_names))

if (nrow(landmark_distances) != dim(coords_array)[3]) {
  stop("Not all processed-coordinate specimens received a distance row.")
}

dir.create(dirname(output_csv), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(landmark_distances, output_csv)

message("Landmark pairs measured: ", paste(pair_names, collapse = ", "))
message("Wrote ", nrow(landmark_distances), " specimens and ",
        length(pair_names), " pairwise distances to ", output_csv)
message("Distances use the shape-size-adjusted coordinates in coords_array.rds; they are not physical lengths.")

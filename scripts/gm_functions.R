# Utility helpers and step-wise functions for vertebra landmark workflows.
# Steps correspond to process_landmarks_vertebra_2nd-to-last.R sections.
# Requires tidyverse, geomorph, and patchwork to be attached by the caller.


gm_parse_specimen <-
  function(data)
  {
    # browser()
   data_sparsed <- data %>%
      mutate(
        site = case_when(
          str_match(specimen, ":([A-Z]{2})")[,2] == "BS" ~ "bais",
          str_match(specimen, ":([A-Z]{2})")[,2] == "BY" ~ "bayawan"
        ),
        sex = case_when(
          str_extract(specimen, "(?<=:[A-Z]{2})[A-Z]") == "F" ~ "female",
          str_extract(specimen, "(?<=:[A-Z]{2})[A-Z]") == "M" ~ "male",
          TRUE ~ "unknown"
        ),
        species = str_extract(specimen, "(?<=:[A-Z]{3})[A-Z]"),
        species = case_when(
          species == "T" ~ "tranquebarica",
          species == "S" ~ "serrata",
          species == "O" ~ "olivacea",
          species == "U" ~ "unknown"
        )
          )

   
   data_sparsed
  }

gm_outline_edges <-
  function()
  {
    tribble(
      ~from, ~to,
      1, 23,
      23, 16,
      16, 2,
      2, 3,
      3, 4,
      4, 5,
      5, 6,
      6, 7,
      7, 8,
      8, 24,
      24, 25,
      25, 26,
      26, 17,
      17, 1,
      15, 18
    )
  }

gm_add_specimen_labels <-
  function(plot, show_labels)
  {
    if (show_labels) {
      plot +
        geom_text(
          aes(label = specimen),
          vjust = -0.5,
          size = 3,
          show.legend = FALSE
        )
    } else {
      plot
    }
  }

gm_category_settings <-
  function(variable, categories)
  {
    settings <- switch(
      variable,
      site = list(colors = "site_colors", labels = "site_labels"),
      sex = list(colors = "sex_colors", labels = "sex_labels"),
      species = list(colors = "species_colors", labels = "species_labels"),
      list(colors = NULL, labels = NULL)
    )
    categories <- unique(as.character(categories))

    colors <- if (!is.null(settings$colors) && exists(settings$colors, inherits = TRUE)) {
      get(settings$colors, inherits = TRUE)
    } else {
      NULL
    }
    if (is.null(colors)) {
      colors <- stats::setNames(scales::hue_pal()(length(categories)), categories)
    } else {
      missing_colors <- setdiff(categories, names(colors))
      if (length(missing_colors) > 0L) {
        colors <- c(
          colors,
          stats::setNames(scales::hue_pal()(length(missing_colors)), missing_colors)
        )
      }
      colors <- colors[categories]
    }

    labels <- if (!is.null(settings$labels) && exists(settings$labels, inherits = TRUE)) {
      get(settings$labels, inherits = TRUE)
    } else {
      NULL
    }
    missing_labels <- setdiff(categories, names(labels))
    if (length(missing_labels) > 0L) {
      labels <- c(labels, stats::setNames(stringr::str_to_title(missing_labels), missing_labels))
    }

    list(colors = colors, labels = labels[categories])
  }

gm_group_color_variable <-
  function(group_vars)
  {
    if ("site" %in% group_vars && "sex" %in% group_vars && !"species" %in% group_vars) {
      return("site")
    }
    if ("species" %in% group_vars) {
      return("species")
    }
    if ("site" %in% group_vars) {
      return("site")
    }
    group_vars[[1]]
  }

gm_group_display_label <-
  function(data, group_vars)
  {
    do.call(
      paste,
      c(
        lapply(group_vars, function(variable) {
          settings <- gm_category_settings(variable, data[[variable]])
          unname(settings$labels[as.character(data[[variable]])])
        }),
        sep = " × "
      )
    )
  }

gm_ordination_aesthetics <-
  function(group_vars)
  {
    group_vars <- as.character(group_vars)
    color_var <- gm_group_color_variable(group_vars)
    shape_var <- setdiff(group_vars, color_var)
    list(
      color_var = color_var,
      shape_var = if (length(shape_var) == 1L) shape_var else NULL
    )
  }

gm_shape_scale_values <-
  function(categories)
  {
    categories <- unique(as.character(categories))
    shapes <- c(16, 17, 15, 18, 3, 7, 8, 0)
    stats::setNames(rep(shapes, length.out = length(categories)), categories)
  }

# Step 4: Turn GPA coordinates into a tidy tibble

gm_step4_tidy_coords <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen
  )
  {
    coords_array %>%
      as.data.frame.table(responseName = "value") %>%
      as_tibble() %>%
      mutate(
        landmark = as.integer(Var1),
        axis     = if_else(Var2 == "X", "y", "x"),
        specimen = as.character(Var3)
      ) %>%
      parse_specimen_fn() %>%
      dplyr::select(
        landmark,
        axis,
        specimen,
        value,
        sex,
        species,
        site
      ) %>%
      # distinct() %>%
      # 
      # dplyr::summarise( n = dplyr::n(), .by = c(landmark, file_name, site, image_id, f_id, specimen, sex, axis) ) %>%
      # dplyr::filter(n > 1L)
      pivot_wider(
        names_from  = axis,
        values_from = value
      ) %>%
      mutate(y = -y)
  }
# Step 5: Mean shape + all specimens plot
gm_step5_mean_shape_plot <-
  function(
    coords_tbl,
    outline_edges = gm_outline_edges(),
    title = "Mean shape (red) with all aligned specimens"
  )
  {
    coords_tbl_rot <- coords_tbl %>%
      mutate(
        x_rot = -y,
        y_rot =  x
      )
    
    mean_shape_tbl <-
      coords_tbl_rot %>%
      group_by(landmark) %>%
      summarise(
        x = mean(x_rot, na.rm = TRUE),
        y = mean(y_rot, na.rm = TRUE),
        .groups = "drop"
      )
    
    outline_mean_tbl <-
      outline_edges %>%
      left_join(
        mean_shape_tbl,
        by = c("from" = "landmark")
      ) %>%
      rename(
        x_from = x,
        y_from = y
      ) %>%
      left_join(
        mean_shape_tbl,
        by = c("to" = "landmark")
      ) %>%
      rename(
        x_to = x,
        y_to = y
      )
    
    plot_mean_shape <- ggplot() +
      geom_point(
        data = coords_tbl_rot,
        aes(x = x_rot, y = y_rot),
        alpha = 0.15,
        size = 1
      ) +
      geom_segment(
        data = outline_mean_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to
        ),
        linewidth = 0.6,
        color = "red"
      ) +
      geom_point(
        data = mean_shape_tbl,
        aes(x = x, y = y),
        color = "red",
        size = 2
      ) +
      geom_text(
        data = mean_shape_tbl,
        aes(
          x = x,
          y = y,
          label = landmark,
          color = "red"
        ),
        vjust = -0.5,
        size = 3
      ) +
      coord_equal() +
      labs(
        x = "X (Procrustes)",
        y = "Y (Procrustes)",
        title = title
      ) +
      theme_minimal()#+
      # geom_text(
      #   data = coords_tbl_rot,
      #   aes(label = image_id,x = x_rot, y = y_rot),
      #   size = 2
      # )
    
    list(
      mean_shape_tbl = mean_shape_tbl,
      outline_mean_tbl = outline_mean_tbl,
      plot = plot_mean_shape
    )
  }

# Step 6: Mean shapes by one or more grouping variables

gm_step6_mean_shape_data <-
  function(
    coords_tbl,
    group,
    outline_edges = gm_outline_edges(),
    facet_by = NULL,
    color_by = NULL
  )
  {
    if (length(group) == 0L || !all(group %in% names(coords_tbl))) {
      stop("group must name one or more columns in coords_tbl")
    }
    facet_by <- facet_by %||% group
    color_by <- color_by %||% gm_group_color_variable(group)
    if (!all(facet_by %in% group)) {
      stop("facet_by must be selected from group")
    }
    if (length(color_by) != 1L || !color_by %in% group) {
      stop("color_by must name one column in group")
    }

    coords_tbl_rot <- coords_tbl %>%
      filter(if_all(all_of(group), ~ !is.na(.x))) %>%
      mutate(
        x_rot = -y,
        y_rot = x
      )

    if ("sex" %in% group) {
      coords_tbl_rot <- coords_tbl_rot %>%
        filter(sex != "unknown")
    }
    if (nrow(coords_tbl_rot) == 0L) {
      stop("No coordinates remain for the requested grouping variables")
    }

    coords_tbl_rot$.group <- do.call(
      paste,
      c(lapply(coords_tbl_rot[group], as.character), sep = " × ")
    )
    coords_tbl_rot$.group_label <- gm_group_display_label(coords_tbl_rot, group)
    coords_tbl_rot$.facet_label <- gm_group_display_label(coords_tbl_rot, facet_by)
    coords_tbl_rot$.color_value <- as.character(coords_tbl_rot[[color_by]])

    mean_shape_tbl <- coords_tbl_rot %>%
      group_by(
        across(all_of(group)),
        .group,
        .group_label,
        .facet_label,
        .color_value,
        landmark
      ) %>%
      summarise(
        x = mean(x_rot, na.rm = TRUE),
        y = mean(y_rot, na.rm = TRUE),
        .groups = "drop"
      )

    group_metadata <- coords_tbl_rot %>%
      distinct(
        .group,
        .facet_label,
        .color_value
      )
    color_settings <- gm_category_settings(
      color_by,
      group_metadata$.color_value
    )

    outline_mean_tbl <- outline_edges %>%
      tidyr::expand_grid(.group = unique(mean_shape_tbl$.group)) %>%
      left_join(
        mean_shape_tbl %>% dplyr::select(.group, landmark, x, y),
        by = c(".group", "from" = "landmark")
      ) %>%
      rename(x_from = x, y_from = y) %>%
      left_join(
        mean_shape_tbl %>% dplyr::select(.group, landmark, x, y),
        by = c(".group", "to" = "landmark")
      ) %>%
      rename(x_to = x, y_to = y) %>%
      left_join(group_metadata, by = ".group")

    list(
      coords_tbl = coords_tbl_rot,
      mean_shape_tbl = mean_shape_tbl,
      outline_mean_tbl = outline_mean_tbl,
      group_labels = color_settings$labels,
      group_colors = color_settings$colors,
      group_color_title = stringr::str_to_title(color_by)
    )
  }

gm_step6_mean_shape_by_group <-
  function(
    coords_tbl,
    group,
    outline_edges = gm_outline_edges(),
    facet_by = NULL,
    color_by = NULL
  )
  {
    results <- gm_step6_mean_shape_data(
      coords_tbl,
      group,
      outline_edges,
      facet_by = facet_by,
      color_by = color_by
    )
    group_label <- paste(group, collapse = " × ")

    plot <- ggplot() +
      geom_point(
        data = results$coords_tbl,
        aes(x = x_rot, y = y_rot, color = .color_value),
        alpha = 0.15,
        size = 1
      ) +
      geom_segment(
        data = results$outline_mean_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to,
          color = .color_value,
          group = .group
        ),
        linewidth = 0.6
      ) +
      geom_point(
        data = results$mean_shape_tbl,
        aes(x = x, y = y, color = .color_value),
        size = 1
      ) +
      geom_text(
        data = results$mean_shape_tbl,
        aes(x = x, y = y, label = landmark, color = .group),
        vjust = -0.5,
        size = 3
      ) +
      coord_equal() +
      facet_wrap(~.facet_label) +
      labs(
        x = "X (Procrustes)",
        y = "Y (Procrustes)",
        title = paste("Mean shapes by", group_label),
        color = group_label
      ) +
      scale_color_manual(
        values = results$group_colors,
        labels = results$group_labels,
        name = results$group_color_title
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_blank(),
        legend.position = "bottom"
      )

    list(
      mean_shape_tbl = results$mean_shape_tbl,
      outline_mean_tbl = results$outline_mean_tbl,
      plot = plot
    )
  }

gm_step6_mean_shape_by_group_unfaceted <-
  function(
    coords_tbl,
    group,
    outline_edges = gm_outline_edges(),
    linewidth = 1.5,
    linealpha = 0.5,
    color_by = NULL
  )
  {
    results <- gm_step6_mean_shape_data(
      coords_tbl,
      group,
      outline_edges,
      color_by = color_by
    )
    group_label <- paste(group, collapse = " × ")

    label_tbl <- results$mean_shape_tbl %>%
      group_by(landmark) %>%
      summarise(x = mean(x), y = mean(y), .groups = "drop")

    plot <- ggplot() +
      geom_segment(
        data = results$outline_mean_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to,
          color = .color_value,
          group = .group
        ),
        linewidth = linewidth,
        alpha = linealpha
      ) +
      geom_point(
        data = results$mean_shape_tbl,
        aes(x = x, y = y, color = .color_value),
        size = 2,
        alpha = 0.5
      ) +
      geom_text(
        data = label_tbl,
        aes(x = x, y = y, label = landmark),
        vjust = -1,
        size = 3
      ) +
      coord_equal() +
      labs(
        x = "X (Procrustes)",
        y = "Y (Procrustes)",
        title = paste("Overlay of mean shapes by", group_label),
        color = group_label
      ) +
      scale_color_manual(
        values = results$group_colors,
        labels = results$group_labels,
        name = results$group_color_title
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        legend.position = "bottom",
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        axis.title = element_text(size = 12)
      )

    list(
      mean_shape_tbl = results$mean_shape_tbl,
      outline_mean_tbl = results$outline_mean_tbl,
      plot = plot
    )
  }


gm_step6_mean_shape_pairwise_comparison <-
  function(
    coords_tbl,
    outline_edges = gm_outline_edges(),
    linewidth = 1,
    linealpha = 0.5
  ){
    group_colors <- c(
      "batangas" = "#F8766D",      
      "liminangcong" = "#A3A500",     
      "matnog" = "#00BF7D",     
      "plaridel" = "#00B0F6",      
      "zamboanga" = "#E76BF3"
    )
    
    coords_tbl_rot <- coords_tbl %>%
      mutate(
        x_rot = -y,
        y_rot =  x
      )
    
    mean_shape_tbl_site <-
      coords_tbl_rot %>%
      group_by(site, landmark) %>%
      summarise(
        x = mean(x_rot, na.rm = TRUE),
        y = mean(y_rot, na.rm = TRUE),
        .groups = "drop"
      )
    
    outline_mean_tbl_site <-
      outline_edges %>%
      tidyr::expand_grid(
        site = unique(coords_tbl_rot$site)
      ) %>%
      left_join(
        mean_shape_tbl_site,
        by = c(
          "site",
          "from" = "landmark"
        )
      ) %>%
      rename(
        x_from = x,
        y_from = y
      ) %>%
      left_join(
        mean_shape_tbl_site,
        by = c(
          "site",
          "to" = "landmark"
        )
      ) %>%
      rename(
        x_to = x,
        y_to = y
      )
    
    label_tbl <- mean_shape_tbl_site %>%
      group_by(landmark) %>%
      summarise(x = mean(x), y = mean(y)) %>%
      mutate(
        x = case_when(
          landmark == 9 ~ x - 0.002,
          landmark == 24 ~ x + 0.01,
          landmark == 26 ~ x + 0.01,
          TRUE ~ x
        ),
        y = case_when(
          landmark == 9 ~ y - 0.0035,
          landmark == 3 ~ y - 0.0046,
          landmark == 4 ~ y - 0.0038,
          TRUE ~ y
        )) 
  
  site_pairs <- combn(unique(coords_tbl_rot$site), 2, simplify = FALSE)
  plots <- list()
  
  for(pair in site_pairs) {
    site1 <- pair[1]
    site2 <- pair[2]
    
    overlay_tbl <- mean_shape_tbl_site %>%
      filter(site %in% c(site1, site2))
    
    overlay_outline_tbl <- outline_mean_tbl_site %>%
      filter(site %in% c(site1, site2))
    
    p <- ggplot() +
      geom_segment(
        data = overlay_outline_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to,
          color = site
          # group = interaction(site)
        ),
        linewidth = linewidth,
        alpha = linealpha
      ) +
      geom_point(
        data = overlay_tbl,
        aes(
          x = x,
          y = y,
          color = site
        ),
        size = 1
      ) +
      geom_text(
        data = label_tbl,
        aes(
          x = x,
          y = y,
          label = landmark
        ),
        vjust = -1.2,
        size = 3
      ) +
      coord_equal() +
      scale_color_manual(values = group_colors) +
      labs(
        x = "X (Procrustes)",
        y = "Y (Procrustes)",
        title = "Overlay of mean shapes by site"
      ) +
      theme_minimal() +
      labs(title = paste(site1, "vs", site2))
    
    
 plots[[paste(site1, site2, sep = "_vs_")]] <- p    
  }
    
return(plots)
  
  }
# Step 7: PCA with gm.prcomp + tidyverse

gm_step7_pca <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of fish shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array) # perform a PCA using geomorph specific function
    
    scores_tbl <-
      pca$x %>% #PC scores
      as.data.frame() %>% # turn matrix into a data frame
      rownames_to_column("specimen") %>% #turn the rownames into cols
      as_tibble() %>% #convert into a tibble
      parse_specimen_fn() %>% # attach relevant metadata
      rename_with(~ str_replace(.x, "^Comp", "PC")) #remname cols from Comp[num] into PC[num]
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = site
      ) +
      stat_ellipse(
        aes(color = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")"),
        color = "Site",
        title = title
         )+
      theme_minimal()   +
      scale_color_manual(values = site_colors, labels = site_labels) +
      theme(
        # plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        plot.title = element_blank(),
        legend.position = "bottom",
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15),
        axis.title = element_text(size = 17),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      )
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      scale_color_manual(values = site_colors, labels = site_labels)
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_sex <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of fish shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      filter(sex != "unknown") %>% #removes all specimens with unknown sex
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    sex_settings <- gm_category_settings("sex", scores_tbl$sex)
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = sex
      ) +
      stat_ellipse(
        aes(color = sex), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")"),
        color = "Sex"
      )+
      theme_minimal()  +
      scale_color_manual(
        values = sex_settings$colors,
        labels = sex_settings$labels
      ) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15)
      )
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      scale_color_manual(values = site_colors, labels = site_labels)
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_sex_site <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of vertebra shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      rename_with(~ str_replace(.x, "^Comp", "PC")) %>%
      mutate(sex_site = interaction(sex, site, drop = TRUE))%>%
      filter(sex != "unknown")
    sex_settings <- gm_category_settings("sex", scores_tbl$sex)
    sex_shapes <- gm_shape_scale_values(scores_tbl$sex)
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = site,
        shape = sex
      ) +
      stat_ellipse(
        aes(group = sex_site),
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")"),
        color = "Site"
      ) +
      facet_wrap(~site) +
      theme_minimal()  +
      scale_color_manual(values = site_colors, labels = site_labels) +
      scale_shape_manual(values = sex_shapes, labels = sex_settings$labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15)
      )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site,
        shape = sex
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal() +
      scale_color_manual(values = site_colors, labels = site_labels) +
      scale_shape_manual(values = sex_shapes, labels = sex_settings$labels)
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_head <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of fish shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = head_pos
      ) +
      stat_ellipse(
        aes(color = head_pos), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")")
      )+
      theme_minimal() 
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_body <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of fish shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = spec_position
      ) +
      stat_ellipse(
        aes(color = spec_position), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")")
      )+
      theme_minimal()
    # geom_text(
    #   aes(label = image_id)
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_mouth <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of fish shape (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = mouth
      ) +
      stat_ellipse(
        aes(color = mouth), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")")
      )+
      theme_minimal()  +
      scale_color_manual(values = site_colors, labels = site_labels) +
      scale_fill_manual(values = site_colors, labels = site_labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15)
      )
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_pop <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of Population Effects on Morphology (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      filter(!is.na(pop_assignment)) %>% #removes all specimens with unknown sex
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = pop_assignment
      ) +
      stat_ellipse(
        aes(color = pop_assignment), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")"),
        color = "Sex",
        title = title
      )+
      theme_minimal()  +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt"), size = 18),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15)
      )
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = site
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = "PC3",
        y = "PC4",
        title = "PCA of vertebra shape (PC3 vs PC4)"
      ) +
      theme_minimal()+
      stat_ellipse(
        aes(group = site), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34
    )
  }

gm_step7_pca_pop_sex <-
  function(
    coords_array,
    parse_specimen_fn = gm_parse_specimen,
    ellipse_level = 0.68,
    title = "PCA of Population and Sex Effects on Morphology (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    
    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      parse_specimen_fn() %>%
      filter(!is.na(pop_assignment)) %>% #removes all specimens with unknown sex
      rename_with(~ str_replace(.x, "^Comp", "PC"))
    
    plot_pca <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC1,
        y = PC2,
        color = pop_assignment,
        shapes = sex,
        fill = pop_assignment
      ) +
      stat_ellipse(
        aes(linetype = sex, color = pop_assignment), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      ) +
      geom_point(
        aes(shape = sex),
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC1 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[1], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC2 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[2], 
                                   accuracy = 0.1), 
                   ")"),
        color = "Population",
        fill = "Population",
        shape = "Sex",
        linetype = "Sex",
        title = title
      )+
      scale_shape_manual(values = sex_shapes) +
      scale_linetype_manual(values = sex_linetype) +
      theme_minimal()  +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt"), size = 18),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15)
      )
    # +
    #   geom_text(
    #     aes(label = image_id)
    #   )
    
    plot_pca_34 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC3,
        y = PC4,
        color = pop_assignment,
        shapes = sex,
        fill = pop_assignment
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC3 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[3], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC4 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[4], 
                                   accuracy = 0.1), 
                   ")")
      ) +
      scale_shape_manual(values = sex_shapes) +
      scale_linetype_manual(values = sex_linetype) +
      theme_minimal()+
      stat_ellipse(
        aes(linetype = sex, color = pop_assignment), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca_56 <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = PC5,
        y = PC6,
        color = pop_assignment,
        shapes = sex,
        fill = pop_assignment
      ) +
      geom_point(
        size = 2,
        alpha = 0.8
      ) +
      coord_equal() +
      labs(
        x = paste0("PC5 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[5], 
                                   accuracy = 0.1), 
                   ")"),
        y = paste0("PC6 (", 
                   scales::percent((pca$sdev^2 / sum(pca$sdev^2))[6], 
                                   accuracy = 0.1), 
                   ")")
      ) +
      scale_shape_manual(values = sex_shapes) +
      scale_linetype_manual(values = sex_linetype) +
      theme_minimal()+
      stat_ellipse(
        aes(linetype = sex, color = pop_assignment), #originally (group = era_site)
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7
      )
    
    plot_pca <- gm_add_specimen_labels(plot_pca, show_labels)
    plot_pca_34 <- gm_add_specimen_labels(plot_pca_34, show_labels)
    plot_pca_56 <- gm_add_specimen_labels(plot_pca_56, show_labels)

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = plot_pca,
      plot_pca_34 = plot_pca_34,
      plot_pca_56 = plot_pca_56
    )
  }

gm_step7_pca_species <-
  function(
    coords_array,
    spec_meta,
    group_vars = "species",
    ellipse_level = 0.68,
    title = "PCA by species (PC1 vs PC2)",
    show_labels = FALSE
  )
  {
    pca <- gm.prcomp(coords_array)
    specimen_order <- rownames(pca$x)
    aesthetics <- gm_ordination_aesthetics(group_vars)

    if (!all(c("specimen", group_vars) %in% names(spec_meta))) {
      stop("spec_meta must contain specimen and all requested grouping variables")
    }
    if (anyDuplicated(as.character(spec_meta$specimen))) {
      stop("spec_meta must contain only one row per specimen")
    }

    metadata_rows <- match(specimen_order, as.character(spec_meta$specimen))
    if (anyNA(metadata_rows)) {
      stop("Some PCA specimens are missing from spec_meta")
    }

    scores_tbl <-
      pca$x %>%
      as.data.frame() %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      rename_with(~ str_replace(.x, "^Comp", "PC")) %>%
      bind_cols(spec_meta[metadata_rows, group_vars, drop = FALSE]) %>%
      filter(if_all(all_of(group_vars), ~ !is.na(.x)))

    if (nrow(scores_tbl) == 0) {
      stop("No PCA specimens have complete grouping metadata")
    }
    scores_tbl$group <- do.call(
      interaction,
      c(as.list(scores_tbl[group_vars]), list(drop = TRUE, sep = ":"))
    )
    color_settings <- gm_category_settings(
      aesthetics$color_var,
      scores_tbl[[aesthetics$color_var]]
    )
    if (!is.null(aesthetics$shape_var)) {
      shape_settings <- gm_category_settings(
        aesthetics$shape_var,
        scores_tbl[[aesthetics$shape_var]]
      )
      shape_values <- gm_shape_scale_values(scores_tbl[[aesthetics$shape_var]])
    }

    make_pc_plot <- function(x_component, y_component, plot_title = NULL) {
      x_var <- paste0("PC", x_component)
      y_var <- paste0("PC", y_component)
      if (!all(c(x_var, y_var) %in% names(scores_tbl))) {
        return(NULL)
      }

      plot <- scores_tbl %>%
        ggplot() +
        aes(
          x = .data[[x_var]],
          y = .data[[y_var]],
          color = .data[[aesthetics$color_var]]
        ) +
        stat_ellipse(
          aes(group = group),
          type = "norm",
          level = ellipse_level,
          linewidth = 0.7
        ) +
        geom_point(
          if (!is.null(aesthetics$shape_var)) {
            aes(shape = .data[[aesthetics$shape_var]])
          },
          size = 2,
          alpha = 0.8
        ) +
        coord_equal() +
        labs(
          x = paste0(
            x_var, " (",
            scales::percent((pca$sdev^2 / sum(pca$sdev^2))[x_component], accuracy = 0.1),
            ")"
          ),
          y = paste0(
            y_var, " (",
            scales::percent((pca$sdev^2 / sum(pca$sdev^2))[y_component], accuracy = 0.1),
            ")"
          ),
          color = stringr::str_to_title(aesthetics$color_var),
          shape = if (!is.null(aesthetics$shape_var)) {
            stringr::str_to_title(aesthetics$shape_var)
          },
          title = plot_title
        ) +
        scale_color_manual(
          values = color_settings$colors,
          labels = color_settings$labels
        ) +
        theme_minimal()

      if (!is.null(aesthetics$shape_var)) {
        plot <- plot +
          scale_shape_manual(
            values = shape_values,
            labels = shape_settings$labels
          )
      }

      gm_add_specimen_labels(plot, show_labels)
    }

    list(
      pca = pca,
      scores_tbl = scores_tbl,
      plot_pca = make_pc_plot(1, 2, title),
      plot_pca_34 = make_pc_plot(3, 4, "PCA (PC3 vs PC4)"),
      plot_pca_56 = make_pc_plot(5, 6, "PCA (PC5 vs PC6)")
    )
  }

gm_make_shape_tbl <-
  function(shape_mat)
  {
    as.data.frame(shape_mat) %>%
      as_tibble(.name_repair = "minimal") %>%
      mutate(
        landmark = row_number(),
        x = X,
        y = Y
      ) %>%
      dplyr::select(landmark, x, y)
  }

gm_make_outline_tbl <-
  function(
    shape_tbl,
    outline_edges
  )
  {
    outline_edges %>%
      left_join(
        shape_tbl,
        by = c("from" = "landmark")
      ) %>%
      rename(
        x_from = x,
        y_from = y
      ) %>%
      left_join(
        shape_tbl,
        by = c("to" = "landmark")
      ) %>%
      rename(
        x_to = x,
        y_to = y
      )
  }


gm_shape_plot <-
  function(
    shape_mat,
    title = "",
    outline_edges,
    mean_shape_tbl,
    outline_mean_tbl
  )
  {
    shape_tbl <- gm_make_shape_tbl(shape_mat)
    outline_tbl <- gm_make_outline_tbl(shape_tbl, outline_edges)
    
    ggplot() +
      geom_segment(
        data = outline_mean_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to
        ),
        linewidth = 0.6,
        color = "grey70"
      ) +
      geom_point(
        data = mean_shape_tbl,
        aes(x = x, y = y),
        color = "grey60",
        size = 1.5
      ) +
      geom_segment(
        data = outline_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to
        )
      ) +
      geom_point(
        data = shape_tbl,
        aes(x = x, y = y),
        size = 2
      ) +
      coord_equal() +
      ggtitle(title) +
      theme_void()
  }

# Step 8: Make shapes at ends of PC axes

gm_step8_pc_end_shapes <-
  function(
    pca,
    outline_edges,
    mean_shape_tbl,
    outline_mean_tbl
  )
  {
    list(
      shape_pc1_min = gm_shape_plot(
        pca$shapes$shapes.comp1$min,
        "PC1 low",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_pc1_max = gm_shape_plot(
        pca$shapes$shapes.comp1$max,
        "PC1 high",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_pc2_min = gm_shape_plot(
        pca$shapes$shapes.comp2$min,
        "PC2 low",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_pc2_max = gm_shape_plot(
        pca$shapes$shapes.comp2$max,
        "PC2 high",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      )
    )
  }

# Step 9: Corner shapes in PC1–PC2 space
gm_step9_corner_shapes <-
  function(
    pca,
    consensus_mat,
    outline_edges,
    mean_shape_tbl,
    outline_mean_tbl
  )
  {
    d1_min <- pca$shapes$shapes.comp1$min - consensus_mat
    d1_max <- pca$shapes$shapes.comp1$max - consensus_mat
    d2_min <- pca$shapes$shapes.comp2$min - consensus_mat
    d2_max <- pca$shapes$shapes.comp2$max - consensus_mat
    
    shape_pc1min_pc2min <- consensus_mat + d1_min + d2_min
    shape_pc1min_pc2max <- consensus_mat + d1_min + d2_max
    shape_pc1max_pc2min <- consensus_mat + d1_max + d2_min
    shape_pc1max_pc2max <- consensus_mat + d1_max + d2_max
    
    list(
      shape_corner_ll = gm_shape_plot(
        shape_pc1min_pc2min,
        "PC1 low, PC2 low",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_corner_lu = gm_shape_plot(
        shape_pc1min_pc2max,
        "PC1 low, PC2 high",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_corner_rl = gm_shape_plot(
        shape_pc1max_pc2min,
        "PC1 high, PC2 low",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      ),
      shape_corner_ru = gm_shape_plot(
        shape_pc1max_pc2max,
        "PC1 high, PC2 high",
        outline_edges,
        mean_shape_tbl,
        outline_mean_tbl
      )
    )
  }
# Step 10: Arrange shapes around the PCA plot
gm_step10_arrange_pca_shapes <-
  function(
    plot_pca,
    shapes_pc,
    corner_shapes
  )
  {
    axis_layout <- (
      plot_spacer() | shapes_pc$shape_pc2_max | plot_spacer()
    ) /
      (
        shapes_pc$shape_pc1_min | plot_pca | shapes_pc$shape_pc1_max
      ) /
      (
        plot_spacer() | shapes_pc$shape_pc2_min | plot_spacer()
      )
    
    corner_layout <- (
      corner_shapes$shape_corner_lu | plot_spacer() | corner_shapes$shape_corner_ru
    ) /
      (
        plot_spacer() | plot_pca | plot_spacer()
      ) /
      (
        corner_shapes$shape_corner_ll | plot_spacer() | corner_shapes$shape_corner_rl
      ) +
      plot_layout(
        widths  = c(1, 1, 1),
        heights = c(1, 1, 1)
      )
  
    
    # design <- c( area(1, 1, 1, 1), # top-left corner 
    #              area(1, 2, 1, 3), # top axis (PC2 max) 
    #              area(1, 4, 1, 4), # top-right corner 
    #              area(2, 1, 3, 1), # left axis (PC1 min) 
    #              area(2, 2, 3, 3), # PCA spans rows 2–3, cols 2–3 
    #              area(2, 4, 3, 4), # right axis (PC1 max) 
    #              area(4, 1, 4, 1), # bottom-left corner
    #              area(4, 2, 4, 3), # bottom axis (PC2 min)
    #              area(4, 4, 4, 4) # bottom-right corner
    # )         
    # 
    # plot(design)
    # 
    # full_layout <- wrap_plots(
    #   corner_shapes$shape_corner_lu,
    #   shapes_pc$shape_pc2_max,
    #   corner_shapes$shape_corner_ru,
    #   shapes_pc$shape_pc1_min,
    #   plot_pca,
    #   shapes_pc$shape_pc1_max,
    #   corner_shapes$shape_corner_ll,
    #   shapes_pc$shape_pc2_min,
    #   corner_shapes$shape_corner_rl,
    #   design = design
    # )
    
    
    wrapped_lu <- wrap_elements(corner_shapes$shape_corner_lu) 
    wrapped_ru <- wrap_elements(corner_shapes$shape_corner_ru) 
    wrapped_ll <- wrap_elements(corner_shapes$shape_corner_ll) 
    wrapped_rl <- wrap_elements(corner_shapes$shape_corner_rl) 
    
    wrapped_pc2_max <- wrap_elements(shapes_pc$shape_pc2_max) 
    wrapped_pc2_min <- wrap_elements(shapes_pc$shape_pc2_min) 
    wrapped_pc1_min <- wrap_elements(shapes_pc$shape_pc1_min) + theme(plot.margin = margin(0, 20, 0, 20))
    wrapped_pc1_max <- wrap_elements(shapes_pc$shape_pc1_max) + theme(plot.margin = margin(0, 20, 0, 20))

    full_layout <- (
      wrapped_lu | wrapped_pc2_max | wrapped_ru
    ) /
      (
        wrapped_pc1_min | plot_pca | wrapped_pc1_max
      ) /
      (
        wrapped_ll | wrapped_pc2_min  | wrapped_rl
      ) +
      plot_layout(
        widths = c(0.5, 4, 0.5), # middle column bigger
        heights = c(1, 2.5, 1) # middle row bigger
        )
    
    shapes_only <- (
      wrapped_lu | wrapped_pc2_max | wrapped_ru
    ) /
      (
        wrapped_pc1_min | plot_spacer() | wrapped_pc1_max
      ) /
      (
        wrapped_ll | wrapped_pc2_min  | wrapped_rl
      ) +
      plot_layout(
        widths = c(0.5, 4, 0.5), # middle column bigger
        heights = c(1, 2.5, 1) # middle row bigger
      )
    
    
    list(
      axis_layout = axis_layout,
      corner_layout = corner_layout,
      full_layout = full_layout,
      shapes_only = shapes_only
    )
  }

# Step 11.1: Build a geomorph data frame

gm_step11_1_geomorph_df <-
  function(
    coords_array,
    Csize,
    coords_tbl
  )
  {
    specimen_order <- dimnames(coords_array)[[3]]
    if (is.null(specimen_order)) {
      stop("coords_array needs specimen names in dimnames(coords_array)[[3]]")
    }
    
    spec_meta_df <-
      coords_tbl %>%
      dplyr::select(specimen, site, sex, species) %>%
      distinct()

    if (anyDuplicated(spec_meta_df$specimen)) {
      stop("coords_tbl has conflicting metadata for one or more specimens")
    }

    missing_specimens <- setdiff(specimen_order, spec_meta_df$specimen)
    extra_specimens <- setdiff(spec_meta_df$specimen, specimen_order)
    if (length(missing_specimens) > 0 || length(extra_specimens) > 0) {
      stop(
        "coords_tbl specimens do not match coords_array; missing: ",
        paste(missing_specimens, collapse = ", "),
        "; extra: ",
        paste(extra_specimens, collapse = ", ")
      )
    }

    spec_meta_df <-
      spec_meta_df[match(specimen_order, spec_meta_df$specimen), , drop = FALSE]
    
    gdf <-
      geomorph.data.frame(
        coords  = coords_array,
        Csize   = Csize,
        site = as.factor(spec_meta_df$site),
        sex     = as.factor(spec_meta_df$sex),
        species = as.factor(spec_meta_df$species)
      )
    
    list(
      gdf = gdf,
      specimen_order = specimen_order,
      spec_meta = spec_meta_df
    )
  }

# 11.2. Test for effect of artefacts on shape

gm_step11_2_test_artefact <-
  function(
    gdf,
    iter = 9999
  )
  {
    procD.lm(
      coords ~ head_pos * mouth * spec_position,
      data  = gdf,
      iter  = iter,
      SS.type = 'III'
    )
  }

#create gdf from corrected shapes
gm_step11_2_artefact_corrected_shapes <- 
  function(
    fit_allom,
    coords_array
  ) {
    res_mat <- residuals(fit_allom)
    
    p <- dim(coords_array)[1]
    k <- dim(coords_array)[2]
    
    coef_mat <- fit_allom$coefficients
    
    if (is.null(fit_allom$fitted)) {
      stop("fit_allom$fitted is missing; cannot build size-adjusted shapes")
    }
    
    ref_shape_vec <- colMeans(fit_allom$fitted)
    
    adjusted_mat <-
      res_mat +
      matrix(
        ref_shape_vec,
        nrow = nrow(res_mat),
        ncol = ncol(res_mat),
        byrow = TRUE
      )
    
    adjusted_shapes <- arrayspecs(adjusted_mat, p = p, k = k)
    dimnames(adjusted_shapes) <- dimnames(coords_array)
    
    adjusted_shapes
  }

gm_step11_2_artefact_corrected_gdf <- 
  function(
    shape_resid,
    Csize,
    spec_meta) {
    
    specimen_order <- dimnames(shape_resid)[[3]]
    if (is.null(specimen_order)) {
      stop("shape_resid needs specimen names in dimnames(shape_resid)[[3]]")
    }
    
    spec_meta <- spec_meta %>%
      mutate(specimen = factor(specimen, levels = specimen_order)) %>%
      arrange(specimen)
    
    stopifnot(all(as.character(spec_meta$specimen) == specimen_order))
    
    gdf_resid <- geomorph.data.frame(
      Csize   = Csize,
      coords  = shape_resid,
      site = spec_meta$site,
      sex     = spec_meta$sex
    )
    
    list(
      gdf_resid = gdf_resid
    )
  }

# Step 11.3: Test for overall allometry
gm_step11_3_test_allometry <-
  function(
    gdf,
    iter = 9999
  )
  {
    procD.lm(
      coords ~ log(Csize),
      data  = gdf,
      iter  = iter,
      SS.type = 'III'
    )
  }

# Step 11.4: Does allometry differ by era or site?
gm_step11_4_test_allometry_by_group <-
  function(
    gdf,
    iter = 9999
  ) {
    fit_allom_site <-
      procD.lm(
        coords ~ log(Csize) * site,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
        
    fit_allom_sex <-
      procD.lm(
        coords ~ log(Csize) * sex,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
    
    fit_allom_species <-
      procD.lm(
        coords ~ log(Csize) * species,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
    
    fit_allom_sex_species <-
      procD.lm(
        coords ~ log(Csize) * sex * species,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )

    fit_allom_full <-
      procD.lm(
        coords ~ log(Csize) * sex * site * species,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
    
    
    
    list(
      fit_allom_sex = fit_allom_sex,
      fit_allom_site = fit_allom_site,
      fit_allom_full = fit_allom_full,
      fit_allom_species = fit_allom_species,
      fit_allom_sex_species = fit_allom_sex_species
    )
  }

gm_step11_5.1_test_shape_by_group_artefacts <- #how each artefact interacts with CSize individually
  function(
    gdf,
    iter = 9999
  ) {
    fit_allom_artefact <-
      procD.lm(
        coords ~ log(Csize) * (head_pos + mouth + spec_position),
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
  }

gm_step11_5.2_test_shape_by_group_artefacts <- 
  #how each artefact interacts with CSize collectively. 
  #NOTE: spec_position was not added as an interactive term since there was no
  #significant interaction between Csize:spec_position based on previous function
  function(
    gdf,
    iter = 9999
  ) {
    fit_allom_artefact_correction <- procD.lm(
        coords ~ log(Csize) * head_pos + log(Csize) * mouth + spec_position,
        data  = gdf,
        iter  = iter,
        SS.type = 'III'
      )
  }

gm_step11_5.3_exploratory_test_shape_by_group_artefacts <- 
  function(
    gdf,
    iter = 9999
  ) {
    
    fit_allom_artefact <- procD.lm(
      coords ~ log(Csize) * (head_pos + mouth + spec_position) + 
        log(Csize) * sex * site,
        data  = gdf,
        iter  = iter,
      SS.type = 'III'
    )
    # fit_allom_artefact <- procD.lm(
    #   coords ~ log(Csize) * sex * site +
    #     log(Csize) * head_pos +
    #     log(Csize) * mouth +
    #     spec_position,
    #   data  = gdf,
    #   iter  = iter
    # )
  }
# Step 11.6: Visualizing the allometric pattern
gm_step11_6_allometry_plot <- 
  function(
    fit_allom,
    gdf,
    title = "Allometry of fish shape by Site"
  ) {
    plot_obj <- plotAllometry(
      fit_allom,
      size   = gdf$Csize,
      logsz  = TRUE,
      method = "RegScore"
    )
    
    allom_df <- tibble(
      logCsize    = log(gdf$Csize),
      RegScore    = as.numeric(plot_obj$RegScore),
      site     = gdf$site,
      sex     = gdf$sex,
      species     = gdf$species
    )
    
    allom_plot <-
      ggplot(
        allom_df,
        aes(
          x = logCsize,
          y = RegScore
        )
      ) +
      geom_point(aes(color = site, x = logCsize, y = RegScore), alpha = 0.75, size = 2, inherit.aes = FALSE) +
      geom_smooth(aes(x = logCsize, y = RegScore), method = "lm", se = FALSE, inherit.aes = FALSE) +
      labs(
        x = "log(Centroid Size)",
        y = "Shape regression score",
        color = "Site",
        title = title
      ) +
      theme_minimal()+
      scale_color_manual(values = site_colors, labels = site_labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15),
        legend.position = "bottom",
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      )
    
    allom_plot_site <-
      ggplot(
        allom_df,
        aes(
          x = logCsize,
          y = RegScore
        )
      ) +
      geom_point(aes(color = site, x = logCsize, y = RegScore), alpha = 0.75, size = 2, inherit.aes = FALSE) +
      geom_smooth(aes(color = site, x = logCsize, y = RegScore), method = "lm", se = FALSE, inherit.aes = FALSE) +
      labs(
        x = "log(Centroid Size)",
        y = "Shape regression score",
        color = "Species",
        title = title
      ) +
      theme_minimal()+
      scale_color_manual(values = site_colors, labels = site_labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_blank(),
        legend.position = "bottom",
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      ) +
      facet_wrap(~site)
    
    allom_plot_species <-
      ggplot(
        allom_df,
        aes(
          x = logCsize,
          y = RegScore
        )
      ) +
      geom_point(aes(color = species, x = logCsize, y = RegScore), alpha = 0.75, size = 2, inherit.aes = FALSE) +
      geom_smooth(aes(color = species, x = logCsize, y = RegScore), method = "lm", se = FALSE, inherit.aes = FALSE) +
      labs(
        x = "log(Centroid Size)",
        y = "Shape regression score",
        color = "Site",
        title = title
      ) +
      theme_minimal()+
      scale_color_manual(values = species_colors, labels = species_labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_blank(),
        legend.position = "bottom",
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      ) +
      facet_wrap(~species)
    
    allom_plot_sex <-
      ggplot(
        allom_df,
        aes(
          x = logCsize,
          y = RegScore
        )
      ) +
      geom_point(aes(color = sex, x = logCsize, y = RegScore), alpha = 0.75, size = 2, inherit.aes = FALSE) +
      geom_smooth(aes(color = sex, x = logCsize, y = RegScore), method = "lm", se = FALSE, inherit.aes = FALSE) +
      labs(
        x = "log(Centroid Size)",
        y = "Shape regression score",
        color = "Site",
        title = title
      ) +
      theme_minimal()+
      scale_color_manual(values = sex_colors, labels = sex_labels) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        strip.text = element_blank(),
        legend.position = "bottom",
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      ) +
      facet_wrap(~sex)
    

    list(
      reg_scores = plot_obj$RegScore,
      allom_df = allom_df,
      plot = allom_plot,
      plot_site = allom_plot_site,
      plot_species = allom_plot_species,
      plot_sex = allom_plot_sex
    )
  }

# Step 11.7: size-corrected shape dataset
gm_step11_7_size_corrected_shapes <- function(
    coords_array,
    gdf,
    group_terms = c("species", "sex", "site"),
    alpha       = 0.05,
    iter        = 10000,
    mode        = c("auto", "correct", "none"),
    seed        = NULL
) {
  mode <- match.arg(mode)
  p <- dim(coords_array)[1]
  k <- dim(coords_array)[2]
  
  stopifnot(nrow(gdf$coords) == dim(coords_array)[3] ||
              length(gdf$Csize) == dim(coords_array)[3])
  
  # 1. Test within-group allometry (size entered last, sequential SS)
  if (!is.null(seed)) set.seed(seed)
  f_a <- stats::reformulate(c(group_terms, "log(Csize)"), response = "coords")
  fit_a <- procD.lm(f_a, data = gdf, iter = iter, SS.type = "I")
  allom_p <- anova(fit_a)$table["log(Csize)", "Pr(>F)"]
  
  # 2. Decide
  do_correct <- switch(
    mode,
    auto    = !is.na(allom_p) && allom_p < alpha,
    correct = TRUE,
    none    = FALSE
  )
  
  # 3. Correct only the size term, or leave data intact
  if (do_correct) {
    b       <- fit_a$coefficients["log(Csize)", ]
    ls      <- log(gdf$Csize)
    ref     <- mean(ls, na.rm = TRUE)
    adj_mat <- geomorph::two.d.array(coords_array) - outer(ls - ref, b)
    out     <- geomorph::arrayspecs(adj_mat, p = p, k = k)
    dimnames(out) <- dimnames(coords_array)
    attr(out, "reference_logCsize") <- ref
  } else {
    out <- coords_array
  }
  
  attr(out, "size_corrected") <- do_correct
  attr(out, "allometry_p")    <- allom_p
  attr(out, "allometry_test") <- fit_a
  message(sprintf("Allometry P = %.4f (alpha = %.2f, mode = %s): %s",
                  allom_p, alpha, mode,
                  if (do_correct) "size correction applied"
                  else "shapes left uncorrected"))
  out
}

# Step 11.8: Test site, sex, and species on size-corrected shapes
gm_step11_8_test_residual_shapes <-
  function(
    shape_resid,
    spec_meta,
    iter = 9999
  ) {
    specimen_order <- dimnames(shape_resid)[[3]]
    if (is.null(specimen_order)) {
      stop("shape_resid needs specimen names in dimnames(shape_resid)[[3]]")
    }
    
    spec_meta <- spec_meta %>%
      mutate(specimen = factor(specimen, levels = specimen_order)) %>%
      arrange(specimen)
  
    
    stopifnot(all(as.character(spec_meta$specimen) == specimen_order))
    
    gdf_resid <- geomorph.data.frame(
      coords  = shape_resid,
      site = spec_meta$site,
      sex     = spec_meta$sex,
      species = spec_meta$species
    )
    
    # Single-factor models
    fit_resid_site <- procD.lm(
      coords ~ site,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    fit_resid_sex <- procD.lm(
      coords ~ sex,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    fit_resid_species <- procD.lm(
      coords ~ species,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    
    # Two-factor interaction models
    fit_resid_site_sex <- procD.lm(
      coords ~ site * sex,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    fit_resid_site_species <- procD.lm(
      coords ~ site * species,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    fit_resid_sex_species <- procD.lm(
      coords ~ sex * species,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    # Three-factor additive model
    fit_resid_site_sex_species_add <- procD.lm(
      coords ~ site + sex + species,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    # Full factorial model
    fit_resid_full <- procD.lm(
      coords ~ site * sex * species,
      data = gdf_resid,
      iter = iter,
      SS.type = "III"
    )
    
    
    list(
      gdf_resid = gdf_resid,
      fit_resid_sex = fit_resid_sex,
      fit_resid_site = fit_resid_site,
      fit_resid_species = fit_resid_species,
      fit_resid_site_sex = fit_resid_site_sex,
      fit_resid_site_species = fit_resid_site_species,
      fit_resid_sex_species = fit_resid_sex_species,
      fit_resid_site_sex_species_add = fit_resid_site_sex_species_add,
      fit_resid_full = fit_resid_full
    )
  }

gm_step11_9_pairwise_analysis <- function(
    fit,
    spec_meta,
    group_vars,
    fit_null     = NULL,
    drop_na      = FALSE,
    specimen_col = NULL,   # e.g. "specimen"
    specimen_order = NULL  # e.g. specimen_order (order used when fitting)
) {
  stopifnot(all(group_vars %in% names(spec_meta)))
  
  meta <- spec_meta
  
  # Optional: drop specimens with missing group info (e.g. pop_assignment)
  if (drop_na) {
    meta <- meta[stats::complete.cases(meta[, group_vars, drop = FALSE]), , drop = FALSE]
  }
  
  # Optional: put specimens in the same order as the fitted model
  if (!is.null(specimen_col) && !is.null(specimen_order)) {
    meta <- meta[order(match(as.character(meta[[specimen_col]]), specimen_order)), , drop = FALSE]
    stopifnot(identical(as.character(meta[[specimen_col]]),
                        specimen_order[specimen_order %in% meta[[specimen_col]]]))
  }
  
  # Build grouping vector: one variable -> that column; several -> interaction
  groups <- if (length(group_vars) == 1) {
    factor(meta[[group_vars]])
  } else {
    interaction(meta[group_vars], drop = TRUE)
  }
  
  # Guard against misalignment between metadata and the fitted model
  n_fit <- nrow(fit$LM$Y)
  if (length(groups) != n_fit) {
    stop(sprintf("Group vector has %d specimens but the model has %d. Check NA filtering and specimen order.",
                 length(groups), n_fit))
  }
  
  pw <- if (is.null(fit_null)) {
    RRPP::pairwise(fit, groups = groups)
  } else {
    RRPP::pairwise(fit, fit.null = fit_null, groups = groups)
  }
  
  list(pairwise_test = pw, groups = groups, group_vars = group_vars)
}




gm_step12_cva_site <-
  function(
    shape_resid,
    spec_meta,
    group_var = c("site"),
    ellipse_level = 0.68,
    show_labels = FALSE
  )
  {
    group_var <- match.arg(group_var)
    
    specimen_order <- dimnames(shape_resid)[[3]]
    
    spec_meta <- spec_meta %>%
      mutate(
        specimen = factor(specimen, levels = specimen_order),
  #      sex = factor(sex),
        site = factor(site),
   #     site_sex = interaction(site, sex, drop = TRUE)
      ) %>%
      arrange(specimen)
    
    stopifnot(all(as.character(spec_meta$specimen) == specimen_order))
    
    groups <-
      dplyr::case_when(
  #      group_var == "sex"      ~ spec_meta$sex,
        group_var == "site"  ~ spec_meta$site,
  #      group_var == "site_sex" ~ spec_meta$site_sex
      ) %>%
      factor()
    
    cva_fit <- CVA(
      shape_resid,
      group = groups,
      rounds = 9999
    )
    
    cv_perc <- cva_fit$Var[, "% Variance"] / 100
    
    cva_vis <- cva_fit$CVvis
    
    scores_tbl <-
      as.data.frame(cva_fit$CVscores) %>%
      setNames(paste0("CV", seq_len(ncol(.)))) %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      bind_cols(
        spec_meta %>% dplyr::select(
        #  sex,
          site
        #  site_sex
        )
      )
    
    plot_cva <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = CV1,
        y = CV2,
        color = site,
#        shape = sex,
        fill  = site
      ) +
      stat_ellipse(
        aes(group = site),
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7,
        alpha = 0.5
      ) +
      geom_point(size = 2, alpha = 0.8) +
     # scale_color_manual(values = group_colors, labels = era_site_labels) +
    #  scale_fill_manual(values = group_colors, labels = era_site_labels) +
    #  scale_shape_manual(values = c("Contemporary" = 21, "Historical" = 24)) +
      labs(
        x = paste0("CV1 (", scales::percent(cv_perc[1], 0.1), ")"),
        y = paste0("CV2 (", scales::percent(cv_perc[2], 0.1), ")"),
        color = "Site",
        fill  = "Site",
        title = "CVA of size-corrected shapes"
      ) +
      coord_equal() +
      theme_minimal()+
      scale_color_manual(values = site_colors, labels = site_labels) +
      scale_fill_manual(values = site_colors, labels = site_labels) +
      theme(
        # plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt")),
        plot.title = element_blank(),
        legend.position = "bottom",
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      )
    
    plot_cva <- gm_add_specimen_labels(plot_cva, show_labels)

    list(
      cva = cva_fit,
      scores_tbl = scores_tbl,
      plot = plot_cva,
      cva_vis = cva_vis
    )
  }

gm_step12_cva_pop <-
  function(
    shape_resid,
    spec_meta,
    group_var = c("pop_assignment"),
    ellipse_level = 0.68,
    show_labels = FALSE
  )
  {
    group_var <- match.arg(group_var)
    
    specimen_order <- dimnames(shape_resid)[[3]]
    
    spec_meta <- spec_meta %>%
      mutate(
        specimen = factor(specimen, levels = specimen_order),
        #      sex = factor(sex),
        pop_assignment = factor(pop_assignment),
        #     site_sex = interaction(site, sex, drop = TRUE)
      ) %>%
      arrange(specimen) %>%
      filter(!is.na(pop_assignment))
    
    # browser()
    specimen_order <- dimnames(shape_resid)[[3]]
    specimen_order <- specimen_order[spec_meta$specimen]
    shape_resid <- shape_resid[ , , spec_meta$specimen]
    
    stopifnot(all(as.character(spec_meta$specimen) == specimen_order))
    
    groups <-
      dplyr::case_when(
        #      group_var == "sex"      ~ spec_meta$sex,
        group_var == "pop_assignment"  ~ spec_meta$pop_assignment
        #      group_var == "site_sex" ~ spec_meta$site_sex
      ) %>%
      factor()
    
    cva_fit <- CVA(
      shape_resid,
      group = groups,
      rounds = 9999
    )
    
    cv_perc <- cva_fit$Var[, "% Variance"] / 100
    
    cva_vis <- cva_fit$CVvis
    
    scores_tbl <-
      as.data.frame(cva_fit$CVscores) %>%
      setNames(paste0("CV", seq_len(ncol(.)))) %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      bind_cols(
        spec_meta %>% dplyr::select(
          #  sex,
          pop_assignment
          #  site_sex
        )
      )
    
    plot_cva <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = CV1,
        y = CV2,
        color = pop_assignment,
        #        shape = sex,
        fill  = pop_assignment
      ) +
      stat_ellipse(
        aes(group = pop_assignment),
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7,
        alpha = 0.5
      ) +
      geom_point(size = 2, alpha = 0.8) +
      # scale_color_manual(values = group_colors, labels = era_site_labels) +
      #  scale_fill_manual(values = group_colors, labels = era_site_labels) +
      #  scale_shape_manual(values = c("Contemporary" = 21, "Historical" = 24)) +
      labs(
        x = paste0("CV1 (", scales::percent(cv_perc[1], 0.1), ")"),
        y = paste0("CV2 (", scales::percent(cv_perc[2], 0.1), ")"),
        color = "Site",
        fill  = "Site",
        title = "CVA of size-corrected morphology"
      ) +
      coord_equal() +
      theme_minimal()+
      # scale_color_manual(values = site_colors, labels = site_labels) +
      # scale_fill_manual(values = site_colors, labels = site_labels) +
      theme(
         plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt"), size = 18),
        # plot.title = element_blank(),
        legend.position = "bottom",
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      )
    
    plot_cva <- gm_add_specimen_labels(plot_cva, show_labels)

    list(
      cva = cva_fit,
      scores_tbl = scores_tbl,
      plot = plot_cva,
      cva_vis = cva_vis
    )
  }

gm_step12_cva_pop_sex <-
  function(
    shape_resid,
    spec_meta,
    group_var = c("pop_sex"),
    ellipse_level = 0.68,
    title = NULL,
    show_labels = FALSE
  )
  {
    # browser()
    group_var <- match.arg(group_var)
    
    specimen_order <- dimnames(shape_resid)[[3]]
    
    spec_meta <- spec_meta %>%
      mutate(
        specimen = factor(specimen, levels = specimen_order),
             sex = factor(sex),
        pop_assignment = factor(pop_assignment),
        pop_sex = interaction(sex, pop_assignment)
        #     site_sex = interaction(site, sex, drop = TRUE)
      ) %>%
      arrange(specimen) %>%
      filter(!is.na(pop_assignment))
    
    # browser()
    specimen_order <- dimnames(shape_resid)[[3]]
    specimen_order <- specimen_order[spec_meta$specimen]
    shape_resid <- shape_resid[ , , spec_meta$specimen]
    
    stopifnot(all(as.character(spec_meta$specimen) == specimen_order))
    
    groups <-
      dplyr::case_when(
        #      group_var == "sex"      ~ spec_meta$sex,
        group_var == "pop_assignment"  ~ spec_meta$pop_assignment,
             group_var == "pop_sex" ~ spec_meta$pop_sex
      ) %>%
      factor()
    
    cva_fit <- CVA(
      shape_resid,
      group = groups,
      rounds = 9999
    )
    
    cv_perc <- cva_fit$Var[, "% Variance"] / 100
    
    cva_vis <- cva_fit$CVvis
    
    scores_tbl <-
      as.data.frame(cva_fit$CVscores) %>%
      setNames(paste0("CV", seq_len(ncol(.)))) %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      bind_cols(
        spec_meta %>% dplyr::select(
           sex,
          pop_assignment,
          pop_sex
          #  site_sex
        )
      )
    
    plot_cva <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = CV1,
        y = CV2,
        color = pop_assignment,
               shape = sex,
        fill  = pop_assignment
      ) +
      stat_ellipse(
        aes(linetype = sex),
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7,
        alpha = 0.5
      ) +
      geom_point(size = 2, alpha = 0.8) +
      # scale_color_manual(values = group_colors, labels = era_site_labels) +
      #  scale_fill_manual(values = group_colors, labels = era_site_labels) +
      labs(
        x = paste0("CV1 (", scales::percent(cv_perc[1], 0.1), ")"),
        y = paste0("CV2 (", scales::percent(cv_perc[2], 0.1), ")"),
        color = "Population",
        fill  = "Population",
        linetype = "Sex",
        shape = "Sex",
        title = title
      ) +
      coord_equal() +
      theme_minimal()+
      scale_shape_manual(values = sex_shapes) +
      scale_linetype_manual(values = sex_linetype)+
      theme(
         plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 20, unit = "pt"), size = 18),
        # plot.title = element_blank(),
        legend.position = "right",
        strip.text = element_text(margin = margin(b = 10, unit = "pt"), size = 15),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13)
      )
    
    plot_cva <- gm_add_specimen_labels(plot_cva, show_labels)

    
    list(
      cva = cva_fit,
      scores_tbl = scores_tbl,
      plot = plot_cva,
      cva_vis = cva_vis
    )
  }

gm_step12_cva_species <-
  function(
    shape_resid,
    spec_meta,
    group_vars = "species",
    ellipse_level = 0.68,
    title = "CVA by species",
    show_labels = FALSE
  )
  {
    specimen_order <- dimnames(shape_resid)[[3]]
    if (is.null(specimen_order)) {
      stop("shape_resid must have specimen names in its third dimension")
    }
    if (!all(c("specimen", group_vars) %in% names(spec_meta))) {
      stop("spec_meta must contain specimen and all requested grouping variables")
    }
    if (anyDuplicated(as.character(spec_meta$specimen))) {
      stop("spec_meta must contain only one row per specimen")
    }

    metadata_rows <- match(specimen_order, as.character(spec_meta$specimen))
    if (anyNA(metadata_rows)) {
      stop("Some shape specimens are missing from spec_meta")
    }

    metadata <- spec_meta[metadata_rows, , drop = FALSE]
    keep <- complete.cases(metadata[, group_vars, drop = FALSE])
    metadata <- metadata[keep, , drop = FALSE]
    shape_subset <- shape_resid[, , keep, drop = FALSE]
    groups <- do.call(
      interaction,
      c(as.list(metadata[group_vars]), list(drop = TRUE, sep = ":"))
    ) %>%
      factor()
    aesthetics <- gm_ordination_aesthetics(group_vars)

    if (nlevels(groups) < 2) {
      stop("CVA requires at least two complete grouping levels")
    }

    cva_fit <- CVA(
      shape_subset,
      group = groups,
      rounds = 9999
    )
    cv_perc <- cva_fit$Var[, "% Variance"] / 100

    scores_tbl <-
      as.data.frame(cva_fit$CVscores) %>%
      setNames(paste0("CV", seq_len(ncol(.)))) %>%
      rownames_to_column("specimen") %>%
      as_tibble() %>%
      bind_cols(metadata %>% dplyr::select(all_of(group_vars))) %>%
      mutate(group = groups)
    color_settings <- gm_category_settings(
      aesthetics$color_var,
      scores_tbl[[aesthetics$color_var]]
    )
    if (!is.null(aesthetics$shape_var)) {
      shape_settings <- gm_category_settings(
        aesthetics$shape_var,
        scores_tbl[[aesthetics$shape_var]]
      )
      shape_values <- gm_shape_scale_values(scores_tbl[[aesthetics$shape_var]])
    }

    plot_cva <-
      scores_tbl %>%
      ggplot() +
      aes(
        x = CV1,
        y = CV2,
        color = .data[[aesthetics$color_var]],
        fill = .data[[aesthetics$color_var]]
      ) +
      stat_ellipse(
        aes(group = group),
        type = "norm",
        level = ellipse_level,
        linewidth = 0.7,
        alpha = 0.5
      ) +
      geom_point(
        if (!is.null(aesthetics$shape_var)) {
          aes(shape = .data[[aesthetics$shape_var]])
        },
        size = 2,
        alpha = 0.8
      ) +
      labs(
        x = paste0("CV1 (", scales::percent(cv_perc[1], 0.1), ")"),
        y = paste0("CV2 (", scales::percent(cv_perc[2], 0.1), ")"),
        color = stringr::str_to_title(aesthetics$color_var),
        fill = stringr::str_to_title(aesthetics$color_var),
        shape = if (!is.null(aesthetics$shape_var)) {
          stringr::str_to_title(aesthetics$shape_var)
        },
        title = title
      ) +
      coord_equal() +
      scale_color_manual(
        values = color_settings$colors,
        labels = color_settings$labels
      ) +
      scale_fill_manual(
        values = color_settings$colors,
        labels = color_settings$labels
      ) +
      theme_minimal() +
      theme(legend.position = "bottom")

    if (!is.null(aesthetics$shape_var)) {
      plot_cva <- plot_cva +
        scale_shape_manual(
          values = shape_values,
          labels = shape_settings$labels
        )
    }

    plot_cva <- gm_add_specimen_labels(plot_cva, show_labels)

    list(
      cva = cva_fit,
      scores_tbl = scores_tbl,
      plot = plot_cva,
      cva_vis = cva_fit$CVvis,
      shape_resid = shape_subset
    )
  }

gm_step12_1_cva_classify <-
  function(
    cva_fit,
    shape_resid,
    spec_meta,
    dimnames_array
  )
  {
    # Get groups in specimen order
    groups <- tryCatch(
      {
        spec_meta %>%
          mutate(
            specimen = factor(specimen,
                              levels = dimnames_array
                              ),
            site = site
          ) %>%
          arrange(specimen) %>%
          pull(site)
      },
      error = function(e) {
        warning(paste("Error creating groups factor:", e$message))
        return(NULL)
      }
    )
    
    if (is.null(groups) || length(groups) == 0) {
      warning("Failed to create groups factor. Cannot perform classification.")
      return(list(
        overall_accuracy = NA,
        per_group_accuracy = NA,
        confusion_matrix = NA
      ))
    }
    
    # Sanity check: count specimens per group
    group_counts <- tibble(
      group = levels(groups),
      n_specimens = sapply(levels(groups), function(g) sum(groups == g))
    )
    
    cat("\n=== SPECIMENS IN ANALYSIS ===\n")
    cat("Total specimens:", length(groups), "\n\n")
    cat("=== SPECIMENS PER GROUP ===\n")
    print(group_counts)
    
    # Run classification
    classified <- tryCatch(
      {
        c <- classify(cva_fit, leave.one.out = TRUE)
        
        # classify() returns a list with $class field containing the classifications
        if (is.list(c) && !is.null(c$class)) {
          c <- c$class
        }
        
        c
      },
      error = function(e) {
        warning(paste("classify() failed:", e$message, ". Using manual classification."))
        return(NULL)
      }
    )
    
    # If classify() failed or returned wrong length, use manual classification
    if (is.null(classified) || length(classified) != length(groups)) {
      cv_scores <- as.matrix(cva_fit$CVscores)
      
      # Compute group means from CV scores for each group
      group_levels <- levels(groups)
      group_means <- matrix(0, nrow = length(group_levels), ncol = ncol(cv_scores))
      rownames(group_means) <- group_levels
      colnames(group_means) <- colnames(cv_scores)
      
      for (i in seq_along(group_levels)) {
        group_mask <- groups == group_levels[i]
        group_means[i, ] <- colMeans(cv_scores[group_mask, , drop = FALSE])
      }
      
      n_specimens <- as.numeric(nrow(cv_scores))
      n_groups <- as.numeric(nrow(group_means))
      
      if (!is.numeric(n_specimens) || !is.numeric(n_groups) || 
          is.na(n_specimens) || is.na(n_groups) ||
          n_specimens <= 0 || n_groups <= 0) {
        warning("Failed to extract valid dimensions from CVA results.")
        return(list(
          overall_accuracy = NA,
          per_group_accuracy = NA,
          confusion_matrix = NA
        ))
      }
      
      distances <- matrix(0, nrow = n_specimens, ncol = n_groups)
      
      for (i in 1:n_specimens) {
        for (j in 1:n_groups) {
          distances[i, j] <- sqrt(sum((cv_scores[i, ] - group_means[j, ]) ^ 2))
        }
      }
      
      classified <- factor(group_levels[apply(distances, 1, which.min)], levels = group_levels)
    }
    
    # Validate that classified is valid
    if (is.null(classified) || length(classified) == 0) {
      warning("Classification resulted in NULL or empty vector.")
      return(list(
        overall_accuracy = NA,
        per_group_accuracy = NA,
        confusion_matrix = NA
      ))
    }
    
    if (length(classified) != length(groups)) {
      warning(paste("Length mismatch: classified has", length(classified), "elements but groups has", length(groups), "elements."))
      return(list(
        overall_accuracy = NA,
        per_group_accuracy = NA,
        confusion_matrix = NA
      ))
    }
    
    # Calculate accuracy metrics
    overall_accuracy <- sum(classified == groups) / length(groups) * 100
    
    # Calculate per-group accuracy
    per_group_accuracy <- tryCatch(
      {
        result <- tapply(
          classified == groups,
          groups,
          function(x) sum(x) / length(x) * 100,
          simplify = TRUE
        )
        
        if (is.null(result)) {
          setNames(numeric(0), character(0))
        } else {
          result
        }
      },
      error = function(e) {
        warning(paste("Error calculating per-group accuracy:", e$message))
        setNames(numeric(0), character(0))
      }
    )
    
    # Create confusion matrix
    confusion_matrix <- tryCatch(
      table(Actual = groups, Predicted = classified),
      error = function(e) {
        warning(paste("Error creating confusion matrix:", e$message))
        matrix(NA_integer_)
      }
    )
    
    # Ensure confusion_matrix is always a valid matrix
    if (!is.matrix(confusion_matrix)) {
      confusion_matrix <- as.matrix(confusion_matrix)
    }
    
    list(
      overall_accuracy = overall_accuracy,
      per_group_accuracy = per_group_accuracy,
      confusion_matrix = confusion_matrix
    )
  }



# Step 13: Make shapes at ends of CVA axes
gm_make_shape_tbl <-
  function(shape_mat)
  {
    # Handle both named and unnamed columns
    as.data.frame(shape_mat) %>%
      as_tibble(.name_repair = "minimal") %>%
      mutate(
        landmark = row_number(),
        x = .[[1]],     # First column (X coordinate)
        y = .[[2]]      # Second column (Y coordinate)
      ) %>%
      dplyr::select(landmark, x, y)
  }

gm_make_outline_tbl <-
  function(
    shape_tbl,
    outline_edges
  )
  {
    outline_edges %>%
      left_join(
        shape_tbl,
        by = c("from" = "landmark")
      ) %>%
      rename(
        x_from = x,
        y_from = y
      ) %>%
      left_join(
        shape_tbl,
        by = c("to" = "landmark")
      ) %>%
      rename(
        x_to = x,
        y_to = y
      )
  }

gm_shape_plot <-
  function(
    shape_mat,
    title = "",
    outline_edges,
    mean_shape_tbl = NULL,
    outline_mean_tbl = NULL
  )
  {
    shape_tbl <- gm_make_shape_tbl(shape_mat)
    outline_tbl <- gm_make_outline_tbl(shape_tbl, outline_edges)
    
    p <- ggplot()
    
    # If mean shapes provided, add them FIRST (background)
    if (!is.null(outline_mean_tbl) && !is.null(mean_shape_tbl)) {
      p <- p +
        geom_segment(
          data = outline_mean_tbl,
          aes(
            x = x_from,
            y = y_from,
            xend = x_to,
            yend = y_to
          ),
          linewidth = 0.5,
          color = "grey60",
          alpha = 0.8
        ) +
        geom_point(
          data = mean_shape_tbl,
          aes(x = x, y = y),
          color = "grey60",
          size = 1.5,
          alpha = 0.8
        )
    }
    
    # Add extreme shape LAST (foreground)
    p <- p +
      geom_segment(
        data = outline_tbl,
        aes(
          x = x_from,
          y = y_from,
          xend = x_to,
          yend = y_to
        )
      ) +
      geom_point(
        data = shape_tbl,
        aes(x = x, y = y),
        size = 2
      ) +
      ggtitle(title) +
      theme_void() +
      coord_equal(expand = TRUE)
    
    p
  }

gm_step13_cva_end_shapes <-
  function(
    shape_resid,
    cva_fit,
    outline_edges
  )
  {
    # Get dimensions
    p <- dim(shape_resid)[1]
    k <- dim(shape_resid)[2]
    n <- dim(shape_resid)[3]
    
    # Get consensus shape for reference overlay
    consensus_array <- matrix(as.numeric(geomorph::mshape(shape_resid)), ncol = k)
    consensus_tbl <- gm_make_shape_tbl(consensus_array)
    outline_consensus_tbl <- gm_make_outline_tbl(consensus_tbl, outline_edges)
    
    # Find specimens at extremes of each CV axis
    cv1_scores <- cva_fit$CVscores[, 1]
    cv2_scores <- cva_fit$CVscores[, 2]
    
    idx_cv1_min <- which.min(cv1_scores)
    idx_cv1_max <- which.max(cv1_scores)
    idx_cv2_min <- which.min(cv2_scores)
    idx_cv2_max <- which.max(cv2_scores)
    
    # Extract shapes at extremes
    shape_cv1_min_array <- shape_resid[, , idx_cv1_min]
    shape_cv1_max_array <- shape_resid[, , idx_cv1_max]
    shape_cv2_min_array <- shape_resid[, , idx_cv2_min]
    shape_cv2_max_array <- shape_resid[, , idx_cv2_max]
    
    list(
      shape_cv1_min = gm_shape_plot(
        shape_cv1_min_array,
        "CV1 low",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_cv1_max = gm_shape_plot(
        shape_cv1_max_array,
        "CV1 high",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_cv2_min = gm_shape_plot(
        shape_cv2_min_array,
        "CV2 low",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_cv2_max = gm_shape_plot(
        shape_cv2_max_array,
        "CV2 high",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      )
    )
  }

# Step 14: Corner shapes in CVA CV1–CV2 space
gm_step14_cva_corner_shapes <-
  function(
    shape_resid,
    cva_fit,
    outline_edges
  )
  {
    # Get dimensions
    p <- dim(shape_resid)[1]
    k <- dim(shape_resid)[2]
    n <- dim(shape_resid)[3]
    
    # Get consensus shape for reference overlay
    consensus_array <- matrix(as.numeric(geomorph::mshape(shape_resid)), ncol = k)
    consensus_tbl <- gm_make_shape_tbl(consensus_array)
    outline_consensus_tbl <- gm_make_outline_tbl(consensus_tbl, outline_edges)
    
    # Find specimens at extremes of each CV axis
    cv1_scores <- cva_fit$CVscores[, 1]
    cv2_scores <- cva_fit$CVscores[, 2]
    
    idx_cv1_min <- which.min(cv1_scores)
    idx_cv1_max <- which.max(cv1_scores)
    idx_cv2_min <- which.min(cv2_scores)
    idx_cv2_max <- which.max(cv2_scores)
    
    # Extract shapes at extremes
    shape_corner_ll_array <- shape_resid[, , idx_cv1_min]
    shape_corner_lu_array <- shape_resid[, , idx_cv2_max]
    shape_corner_rl_array <- shape_resid[, , idx_cv1_max]
    shape_corner_ru_array <- shape_resid[, , which.max(cv1_scores + cv2_scores)]
    
    list(
      shape_corner_ll = gm_shape_plot(
        shape_corner_ll_array,
        "CV1 low, CV2 low",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_corner_lu = gm_shape_plot(
        shape_corner_lu_array,
        "CV1 low, CV2 high",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_corner_rl = gm_shape_plot(
        shape_corner_rl_array,
        "CV1 high, CV2 low",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      ),
      shape_corner_ru = gm_shape_plot(
        shape_corner_ru_array,
        "CV1 high, CV2 high",
        outline_edges,
        consensus_tbl,
        outline_consensus_tbl
      )
    )
  }

# Step 15: Arrange shapes around the CVA plot
gm_step15_arrange_cva_shapes <-
  function(
    plot_cva,
    shapes_cv,
    corner_shapes
  )
  {
    # Create proper 3x3 grid layout for axis shapes
    axis_layout <- (
      plot_spacer() + shapes_cv$shape_cv2_max + plot_spacer() +
        shapes_cv$shape_cv1_min + plot_cva + shapes_cv$shape_cv1_max +
        plot_spacer() + shapes_cv$shape_cv2_min + plot_spacer()
    ) + 
      plot_layout(
        ncol = 3,
        nrow = 3,
        widths  = c(1, 1, 1),
        heights = c(1, 1, 1)
      )
    
    # Create proper 3x3 grid layout for corner shapes
    corner_layout <- (
      corner_shapes$shape_corner_lu + plot_spacer() + corner_shapes$shape_corner_ru +
        plot_spacer() + plot_cva + plot_spacer() +
        corner_shapes$shape_corner_ll + plot_spacer() + corner_shapes$shape_corner_rl
    ) +
      plot_layout(
        ncol = 3,
        nrow = 3,
        widths  = c(1, 1, 1),
        heights = c(1, 1, 1)
      )
    
    
    wrapped_lu <- wrap_elements(corner_shapes$shape_corner_lu) 
    wrapped_ru <- wrap_elements(corner_shapes$shape_corner_ru) 
    wrapped_ll <- wrap_elements(corner_shapes$shape_corner_ll) 
    wrapped_rl <- wrap_elements(corner_shapes$shape_corner_rl) 
    
    wrapped_cv2_max <- wrap_elements(shapes_cv$shape_cv2_max) 
    wrapped_cv2_min <- wrap_elements(shapes_cv$shape_cv2_min) 
    wrapped_cv1_min <- wrap_elements(shapes_cv$shape_cv1_min) + theme(plot.margin = margin(0, 20, 0, 20))
    wrapped_cv1_max <- wrap_elements(shapes_cv$shape_cv1_max) + theme(plot.margin = margin(0, 20, 0, 20))
    
    full_layout <- (
      wrapped_lu | wrapped_cv2_max | wrapped_ru
    ) /
      (
        wrapped_cv1_min | plot_cva | wrapped_cv1_max
      ) /
      (
        wrapped_ll | wrapped_cv2_min  | wrapped_rl
      ) +
      plot_layout(
        widths = c(0.5, 4, 0.5), # middle column bigger
        heights = c(1, 2.5, 1) # middle row bigger
      )
    
    shapes_only <- (
      wrapped_lu | wrapped_cv2_max | wrapped_ru
    ) /
      (
        wrapped_cv1_min | plot_spacer() | wrapped_cv1_max
      ) /
      (
        wrapped_ll | wrapped_cv2_min  | wrapped_rl
      ) +
      plot_layout(
        widths = c(0.5, 4, 0.5), # middle column bigger
        heights = c(1, 2.5, 1) # middle row bigger
      )
    
    
    list(
      axis_layout = axis_layout,
      corner_layout = corner_layout,
      full_layout = full_layout,
      shapes_only = shapes_only
    )
  }
# Save csv or png output

save_output <- 
  function(object, 
           filename,
           type,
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
      
      out_path <- file.path("../results/", subdir, 
                            paste0("_", filename, ".csv"))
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
      
      out_path <- file.path("../plots/geometric_morphometrics", subdir, 
                            paste0("_", filename, ".png"))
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


#Extract raster data 

extract_raster_data <- 
  function(raster,
           location,
           na.rm){
    extracted_data <- list()
    
    env_data_sp <- project(location, crs(raster))
    
    for(layer_name in names(raster)){
      extracted_data[[layer_name]] <- terra::extract(
        raster[[layer_name]],
        location, 
        fun = mean,
        na.rm = na.rm
      )
    }
    
    extracted_data <- Reduce(function(x, y) left_join(x, y, by = "ID"), extracted_data)
    
  }



# fit_and_plot_env <- 
#   function(
#     pca_results,
#     env_data,
#     vec_scale
#   ){
#     
#     #note: "pca_results" argument must come from "gm_step7" pca function above
#     
#     pca <- pca_results$pca$x
#     
#     scores_tbl <- pca_results$scores_tbl
#     
#     env_fit <- envfit(pca, env_data, na.rm = TRUE)
#     
#     
#     # Extract envfit vectors
#     vecs <- scores(env_fit, display = "vectors")
#     vecs_df <- as.data.frame(vecs)%>%
#       rownames_to_column("row_id") %>%
#       mutate(
#         Comp1 = Comp1 * vec_scale,
#         Comp2 = Comp2 * vec_scale
#       )
#     
#     # Extract envfit centroids (for factors)
#     centroids <- scores(env_fit, display = "factors")
#     centroids_df <- as.data.frame(centroids) %>%
#       rownames_to_column("row_id") %>%
#       filter(grepl("site", row_id)) %>%
#       mutate(
#         site = str_remove(row_id, "^site")
#       )
#     
#     plot_12 <- ggplot(data = scores_tbl, aes(x = PC1, y = PC2)) +
#       geom_point(aes(color = site)) +
#       geom_segment(data = vecs_df,
#                    aes(x = 0, y = 0, xend = Comp1, yend = Comp2),
#                    arrow = arrow(length = unit(0.2, "cm")),
#                    color = "red",
#       ) +
#       geom_text(data = vecs_df,
#                 aes(x = Comp1, y = Comp2, label = row_id),
#                 color = "red") +
#       stat_ellipse(
#         aes(color = site), #originally (group = era_site)
#         type = "norm",
#         level = 0.68,
#         linewidth = 0.7
#       )
#     
#     plot_34 <- ggplot(data = scores_tbl, aes(x = PC3, y = PC4)) +
#       geom_point(aes(color = site)) +
#       geom_segment(data = vecs_df,
#                    aes(x = 0, y = 0, xend = Comp3, yend = Comp4),
#                    arrow = arrow(length = unit(0.2, "cm")),
#                    color = "red",
#       ) +
#       geom_text(data = vecs_df,
#                 aes(x = Comp3, y = Comp4, label = row_id),
#                 color = "red") +
#       stat_ellipse(
#         aes(color = site), #originally (group = era_site)
#         type = "norm",
#         level = 0.68,
#         linewidth = 0.7
#       )
#     
#     
#     plot_12_vectors <- ggplot(data = scores_tbl, aes(x = PC1, y = PC2)) +
#       geom_segment(data = vecs_df,
#                    aes(x = 0, y = 0, xend = Comp1, yend = Comp2),
#                    arrow = arrow(length = unit(0.2, "cm")),
#                    color = "red",
#       ) +
#       geom_text(data = vecs_df,
#                 aes(x = Comp1, y = Comp2, label = row_id),
#                 color = "red")
#     
#     list(
#       env_fit_results = env_fit,
#       plot_envfit = plot_12,
#       plot_envift_34 = plot_34,
#       plot_envfit_vectors = plot_12_vectors
#     )
#   }

fit_and_plot_env <-
  function(
    pca_results,
    env_data,
    vec_scale
  ){
    
    #note: "pca_results" argument must come from "gm_step7" pca function above
    #note: env_data must have ONE ROW PER SITE (with a site column) that
    #      matches the site values in pca_results$scores_tbl. PCA scores are
    #      averaged to the site level below so they can be fit against
    #      site-level environmental data (envfit requires equal row counts).
    
    scores_tbl <- pca_results$scores_tbl
    
    # Extract mean PCA values per site
    site_pca_means <- scores_tbl %>%
      group_by(site) %>%
      summarise(
        across(matches("^PC[0-9]+$"), ~ mean(.x, na.rm = TRUE)),
        .groups = "drop"
      )
     # browser()
    # Align env_data to the same sites / order as site_pca_means
    env_data_aligned <- env_data %>%
      select(
        -specimen,
        -muni,
      ) %>%
      distinct() %>%
      filter(site %in% site_pca_means$site) %>%
      arrange(match(site, site_pca_means$site))
    # 
    # stopifnot(identical(site_pca_means$site, env_data_aligned$site))
    
    # Matrix of site-level mean PCA scores (rows = sites) for envfit
    pca_site_mat <- site_pca_means %>%
      column_to_rownames("site") %>%
      as.matrix()
    
    # Environmental predictors, keyed by site
    env_data_mat <- env_data_aligned %>%
      column_to_rownames("site")
    
    env_fit <- envfit(pca_site_mat, env_data_mat, na.rm = TRUE)
    
    
    # Extract envfit vectors
    vecs <- scores(env_fit, display = "vectors")
    vecs_df <- as.data.frame(vecs) %>%
      rownames_to_column("row_id") %>%
      mutate(
        Comp1 = PC1 * vec_scale,
        Comp2 = PC2 * vec_scale
      )
    
    # Extract envfit centroids (only relevant if env_data still has factor cols)
    centroids_df <- tryCatch({
      centroids <- scores(env_fit, display = "factors")
      as.data.frame(centroids) %>%
        rownames_to_column("row_id")
    }, error = function(e) NULL)
    
    plot_12 <- ggplot(data = scores_tbl, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = site)) +
      geom_segment(data = vecs_df,
                   aes(x = 0, y = 0, xend = Comp1, yend = Comp2),
                   arrow = arrow(length = unit(0.2, "cm")),
                   color = "red",
      ) +
      geom_text(data = vecs_df,
                aes(x = Comp1, y = Comp2, label = row_id),
                color = "red") +
      stat_ellipse(
        aes(color = site),
        type = "norm",
        level = 0.68,
        linewidth = 0.7
      )
    
    plot_34 <- ggplot(data = scores_tbl, aes(x = PC3, y = PC4)) +
      geom_point(aes(color = site)) +
      geom_segment(data = vecs_df,
                   aes(x = 0, y = 0, xend = Comp3, yend = Comp4),
                   arrow = arrow(length = unit(0.2, "cm")),
                   color = "red",
      ) +
      geom_text(data = vecs_df,
                aes(x = Comp3, y = Comp4, label = row_id),
                color = "red") +
      stat_ellipse(
        aes(color = site),
        type = "norm",
        level = 0.68,
        linewidth = 0.7
      )
    
    
    plot_12_vectors <- ggplot(data = scores_tbl, aes(x = PC1, y = PC2)) +
      geom_segment(data = vecs_df,
                   aes(x = 0, y = 0, xend = Comp1, yend = Comp2),
                   arrow = arrow(length = unit(0.2, "cm")),
                   color = "red",
      ) +
      geom_text(data = vecs_df,
                aes(x = Comp1, y = Comp2, label = row_id),
                color = "red")
    
    # Site-level envfit plot: one point per site (mean PCA scores) + vectors
    plot_envfit_sites <- ggplot(data = site_pca_means, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = site), size = 3) +
      geom_text(aes(label = site), vjust = -0.8, show.legend = FALSE) +
      geom_segment(data = vecs_df,
                   aes(x = 0, y = 0, xend = Comp1, yend = Comp2),
                   arrow = arrow(length = unit(0.2, "cm")),
                   color = "red",
                   inherit.aes = FALSE) +
      geom_text(data = vecs_df,
                aes(x = Comp1, y = Comp2, label = row_id),
                color = "red",
                inherit.aes = FALSE) +
      labs(color = "Site") +
      theme_minimal()
    
    list(
      site_pca_means = site_pca_means,
      env_fit_results = env_fit,
      env_fit_centroids = centroids_df,
      plot_envfit = plot_12,
      plot_envift_34 = plot_34,
      plot_envfit_vectors = plot_12_vectors,
      plot_envfit_sites = plot_envfit_sites
    )
  }

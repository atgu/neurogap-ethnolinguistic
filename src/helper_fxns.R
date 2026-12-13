### helper functions ###

### 1) PCA ### - outside of Procrustes analysis 

library(tidyverse)

# function for plotting genetic PCA 
plot_PCA <- function(pc_scores, max_pc = 20, pc_prefix = NULL, plot_title = NULL) {
  
  # Rename relevant PCs temporarily to PC1–PC20
  pc_names <- paste0(pc_prefix, "PC", 1:max_pc)
  pc_renamed <- setNames(pc_names, paste0("PC", 1:max_pc))
  
  # Ensure required columns exist
  missing_cols <- setdiff(pc_names, colnames(pc_scores))
  if (length(missing_cols) > 0) {
    stop("Missing columns in data: ", paste(missing_cols, collapse = ", "))
  }
  
  # Rename to PC1–PC20
  pc_scores <- pc_scores %>% rename(!!!pc_renamed)
  
  # Site colors
  site_colors <- unique(pc_scores[c("site_country", "site_country_colors")]) %>% pull(site_country_colors, site_country)
  
  # Single plot PC1 vs PC2
  p_single <- ggplot(pc_scores, aes(x = PC1, y = PC2, color = site_country, text = s)) +
    geom_point(alpha = 0.4, size = 3) +
    theme_classic() +
    guides(color = guide_legend(override.aes = list(alpha = 1))) +
    scale_color_manual(values = site_colors, name = "Study sites/countries") +
    theme(
      legend.title = element_text(size = 14, face = "bold"),
      legend.text  = element_text(size = 12),
      legend.spacing.y = unit(0.3, 'cm'),
      axis.title   = element_text(size = 16),
      axis.text    = element_text(size = 14),
      axis.ticks   = element_line(linewidth = 1.2)
    )
  
  # All PC plots
  odd_pcs <- (1:max_pc)[(1:max_pc) %% 2 == 1]
  p_all <- lapply(odd_pcs, function(x) {
    ggplot(pc_scores, aes(x = !!sym(paste0("PC", x)),
                          y = !!sym(paste0("PC", x + 1)),
                          color = site_country, text = s)) +
      geom_point(alpha = 0.4, size = 3) +
      theme_classic() +
      guides(color = guide_legend(override.aes = list(size = 5, alpha = 1))) +
      scale_color_manual(values = site_colors, name = "Study sites/countries") +
      theme(
        legend.title = element_text(size = 20, face = "bold"),
        legend.text  = element_text(size = 18),
        legend.key.height = unit(1, 'cm'),
        legend.key.width  = unit(1, 'cm'),
        legend.spacing.y  = unit(0.3, 'cm'),
        legend.spacing.x  = unit(0.3, 'cm'),
        axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 16),
        axis.ticks   = element_line(linewidth = 1.2)
      )
  })
  
  # PC1–PC4 combined plot
  pc1_4 <- plot_grid(
    plot_grid(p_all[[1]] + theme(legend.position = "none"),
              p_all[[2]] + theme(legend.position = "none")),
    get_legend(p_all[[1]]),
    rel_widths = c(2.4, 0.6)
  )
  
  # PC1–PCmax combined plot
  pc_all <- plot_grid(
    plot_grid(plotlist = lapply(p_all, function(x) x + theme(legend.position = "none")),
              nrow = 2),
    get_legend(p_all[[1]] + theme(legend.direction = "horizontal")),
    nrow = 2,
    rel_heights = c(10, 1)
  )
  
  # Add plot title for when plotting PC1-20
  if (!is.null(plot_title)) {
    pc_all <- ggdraw() + 
      draw_plot(pc_all, x = 0, y = 0, width = 1, height = 0.93) + 
      draw_label(plot_title, x = 0.01, y = 0.99, hjust = 0, vjust = 1, fontface = "bold", size = 27)}
  
  return(list(
    p_single       = p_single, # single PCA plot PC1-2
    #p_all          = p_all, # all PC plots as single figures 
    pc1_4          = pc1_4, # PC1-4 in a grid
    pc_all         = pc_all # PC1-20 in a grid 
  ))
}

### 2) Procrustes Analysis components ###

#### 2a) GEOGRAPHY ####

#### 2a-1) Convert between spherical latitude and longitude (geographical coordinate) and 3D Cartesian coordinates ####

# A) Convert spherical latitude and longitude to 3D Cartesian coordinates
# sphere_to_coord_mtrx
sphere_to_cartesian <- function(d) {
  # Check if 'd' is a matrix or a single coordinate pair
  if (is.matrix(d)) {
    # Extract longitude and latitude in radians
    lambda_rad <- d[, 1] * pi / 180  # Longitude
    phi_rad <- d[, 2] * pi / 180     # Latitude
  } else {
    # Single coordinate pair
    lambda_rad <- d[1] * pi / 180     # Longitude
    phi_rad <- d[2] * pi / 180        # Latitude
  }
  
  # Calculate Cartesian coordinates
  x <- cos(phi_rad) * cos(lambda_rad)  # X-coordinate
  y <- cos(phi_rad) * sin(lambda_rad)  # Y-coordinate
  z <- sin(phi_rad)                    # Z-coordinate
  
  # Combine into a matrix
  return(cbind(x, y, z))
}

# B) Convert 3D Cartesian coordinates back to spherical longitude and latitude
cartesian_to_spherical <- function(d) {
  # Check if 'd' is a matrix or a single coordinate triplet
  if (is.matrix(d)) {
    x <- d[, 1]
    y <- d[, 2]
    z <- d[, 3]
    r <- sqrt(rowSums(d^2))  # Radius
  } else {
    # Single coordinate triplet
    x <- d[1]
    y <- d[2]
    z <- d[3]
    r <- sqrt(sum(d^2))       # Radius
  }
  
  # Calculate spherical coordinates in radians
  lambda_rad <- atan2(y, x)        # Longitude
  phi_rad <- asin(z / r)           # Latitude
  
  # Convert radians to degrees
  lambda_deg <- lambda_rad * 180 / pi  # Longitude in degrees
  phi_deg <- phi_rad * 180 / pi    # Latitude in degrees
  
  # Combine into a matrix with longitude first and latitude second
  return(cbind(lambda_deg, phi_deg))
}

#### 2a-2) function to find the primary language 
# record the language reported under lang_*_1 as primary
# if NA, Other or English is recorded for lang_*_1, then record the non-English language in lang_*_2 column (non-NA value) as primary language 
# if both lang_*_1 and lang_*_2 are NA, Other or English, then record what's in lang_*_3 (Non-NA value) as primary language 
# if the only language they have recorded is English, then use that as primary language 
primary_language <- function(languages) {
  first_non_english <- languages[!is.na(languages) & languages != "Other" & languages != "English"][1]
  if (!is.na(first_non_english)) {
    return(first_non_english)
  } else {
    return("English")
  }
}

#### 2a-3) Average position of each individual based on the languages reported by themselves, matrilineal and patrilineal lineages, and across all family members ####
compute_language_coordinates <- function(df, lang_column, lang_codes_upd) {
  lang_lat_long_tmp <- t(sapply(df[[lang_column]], function(d) {
    if (is.null(d)) return(c(NA, NA)) # if no language is recorded, then have coordinate values as NA (can be the case where the only language reported is "English" or "Other" or "NA")
    
    if (length(d) == 1) {
      return(as.numeric( # if only one language is reported 
        lang_codes_upd[which(lang_codes_upd$neurogap_lang %in% d), c("longitude", "latitude")])) # use that language's geo coordinate obtained from Glottolog database 
    } else { # if more than one language is reported - convert the geo corr to cartesian corr, compute the column-wise mean (colMeans) of the cartesian coordinates to get an average
      return(as.numeric(
        cartesian_to_spherical(colMeans(
          sphere_to_cartesian(lang_codes_upd[which(lang_codes_upd$neurogap_lang %in% d), c("longitude", "latitude")]),
          na.rm = T))))
    }
  }))
  
  # replace any instances where the computed longitude is NaN (Not a Number) with NA for both longitude and latitude
  lang_lat_long_tmp[which(is.nan(unlist(lang_lat_long_tmp[, 1]))), ] <- NA
  
  # add the computed longitude and latitude to the df with dynamic column names
  df[[paste0(lang_column, "_longitude")]] <- unlist(lang_lat_long_tmp[, 1])
  df[[paste0(lang_column, "_latitude")]] <- unlist(lang_lat_long_tmp[, 2])
  
  # Return updated data frame
  return(df)
}

### 2b) LANGUAGE ###

#### 2b-1) function to get phoneme presence or absence for each NeuroGAP individual based on the languages they reported speaking 
calculate_weighted_phonemes <- function(participant_data, phoneme_data) {
  
  # keep track of which columns in our data are self, parents and grandparents 
  self_cols <- grep("lang_self_", colnames(participant_data))
  parent_cols <- c(grep("lang_mat_", colnames(participant_data)), grep("lang_pat_", colnames(participant_data)))
  grandparent_cols <- c(grep("lang_mgm_", colnames(participant_data)), grep("lang_mgf_", colnames(participant_data)),
                        grep("lang_pgm_", colnames(participant_data)), grep("lang_pgf_", colnames(participant_data)))
  
  
  results <- list()
  
  for (i in 1:nrow(participant_data)) {
    participant_languages <- as.character(unlist(participant_data[i, self_cols]))
    parent_languages <- as.character(unlist(participant_data[i, parent_cols]))
    grandparent_languages <- as.character(unlist(participant_data[i, grandparent_cols]))
    
    # Remove empty NAs
    participant_languages <- participant_languages[!is.na(participant_languages)] # remove NA values 
    parent_languages <- parent_languages[!is.na(parent_languages)]
    grandparent_languages <- grandparent_languages[!is.na(grandparent_languages)]
    
    # set up weights based on reported language for each family member 
    weights <- c(rep(1, length(participant_languages)), 
                 rep(0.5, length(parent_languages)), 
                 rep(0.25, length(grandparent_languages)))
    
    # put all reported languages together 
    all_languages <- c(participant_languages, parent_languages, grandparent_languages)
    
    # for each reported language, assign a weight depending on which family member they come from 
    valid_indices <- !is.na(all_languages)
    #all_languages <- all_languages[valid_indices]
    weights <- weights[valid_indices]
    
    # match languages with phoneme_data - check which language we have phoneme information for - if we don't have phoneme for it, then it'll be NA  
    matched_indices <- match(all_languages, rownames(phoneme_data))
    valid_indices <- !is.na(matched_indices) # update our index since not we are only considering languages we have phoneme info for 
    
    if (sum(valid_indices) == 0) { # if we don't have phoneme information for all the languages reported by an individual, then just add 0s for it for all the phonemes  
      # Create a data frame with NA values for phonemes
      participant_id <- participant_data$IID[i]
      empty_phonemes <- setNames(rep(0, ncol(phoneme_data)), colnames(phoneme_data))
      results[[participant_id]] <- empty_phonemes
      next
    }
    
    matched_indices <- matched_indices[valid_indices] # extract only the index of languages that we have a match for in the phoneme table 
    language_weights <- weights[valid_indices] # assign weights to those we found information for 
    all_languages <- all_languages[valid_indices] # grab the language names of those we could match in the phoneme table 
    
    # Get phoneme data for matched languages
    phoneme_matrix <- phoneme_data[matched_indices, , drop = FALSE]
    
    # Multiply each row in phoneme_matrix by its corresponding weight
    weighted_phoneme_matrix <- sweep(phoneme_matrix, 1, language_weights, `*`)
    
    # Sum the weighted phoneme presence columnwise - so get total phoneme presence across all reported languages we have phoneme information for 
    weighted_sums <- colSums(weighted_phoneme_matrix, na.rm = TRUE)
    
    # Compute total weight to average by 
    total_weight <- sum(language_weights)
    
    # Calculate weighted average based on the # of languages reported and weights for each generation 
    weighted_phonemes <- weighted_sums / total_weight
    
    # for each participant, assign the weighed mean phoneme presence based on the languages they, their parents and grandparents reported speaking (languages we have phoneme information for)  
    participant_id <- participant_data$IID[i]
    results[[participant_id]] <- weighted_phonemes
  }
  
  result_df <- do.call(rbind, results) # create on big table that has weighed mean phoneme information for all individuals  
  return(result_df) # return table - the dimensions should be # of samples by the # of phonemes 
}


#### 2b-2) function to perform PCA on phoneme matrix to get linguistic PCs  
perform_pca_analysis <- function(phoneme_tbl, num_pcs = 20, tbl_type = NA) {
  
  # Check if all entries are numeric
  if (!is.numeric(phoneme_tbl)) stop("All entries in the matrix must be numeric for PCA.")
  
  # Check for NA values
  if (any(is.na(phoneme_tbl))) stop("Matrix contains NA values. Please handle them before PCA.")
  
  # Remove columns with zero variance
  phoneme_tbl_clean <- phoneme_tbl[, apply(phoneme_tbl, 2, function(x) length(unique(x)) > 1)] 
  
  # Perform PCA (center and scale data)
  pca_result <- prcomp(phoneme_tbl_clean, center = TRUE, scale. = TRUE)
  
  # Extract first `num_pcs` principal components
  language_ave_pca <- pca_result$x[, 1:num_pcs]
  
  # Calculate explained variance (eigenvalues)
  eigenvalues <- (pca_result$sdev)^2
  
  # Find the proportions of each eigenvalue for weighing the first 20 PC scores  
  eval_prop <- (eigenvalues/sum(eigenvalues))[1:num_pcs]
  
  # Plot explained variance proportions 
  plot(eval_prop, type = "b", xlab = "Principal Components", ylab = "Variance explained", main = paste0(tbl_type, "explained_variance_by_PC"))
  
  # Weigh the first 20 PCs by proportions of variance explained
  weighed_language_pcs <- sweep(language_ave_pca, 2, eval_prop, "*")
  
  # Convert weighed PC matrix to dataframe with identifiers
  weighed_langPC_df <- as.data.frame(weighed_language_pcs) %>%
    rownames_to_column(var = "IID") %>%
    rename_with(~ paste0(tbl_type, .), -IID)
  
  return(weighed_langPC_df)
}


### 2c) GENETICS ###

#### 2c-1 function to weigh each PC score by the variance it explains - multiply each PC score column by its corresponding eigenvalue proportion
weigh_pcs <- function(pc_table, eigen_values, prefix) {
  
  pc_cols <- paste0(prefix, "PC", 1:length(eigen_values))
  
  # Sanity check
  if (!all(pc_cols %in% colnames(pc_table))) {
    stop(paste("Missing columns for prefix:", prefix))
  }
  
  # Function: calculate eigenvalue proportions using a power-law fit (decays slower as compared to exponential decay and retains signal across thousands of components which is expected in PCA of real data)
  # predict all the eigenvalues using the first 20 and then find the proportions of the first 20 eigenvalues to weigh the first 20 PC scores with
  get_eigen_proportions <- function(eigen_values, n_total) {
    x <- 1:length(eigen_values)
    fit <- nls(eigen_values ~ a * x^(-b), start = list(a = max(eigen_values), b = 1))
    predicted <- predict(fit, newdata = data.frame(x = (length(eigen_values) + 1):n_total))
    full <- c(eigen_values, predicted)
    eigen_values / sum(full)
  }
  
  prop <- get_eigen_proportions(eigen_values, n_total = nrow(pc_table)) # eigenvalue proportions to multiply each corresponding PC score with 
  
  # Apply weights
  pc_table[, pc_cols] <- sweep(pc_table[, pc_cols, drop = FALSE], 2, prop, "*")
  return(pc_table)
}


### 3) PROCRUSTES ANALYSIS ###

#### 3a)Function to run procrustes analysis - prints results and saves a plot at the end of run if specified 
procrust_fxn <- function(data1, data2, geographic = T, nperm = 19999, title = NA, png_path = NA, EAfr = F) {
  require(vegan) # protest function used for procrustes is here
  require(ggplot2)
  require(maps)
  
  rn_d1 <- rownames(data1)
  if (typeof(data1) == "list") {
    data1 <- as.matrix(data1) # convert into matrix 
  }
  
  if (geographic) { # if data1 is a geographic data
    data1 <- sphere_to_cartesian(data1) # convert the geographic points to 3D Cartesian coordinates so that euclidean distances are meaningful 
  }
  
  # run procrustes  
  p_test <- protest(data1, data2, permutations = how(nperm = nperm)) 
  bootstrapped_proc <- sapply(
    1:500,
    function (d) {
      samples <- sample(
        1:nrow(data1),
        size = nrow(data1),
        replace = T)
      return(protest(data1[samples, ],
                     data2[samples, ],
                     permutations = 9)$t0)
    })
  qb <- quantile(bootstrapped_proc, probs = c(0.025, 0.5, 0.975))
  
  
  # if path to save plot is provided when running function then run the following to generate and save plot   
  if (!is.na(png_path)) {
    p <- procrustes(data1, data2)
    
    if (geographic) {
      
      # original points, for plotting on a map - convert back to geographic coordinates
      orig_points <- cartesian_to_spherical(
        p$X + t(matrix(rep(p$xmean, nrow(p$X)), ncol = nrow(p$X)))
      )
      
      # procrustes-tranformed points, for plotting on a map
      proc_points <- cartesian_to_spherical(
        p$Yrot + t(matrix(rep(p$xmean, nrow(p$X)), ncol = nrow(p$X)))
      )
      
    } else { # if not geographic data, use points without conversion  
      orig_points <- p$X + t(matrix(rep(p$xmean, nrow(p$X)), ncol = nrow(p$X))) 
      proc_points <- p$Yrot + t(matrix(rep(p$xmean, nrow(p$X)), ncol = nrow(p$X)))
    }
    
    # extract three-letter codes that represent study of origin - from IID column
    point_qual <- factor(c(sub("[0-9]*$", "", rn_d1)))
    
    # colors 
    color_list <- c(
      "AAP"=rgb(0, 0, 0),
      "CTP"=rgb(.9, .4, .5),
      "KWP"=rgb(.2, .6, .9),
      "MAP"=rgb(1, 0, 0),
      "MOP"=rgb(0, .9, 0),
      "WSP" = rgb(.5, .5, .5)) 
    color_list <- color_list[names(color_list) %in% point_qual]
    
    # shapes 
    shape_list <- c("AAP"=8, 
                    "CTP"=10, 
                    "KWP"=7,
                    "MAP"=12, 
                    "MOP"=9, 
                    "WSP" = 11)
    shape_list <- shape_list[names(shape_list) %in% point_qual]    
    
    # Create a data frame combining relevant columns
    df <- data.frame(
      upoint1 = proc_points[, 1],
      upoint2 = proc_points[, 2],
      point_qual = point_qual,
      orig_x = orig_points[, 1],
      orig_y = orig_points[, 2]
    )
    
    # Group by 'upoint1', 'upoint2', and 'point_qual', then summarize
    plotting_df <- df %>%
      group_by(upoint1, upoint2, point_qual) %>%
      summarize(
        x = first(orig_x),
        y = first(orig_y),
        xend = first(upoint1),
        yend = first(upoint2),
        numind = n(),
        .groups = 'drop'
      )
    plotting_df <- plotting_df[sample(1:nrow(plotting_df)),]
    
    # set up plotting planes based on if there is geographic data or not 
    if (geographic) {
      
      if (EAfr) { # only East Africa 
        limits = list(xlim = c(27, 47), ylim = c(-7, 15))
      } else {
        limits = list(xlim = c(min(plotting_df$xend)-10, max(plotting_df$xend)+10), ylim = c(min(plotting_df$yend)-5, max(plotting_df$yend)+10)) # xlim right - 20, ylim up - 56
      } 
      
      world <- map_data("world")
      ggp <- ggplot(world, mapping=aes(long, lat, group = group)) +
        geom_polygon(fill="#f0e8d8", color='#00000010') +
        coord_fixed(xlim = limits$xlim, ylim = limits$ylim) +
        theme_void() + 
        theme(panel.background = element_rect(fill='#A0C0F0', linetype=0))
    } else {
      ggp <- ggplot() + theme_classic() +
        theme(
          rect = element_blank(),
          legend.title = element_blank(),
          axis.line = element_line(color = '#505050', size = .5),
          panel.grid = element_blank(),
          # panel.grid.minor.y = element_line(color = '#CCCCCC', size = .1),
          # panel.grid.major.y = element_line(color = '#CCCCCC', size = .2),
          plot.title = element_text(size = 8),
          axis.ticks.length = unit(-0.05, "in"),
          axis.text.y = element_text(margin=unit(c(0.3,0.3,0.3,0.3), "cm")),
          axis.text.x = element_text(margin=unit(c(0.3,0.3,0.3,0.3), "cm")),
          axis.ticks.x = element_blank(),
          aspect.ratio = 0.8,
          legend.background = element_rect(color = "white", fill = "white"),
          text = element_text(size = 20)
        )
    }
    
    # setup plotting theme
    ggp <- ggp + ggtitle(label=title)
    
    # add mean points representing the center-points of geographic sites - mean of geographic coordinates grouped by site/point_qual
    mean_aggr <- aggregate(x=orig_points, by = list(point_qual), mean)
    colnames(mean_aggr)[1:3] <- c("site", "x", "y")
    
    ggp <- ggp + geom_point(
      data = mean_aggr,
      mapping = aes(x=x, y=y, color=site, shape=site), # Note: x is longitude and y is latitude 
      alpha = 1, inherit.aes = FALSE, size = 5) +
      scale_color_manual(values = color_list) +
      scale_shape_manual(values = shape_list) +
      guides(shape = "none")
    
    # add procr-rotated points
    range_max <- min(8, log(2 + 0.5 * max(plotting_df$numind)))
    ggp <- ggp + 
      geom_point(data=plotting_df,mapping = aes(x=xend, y=yend,color=point_qual, size=numind), inherit.aes = FALSE, alpha = 0.6, shape = 16) +
      scale_color_manual(values = color_list) +
      scale_size_continuous(range = c(4, range_max)) +
      labs(color = "Site", size = "Number of individuals")
    
    if (max(plotting_df$numind) == 1) {
      ggp <- ggp + guides(size = "none")
    }
    
    # # Draw arrows
    # ggp <- ggp + geom_segment(
    #   data = plotting_df,
    #   mapping = aes(x=x, y=y, xend=xend, yend=yend,
    #                 size=numind, color=point_qual),
    #   arrow = arrow(), inherit.aes = FALSE, alpha = 0.5,
    #   lineend = "butt", linejoin = "mitre"
    # )
    
    ggsave(ggp, filename = png_path, width = 8, height = 10, units = "in")   
    
    # return both p_test result and plot as a list
    return(list(result = p_test, t0vec = bootstrapped_proc, quantile = qb, plot = ggp))
    
  }else{
    
    # return just the p_test result 
    return(list(result = p_test, t0vec = bootstrapped_proc, quantile = qb))
    
  }
  
  # print output 
  print(paste("done running:", title))
}



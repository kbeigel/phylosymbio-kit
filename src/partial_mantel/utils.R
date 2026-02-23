#' Run partial Mantel
#'
#' Run a partial Mantel test. A partial Mantel test is an extension of the Mantel test that 
#' accounts for a third distance matrix.
#' 
#' For example, when examining the correclation between species similarity and geographic distance,
#' a partial Mantel can control for some kind of environmental variable distance.
#' 
#' Matrix 1: Ecological distances (e.g., )
#' 
#' @param x Description of parameter x
#' @param y Description of parameter y
#' @param z Description of parameter z
#'
#' @return Description of the returned value
#'
#' @examples
#' my_function(1, 2)
#'
#' @export
run_all_partial_mantels = function(
    project_name,
    matrices, 
    matrix_names = names(matrices),
    mantel_method = "pearson",
    permutations = 999,
    output_dir = "output_partial_mantel"
) {
    
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Helper to generate filenames
  generate_filename = function(
    response,
    predictor,
    controlled = NULL
) {
  if (is.null(controlled)) {
      paste0(output_dir, "/", project_name, '__Mantel__', response, "_vs_", predictor, ".txt")
    } else {
      paste0(output_dir, "/", project_name, '__partial_Mantel__', response, "_vs_", predictor, "_control_", controlled, ".txt")
    }
  }

  for (name in names(matrices)) {
    mat = matrices[[name]]
    
    # Convert to matrix if it's a 'dist' object
    if (inherits(mat, "dist")) {
      mat = as.matrix(mat)
    }
    
    # File path
    file_path <- paste0(output_dir, '/', project_name, '__', name, '_distance_matrix.tsv')
    
    # Write to tab-delimited file
    write.table(mat,
                file = file_path,
                sep = "\t",
                quote = FALSE,
                row.names = TRUE,
                col.names = NA)
    
    message("Saved matrix: ", file_path)
  }
  
  
  # All pairwise combinations
  combs = combn(length(matrices), 2, simplify = FALSE)
  
  for (pair in combs) {
    i = pair[1]
    j = pair[2]
    response = matrix_names[i]
    predictor = matrix_names[j]
    
    mat1 = as.dist(matrices[[i]])
    mat2 = as.dist(matrices[[j]])

    # 1. Regular Mantel (no control)
    log_message(sprintf("Running Mantel for: %s vs. %s", response, predictor), level = "INFO")

    mantel_res = mantel(mat1, mat2, method = mantel_method, permutations = permutations)
    file1 = generate_filename(response, predictor)
    capture.output(mantel_res, file = file1)
      
    # 2. Partial Mantel controlling for third matrix (if exists)
    remaining_idx = setdiff(1:length(matrices), pair)

    if (length(remaining_idx) == 1) {

      controlled_name = matrix_names[remaining_idx]
      mat_control = as.dist(matrices[[remaining_idx]])
             
      log_message(sprintf("Running partial Mantel for: %s vs. %s with %s", response, predictor, controlled_name), level = "INFO")
      
      partial_res = mantel.partial(mat1, mat2, mat_control, method = mantel_method, permutations = permutations)
      file2 = generate_filename(response, predictor, controlled_name)
      capture.output(partial_res, file = file2)
    }
  }
  
  log_message(paste0("All Mantel and partial Mantel results saved to: ", output_dir), level = "INFO")
}


check_matrix_names = function(
    matrices
) {
    # Initialize result list to store differences
    differences = list()
    
    # Extract rownames (and colnames if requested) from all matrices
    rownames_list = lapply(matrices, rownames)
    colnames_list = lapply(matrices, colnames)
    
    # Compare rownames across all matrices
    reference_rownames = rownames_list[[1]]
    for (i in 2:length(matrices)) {
        if (!identical(reference_rownames, rownames_list[[i]])) {
        differences[[paste0("Row names differ between matrix 1 and matrix ", i)]] <-
            list(diff_rownames = list(reference_rownames, rownames_list[[i]]))
            stop()
        }
    }
  
    # Compare colnames across all matrices
    reference_colnames = colnames_list[[1]]
    for (i in 2:length(matrices)) {
        if (!identical(reference_colnames, colnames_list[[i]])) {
            differences[[paste0("Column names differ between matrix 1 and matrix ", i)]] <-
                list(diff_colnames = list(reference_colnames, colnames_list[[i]]))
            stop()
        }
    }
  
    # If there are differences, print them, else indicate no differences
    if (length(differences) > 0) {
        message("Differences found in rownames or colnames across matrices:")
        for (diff in names(differences)) {
            cat("\n", diff, ":\n")
            print(differences[[diff]])
        }
        stop()
    } else {
        message("All matrices have identical rownames and colnames.")
    }
}

plot_distance_heatmaps <- function(
    matrices,
    output_file,
    cluster_by = 1,
    scale_mode = c("independent", "global", "rescale01"),
    width = 12,
    height = 4,
    dpi = 600
) {
  
  library(reshape2)
  library(ggplot2)
  library(patchwork)
  
  scale_mode <- match.arg(scale_mode)
  
  if (is.null(output_file)) {
    stop("You must provide output_file.")
  }
  
  # -------------------------------
  # 1. Align sample IDs
  # -------------------------------
  common_ids <- Reduce(intersect, lapply(matrices, rownames))
  
  if (length(common_ids) == 0) {
    stop("No shared sample IDs across matrices.")
  }
  
  matrices <- lapply(matrices, function(mat) {
    mat[common_ids, common_ids]
  })
  
  # -------------------------------
  # 2. Cluster once
  # -------------------------------
  if (!is.null(cluster_by)) {
    if (!inherits(matrices[[cluster_by]], "dist")) {
      hc <- hclust(as.dist(matrices[[cluster_by]]))
    } else {
      hc <- hclust(matrices[[cluster_by]])
    }
    
    ord <- hc$order
    matrices <- lapply(matrices, function(mat) {
      mat[ord, ord]
    })
  }
  
  # -------------------------------
  # 3. Scaling
  # -------------------------------
  if (scale_mode == "rescale01") {
    matrices <- lapply(matrices, function(mat) {
      rng <- range(mat)
      (mat - rng[1]) / (rng[2] - rng[1])
    })
  }
  
  global_limits <- NULL
  if (scale_mode == "global") {
    all_vals <- unlist(matrices)
    global_limits <- range(all_vals)
  }
  
  # -------------------------------
  # 4. Heatmap builder
  # -------------------------------
  make_heatmap <- function(mat, title) {
    df <- reshape2::melt(mat)
    
    p <- ggplot(df, aes(Var1, Var2, fill = value)) +
      geom_tile() +
      theme_minimal() +
      theme(
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank()
      ) +
      labs(title = title)
    
    if (scale_mode == "global") {
      p <- p + scale_fill_viridis_c(limits = global_limits)
    } else {
      p <- p + scale_fill_viridis_c()
    }
    
    return(p)
  }
  
  plots <- Map(make_heatmap, matrices, names(matrices))
  combined_plot <- patchwork::wrap_plots(plots)
  
  # -------------------------------
  # 5. Save to file
  # -------------------------------
  ggsave(filename = output_file,
         plot = combined_plot,
         width = width,
         height = height,
         dpi = dpi)
  
  message("Saved heatmap figure to: ", output_file)
}


write_matrices = function(
  matrices
) {

}
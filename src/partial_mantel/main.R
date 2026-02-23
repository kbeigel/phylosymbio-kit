# ============================================================================
# Project: Partial Mantel test
# Script: partial_mantel.R
#
# Purpose:
#   - Load and clean data
#   - Run partial Mantel analyses
#   - Generate all figures and tables
#
# Inputs:
#   - 
#
# Outputs:
#   - results/model_output.rds
#   - figures/figure1.pdf
#
# Usage:
#   source("01_run_analysis.R")
#
# ============================================================================


suppressPackageStartupMessages(library('optparse'))

option_list = list(
  make_option(
    c("-v", "--version"),
    type = "character",
    help = "Version name",
    metavar = "STRING"
  ),
  make_option(
    c("-H", "--host_name"),
    type = "character",
    help = "Host name",
    metavar = "STRING"
  ),
  make_option(
    c("-M", "--microbiome_name"),
    type = "character",
    help = "Microbiome name",
    metavar = "STRING"
  ),
  make_option(
    c("-m", "--metadata_file"),
    type = "character",
    help = "Metadata file with geography coordinates",
    metavar = "FILE"
  ),
  make_option(
    c("-s", "--species_subset"),
    type = "character",
    help = "List of taxa to subset.",
    metavar = "FILE",
    default = NULL
  )
)

parser = OptionParser(option_list = option_list)
opts = parse_args(parser)

print(opts)

# Set up session
# ---------------------------------------------------------------------------
set.seed(42)
# ---------------------------------------------------------------------------

# Packages
# ---------------------------------------------------------------------------
packages = c(
  'optparse',
  'tidyr',
  'tidyverse',
  'ggplot2',
  'vegan',
  'phangorn',
  'geosphere'
)

invisible(
  lapply(
    packages,
    function(pkg) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        stop(sprintf("Package '%s' is not installed", pkg))
      }
      suppressPackageStartupMessages(
        library(pkg, character.only = TRUE)
      )
    }
  )
)
# ---------------------------------------------------------------------------

# Source scripts
# ---------------------------------------------------------------------------
source('src/partial_mantel/utils.R')
source('src/R/utils.R')
# ---------------------------------------------------------------------------

# Load data
# ---------------------------------------------------------------------------
log_message('Loading data.', level = "INFO")
project_name = paste0(opts$host_name, '_', opts$microbiome_name)
key_file = paste0('output/', opts$version, '/protest/', project_name, '/', project_name, '__host-microbiome_key.txt')
metadata_file = opts$metadata_file
host_cophenetic_file = paste0('output/', opts$version, '/protest/', project_name, '/', project_name, '__host_cophenetic-distances.txt')
microbiome_dist_file = paste0('output/', opts$version, '/protest/', project_name, '/', project_name, '__microbiome_distances.txt')

# Read in key from the protest analysis
key = read.table(
    file = key_file,
    sep = '\t',
    header = TRUE
) %>% select(host_ID, mb_ID)

# Read in metadata file
metadata_raw = read.csv(
    file = opts$metadata_file,
    header = TRUE, 
    row.names = 1
)

metadata = metadata_raw %>%
    filter(mb_id %in% key$mb_ID)

if (!is.null(opts$species_subset)) {
  species_list = strsplit(opts$species_subset, ",")[[1]]
  metadata = metadata %>%
    filter(species %in% species_list)

  project_name = paste0(project_name, '_', gsub(',', '_', opts$species_subset))
  log_message(sprintf('Keeping species: %s', species_list), level = "INFO")
}
# ---------------------------------------------------------------------------

###############################################################################
######################## HOST COPHENETIC DISTANCE #############################
###############################################################################

# Load cophenetic distances 
host_cophenetic = read.table(
    file = host_cophenetic_file
)

if (identical(rownames(host_cophenetic), metadata$mb_id)) {
  message('Host taxa and metadata table match.')
} else if (identical(sort(rownames(host_cophenetic)), sort(metadata$mb_id))) {
  message('Host taxa and metadata table match but are not properly ordered. Sorting.')
  host_cophenetic = host_cophenetic[
    metadata$mb_id,
    metadata$mb_id
  ]
  if (identical(rownames(host_cophenetic), metadata$mb_id)) {
    message('Taxa sorted in host cophenetic table to match metadata table.')
    message(paste0('Row names: ', paste0(rownames(host_cophenetic), collapse = ', ')))
    message(paste0('Col names: ', paste0(colnames(host_cophenetic), collapse = ', ')))
  }
} else {
  message('Microbiome taxa and metadata table DO NOT MATCH. Subsetting microbiome matrix to metadata IDs.')
  host_cophenetic = host_cophenetic[
    metadata$mb_id,
    metadata$mb_id
  ]
}
###############################################################################
###############################################################################

###############################################################################
############################ MICROBIOME DISTANCE ##############################
###############################################################################
microbiome_dist = read.table(
    file = microbiome_dist_file
)

if (identical(rownames(microbiome_dist), metadata$mb_id)) {
    message('Microbiome taxa and metadata table match.')
} else if (identical(sort(rownames(microbiome_dist)), sort(metadata$mb_id))) {
    message('Microbiome taxa and metadata table match but are not properly ordered. Sorting.')
    microbiome_dist = microbiome_dist[
        metadata$mb_id,
        metadata$mb_id
    ]
} else {
    message('Microbiome taxa and metadata table DO NOT MATCH. Subsetting microbiome matrix to metadata IDs.')
    microbiome_dist = microbiome_dist[
        metadata$mb_id,
        metadata$mb_id
    ]
}

if (identical(rownames(microbiome_dist), metadata$mb_id)) {
    message('Taxa sorted in microbiome dist table to match metadata table.')
    message(paste0('Row names: ', paste0(rownames(microbiome_dist), collapse = ', ')))
    message(paste0('Col names: ', paste0(colnames(microbiome_dist), collapse = ', ')))
}
###############################################################################
###############################################################################

###############################################################################
# Geography stuff
###############################################################################
# Get distances and then divide by 1000 to get km
log_message('Loading geographic data.', level = "INFO")
geo_dist = geosphere::distm(
    cbind(
        as.numeric(metadata$lon),
        as.numeric(metadata$lat)
    ), 
    fun = geosphere::distGeo
) / 1000
row.names(geo_dist) = metadata$mb_id
colnames(geo_dist) = metadata$mb_id
###############################################################################
###############################################################################
# ---------------------------------------------------------------------------

# Make a list of all the matrices
# ---------------------------------------------------------------------------log_message('Loading data.', level = "INFO")
log_message('Making a list of the matrices.', level = "INFO")
matrix_list = list(
  microbiome = microbiome_dist,
  hostphylo = host_cophenetic,
  geo = geo_dist
)

check_matrix_names(
  matrices = matrix_list
)
# ---------------------------------------------------------------------------

# Run Mantel and partial Mantel for all combinations with all taxa
# ---------------------------------------------------------------------------
run_all_partial_mantels(
  project_name = project_name,
  matrices = matrix_list,
  matrix_names = names(matrix_list),
  mantel_method = 'pearson',
  permutations = 9999,
  output_dir = paste0('output/', opts$version, '/mantel/', project_name)
)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# plot_distance_heatmaps(
#   matrices = matrix_list,
#   output_file = paste0(
#     'output/', opts$version, '/mantel/', project_name, '/', project_name, '__heatmap.png'
#   )
# )
# ---------------------------------------------------------------------------
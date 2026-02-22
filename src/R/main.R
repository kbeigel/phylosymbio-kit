# ============================================================================
# Project: Phylogeny of XYZ
# Script: 01_run_analysis.R
#
# Purpose:
#   - Load data
#   - Run statistical analyses
#   - Generate all figures and tables
#
# Inputs:
#   - data/clean_data.csv
#
# Outputs:
#   - results/model_output.rds
#   - figures/figure1.pdf
#
# Usage:
#   source("01_run_analysis.R")
#
# ============================================================================


# # Project configs
# # ---------------------------------------------------------------------------
# project_name = ''
# host_name = ''
# microbiome_name = ''
# # ---------------------------------------------------------------------------

# # Input files
# # ---------------------------------------------------------------------------
# # RAxML best ML tree with support values
# opts$tree_file = paste0(
#   'output/v2/raxml-ng/',
#   'TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat_v2',
#   '.raxml.support'
# )

# # icrobiome table
# microbiome_file = paste0(
#   'input/Microbiome/',
#   'five species rarefied to 1280/five1280-distance-matrix.tsv'
# )

# ## TEXT FILE WITH COLUMNS SPECIFYING NAMES AND METADATA:
# # 1. colony ID, 2. host species, 3. host code, 4. microbiome code
# mapping_file = paste0(
#   'input/metadata/', 
#   '5spp_mapping_ambiome.txt'
# )

# # Taxa to drop from the ant tree
# ant_opts$taxa_exclusion_file = paste0(
#   'input/metadata/antDNA_fungusMicrobiome__taxa_exclusions.txt'
# )

# outgroup = paste0(
#   'Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12'
# )
# # ---------------------------------------------------------------------------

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
    c("-t", "--tree_file"),
    type = "character",
    default = "PROJECT_NAME_VERSION.raxml.support",
    help = "Tree file (output from RAxML)",
    metavar = "FILE"
  ),
  make_option(
    c("-m", "--microbiome_file"),
    type = "character",
    default = "microbiome-distance-matrix.tsv",
    help = "Microbiome file",
    metavar = "FILE"
  ),
  make_option(
    c("-k", "--mapping_file"),
    type = "character",
    default = "metadata/mapping.tsv",
    help = "Metadata key mapping file",
    metavar = "FILE"
  ),
  make_option(
    c("-x", "--taxa_exclusion_file"),
    type = "character",
    default = "metadata/taxa_exclusions.txt",
    help = "Metadata mapping file",
    metavar = "FILE"
  ),
  make_option(
    c("-o", "--outgroup"),
    type = "character",
    help = "Outgroup name",
    metavar = "STRING"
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
  'tidyverse',
  'ggplot2',
  'ape',
  'phytools',
  'vegan',
  'phangorn',
  'phylotools'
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
source('src/R/utils.R')
# ---------------------------------------------------------------------------

# FUNCTIONS
# ---------------------------------------------------------------------------
check_dimensions = function(rows, cols) {
  if (length(cols) == length(rows)) {
    size = length(rows)
    cat("Column length:", size)
    return(size)
  } else {
    print("ERROR: List of row names and list of column names are not equal.")
  }
}
# ---------------------------------------------------------------------------

# Set additional variables
# ---------------------------------------------------------------------------
project_name = paste0(opts$host_name, '_', opts$microbiome_name)
output_dir = paste0('output/', opts$version, '/protest/', project_name, '/')
outfile_base = paste0(output_dir, project_name)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
# ---------------------------------------------------------------------------

# Load files
# ---------------------------------------------------------------------------
# Import full tree of five species as CLASS PHYLO
tree_orig = read.tree(
  file = opts$tree_file
)

tree_taxa_exclusions = read.table(
  file = opts$taxa_exclusion_file
) %>% pull(V1)

# Import microbiome data
microbiome = read.table(
  file = opts$microbiome_file,
  sep = '\t',
  header = TRUE,
  row.names = 1
)

mapping = read.table(
  file = opts$mapping_file,
  sep = '\t',
  header = TRUE
)
# ---------------------------------------------------------------------------

# Clean up tree
# ---------------------------------------------------------------------------
# Drop tips
tree_orig = drop.tip(
  tree_orig,
  c(opts$outgroup, tree_taxa_exclusions)
)
# ---------------------------------------------------------------------------

# Filter mapping file
# ---------------------------------------------------------------------------
data_key = mapping %>%
  filter(!NAME %in% tree_taxa_exclusions) %>%
  filter(!CODE_MBIOME %in% tree_taxa_exclusions)
# ---------------------------------------------------------------------------

# Clean up microbiome table
# ---------------------------------------------------------------------------
mbiome_dist = microbiome[data_key$CODE_MBIOME, data_key$CODE_MBIOME]
# ---------------------------------------------------------------------------

# Match codes on tree with mbiome codes, make ant tree names == mb_ID
# ---------------------------------------------------------------------------
assoc_key = data.frame(
  host_ID = data_key$NAME,
  mb_ID = data_key$CODE_MBIOME
)

tree = phylotools::sub.taxa.label(
  tree = tree_orig,
  dat = assoc_key
)
# ---------------------------------------------------------------------------

# Get vectors of host and microbiome IDs
# ---------------------------------------------------------------------------
# Get colony names (Column 1)
colony_id_list = (data_key[, 1])

# Get host species (Column 2)
host_sp_list = (data_key[, 2])

# Get host codes (Column 3)
host_id_list = (data_key[, 3])

# Get symbiont codes (Column 4)
mb_id_list = (data_key[, 4])
# ---------------------------------------------------------------------------

# Identity matrix
# ---------------------------------------------------------------------------
size = check_dimensions(
  assoc_key$host_ID,
  assoc_key$mb_ID
)

# Build an identity matrix where associations between hosts
assoc_matrix = diag(size)

rownames(assoc_matrix) = assoc_key$host_ID
colnames(assoc_matrix) = assoc_key$mb

write.table(
  x = assoc_key,
  file = paste0(outfile_base, "__host-microbiome_key.txt"),
  quote = FALSE,
  sep = "\t",
  col.names = NA
)

write.table(
  x = assoc_matrix,
  file = paste0(outfile_base, "__host-microbiome_matrix.txt"),
  quote = FALSE,
  sep = "\t",
  col.names = NA
)
# ---------------------------------------------------------------------------

# Get cophenetic distances from host tree
# ---------------------------------------------------------------------------
cophenetic_dist = cophenetic(tree)
# ---------------------------------------------------------------------------

# Order matrix so rows and cols are in the same order
# ---------------------------------------------------------------------------
col_order = colnames(mbiome_dist)
row_order = rownames(mbiome_dist)

cophenetic_dist = cophenetic_dist[row_order, col_order]

write.table(
  x = cophenetic_dist,
  file = paste0(outfile_base, "__host_cophenetic-distances.txt"),
  quote = FALSE,
  sep = "\t",
  col.names = NA
)
# ---------------------------------------------------------------------------

##############################################################################
############## Procrustes superimposition using PROTEST (vegan) ##############
##############################################################################

############################# PROCRUSTES #####################################
# Procrustes test
# ---------------------------------------------------------------------------
host_mbiome_proc = procrustes(
  X = cophenetic_dist,
  Y = mbiome_dist,
  scale = TRUE,
  symmetric = FALSE
)

capture.output(
  host_mbiome_proc,
  file = paste0(outfile_base, "__procrustes_results.txt")
)

capture.output(
  summary(host_mbiome_proc),
  file = paste0(outfile_base, "__procrustes_summary.txt")
)
# ---------------------------------------------------------------------------

# Plot out error plots
# ---------------------------------------------------------------------------
fxn_pdf_and_png(
  plot_fxn = function() {
    plot(host_mbiome_proc, kind = 1, type = "text")
  },
  file = paste0(outfile_base, '__procrustes_errorPlot1'),
  width = 8,
  height = 8
)

fxn_pdf_and_png(
  plot_fxn = function() {
    plot(host_mbiome_proc, kind = 2)
  },
  file = paste0(outfile_base, '__procrustes_errorPlot2'),
  width = 8,
  height = 8
)
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------

############################### PROTEST ######################################
# ---------------------------------------------------------------------------
host_mbiome_prot = protest(
  X = cophenetic_dist,
  Y = mbiome_dist,
  permutation = how(nperm = 999)
)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
capture.output(
  host_mbiome_prot,
  file = paste0(outfile_base, "__protest_results.txt")
)

capture.output(
  summary(host_mbiome_prot),
  file = paste0(outfile_base, "__protest_summary.txt")
)
# ---------------------------------------------------------------------------

# Plot out error plots
# ---------------------------------------------------------------------------
fxn_pdf_and_png(
  plot_fxn = function() {
    plot(host_mbiome_prot, kind = 1, type = "text")
  },
  file = paste0(outfile_base, '__protest_errorPlot1'),
  width = 8,
  height = 8
)

fxn_pdf_and_png(
  plot_fxn = function() {
    plot(host_mbiome_prot, kind = 2)
  },
  file = paste0(outfile_base, '__protest_errorPlot2'),
  width = 8,
  height = 8
)
# ---------------------------------------------------------------------------
##############################################################################

##############################################################################
############################## TREE OUTPUT ###################################
##############################################################################

# Host tree with updated tip labels
# ---------------------------------------------------------------------------
write.tree(
  tree,
  file = paste0(outfile_base, "__host__", opts$host_name, "_ML_tree.tre")
)

fxn_pdf_and_png(
  plot_fxn = function() {
    plot(tree)
  },
  file = paste0(outfile_base, "__host__", opts$host_name, "_ML_tree"),
  width = 8,
  height = 8
)
# ---------------------------------------------------------------------------

# Microbiome UPGMA tree
# ---------------------------------------------------------------------------
mbiome_UPGMA = upgma(mbiome_dist)

write.tree(
  mbiome_UPGMA,
  file = paste0(outfile_base, "__microbiome__", opts$host_name, "_UPGMA_tree.tre")
)

fxn_pdf_and_png(
  plot_fxn = function() {
    plot(mbiome_UPGMA, main = "UPGMA")
  },
  file = paste0(outfile_base, "__microbiome__", opts$host_name, "_UPGMA_tree"),
  width = 8,
  height = 8
)
# ---------------------------------------------------------------------------

# ############################################################################
# Build an identity matrix
# ---------------------------------------------------------------------------
id_matrix = diag(size)

rownames(id_matrix) = assoc_key$host_ID
colnames(id_matrix) = assoc_key$mb_ID
# ---------------------------------------------------------------------------

# Write
# ---------------------------------------------------------------------------
write.table(
  x = id_matrix,
  file = paste0(outfile_base, "__identity_matrix.txt"),
  quote = FALSE,
  sep = "\t",
  col.names = NA
)
# ---------------------------------------------------------------------------
# ############################################################################

##############################################################################
##################### COPHYLO PDF OUTPUT #####################################
##############################################################################
# ---------------------------------------------------------------------------
assoc_matrix = data.frame(
  V1 = rownames(id_matrix),
  V2 = colnames(id_matrix)
)

cophy = cophylo(
  tree_orig,
  mbiome_UPGMA,
  assoc = assoc_matrix,
  rotate = TRUE
)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
fxn_pdf_and_png(
  plot_fxn = function() {
    plot(cophy)
    nodelabels.cophylo(
      cophy$trees[[1]]$node.label,
      1:cophy$trees[[1]]$Nnode + Ntip(cophy$trees[[1]]),
      which = "left",
      frame = "none",
      cex = 1,
      adj = c(1.0, -0.2)
    )
  },
  filename = paste0(outfile_base, "__cophylo"),
  width = 12,
  height = 12
)
# ---------------------------------------------------------------------------
##############################################################################
##############################################################################
##############################################################################


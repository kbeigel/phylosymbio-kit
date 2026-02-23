# Install renv
install.packages('renv')

# Set up renv for R
renv::init()

# List of packages
pkgs = c(
    'tidyverse',
    'ggplot2',
    'remotes',
    'devtools',
    'ape',
    'vegan',
    'phangorn',
    'phytools'
)

# Install packages
lapply(pkgs, install.packages)

# Install phylotools
devtools::install_github("helixcn/phylotools", build_vignettes = FALSE)

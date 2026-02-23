#!/bin/bash

while getopts "i:r:v:o:" opt; do
    case "$opt" in
        i) input_dir="$OPTARG" ;;
        r) results_name="$OPTARG" ;;
        v) version="$OPTARG" ;;
        o) outgroup="$OPTARG" ;;
        *) 
            echo "Usage: $0 -i input_dir -r results_name -v version -o outgroup"
            exit 1
            ;;
    esac
done

# bash src/phylogeny/amas_concatenation.sh \
#     -i "$input_dir" \
#     -r "$results_name" \
#     -v "$version"

# bash src/phylogeny/iqtree2_max_likelihood.sh \
#     -r "$results_name" \
#     -v "$version" \
#     -o "$outgroup"

# bash src/phylogeny/run_modeltest.sh \
#     -i "$input_dir" \
#     -r "$results_name" \
#     -v "$version"

# bash src/phylogeny/run_raxml.sh \
#     -i "$input_dir" \
#     -r "$results_name" \
#     -v "$version" \
#     -o "$outgroup"

bash src/run_phylosymbiosis.sh \
    -v "$version"
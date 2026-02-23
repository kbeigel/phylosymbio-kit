#!/bin/bash

while getopts "v:" opt; do
    case "$opt" in
        v) version="$OPTARG" ;;
        *) 
            echo "Usage: $0 -v version"
            exit 1
            ;;
    esac
done

VERSION=${version}

mkdir -p output/${VERSION}/protest/logs/
mkdir -p output/${VERSION}/topological_congruence/logs/
mkdir -p output/${VERSION}/mantel/logs/

# Ant microbiome
# ---------------------------------------------------------------------------------------------------------------------------------------------
# Protest and procrustes
Rscript src/protest/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --tree_file output/${VERSION}/raxml-ng/TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat_${VERSION}.raxml.support \
    --microbiome_file input/Microbiome/five_species_rarefied_to_1280/five1280-distance-matrix.tsv \
    --mapping_file input/metadata/5spp_mapping_ambiome.txt \
    --taxa_exclusion_file input/metadata/antDNA_antMicrobiome__taxa_exclusions.txt \
    --outgroup Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12 \
    > output/${VERSION}/protest/logs/protest__antDNA_antMicrobiome__${VERSION}.log 2>&1

# Topological congruence
python3 src/topology/topological_congruence_custom.py \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --num_random_trees 10000 \
    > output/${VERSION}/topological_congruence/logs/topo_congruence__antDNA_antMicrobiome__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    > output/${VERSION}/mantel/logs/mantel__antDNA_antMicrobiome__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    --species_subset arizonensis,pomonae,smithi \
    > output/${VERSION}/mantel/logs/mantel__antDNA_antMicrobiome__arizonensis_pomonae_smithi__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    --species_subset septentrionalis,turrifex \
    > output/${VERSION}/mantel/logs/mantel__antDNA_antMicrobiome__septentrionalis_turrifex__${VERSION}.log 2>&1
# ---------------------------------------------------------------------------------------------------------------------------------------------

# Fungus microbiome
# ---------------------------------------------------------------------------------------------------------------------------------------------
# Protest and procrustes
Rscript src/protest/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --tree_file output/${VERSION}/raxml-ng/TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat_${VERSION}.raxml.support \
    --microbiome_file input/Microbiome/five_species_rarefied_to_1280/five1280-distance-matrix.tsv \
    --mapping_file input/metadata/5spp_mapping_fmbiome.txt \
    --taxa_exclusion_file input/metadata/antDNA_fungusMicrobiome__taxa_exclusions.txt \
    --outgroup Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12 \
    > output/${VERSION}/protest/logs/protest__antDNA_fungusMicrobiome__${VERSION}.log 2>&1

# Topological congruence
python3 src/topology/topological_congruence_custom.py \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --num_random_trees 10000 \
    > output/${VERSION}/topological_congruence/logs/topo_congruence__antDNA_fungusMicrobiome__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    > output/${VERSION}/mantel/logs/mantel__antDNA_fungusMicrobiome__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    --species_subset arizonensis,pomonae,smithi \
    > output/${VERSION}/mantel/logs/mantel__antDNA_fungusMicrobiome_arizonensis_pomonae_smithi__${VERSION}.log 2>&1

Rscript src/partial_mantel/main.R \
    --version ${VERSION} \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --metadata_file input/metadata/5spp_metadata.csv \
    --species_subset septentrionalis,turrifex \
    > output/${VERSION}/mantel/logs/mantel__antDNA_fungusMicrobiome_septentrionalis_turrifex__${VERSION}.log 2>&1
# ---------------------------------------------------------------------------------------------------------------------------------------------

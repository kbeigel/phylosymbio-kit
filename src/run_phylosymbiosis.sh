#!/bin/bash

# Ant microbiome
Rscript src/R/main.R \
    --version v2 \
    --host_name antDNA \
    --microbiome_name antMicrobiome \
    --tree_file output/v2/raxml-ng/TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat_v2.raxml.support \
    --microbiome_file input/Microbiome/five_species_rarefied_to_1280/five1280-distance-matrix.tsv \
    --mapping_file input/metadata/5spp_mapping_ambiome.txt \
    --taxa_exclusion_file input/metadata/antDNA_antMicrobiome__taxa_exclusions.txt \
    --outgroup Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12

# Fungus microbiome
Rscript src/R/main.R \
    --version v2 \
    --host_name antDNA \
    --microbiome_name fungusMicrobiome \
    --tree_file output/v2/raxml-ng/TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat_v2.raxml.support \
    --microbiome_file input/Microbiome/five_species_rarefied_to_1280/five1280-distance-matrix.tsv \
    --mapping_file input/metadata/5spp_mapping_fmbiome.txt \
    --taxa_exclusion_file input/metadata/antDNA_fungusMicrobiome__taxa_exclusions.txt \
    --outgroup Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12

# Topological congruence

# Topological congruence

# Topological congruence

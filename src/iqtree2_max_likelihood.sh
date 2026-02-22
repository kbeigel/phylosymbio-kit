#!/bin/bash

while getopts "r:v:o" opt; do
    case $opt in
        i) input_dir=$OPTARG ;;
        r) results_name=$OPTARG ;;
        v) version=$OPTARG ;;
        o) outgroup=$OPTARG ;;
        *) echo "Invalid option" ;;
    esac
done

# -s concatenated.fasta	Input alignment
# -p partitions.txt	Partition file
# -m MFP	ModelFinder Plus: IQ-TREE will pick the best substitution model per partition
# -bb 1000	Ultrafast bootstrap with 1000 replicates
# -nt AUTO	Automatically use all available CPU threads

FASTA_FILE=output/${version}/concatenation/${results_name}_${version}_oneline.fasta
PARTITION_FILE=output/${version}/concatenation/${results_name}_${version}__partitions_iqtree.txt
OUTGROUP=${outgroup}

OUTDIR=output/${version}/iqtree2/
LOGDIR=${OUTDIR}/logs
PREFIX=${OUTDIR}/

mkdir -p ${OUTDIR}
mkdir -p ${LOGDIR}

# v2: 200 runs and no specified outgroup
iqtree2 \
    -s ${FASTA_FILE} \
    -st DNA \
    -spp ${PARTITION_FILE} \
    --prefix ${OUTDIR}/${results_name}__IQTREE2__${version} \
    --runs 1000 \
    -m MFP \
    -B 1000 \
    -T AUTO \
    > ${LOGDIR}/iqtree2_max_likelihood.log 2>&1
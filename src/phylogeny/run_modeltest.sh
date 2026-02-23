#!/bin/bash

while getopts "i:r:v:" opt; do
    case $opt in
        i) input_dir=$OPTARG ;;
        r) results_name=$OPTARG ;;
        v) version=$OPTARG ;;
        *) echo "Invalid option" ;;
    esac
done

# Script for running modeltest on partitioned alignment
INDIR=${input_dir}
VERSION=${version}
INFILE_BASE=${results_name}

# inputs
ALIGNMENT=output/${VERSION}/concatenation/${INFILE_BASE}_${VERSION}__oneline.fasta
PARTITION_FILE=output/${VERSION}/concatenation/${INFILE_BASE}_${VERSION}__partitions_iqtree.txt

# outputs
OUTDIR=output/${VERSION}/modeltest/
LOGDIR=${OUTDIR}/logs/
OUTFILE=${OUTDIR}/${results_name}_${VERSION}__partition_raxml

mkdir -p ${OUTDIR}
mkdir -p ${LOGDIR}

# ModelTest NG
# https://github.com/ddarriba/modeltest?tab=readme-ov-file
# -i --input filename Input MSA file in FASTA or PHYLIP format. Check section 5.1
# -o --output filename Pipes the output into a file
# -q --partitions filename       Partitions filename in RAxML format. 
# -h --model-het [uigfh] Sets the candidate models rate heterogeneity
        # u: *Uniform
        # i: *Proportion of invariant sites (+I)
        # g: *Discrite Gamma rate categories (+G)
        # f: *Both +I and +G (+I+G)
        # r: Free rate models (+R)
        # * included by default
# -f --frequencies [ef] Sets the candidate models frequencies
        # e: Estimated - maximum likelihood (DNA) / empirical (AA)
        # f: Fixed - equal (DNA) / model defined (AA)

~/modeltest/bin/modeltest-ng \
    --input ${ALIGNMENT} \
    --partitions ${PARTITION_FILE} \
    --model-het uigfr \
    --frequencies ef \
    --output ${OUTFILE} \
    > ${LOGDIR}/run_modeltest.log 2>&1
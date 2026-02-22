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

INDIR=${input_dir}
VERSION=${version}
INFILE_BASE=${results_name}

# inputs
ALIGNMENT=output/${VERSION}/concatenation/${INFILE_BASE}_${VERSION}.phy
PARTITION_FILE=output/${VERSION}/modeltest/${INFILE_BASE}_${VERSION}__partition_raxml.part.aicc

# outputs
OUTDIR=output/${VERSION}/raxml-ng/
LOGDIR=${OUTDIR}/logs/
OUTFILE_BASE=${OUTDIR}/${results_name}_${VERSION}

ML_OUTFILE=${OUTDIR}/${results_name}_${VERSION}.ML1000
BS_OUTFILE=${OUTDIR}/${results_name}_${VERSION}.BS1000
FINAL_OUTFILE=${OUTDIR}/${results_name}_${VERSION}.ML1000.BS1000

mkdir -p ${OUTDIR}
mkdir -p ${LOGDIR}

# params


# Maximum likelihood trees
raxml-ng \
    --search \
    --tree pars{500},rand{500} \
    --prefix "${OUTFILE_BASE}" \
    --msa "${ALIGNMENT}" \
    --model "${PARTITION_FILE}" \
    --data-type DNA \
    --outgroup ${outgroup} \
    --seed 3456 \
    --threads 2 \
    --log VERBOSE \
    > ${LOGDIR}/run_raxml_ml-search.log 2>&1

# Boostrapping
raxml-ng \
    --bootstrap \
    --bs-trees 1000 \
    --prefix "${OUTFILE_BASE}" \
    --msa "${ALIGNMENT}" \
    --model "${OUTFILE_BASE}.raxml.bestModel" \
    --data-type DNA \
    --outgroup ${outgroup} \
    --seed 3456 \
    --threads 2 \
    --log VERBOSE \
    > ${LOGDIR}/run_raxml_bootstrap.log 2>&1

raxml-ng \
    --support \
    --tree "${OUTFILE_BASE}.raxml.bestTree" \
    --bs-trees "${OUTFILE_BASE}.raxml.bootstraps" \
    --prefix "${OUTFILE_BASE}" \
    --seed 3456 \
    --threads 2 \
    --log VERBOSE \
    > ${LOGDIR}/run_support_tree.log 2>&1
    
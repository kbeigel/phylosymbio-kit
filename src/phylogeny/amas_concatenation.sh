#!/bin/bash

while getopts "i:r:v:" opt; do
    case $opt in
        i) input_dir=$OPTARG ;;
        r) results_name=$OPTARG ;;
        v) version=$OPTARG ;;
        *) echo "Invalid option" ;;
    esac
done

# Script for running amas to make a concatenated alignment and 
# perform maximum likelihood tree analysis.
INDIR=${input_dir}
VERSION=${version}
OUTFILE=${results_name}_${VERSION}

# outputs
OUTDIR=output/${VERSION}/concatenation/
LOGDIR=${OUTDIR}/logs/

mkdir -p ${OUTDIR}
mkdir -p ${LOGDIR}

python3 src/phylogeny/amas_concat.py \
  ${INDIR} \
  ${OUTDIR} \
  ${OUTFILE} \
  > ${LOGDIR}/amas_concatenation.log 2>&1

# python3 src/make_concat_oneline.py \
#   ${OUTDIR}/${OUTFILE}_${VERSION}.fasta \
#   ${OUTDIR}/${OUTFILE}_oneline.fasta \
#   > ${LOGDIR}/make_concat_oneline.log 2>&1

seqmagick convert \
  ${OUTDIR}/${OUTFILE}__oneline.fasta \
  ${OUTDIR}/${OUTFILE}.phy \
  --output-format phylip-relaxed \
  > ${LOGDIR}/seqmagick_convert.log 2>&1


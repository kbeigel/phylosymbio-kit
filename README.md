# Phylosymbiosis

## SET UP

### Set up python environment
```bash
# Make and activate venv
python -m venv .venv
source .venv/bin/activate

# Upgrade pip
pip install --upgrade pip

# Instlal packages from freeze file
pip install -r src/setup/requirements.txt
```

### Set up R environment
```bash
# Install libraries needed for some R packages
bash src/setup/R_setup.sh

# Initial setup
# Rscript src/setup/setup_initial.R

# Restore renv
Rscript src/setup/setup_restore.R
```

### Set up toplogical congruence script (git clone)
```bash
bash src/setup/topo_congruence_setup.sh
```
---

## Analysis

### VERSION 1
Version 1 was testing and had incomplete results.

### VERSION 2
This version has JNS160525-1 and JNS160525-3 removed.
```bash
bash src/run.sh \
    -i input/TaTpTsMtTi_with_Sericomyrmex/Alignment_v2 \
    -r TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat \
    -v v2 \
    -o Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12
```

### VERSION 3
This version has JNS160525-1, JNS160525-3 and KK160530-3 removed.
```bash
bash src/run.sh \
    -i input/TaTpTsMtTi_with_Sericomyrmex/Alignment_v3 \
    -r TaTpTsMtTi__Sericomyrmex_outgroup__MEGA11_ClustalW_alignment__Ef1a_LWR_Wg_concat \
    -v v3 \
    -o Sericomyrmex_parvulus_voucher_USNM_JSC051026-01-LS12
```


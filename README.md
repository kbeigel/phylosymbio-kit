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

## Example

```bash
bash src/run.sh \
    -i input/MultiSpecies_MultiGene_with_OutgroupName/Alignment \
    -r MultiSpecies_MultiGene_Alginment \
    -v v0 \
    -o OutgroupName
```


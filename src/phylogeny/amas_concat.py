#!/usr/bin/env python3
"""
Portable AMAS concatenation script with IQ-TREE-compatible partitions.

Usage:
    python3 amas_concat.py <input_dir> <output_dir> <output_basename>
"""

import sys
import os
import subprocess
import glob
from Bio import SeqIO

if len(sys.argv) != 4:
    sys.exit("Usage: python3 amas_concat.py <input_dir> <output_dir> <output_basename>")

input_dir = sys.argv[1]
output_dir = sys.argv[2]
outfile_base = sys.argv[3]

# Ensure output directory exists
os.makedirs(output_dir, exist_ok=True)

# Find AMAS.py dynamically
try:
    import amas
    amas_path = os.path.join(os.path.dirname(amas.__file__), "AMAS.py")
except ModuleNotFoundError:
    amas_path = os.path.join(os.path.dirname(__file__), "AMAS.py")

if not os.path.exists(amas_path):
    sys.exit("ERROR: AMAS.py not found. Place it in the same folder or install amas.")

# Collect all input FASTA files
fasta_files = sorted(glob.glob(os.path.join(input_dir, "*.fas")))
if not fasta_files:
    sys.exit(f"No FASTA files found in {input_dir}")

# Paths for outputs
concat_fasta = os.path.join(output_dir, f"{outfile_base}.fasta")
partitions_raxml = os.path.join(output_dir, f"{outfile_base}__partitions.txt")
concat_fasta_oneline = os.path.join(output_dir, f"{outfile_base}__oneline.fasta")
partitions_iqtree = os.path.join(output_dir, f"{outfile_base}__partitions_iqtree.txt")

# Build the AMAS command
cmd = [
    "python3", amas_path, "concat",
    "-i"
] + fasta_files + [
    "-f", "fasta",
    "-d", "dna",
    "-t", concat_fasta,
    "-p", partitions_raxml
]

# Run AMAS
print("Running AMAS concatenation...")
print(" ".join(cmd))
result = subprocess.run(cmd)
if result.returncode != 0:
    sys.exit(f"AMAS failed with code {result.returncode}")
print("Concatenation complete!")

# Convert concatenated FASTA to single-line sequences for IQ-TREE
print("Converting concatenated FASTA to single-line sequences...")
with open(concat_fasta_oneline, "w") as out_handle:
    for record in SeqIO.parse(concat_fasta, "fasta"):
        out_handle.write(f">{record.id}\n{str(record.seq)}\n")
print(f"Single-line FASTA written to {concat_fasta_oneline}")

# Convert AMAS partitions to IQ-TREE-compatible format with "DNA, " prefix
print("Converting partition file to IQ-TREE-compatible format...")
with open(partitions_raxml) as in_handle, open(partitions_iqtree, "w") as out_handle:
    for line in in_handle:
        line = line.strip()
        if not line:
            continue
        # Ensure the line starts with 'DNA, '
        if not line.startswith("DNA, "):
            # Remove any leading type if present and add "DNA, "
            if "=" in line:
                part_name = line.split("=")[0].strip()
                rest = line.split("=",1)[1].strip()
                line = f"DNA, {part_name} = {rest}"
            else:
                line = f"DNA, {line}"
        out_handle.write(line + "\n")
print(f"IQ-TREE partition file written to {partitions_iqtree}")

print("Done! Outputs ready for IQ-TREE:")
print(f"  FASTA: {concat_fasta_oneline}")
print(f"  Partitions: {partitions_iqtree}")

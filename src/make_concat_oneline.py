from Bio import SeqIO
import sys

infile = sys.argv[1]
outfile = sys.argv[2]

with open(outfile, "w") as out:
    for rec in SeqIO.parse(infile, "fasta"):
        out.write(f">{rec.id}\n{str(rec.seq)}\n")

print(f"Single-line FASTA written to {outfile}")
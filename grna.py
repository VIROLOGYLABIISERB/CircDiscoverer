#!/home/aclab/miniconda3/bin/python3

from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path

# Find all input FASTA files
INPUT_FILES = sorted(Path(".").glob("*.50bp.fa"))

if not INPUT_FILES:
    print("No .50bp.fa files found!")

for fasta_file in INPUT_FILES:

    print(f"Processing {fasta_file}")

    # Extract gene name
    suffix = ".backsplice.50bp.fa"

    if fasta_file.name.endswith(suffix):
        gene = fasta_file.name[:-len(suffix)]
    else:
        gene = fasta_file.name[:-len(".50bp.fa")]

    print(f"Gene: {gene}")

    # Temporary files for 16 different starting positions
    temp_files = []

    # Extract 23 nt sequences from positions 5 to 20
    for start in range(5, 21):

        temp_file = Path(f"{gene}_{start-4}.sgrna.fa")
        temp_files.append(temp_file)

        with open(temp_file, "w") as out:

            for record in SeqIO.parse(fasta_file, "fasta"):

                seq = str(record.seq).upper()

                # Extract 23 nt from the selected position
                sgrna = seq[start-1:start-1+23]

                out.write(f">{record.description}\n")
                out.write(f"{sgrna}\n")

    # Merge all 16 files in the same lexical order as Bash glob
    merged_file = Path(f"{gene}_sgrna.fa")

    with open(merged_file, "w") as out:

        for temp_file in sorted(temp_files, key=lambda p: p.name):

            with open(temp_file) as inp:
                out.write(inp.read())

    # Remove temporary files
    for temp_file in temp_files:
        temp_file.unlink()

    print(f"Combined sgRNA file: {merged_file}")

    # Generate reverse complement
    comp_file = Path(f"{gene}_comp.sgrna.fa")

    with open(merged_file) as inp, open(comp_file, "w") as out:

        for record in SeqIO.parse(merged_file, "fasta"):

            comp_seq = str(
                Seq(str(record.seq)).reverse_complement()
            )

            out.write(f">{record.description}\n")
            out.write(f"{comp_seq}\n")

    print(f"Reverse complement file: {comp_file}")

print("All sgRNA processing completed!")

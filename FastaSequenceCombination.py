from Bio import SeqIO
from pathlib import Path

# User input
fasta_file = Path(input("Enter FASTA file path: ").strip())

# Check if file exists
while not fasta_file.is_file():
    print("Invalid file path. Please enter a valid FASTA file.")
    fasta_file = Path(input("Enter FASTA file path: ").strip())

output_fasta_file = Path("combined_sequence.fasta")

# Read sequences
sequences = (str(record.seq) for record in SeqIO.parse(fasta_file, "fasta"))

# Combine sequences with 100 Ns
separator = "N" * 100
combined_sequence = separator.join(sequences)

# Write output FASTA
with open(output_fasta_file, "w") as output_handle:
    output_handle.write(">SeqCombined\n")
    output_handle.write(combined_sequence + "\n")

print(f"Combined FASTA written to: {output_fasta_file}")



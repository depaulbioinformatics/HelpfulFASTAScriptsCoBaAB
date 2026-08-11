'''FASTA Sequence Selection Based on Genome Size and Coverage'''
import os
import re
from Bio import SeqIO

#Allowing user to input units for numbers
def parse_size(size_str):
    '''Parse genome size inputs like 3GB, 500MB, 3e6, etc.'''
    size_str = size_str.strip().lower()

    match = re.match(r"([\d\.eE+-]+)\s*([a-z]*)", size_str)
    if not match:
        raise ValueError("Invalid genome size format.")

    number, unit = match.groups()
    number = float(number)

    unit_multipliers = {
        "": 1,
        "bp": 1,
        "k": 1e3,
        "kb": 1e3,
        "kbp": 1e3,
        "m": 1e6,
        "mb": 1e6,
        "mbp": 1e6,
        "meg": 1e6,
        "megs": 1e6,
        "g": 1e9,
        "gb": 1e9,
        "gbp": 1e9,
    }

    if unit not in unit_multipliers:
        raise ValueError(f"Unknown unit: {unit}")

    return int(number * unit_multipliers[unit])

'''Step One: Prompt user to input FASTA file, expected genome size, and desired genome coverage (e.g., 10x, 20x)'''
def get_user_input():
    '''Prompting the user for input and validating the inputs'''
    fasta_file = input("Enter the path to the FASTA file: ")
    while not os.path.isfile(fasta_file):
        print("File not found. Please enter a valid file path.")
        fasta_file = input("Enter the path to the FASTA file: ")

    genome_size_input = input("Enter the expected genome size (e.g., 3GB, 200megs, etc): ") 
    try:
        genome_size = parse_size(genome_size_input)
    except ValueError as e:
        print(e)
        return get_user_input()
    
    coverage = input("Enter the desired genome coverage (e.g., 10 or 10x): ").lower()
    coverage = coverage.replace("x", "")
    while True:
        try:
            coverage = float(coverage)
            break
        except ValueError:
            print("Invalid input. Please enter a numeric value for coverage.")
            coverage = input("Enter the desired genome coverage (e.g., 10 or 10x): ").lower()
            coverage = coverage.replace("x", "")

    return fasta_file, genome_size, coverage

'''Step Two: Read and Parse the input FASTA file, sort all sequences in descending order of length(longest to shortest)'''
def read_fasta_metadata(fasta_file):
    '''Collect (id, length) without storing full sequences for computational efficiency'''
    metadata = []
    for record in SeqIO.parse(fasta_file, "fasta"):
        metadata.append((record.id, len(record.seq)))
    
    # Sort by length descending
    metadata.sort(key=lambda x: x[1], reverse=True)
    return metadata

'''Step Three: Select sequences from length sorted list until the cumulative length of the selected sequences satisfies the required genome coverage,
defined as Total Length >= Genome Size * Coverage'''

def select_sequence_ids(metadata, genome_size, coverage):
    '''Select sequence IDs based on sorted lengths'''
    required_length = genome_size * coverage
    selected_ids = set()
    cumulative_length = 0

    for seq_id, length in metadata:
        if cumulative_length >= required_length:
            break
        selected_ids.add(seq_id)
        cumulative_length += length

    return selected_ids, cumulative_length

    
'''Step Four: Output the selected subset of sequences into a new FASTA file. Report the summary statistics of:
Total number of sequences selected, Total cumulative length of the selected sequences, and Achieved genome coverage'''

def write_selected_sequences(fasta_file, selected_ids, output_file):
    '''Stream FASTA and write only selected sequences'''
    selected_records = (
        record for record in SeqIO.parse(fasta_file, "fasta")
        if record.id in selected_ids
    )
    SeqIO.write(selected_records, output_file, "fasta")

def main():
    fasta_file, genome_size, coverage = get_user_input()
    
    #1: Collect metadata (id, length) and sort
    metadata = read_fasta_metadata(fasta_file)
    
    #2: Select sequence IDs based on coverage requirement
    selected_ids, cumulative_length = select_sequence_ids(metadata, genome_size, coverage)
    
    #3: Stream FASTA and write only selected sequences
    output_file = "selected_sequences.fasta"
    write_selected_sequences(fasta_file, selected_ids, output_file)

    print(f"Total number of sequences selected: {len(selected_ids)}")
    print(f"Total cumulative length of the selected sequences: {cumulative_length} bp")
    
    achieved_coverage = cumulative_length / genome_size if genome_size > 0 else 0
    print(f"Achieved genome coverage: {achieved_coverage:.2f}x")
    print(f"Selected sequences written to: {output_file}")


if __name__ == "__main__":
    main()


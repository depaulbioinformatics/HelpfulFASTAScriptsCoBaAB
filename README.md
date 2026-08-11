FastaSequenceCombination:
- Combines the sequences in a FASTA file into a single continuous sequence, while inserting 100 "N" characters as separators


FastaSequenceSelection:
- Selects sequences from a FASTA file based on user-defined parameters in a way that is computationally efficient and capable of handling large files
  
- Processing Steps:
  1. Reads and parses input FASTA file
  2. Sorts sequences in descending order (longest to shortest)
  3. Iteratively selects sequences from sorted list beginning with longest
  4. Continues selecting sequences until: Total Length of Selected Sequences ≥ Genome Size * Coverage
     
- Inputs include the expected genome size (in base pairs), the desired genome coverage (e.g. 10x, 20x)

  


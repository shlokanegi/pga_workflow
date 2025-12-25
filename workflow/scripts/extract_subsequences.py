import sys
import pysam
import pandas as pd

def extract_subsequences():
    """
    Extracts subsequences from aligned reads in a BAM file based on genomic coordinates.
    If a read's sequence is not in the BAM, it is fetched from a provided FASTA file.
    """
    if len(sys.argv) != 5:
        print(f"Usage: python {sys.argv[0]} <bam_file> <coords_file> <fasta_file> <output_fasta>")
        sys.exit(1)
    bam_file, coords_file, fasta_file, output_fasta = sys.argv[1:5]

    try:
        coords_df = pd.read_csv(coords_file, sep="\t")
    except FileNotFoundError:
        print(f"Error: Coordinates file not found at {coords_file}")
        sys.exit(1)

    try:
        samfile = pysam.AlignmentFile(bam_file, "rb")
        sequences = pysam.FastaFile(fasta_file)
    except (FileNotFoundError, ValueError) as e:
        print(f"Error opening BAM or FASTA file: {e}")
        sys.exit(1)

    with open(output_fasta, "w") as fasta_out:
        for index, row in coords_df.iterrows():
            contig = row['haplotype']
            start = int(row['start']) - 1
            end = int(row['end'])

            try:
                fetched_reads = samfile.fetch(contig, start, end)
            except ValueError:
                print(f"Warning: Contig '{contig}' not found in BAM. Skipping.")
                continue

            for read in fetched_reads:
                query_sequence = read.query_sequence
                if query_sequence is None:
                    try:
                        query_sequence = sequences.fetch(read.query_name)
                    except KeyError:
                        print(f"Warning: Read '{read.query_name}' has no sequence in BAM and was not found in FASTA. Skipping.")
                        continue
                
                subsequence = []
                aligned_pairs = read.get_aligned_pairs()

                for q_pos, r_pos in aligned_pairs:
                    if r_pos is not None and start <= r_pos < end:
                        if q_pos is not None:
                            subsequence.append(query_sequence[q_pos])
                
                if subsequence:
                    sub_seq_str = "".join(subsequence)
                    header = f">{read.query_name}_{contig}_{start + 1}_{end}"
                    fasta_out.write(f"{header}\n{sub_seq_str}\n")

    samfile.close()
    sequences.close()

if __name__ == "__main__":
    extract_subsequences()

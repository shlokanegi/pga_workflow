import sys
import os
import pysam
import pandas as pd

def parse_fai_for_haplotypes(fai_file, chromosome):
    """
    Parse a FASTA index file to extract MATERNAL and PATERNAL start and end positions
    for a given chromosome.
    
    Returns a list of dictionaries with 'haplotype', 'start', and 'end' keys.
    """
    regions = []
    maternal_entry = None
    paternal_entry = None
    
    try:
        with open(fai_file, 'r') as f:
            for line in f:
                fields = line.strip().split('\t')
                if len(fields) < 2:
                    continue
                
                seq_name = fields[0]
                length = int(fields[1])
                
                # Check if this entry matches the chromosome with MATERNAL or PATERNAL suffix
                if seq_name == f"{chromosome}_MATERNAL" or seq_name.endswith(f"_{chromosome}_MATERNAL"):
                    maternal_entry = {
                        'haplotype': seq_name,
                        'start': 0,
                        'end': length
                    }
                elif seq_name == f"{chromosome}_PATERNAL" or seq_name.endswith(f"_{chromosome}_PATERNAL"):
                    paternal_entry = {
                        'haplotype': seq_name,
                        'start': 0,
                        'end': length
                    }
                # Also check for patterns like "MATERNAL_chromosome" or "PATERNAL_chromosome"
                elif seq_name == f"MATERNAL_{chromosome}" or seq_name.startswith(f"MATERNAL_{chromosome}_"):
                    maternal_entry = {
                        'haplotype': seq_name,
                        'start': 0,
                        'end': length
                    }
                elif seq_name == f"PATERNAL_{chromosome}" or seq_name.startswith(f"PATERNAL_{chromosome}_"):
                    paternal_entry = {
                        'haplotype': seq_name,
                        'start': 0,
                        'end': length
                    }
    
    except FileNotFoundError:
        print(f"Error: FASTA index file not found at {fai_file}")
        sys.exit(1)
    except Exception as e:
        print(f"Error parsing FASTA index file: {e}")
        sys.exit(1)
    
    if maternal_entry:
        regions.append(maternal_entry)
    if paternal_entry:
        regions.append(paternal_entry)
    
    if not regions:
        print(f"Warning: No MATERNAL or PATERNAL entries found for chromosome '{chromosome}' in {fai_file}")
        print(f"Looking for entries matching patterns like: {chromosome}_MATERNAL, {chromosome}_PATERNAL, MATERNAL_{chromosome}, PATERNAL_{chromosome}")
    
    return regions

def extract_full_contigs():
    """
    Identifies contigs that align to specific genomic regions and extracts their
    full sequences from a FASTA file.
    
    Usage modes:
    1. With coordinates file:
       python script.py <bam_file> <coords_file> <hifiasm_assembly_fasta_file> <hifiasm_subregion_assembly_fasta>
    
    2. With chromosome name and HG002 reference FASTA index:
       python script.py <bam_file> <chromosome_name> <hifiasm_assembly_fasta_file> <hifiasm_chromosome_assembly_fasta> [HG002_reference_fasta_index.fai]
    """
    # Parse arguments
    if len(sys.argv) < 5:
        print("Usage mode 1 (with coordinates file):")
        print(f"  python {sys.argv[0]} <bam_file> <coords_file> <hifiasm_assembly_fasta_file> <hifiasm_subregion_assembly_fasta>")
        print("\nUsage mode 2 (with chromosome name and optional FASTA index):")
        print(f"  python {sys.argv[0]} <bam_file> <chromosome_name> <hifiasm_assembly_fasta_file> <hifiasm_chromosome_assembly_fasta> [HG002_reference_fasta_index.fai]")
        sys.exit(1)
    
    bam_file = sys.argv[1]
    arg2 = sys.argv[2]
    fasta_file = sys.argv[3]
    output_fasta = sys.argv[4]
    fai_file = sys.argv[5] if len(sys.argv) > 5 else None
    
    # Determine if we're using coords_file or chromosome_name mode
    # Check if arg2 is a file that exists (coordinates file) or a chromosome name
    coords_file = None
    chromosome_name = None
    
    if os.path.isfile(arg2):
        # Mode 1: Use coordinates file
        coords_file = arg2
        print(f"Using coordinates file mode: coords_file={coords_file}")
    else:
        # Mode 2: Use chromosome name and FASTA index
        chromosome_name = arg2
        # If fai_file not provided, try to infer it from fasta_file
        if not fai_file:
            fai_file = fasta_file + ".fai"
            if not os.path.isfile(fai_file):
                print(f"Error: Reference FASTA index file not found. Expected at {fai_file}")
                print(f"Please provide the .fai file as the 5th argument")
                sys.exit(1)
        print(f"Using chromosome mode: chromosome={chromosome_name}, fai_file={fai_file}")

    try:
        samfile = pysam.AlignmentFile(bam_file, "rb")
        sequences = pysam.FastaFile(fasta_file)
    except (FileNotFoundError, ValueError) as e:
        print(f"Error opening BAM or FASTA file: {e}")
        sys.exit(1)

    # Get regions to process
    if coords_file:
        # Mode 1: Use coordinates file
        try:
            coords_df = pd.read_csv(coords_file, sep="\t")
        except FileNotFoundError:
            print(f"Error: Coordinates file not found at {coords_file}")
            sys.exit(1)
        regions = coords_df.to_dict('records')
    else:
        # Mode 2: Use chromosome name and FASTA index
        regions = parse_fai_for_haplotypes(fai_file, chromosome_name)
        if not regions:
            print(f"Error: Could not find MATERNAL or PATERNAL entries for chromosome '{chromosome_name}'")
            sys.exit(1)

    # Step 1: Find all unique contig names that map to the target regions
    mapped_contig_names = set()
    for region in regions:
        contig = region['haplotype']
        start = int(region['start']) - 1000000
        if start < 0:
            start = 0
        end = int(region['end']) + 1000000

        try:
            fetched_reads = samfile.fetch(contig, start, end)
            for read in fetched_reads:
                mapped_contig_names.add(read.query_name)
        except ValueError:
            print(f"Warning: Contig '{contig}' not found in BAM. Skipping region.")
            continue
    
    print(f"Found {len(mapped_contig_names)} unique contigs aligning to the target regions.")

    # Step 2: Write the full sequences of those contigs to the output file
    with open(output_fasta, "w") as fasta_out:
        for name in mapped_contig_names:
            try:
                sequence = sequences.fetch(name)
                fasta_out.write(f">{name}\n{sequence}\n")
            except KeyError:
                print(f"Warning: Contig '{name}' found in BAM but not in FASTA file. Skipping.")

    samfile.close()
    sequences.close()

if __name__ == "__main__":
    extract_full_contigs()

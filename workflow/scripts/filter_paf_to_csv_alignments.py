import sys
import csv
import argparse

def main():
    parser = argparse.ArgumentParser(description="Filter a PAF file based on a CSV file of alignments.")
    parser.add_argument("--csv", required=True, help="Input CSV file.")
    parser.add_argument("--paf", required=True, help="Input PAF file.")
    parser.add_argument("--output", required=True, help="Output filtered PAF file.")
    args = parser.parse_args()

    contigs_to_keep = set()
    with open(args.csv, 'r') as csvfile:
        reader = csv.reader(csvfile)
        try:
            next(reader)  # Skip header
        except StopIteration:
            return
        for row in reader:
            if row and len(row) > 6:
                contigs_to_keep.add(row[6]) # 'Assembled name' is the 7th column

    with open(args.paf, 'r') as paf_in, open(args.output, 'w') as paf_out:
        for line in paf_in:
            fields = line.strip().split('\t')
            # 'Query sequence' is the 1st column and 'Mapping quality' is the 12th column
            if fields and fields[0] in contigs_to_keep and int(fields[11]) > 0:
                paf_out.write(line)

if __name__ == "__main__":
    main()

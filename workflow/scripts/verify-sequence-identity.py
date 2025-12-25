import argparse
import json
import os
import pysam
import re


def indexFastaFile(fasta):
    """Index the fasta file using pysam.faidx."""
    index_file = fasta + '.fai'
    if not os.path.exists(index_file):
        pysam.faidx(fasta)
    return index_file


def readAnchorsJson(anchors_json):
    """Read the anchors.json file."""
    with open(anchors_json, 'r') as f:
        anchors = json.load(f)
    return anchors


def reverse_complement(seq):
    """Return reverse complement of a DNA sequence."""
    complement = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(complement)[::-1]

def complement(seq):
    """Return complement of a DNA sequence."""
    complement = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(complement)

def verify_sequence_identity(anchors_json, fasta):
    """Verify the sequence identity of the anchors."""
    anchors = readAnchorsJson(anchors_json)
    fasta_records = pysam.FastaFile(fasta)

    inconsistent_anchors = {}

    for anchor_entry in anchors:
        anchor_id = anchor_entry[0]
        read_info = anchor_entry[1]
        records = []
        seqs = []

        for read in read_info:
            read_id, read_strand, read_start, read_end = read
            read_start, read_end = int(read_start), int(read_end)

            if int(read_strand) == 0:
                seq = fasta_records.fetch(read_id, read_start, read_end)
            else:
                seq = fasta_records.fetch(read_id)
                seq = seq[::-1][read_start:read_end]
                seq = complement(seq)

            seqs.append(seq)
            records.append([read_id, seq, read_strand, read_start, read_end])

        # Check if all sequences are identical
        if len(set(seqs)) > 1:
            inconsistent_anchors[anchor_id] = records

    return inconsistent_anchors


def verify_anchor_id_correctness(anchors_json):
    """Verify the anchor ID correctness."""
   
    anchors = readAnchorsJson(anchors_json)

    faulty_anchor_ids = {}

    for anchor_entry in anchors:
        anchor_id = anchor_entry[0]
        anchor_nodes_list = re.split(r'[><]', anchor_id)
        if len(set(anchor_nodes_list)) != len(anchor_nodes_list):
            faulty_anchor_ids[anchor_id] = anchor_nodes_list
    return faulty_anchor_ids


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify anchor sequence identity across reads.")
    parser.add_argument("--anchors_json", "-j", required=True, help="Path to anchors.json file.")
    parser.add_argument("--fasta", "-f", required=True, help="Path to FASTA file.")
    parser.add_argument("--output-prefix", "-o", default="anchors_verification", help="Output prefix.")
    args = parser.parse_args()

    indexFastaFile(args.fasta)
    # inconsistent = verify_sequence_identity(args.anchors_json, args.fasta)

    # with open(f"{args.output_prefix}_non_identical.json", "w") as f:
    #     json.dump(inconsistent, f, indent=2)
    # print(f"Verification complete. {len(inconsistent)} inconsistent anchors found.")

    faulty_anchors = verify_anchor_id_correctness(args.anchors_json)

    with open(f"{args.output_prefix}_faulty_ids.json", "w") as f:
        json.dump(faulty_anchors, f, indent=2)
    
    print(f"Verification complete. {len(faulty_anchors)} faulty anchor IDs found.")

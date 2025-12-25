from sys import argv, stderr
import zstandard as zstd
from contextlib import contextmanager
import re # Import the regular expression module

MAP_Q_ID = 11 # 0-based index for GAF Mapping Quality field (12th field)
NODE_RANGE_START = 49729103
NODE_RANGE_END = 49731831

@contextmanager
def open_gaf(filename):
    if filename.endswith(".zst"):
        with zstd.open(filename, 'rt') as f:
            yield f
    else:
        with open(filename) as f:
            yield f

def print_only_primary_alignments(file):
    # Counters for original script's filtering logic
    star_lines = tag_lines = no_tag_lines = 0
    tag_lines_selected = no_tag_lines_selected = 0
    tot_lines = 0
    
    # New counters for node range and MAPQ
    low_mapq_in_node_range_count = 0
    high_mapq_in_node_range_count = 0
    
    with open_gaf(file) as f:
        for line in f:
            tot_lines += 1
            sp_line = line.strip().split('\t')
            
            # --- Original Filtering Logic (for printing lines to stdout) ---
            # This part determines if the current GAF line is printed.
            # The new node range counting logic below is separate and applies to all aligned reads.
            line_passes_original_filter_for_print = False
            if len(sp_line) < 6: # Basic check for GAF structure before accessing fields
                # This line is too short to be a valid GAF alignment record, skip
                # Or count as an "error_line" if needed
                continue

            if sp_line[4] == '*': # Path field (0-indexed 4, GAF field 5)
                star_lines += 1
            elif sp_line[1].startswith("M"): # Query name (0-indexed 1, GAF field 2)
                tag_lines += 1
                # Original script's quality check for "M" lines (using field at index MAP_Q_ID + 2, which is field 14 or sp_line[13])
                # This was likely Query Length in the original script's intent, not MAPQ.
                if len(sp_line) > MAP_Q_ID + 2: # Check if field exists
                    try:
                        if int(sp_line[MAP_Q_ID + 2]) >= 40:
                            tag_lines_selected += 1
                            line_passes_original_filter_for_print = True
                    except ValueError:
                        pass # Value at MAP_Q_ID + 2 is not an integer
            else: # Not "M"-tagged, assumed primary by original script
                no_tag_lines += 1
                # Original script's quality check for non-"M" lines (using standard MAPQ at index MAP_Q_ID)
                if len(sp_line) > MAP_Q_ID: # Check if MAPQ field exists
                    try:
                        if int(sp_line[MAP_Q_ID]) >= 40:
                            no_tag_lines_selected += 1
                            line_passes_original_filter_for_print = True
                    except ValueError:
                        pass # MAPQ value is not an integer
            
            if line_passes_original_filter_for_print:
                print(line, end="")

            # --- New Node Range Counting Logic (for all aligned reads) ---
            # This applies to reads regardless of whether they passed the original print filter.
            if sp_line[4] != '*': # Check if the read is aligned (path is not '*')
                current_standard_mapq = -1 # Default for missing or invalid MAPQ
                if len(sp_line) > MAP_Q_ID: # Standard GAF MAPQ is field 12 (index 11)
                    try:
                        current_standard_mapq = int(sp_line[MAP_Q_ID])
                    except ValueError:
                        # MAPQ value is not a valid integer, treat as low/unreliable
                        pass 
                
                path_str = sp_line[5] # GAF field 6 is the path string
                path_contains_target_node = False
                
                # Extract all sequences of digits from the path string as potential node IDs
                node_ids_in_path_str = re.findall(r'\d+', path_str) 
                
                for node_id_str_from_path in node_ids_in_path_str:
                    try:
                        node_id = int(node_id_str_from_path)
                        if NODE_RANGE_START <= node_id <= NODE_RANGE_END:
                            path_contains_target_node = True
                            break # Found at least one node in range
                    except ValueError:
                        # If a number found in path string is not a valid int (should not happen for simple node IDs)
                        pass 
                
                if path_contains_target_node:
                    if current_standard_mapq != -1 and current_standard_mapq < 40 :
                        low_mapq_in_node_range_count += 1
                    # Count as high MAPQ if MAPQ is valid (>=0) and >= 40
                    elif current_standard_mapq != -1 and current_standard_mapq >= 40: 
                        high_mapq_in_node_range_count += 1
            # --- End New Node Range Counting Logic ---

    # --- Print Summary Statistics (appended new counts) ---
    summary_stats = (
        f"TOT_LINES: {tot_lines}\tSTAR_LINES: {star_lines}\t"
        f"ML/MF_TAG_LINES: {tag_lines}\tSELECTED_ML/MF_TAG_LINES_PRINTED: {tag_lines_selected}\t"
        f"NO_TAG_LINES: {no_tag_lines}\tSELECTED_NO_TAG_LINES_PRINTED: {no_tag_lines_selected}\t"
        f"SUM_ALIGNED_UNALIGNED_CATEGORIZED: {star_lines + tag_lines + no_tag_lines}\t"
        f"LOW_MAPQ_IN_NODE_RANGE: {low_mapq_in_node_range_count}\t" # New stat
        f"HIGH_MAPQ_IN_NODE_RANGE: {high_mapq_in_node_range_count}"  # New stat
    )
    print(summary_stats, file=stderr)

if __name__ == "__main__":
    if len(argv) < 2:
        print("Usage: python3 script_name.py <input.gaf>", file=stderr)
        exit(1)
    print_only_primary_alignments(argv[1])

#!/usr/bin/env python3
"""
Call structural variants (INS/DEL >= min_size) from a PAF file with cs tags.
Only uses primary alignments (tp:A:P).

Outputs:
  - BED file for IGV visualization
  - TSV with detailed SV info (separate DEL and INS)
  - VCF file for IGV visualization

Extracts flanking reference sequence context from the cs tag to help identify
whether SVs fall in homopolymers, STRs, or unique regions.
"""

import argparse
import bisect
import re
import sys
import gzip
from collections import defaultdict
from datetime import datetime


def load_chunk_to_chroms(tsv_path):
    """
    Parse the chunks TSV and return dict mapping chunk_id (the 0-indexed row
    number of the data, as a string) -> set of valid chromosomes
    (e.g., {'chr1'}). Contigs in the PAF are named '<row_idx>#...', so the
    chunk id is the position of the row in the TSV (excluding the header),
    not the value of the window_idx column.
    """
    open_fn = gzip.open if tsv_path.endswith('.gz') else open
    mapping = defaultdict(set)
    with open_fn(tsv_path, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        try:
            path_col = header.index('path_name')
        except ValueError:
            raise SystemExit(
                f"chunks TSV missing required 'path_name' column: {header}")
        row_idx = 0
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) <= path_col:
                continue
            path_name = fields[path_col].strip()
            if not path_name:
                row_idx += 1
                continue
            chrom = path_name.split('#')[-1]
            mapping[str(row_idx)].add(chrom)
            row_idx += 1
    return dict(mapping)


def target_matches_chrom(target_name, chroms):
    """True if target_name corresponds to any chromosome in chroms.
    Accepts exact match or '<chrom>_<haplotype>' (e.g., chr1_MATERNAL)."""
    for c in chroms:
        if target_name == c or target_name.startswith(c + '_'):
            return True
    return False


def filter_paf_by_chunk(paf_path, out_path, chunk_to_chroms, keep_unmapped=False):
    """
    Stream PAF, writing only alignments where the contig's chunk-derived
    chromosome set contains the PAF target chromosome.

    Contig chunk id is taken as the prefix before the first '#' in the query name.
    Returns (n_kept, n_dropped, n_unknown_chunk).
    Lines with a chunk id not present in chunk_to_chroms are kept iff
    keep_unmapped is True; otherwise dropped (and counted as n_unknown_chunk).
    """
    open_in = gzip.open if paf_path.endswith('.gz') else open
    open_out = gzip.open if out_path.endswith('.gz') else open
    n_kept = 0
    n_drop = 0
    n_unknown = 0
    with open_in(paf_path, 'rt') as fin, open_out(out_path, 'wt') as fout:
        for line in fin:
            if not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 12:
                continue
            qname = fields[0]
            tname = fields[5]
            chunk_id = qname.split('#', 1)[0] if '#' in qname else None
            chroms = chunk_to_chroms.get(chunk_id) if chunk_id is not None else None
            if chroms is None:
                n_unknown += 1
                if keep_unmapped:
                    fout.write(line)
                    n_kept += 1
                else:
                    n_drop += 1
                continue
            if target_matches_chrom(tname, chroms):
                fout.write(line)
                n_kept += 1
            else:
                n_drop += 1
    return n_kept, n_drop, n_unknown


def load_censat_regions(bed_path, flank=0):
    """
    Load BED regions and apply flank on both sides. Returns dict
    chrom -> sorted list of merged non-overlapping (start, end) tuples
    (BED half-open coordinates).
    """
    regions = defaultdict(list)
    open_fn = gzip.open if bed_path.endswith('.gz') else open
    with open_fn(bed_path, 'rt') as f:
        for line in f:
            if not line or line.startswith('#') or line.startswith('track') or line.startswith('browser'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 3:
                continue
            try:
                start = max(0, int(fields[1]) - flank)
                end = int(fields[2]) + flank
            except ValueError:
                continue
            if end <= start:
                continue
            regions[fields[0]].append((start, end))

    merged = {}
    for chrom, ivs in regions.items():
        ivs.sort()
        out = []
        for s, e in ivs:
            if out and s <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[chrom] = out
    return merged


def overlaps_censat(chrom, start, end, regions_by_chrom):
    """Return True if half-open [start, end) overlaps any region on chrom."""
    regs = regions_by_chrom.get(chrom)
    if not regs:
        return False
    starts = [r[0] for r in regs]
    idx = bisect.bisect_left(starts, end) - 1
    if idx < 0:
        return False
    _, re_end = regs[idx]
    return re_end > start


def parse_cs_tag(cs_string):
    """
    Parse a cs tag into a list of operations.
    cs format: :N (match N bases), *XY (sub X->Y), +seq (ins), -seq (del)
    Returns list of (op, value) tuples:
        ('M', length)   - match
        ('S', (ref, alt))  - substitution
        ('I', seq)      - insertion
        ('D', seq)      - deletion
    """
    ops = []
    i = 0
    while i < len(cs_string):
        if cs_string[i] == ':':
            # Match
            j = i + 1
            while j < len(cs_string) and cs_string[j].isdigit():
                j += 1
            ops.append(('M', int(cs_string[i+1:j])))
            i = j
        elif cs_string[i] == '*':
            # Substitution
            ops.append(('S', (cs_string[i+1], cs_string[i+2])))
            i += 3
        elif cs_string[i] == '+':
            # Insertion
            j = i + 1
            while j < len(cs_string) and cs_string[j].isalpha():
                j += 1
            ops.append(('I', cs_string[i+1:j]))
            i = j
        elif cs_string[i] == '-':
            # Deletion
            j = i + 1
            while j < len(cs_string) and cs_string[j].isalpha():
                j += 1
            ops.append(('D', cs_string[i+1:j]))
            i = j
        else:
            i += 1
    return ops


def get_sequence_context(ops, op_idx, ref_pos_at_op, context_len=50):
    """
    Extract flanking reference context around an SV from the cs operations.
    Returns (left_context, right_context) as strings of reference bases.
    We reconstruct reference bases from match and substitution ops.
    """
    # For context, we collect reference bases from surrounding operations
    # Left context: walk backwards collecting ref bases
    left_bases = []
    for i in range(op_idx - 1, -1, -1):
        op, val = ops[i]
        if op == 'M':
            # We don't have the actual bases from match, represent as length
            left_bases.insert(0, f"[{val}bp_match]")
            if sum(v if isinstance(v, int) else len(str(v)) for v in [val]) >= context_len:
                break
        elif op == 'S':
            left_bases.insert(0, val[0])  # ref base
        elif op == 'D':
            left_bases.insert(0, val.upper())
        elif op == 'I':
            pass  # insertions don't consume reference
        if len(left_bases) >= 3:
            break

    right_bases = []
    for i in range(op_idx + 1, len(ops)):
        op, val = ops[i]
        if op == 'M':
            right_bases.append(f"[{val}bp_match]")
            if sum(v if isinstance(v, int) else len(str(v)) for v in [val]) >= context_len:
                break
        elif op == 'S':
            right_bases.append(val[0])
        elif op == 'D':
            right_bases.append(val.upper())
        elif op == 'I':
            pass
        if len(right_bases) >= 3:
            break

    return "".join(left_bases), "".join(right_bases)


def classify_sequence(seq):
    """
    Classify an SV sequence to help identify context.
    Returns: (base_composition, homopolymer_frac, longest_homopolymer,
              dinuc_repeat_frac, is_likely_str)
    """
    seq = seq.upper()
    n = len(seq)
    if n == 0:
        return {}, 0.0, 0, 0.0, False

    # Base composition
    comp = {}
    for b in 'ACGT':
        cnt = seq.count(b)
        if cnt > 0:
            comp[b] = cnt

    # Longest homopolymer run
    max_hp = 1
    cur_hp = 1
    total_hp_bases = 0  # bases in homopolymer runs >= 3
    for i in range(1, n):
        if seq[i] == seq[i-1]:
            cur_hp += 1
        else:
            if cur_hp >= 3:
                total_hp_bases += cur_hp
            max_hp = max(max_hp, cur_hp)
            cur_hp = 1
    if cur_hp >= 3:
        total_hp_bases += cur_hp
    max_hp = max(max_hp, cur_hp)

    hp_frac = total_hp_bases / n if n > 0 else 0

    # Dinucleotide repeat detection
    best_dinuc_frac = 0.0
    if n >= 4:
        for motif_len in [2, 3, 4, 5, 6]:
            if motif_len > n // 2:
                break
            for start in range(motif_len):
                motif = seq[start:start + motif_len]
                repeat_bases = 0
                pos = start
                while pos + motif_len <= n:
                    if seq[pos:pos + motif_len] == motif:
                        repeat_bases += motif_len
                        pos += motif_len
                    else:
                        pos += 1
                frac = repeat_bases / n
                best_dinuc_frac = max(best_dinuc_frac, frac)

    is_str = best_dinuc_frac >= 0.7 or hp_frac >= 0.5

    return comp, hp_frac, max_hp, best_dinuc_frac, is_str


def format_composition(comp):
    """Format base composition as string."""
    if not comp:
        return "."
    return ",".join(f"{b}:{c}" for b, c in sorted(comp.items()))


def call_svs_from_paf(paf_path, min_size=50):
    """
    Parse PAF file and extract SVs from cs tags of primary alignments.
    """
    svs = []

    open_fn = gzip.open if paf_path.endswith('.gz') else open
    with open_fn(paf_path, 'rt') as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 12:
                continue

            qname = fields[0]
            qlen = int(fields[1])
            qstart = int(fields[2])
            qend = int(fields[3])
            strand = fields[4]
            tname = fields[5]
            tlen = int(fields[6])
            tstart = int(fields[7])
            tend = int(fields[8])
            nmatch = int(fields[9])
            alen = int(fields[10])
            mapq = int(fields[11])

            # Only use primary alignments
            tp = None
            cs = None
            for tag in fields[12:]:
                if tag.startswith('tp:A:'):
                    tp = tag[5]
                elif tag.startswith('cs:Z:'):
                    cs = tag[5:]

            if tp != 'P':
                continue
            if cs is None:
                continue

            # Parse cs tag
            ops = parse_cs_tag(cs)

            # Walk through operations tracking reference position
            ref_pos = tstart
            query_pos = qstart

            for op_idx, (op, val) in enumerate(ops):
                if op == 'M':
                    ref_pos += val
                    query_pos += val
                elif op == 'S':
                    ref_pos += 1
                    query_pos += 1
                elif op == 'I':
                    seq = val
                    sv_len = len(seq)
                    if sv_len >= min_size:
                        comp, hp_frac, max_hp, repeat_frac, is_str = classify_sequence(seq)
                        left_ctx, right_ctx = get_sequence_context(ops, op_idx, ref_pos)
                        svs.append({
                            'chrom': tname,
                            'start': ref_pos,
                            'end': ref_pos,  # INS: start == end in ref coords
                            'sv_type': 'INS',
                            'sv_len': sv_len,
                            'seq': seq.upper(),
                            'contig': qname,
                            'contig_len': qlen,
                            'contig_start': query_pos,
                            'contig_end': query_pos + sv_len,
                            'strand': strand,
                            'mapq': mapq,
                            'aln_ref_start': tstart,
                            'aln_ref_end': tend,
                            'aln_identity': nmatch / alen if alen > 0 else 0,
                            'composition': format_composition(comp),
                            'homopolymer_frac': hp_frac,
                            'longest_homopolymer': max_hp,
                            'repeat_frac': repeat_frac,
                            'is_likely_str': is_str,
                            'left_context': left_ctx,
                            'right_context': right_ctx,
                        })
                    query_pos += sv_len
                elif op == 'D':
                    seq = val
                    sv_len = len(seq)
                    if sv_len >= min_size:
                        comp, hp_frac, max_hp, repeat_frac, is_str = classify_sequence(seq)
                        left_ctx, right_ctx = get_sequence_context(ops, op_idx, ref_pos)
                        svs.append({
                            'chrom': tname,
                            'start': ref_pos,
                            'end': ref_pos + sv_len,
                            'sv_type': 'DEL',
                            'sv_len': sv_len,
                            'seq': seq.upper(),
                            'contig': qname,
                            'contig_len': qlen,
                            'contig_start': query_pos,
                            'contig_end': query_pos,
                            'strand': strand,
                            'mapq': mapq,
                            'aln_ref_start': tstart,
                            'aln_ref_end': tend,
                            'aln_identity': nmatch / alen if alen > 0 else 0,
                            'composition': format_composition(comp),
                            'homopolymer_frac': hp_frac,
                            'longest_homopolymer': max_hp,
                            'repeat_frac': repeat_frac,
                            'is_likely_str': is_str,
                            'left_context': left_ctx,
                            'right_context': right_ctx,
                        })
                    ref_pos += sv_len

    # Sort by chrom, start
    svs.sort(key=lambda x: (x['chrom'], x['start']))
    return svs


def write_bed(svs, output_path):
    """Write BED file for IGV. Uses BED4+ with color coding (red=DEL, blue=INS)."""
    with open(output_path, 'w') as f:
        f.write('#track name="PGA_gfase_SVs" description="SVs from PAF cs tags (>=50bp)" itemRgb="On"\n')
        for sv in svs:
            # For INS, show a small region around the insertion point
            bed_start = sv['start']
            bed_end = sv['end'] if sv['sv_type'] == 'DEL' else sv['start'] + 1
            name = f"{sv['sv_type']}_{sv['sv_len']}bp_{sv['contig']}"
            score = min(sv['mapq'] * 10, 1000)
            color = "255,0,0" if sv['sv_type'] == 'DEL' else "0,0,255"
            str_tag = "STR" if sv['is_likely_str'] else "unique"
            f.write(f"{sv['chrom']}\t{bed_start}\t{bed_end}\t{name}\t{score}\t{sv['strand']}\t{bed_start}\t{bed_end}\t{color}\n")


def write_tsv(svs, output_path, sv_type=None):
    """Write detailed TSV file."""
    filtered = [sv for sv in svs if sv_type is None or sv['sv_type'] == sv_type]
    header = [
        'chrom', 'start', 'end', 'sv_type', 'sv_len',
        'contig', 'contig_len', 'contig_start', 'contig_end', 'strand',
        'mapq', 'aln_ref_start', 'aln_ref_end', 'aln_identity',
        'composition', 'homopolymer_frac', 'longest_homopolymer',
        'repeat_frac', 'is_likely_str',
        'left_context', 'right_context',
        'seq'
    ]
    with open(output_path, 'w') as f:
        f.write('\t'.join(header) + '\n')
        for sv in filtered:
            row = [
                sv['chrom'], str(sv['start']), str(sv['end']),
                sv['sv_type'], str(sv['sv_len']),
                sv['contig'], str(sv['contig_len']),
                str(sv['contig_start']), str(sv['contig_end']),
                sv['strand'], str(sv['mapq']),
                str(sv['aln_ref_start']), str(sv['aln_ref_end']),
                f"{sv['aln_identity']:.4f}",
                sv['composition'],
                f"{sv['homopolymer_frac']:.3f}",
                str(sv['longest_homopolymer']),
                f"{sv['repeat_frac']:.3f}",
                str(sv['is_likely_str']),
                sv['left_context'], sv['right_context'],
                sv['seq'][:200] + ('...' if len(sv['seq']) > 200 else '')
            ]
            f.write('\t'.join(row) + '\n')


def write_vcf(svs, output_path, ref_name="hg002v1.1"):
    """Write VCF file for IGV visualization."""
    # Collect all unique chroms with their max positions for header
    chrom_lens = defaultdict(int)
    for sv in svs:
        chrom_lens[sv['chrom']] = max(chrom_lens[sv['chrom']], sv['end'] + 1000)

    with open(output_path, 'w') as f:
        # VCF header
        f.write('##fileformat=VCFv4.2\n')
        f.write(f'##fileDate={datetime.now().strftime("%Y%m%d")}\n')
        f.write(f'##source=call_svs_from_paf.py\n')
        f.write(f'##reference={ref_name}\n')
        for chrom in sorted(chrom_lens.keys()):
            f.write(f'##contig=<ID={chrom},length={chrom_lens[chrom]}>\n')
        f.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
        f.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">\n')
        f.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
        f.write('##INFO=<ID=CONTIG,Number=1,Type=String,Description="Source contig name">\n')
        f.write('##INFO=<ID=CONTIG_POS,Number=1,Type=String,Description="Contig coordinates (start-end)">\n')
        f.write('##INFO=<ID=MAPQ,Number=1,Type=Integer,Description="Mapping quality of source alignment">\n')
        f.write('##INFO=<ID=ALN_IDENT,Number=1,Type=Float,Description="Alignment identity">\n')
        f.write('##INFO=<ID=HP_FRAC,Number=1,Type=Float,Description="Fraction of SV bases in homopolymer runs">\n')
        f.write('##INFO=<ID=MAX_HP,Number=1,Type=Integer,Description="Longest homopolymer run in SV">\n')
        f.write('##INFO=<ID=REPEAT_FRAC,Number=1,Type=Float,Description="Fraction of SV in short tandem repeats">\n')
        f.write('##INFO=<ID=IS_STR,Number=0,Type=Flag,Description="SV is likely in a short tandem repeat">\n')
        f.write('##INFO=<ID=SEQ,Number=1,Type=String,Description="SV sequence (truncated at 200bp)">\n')
        f.write('##ALT=<ID=INS,Description="Insertion">\n')
        f.write('##ALT=<ID=DEL,Description="Deletion">\n')
        f.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n')

        for i, sv in enumerate(svs):
            chrom = sv['chrom']
            pos = sv['start'] + 1  # VCF is 1-based
            sv_id = f"pga_gfase_{sv['sv_type']}_{i}"
            ref_base = "N"
            if sv['sv_type'] == 'DEL':
                alt = "<DEL>"
                svlen = -sv['sv_len']
                end = sv['end']
            else:
                alt = "<INS>"
                svlen = sv['sv_len']
                end = sv['start'] + 1

            info_parts = [
                f"SVTYPE={sv['sv_type']}",
                f"SVLEN={svlen}",
                f"END={end}",
                f"CONTIG={sv['contig']}",
                f"CONTIG_POS={sv['contig_start']}-{sv['contig_end']}",
                f"MAPQ={sv['mapq']}",
                f"ALN_IDENT={sv['aln_identity']:.4f}",
                f"HP_FRAC={sv['homopolymer_frac']:.3f}",
                f"MAX_HP={sv['longest_homopolymer']}",
                f"REPEAT_FRAC={sv['repeat_frac']:.3f}",
            ]
            if sv['is_likely_str']:
                info_parts.append("IS_STR")

            seq_trunc = sv['seq'][:200]
            info_parts.append(f"SEQ={seq_trunc}")

            info = ";".join(info_parts)
            qual = str(sv['mapq'])

            f.write(f"{chrom}\t{pos}\t{sv_id}\t{ref_base}\t{alt}\t{qual}\tPASS\t{info}\tGT\t1/1\n")


def main():
    parser = argparse.ArgumentParser(
        description="Call SVs (INS/DEL) from PAF file cs tags, primary alignments only")
    parser.add_argument("paf", help="Input PAF file (with cs tags)")
    parser.add_argument("-o", "--output-prefix", required=True,
                        help="Output prefix for BED/TSV/VCF files")
    parser.add_argument("-s", "--min-size", type=int, default=50,
                        help="Minimum SV size in bp [50]")
    parser.add_argument("--ref-name", default="hg002v1.1",
                        help="Reference name for VCF header [hg002v1.1]")
    parser.add_argument("--censat-bed", default=None,
                        help="BED file of censat regions; SVs overlapping these are dropped")
    parser.add_argument("--censat-flank", type=int, default=0,
                        help="Extend each censat region by this many bp on each side before filtering [0]")
    parser.add_argument("--chunks-tsv", default=None,
                        help="Chunks TSV (with window_idx and path_name columns). When set, the "
                             "PAF is prefiltered to drop alignments where the contig's chunk does "
                             "not correspond to the target chromosome.")
    parser.add_argument("--keep-unmapped-chunks", action="store_true",
                        help="Keep PAF alignments whose contig prefix is not found in --chunks-tsv "
                             "(default: drop them)")
    args = parser.parse_args()

    print(f"Parsing PAF: {args.paf}", file=sys.stderr)
    print(f"Min SV size: {args.min_size}bp", file=sys.stderr)

    paf_for_calling = args.paf
    if args.chunks_tsv:
        print(f"Loading chunks TSV: {args.chunks_tsv}", file=sys.stderr)
        chunk_to_chroms = load_chunk_to_chroms(args.chunks_tsv)
        print(f"  loaded {len(chunk_to_chroms)} chunk ids", file=sys.stderr)
        filtered_paf = f"{args.output_prefix}.chunk_filtered.paf"
        if args.paf.endswith('.gz'):
            filtered_paf += '.gz'
        n_kept, n_drop, n_unknown = filter_paf_by_chunk(
            args.paf, filtered_paf, chunk_to_chroms,
            keep_unmapped=args.keep_unmapped_chunks)
        print(f"Chunk-prefiltered PAF: kept {n_kept}, dropped {n_drop}, "
              f"unknown-chunk {n_unknown} "
              f"({'kept' if args.keep_unmapped_chunks else 'dropped'})", file=sys.stderr)
        print(f"Wrote filtered PAF: {filtered_paf}", file=sys.stderr)
        paf_for_calling = filtered_paf

    svs = call_svs_from_paf(paf_for_calling, min_size=args.min_size)

    n_del = sum(1 for sv in svs if sv['sv_type'] == 'DEL')
    n_ins = sum(1 for sv in svs if sv['sv_type'] == 'INS')
    print(f"Found {len(svs)} SVs before filtering: {n_del} DEL, {n_ins} INS", file=sys.stderr)

    if args.censat_bed:
        print(f"Loading censat BED: {args.censat_bed} (flank={args.censat_flank}bp)", file=sys.stderr)
        censat = load_censat_regions(args.censat_bed, flank=args.censat_flank)
        kept = []
        n_drop_del = 0
        n_drop_ins = 0
        for sv in svs:
            if sv['sv_type'] == 'INS':
                s, e = sv['start'], sv['start'] + 1
            else:
                s, e = sv['start'], sv['end']
            if overlaps_censat(sv['chrom'], s, e, censat):
                if sv['sv_type'] == 'DEL':
                    n_drop_del += 1
                else:
                    n_drop_ins += 1
                continue
            kept.append(sv)
        svs = kept
        n_del = sum(1 for sv in svs if sv['sv_type'] == 'DEL')
        n_ins = sum(1 for sv in svs if sv['sv_type'] == 'INS')
        print(f"Dropped {n_drop_del + n_drop_ins} SVs overlapping censat "
              f"({n_drop_del} DEL, {n_drop_ins} INS)", file=sys.stderr)
        print(f"Retained {len(svs)} SVs: {n_del} DEL, {n_ins} INS", file=sys.stderr)

    # Summary stats
    del_sizes = [sv['sv_len'] for sv in svs if sv['sv_type'] == 'DEL']
    ins_sizes = [sv['sv_len'] for sv in svs if sv['sv_type'] == 'INS']
    if del_sizes:
        print(f"  DEL size range: {min(del_sizes)}-{max(del_sizes)} bp, "
              f"median: {sorted(del_sizes)[len(del_sizes)//2]} bp", file=sys.stderr)
    if ins_sizes:
        print(f"  INS size range: {min(ins_sizes)}-{max(ins_sizes)} bp, "
              f"median: {sorted(ins_sizes)[len(ins_sizes)//2]} bp", file=sys.stderr)

    n_str = sum(1 for sv in svs if sv['is_likely_str'])
    print(f"  Likely STR/homopolymer: {n_str} ({100*n_str/len(svs):.1f}%)" if svs else "", file=sys.stderr)

    # Write outputs
    bed_path = f"{args.output_prefix}.svs.bed"
    write_bed(svs, bed_path)
    print(f"Wrote BED: {bed_path}", file=sys.stderr)

    tsv_all = f"{args.output_prefix}.svs.all.tsv"
    write_tsv(svs, tsv_all)
    print(f"Wrote TSV (all): {tsv_all}", file=sys.stderr)

    tsv_del = f"{args.output_prefix}.svs.DEL.tsv"
    write_tsv(svs, tsv_del, sv_type='DEL')
    print(f"Wrote TSV (DEL): {tsv_del} ({n_del} variants)", file=sys.stderr)

    tsv_ins = f"{args.output_prefix}.svs.INS.tsv"
    write_tsv(svs, tsv_ins, sv_type='INS')
    print(f"Wrote TSV (INS): {tsv_ins} ({n_ins} variants)", file=sys.stderr)

    vcf_path = f"{args.output_prefix}.svs.vcf"
    write_vcf(svs, vcf_path, ref_name=args.ref_name)
    print(f"Wrote VCF: {vcf_path}", file=sys.stderr)

    # bgzip and tabix if available
    import shutil
    if shutil.which('bgzip') and shutil.which('tabix'):
        import subprocess
        subprocess.run(['bgzip', '-f', vcf_path], check=True)
        subprocess.run(['tabix', '-p', 'vcf', vcf_path + '.gz'], check=True)
        print(f"Compressed: {vcf_path}.gz + .tbi", file=sys.stderr)
    else:
        print("bgzip/tabix not found, VCF left uncompressed", file=sys.stderr)


if __name__ == "__main__":
    main()

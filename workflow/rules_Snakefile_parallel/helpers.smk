# Shared helper functions for input resolution, config lookups, and chunk metadata.
# Include this file from Snakefile before rule modules that depend on these helpers.

import pandas as pd

# vg binary used by EVERY `vg ...` shell command across the workflow. Rules reference it
# as {VG_BIN}. Override in the config with:
#   VG:
#     bin: "/private/groups/migalab/shnegi/vg_anchors_project/vg_recomb"
# Falls back to `vg` on PATH if unset. Defined here (helpers.smk is included first) so it is
# a global available to every rule module.
VG_BIN = config.get("VG", {}).get("bin", "vg")

# vg used ONLY by haplotype_sample_graph, which reads the reference graph's .hapl. If that
# .hapl's format predates VG_BIN's vg (e.g. shared HPRC-v2 .hapl is v4, unreadable by vg 1.74),
# set VG.haplotypes_bin to a graph-matched vg. Defaults to VG_BIN when unset.
VG_HAPLOTYPES_BIN = config.get("VG", {}).get("haplotypes_bin", VG_BIN)

# --- Per-sample chunk metadata loaders -------------------------------------
#
# The chunk-point TSV is produced by the `run_chunk_point_finding` CHECKPOINT
# in pga_chunking.smk. Its path is per-sample (see
# get_output_file_name_for_chunking_tsv), so we load it lazily on first use
# for each (sample_id, k, ds) combo and cache it.
#
# These helpers MUST NOT be called at module-load time. They expect the
# checkpoint to have produced the TSV — call them from input/params
# functions (which Snakemake re-evaluates after the checkpoint runs) or
# from `rule all`'s collector (`get_final_targets`) AFTER a call to
# `checkpoints.run_chunk_point_finding.get(...)` for that sample.

_chunk_df_cache = {}   # (sample_id, k_str, ds) -> DataFrame
_chunks_cache = {}     # same key -> list[str]


def _chunk_cache_key(sample_id, k, ds):
    return (str(sample_id), str(k), str(ds))


def _load_chunk_df(sample_id, k, ds):
    """Load the per-sample chunk-point TSV (cached). Returns the DataFrame.

    Also primes the per-sample CHUNKS list (skip-chr filtered, optionally
    further filtered by config['CHUNKS_FILTER'])."""
    key = _chunk_cache_key(sample_id, k, ds)
    if key in _chunk_df_cache:
        return _chunk_df_cache[key]
    tsv_path = get_output_file_name_for_chunking_tsv().format(
        sample_id=sample_id, k=k, ds=ds
    )
    df = pd.read_csv(tsv_path, sep="\t")
    _chunk_df_cache[key] = df
    chrs = df["path_name"].str.split("#").str[2]
    skip = set(config.get("SKIP_CHROMOSOMES") or [])
    chunks = list(map(str, df.index[~chrs.isin(skip)]))
    cf = config.get("CHUNKS_FILTER")
    if cf:
        cf_set = set(map(str, cf))
        chunks = [c for c in chunks if c in cf_set]
    _chunks_cache[key] = chunks
    return df


def get_chunk_df_for_sample(sample_id, k, ds):
    """Return the chunk DataFrame for a given sample (cached)."""
    return _load_chunk_df(sample_id, k, ds)


def chunks_for(sample_id, k, ds):
    """Return the list of chunk IDs (as strings) for a given sample.

    Skip-chr filtered, with optional further filter via config['CHUNKS_FILTER']."""
    _load_chunk_df(sample_id, k, ds)
    return list(_chunks_cache[_chunk_cache_key(sample_id, k, ds)])


def chunks_per_chromosome_for(sample_id, k, ds):
    """Return {chromosome: [chunk_id, ...]} for a sample.

    Honors both SKIP_CHROMOSOMES (drops chunks on those chromosomes) and
    CHUNKS_FILTER (restricts to specific chunk IDs). With CHUNKS_FILTER set,
    `chunk_pairs_per_chromosome_for` will only return pairs where BOTH chunk
    IDs are in the filter — so stitching won't ask for neighbors you didn't
    select.
    """
    df = _load_chunk_df(sample_id, k, ds)
    skip = set(config.get("SKIP_CHROMOSOMES") or [])
    cf = config.get("CHUNKS_FILTER")
    cf_set = set(map(int, cf)) if cf else None
    out = {}
    for cid, row in df.iterrows():
        chrom = row["path_name"].split("#")[2]
        if chrom in skip:
            continue
        if cf_set is not None and cid not in cf_set:
            continue
        out.setdefault(chrom, []).append(cid)
    return out


def chunk_pairs_per_chromosome_for(sample_id, k, ds):
    """Return {chromosome: [(c_i, c_i+1), ...]} for the sample."""
    cpc = chunks_per_chromosome_for(sample_id, k, ds)
    pairs = {}
    for chrom, cids in cpc.items():
        cset = set(cids)
        for cid in cids:
            if cid + 1 in cset:
                pairs.setdefault(chrom, []).append((cid, cid + 1))
    return pairs


def get_ont_r10_fastq(wildcards):
    """Return the ONT R10 FASTQ path for wildcards.sample_id from config.

    Used by:
        - Snakefile
        - pga.smk
        - pga_regional.smk
        - positive_control.smk
        - downsample_reads.smk
        - shasta0.smk
        - hifiasm.smk
        - hifiasm_without_ec.smk
    """
    reads = config["ONT_R10_READS"]
    sample_id = wildcards.sample_id
    if sample_id not in reads:
        raise KeyError(
            f"No ONT R10 read path configured for sample '{sample_id}' in ONT_R10_READS"
        )
    return reads[sample_id]


def get_ont_r10_fai(wildcards):
    """Return the .fai index path for the per-sample ONT R10 FASTQ.

    Used by:
        - downsample_reads.smk
    """
    return f"{get_ont_r10_fastq(wildcards)}.fai"


def get_chain_bounds_for_chunk(wildcards):
    """Return vg gbz-query chain bounds (start:end) for a chunk ID.

    Resolved per-sample via the checkpoint output.

    Used by:
        - pga.smk
    """
    df = _load_chunk_df(wildcards.sample_id, wildcards.k, wildcards.ds)
    chunk_id = int(wildcards.chunk_id)
    start_node = df.loc[chunk_id, "start_node"]
    end_node = df.loc[chunk_id, "end_node"]
    start_orient = df.loc[chunk_id, "start_orientation"]
    end_orient = df.loc[chunk_id, "end_orientation"]
    return f"{start_node}{start_orient}:{end_node}{end_orient}"


def get_suffix_for_shastarun(shasta_conf):
    """Parse Shasta conf and return a p{k}_c{c} run suffix for output paths.

    Used by:
        - pga.smk
    """
    with open(shasta_conf, "r") as f:
        for line in f:
            if line.startswith("probability = "):
                p = line.split("=")[1].strip()
            elif line.startswith("k = "):
                k = line.split("=")[1].strip()
            elif line.startswith("mode3.minAnchorCoverage ="):
                c = line.split("=")[1].strip()
    return f"p{p}_k{k}_c{c}"


def get_suffix_for_shasta2run(shasta2_conf, anchors_conf):
    """Parse Shasta2 and vg_anchors confs and return an a{a}_c{c} run suffix.

    Used by:
        - pga.smk
    """
    with open(shasta2_conf, "r") as f:
        for line in f:
            if line.startswith("min-anchor-coverage = "):
                c = line.split("=")[1].strip()
    with open(anchors_conf, "r") as f:
        for line in f:
            if line.startswith("MIN_ANCHOR_LENGTH = "):
                a = line.split("=")[1].strip()
    return f"a{a}_c{c}"


def get_anchor_length_from_vg_anchors_conf(anchors_conf):
    """Read MIN_ANCHOR_LENGTH from a vg_anchors ini file.

    Used by:
        - pga.smk
        - final_targets/raw.smk
    """
    with open(anchors_conf, "r") as f:
        for line in f:
            if line.startswith("MIN_ANCHOR_LENGTH = "):
                return int(line.split(" = ")[1].strip())


def shasta2_external_suffix(config):
    """Path-safe suffix for the shasta2-external output dir, derived from
    RUN_SHASTA2_PER_CHUNK.extra_args. Returns "" for empty args (unsuffixed,
    back-compat) else "_<token>". MUST be used by BOTH the rules (pga.smk) and
    the target list (final_targets/raw.smk) so their paths always agree.

    Used by:
        - pga.smk
        - final_targets/raw.smk
    """
    import re, hashlib
    s = str((config.get("RUN_SHASTA2_PER_CHUNK", {}) or {}).get("extra_args", "") or "").strip()
    if not s:
        return ""
    tok = "_".join(t.lstrip("-") for t in s.split())     # drop leading dashes, join by _
    tok = re.sub(r"[^A-Za-z0-9._-]", "-", tok)           # keep it filesystem-safe
    if len(tok) > 80:                                    # stay well under the 255-char fs limit
        tok = tok[:60] + "-" + hashlib.md5(s.encode()).hexdigest()[:8]
    return "_" + tok


def filter_anchors_by_coverage(in_jsonl, out_jsonl, min_coverage):
    """Filter an extended anchors JSON by coverage (number of reads per anchor).

    The input is ONE big JSON array of records
        [ "<anchor_path>", [ [read_uuid, orient, start, end], ... ] ]
    where an anchor's coverage = len(reads sub-array). Records with
    coverage >= min_coverage are written to out_jsonl as a JSON array in the
    same shape (compact; whitespace-agnostic for any json.load reader).

    Parsed one top-level element at a time via JSONDecoder.raw_decode so peak RAM
    is ~ the source-text size, not a multi-GB Python object tree.

    Returns (total_anchors, kept_anchors).

    Used by:
        - pga.smk (rule filter_anchors_by_coverage)
    """
    import json
    with open(in_jsonl) as f:
        s = f.read()
    dec = json.JSONDecoder()
    n = len(s)
    i = s.find("[")
    if i < 0:
        raise ValueError(f"no opening '[' in {in_jsonl}")
    i += 1                              # step past the top-level '['
    WS = " \t\r\n,"
    kept = total = 0
    with open(out_jsonl, "w") as out:
        out.write("[")
        first = True
        while True:
            while i < n and s[i] in WS:          # skip whitespace / element commas
                i += 1
            if i >= n or s[i] == "]":             # end of the top-level array
                break
            rec, i = dec.raw_decode(s, i)          # parse exactly one anchor record
            total += 1
            cov = len(rec[1]) if len(rec) > 1 and rec[1] else 0
            if cov >= min_coverage:
                if not first:
                    out.write(",")
                out.write(json.dumps(rec, separators=(",", ":")))
                first = False
                kept += 1
        out.write("]")
    return total, kept


def construct_shasta2_params_str_from_config():
    """Build a Shasta2 parameter tag (k, p, c, C) from config SHASTA2 conf.

    Used by:
        - shasta2.smk
        - final_targets/raw.smk
    """
    shasta2_conf_file = config["SHASTA2"]["conf"]
    with open(shasta2_conf_file, "r") as f:
        for line in f:
            if line.startswith("k = "):
                k = int(line.split(" = ")[1].strip())
            if line.startswith("marker-density = "):
                p = float(line.split(" = ")[1].strip())
            if line.startswith("min-anchor-coverage = "):
                c = int(line.split(" = ")[1].strip())
            if line.startswith("max-anchor-coverage = "):
                C = int(line.split(" = ")[1].strip())
    return f"k{k}_p{p}_c{c}_C{C}"


## For chunking TSV
def get_output_file_name_for_chunking_tsv():
    """Get the output file name for the chunking TSV
    
    Used by:
        - pga_chunking.smk
        - final_targets/raw.smk
    """
    chunking_params = config["CHUNK_POINT_FINDING"]["chunking_params"]
    chunking_params_split = chunking_params.split()
    suffix=config["CHUNK_POINT_FINDING"]["file_prefix"]
    for i in range(0, len(chunking_params_split), 2):
        param = chunking_params_split[i][1:]
        value = int(chunking_params_split[i+1])
        if param == "t" and value > 1000:
            value = value // 1000
            suffix+=f"_{param}{value}k"
        elif param == "M" and value > 1000:
            value = value // 1000
            suffix+=f"_{param}{value}k"
        else:
            suffix+=f"_{param}{value}"
    return f"results_hs/graph/{{sample_id}}/{{sample_id}}-{{k}}{{ds}}-sampled.{suffix}.tsv"


def get_output_file_name_for_reliability_stats():
    """Build the anchors reliability stats TSV path from vg_anchors conf flags.

    Used by:
        - pga.smk
        - final_targets/raw.smk
    """
    vg_anchors_conf_file = config["VG_ANCHORS"]["conf"]
    with open(vg_anchors_conf_file, "r") as f:
        for line in f:
            if line.startswith("MIN_READS_FOR_PARTITION_COMPATIBILITY = "):
                partition_allele_cov_threshold = line.split(" = ")[1].strip()
            if line.startswith("ENABLE_PROBABILISTIC_RELIABILITY_CHECKING = "):
                M1_selected = line.split(" = ")[1].strip() == "True"
            if line.startswith("ENABLE_REFINED_PROBABILISTIC_RELIABILITY_CHECKING = "):
                M2_selected = line.split(" = ")[1].strip() == "True"
            if line.startswith("INVERSE_THRESHOLD = "):
                inverse_threshold = float(line.split(" = ")[1].strip())
            if line.startswith("ENABLE_BINOMIAL_RELIABILITY_CHECKING = "):
                M3_selected = line.split(" = ")[1].strip() == "True"
            if line.startswith("BINOMIAL_PVALUE_THRESHOLD = "):
                binomial_pvalue_threshold = line.split(" = ")[1].strip()
            if line.startswith("ALLELE_SKEW_PVALUE_THRESHOLD = "):
                allele_skew_pvalue_threshold = line.split(" = ")[1].strip()

    mantissa, exp = f"{inverse_threshold:.0e}".split("e")
    it_str = f"{mantissa}e{int(exp)}"

    if M1_selected:
        suffix = f"M1_IT_{it_str}"
    elif M2_selected:
        suffix = f"M2_IT_{it_str}"
    elif M3_selected:
        suffix = f"M3_P_{binomial_pvalue_threshold}_S_{allele_skew_pvalue_threshold}"
    else:
        suffix = f"HEUR_cov{partition_allele_cov_threshold}"

    return f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/reliable_snarl_stats/anchors_reliability_{suffix}.tsv"


def get_reference_path():
    """Return the FASTA path for config REFERENCE.

    Used by:
        - Snakefile
        - pga_regional.smk
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking/sv_comparison_sveval.smk
        - benchmarking_regional.smk
    """
    reference_genome = config.get("REFERENCE")
    return config[reference_genome]["FASTA"]


def get_reference_name():
    """Return the config key for the active reference genome (e.g. CHM13).

    Used by:
        - Snakefile
        - pga_regional.smk
        - final_targets/raw.smk
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking/sv_comparison_sveval.smk
        - benchmarking_regional.smk
    """
    reference_genome = config.get("REFERENCE")
    return reference_genome


def get_reference_giab_stratification_dir():
    """Return the GIAB stratification directory for config REFERENCE.

    Used by:
        - benchmarking/small_vars_comparison.smk
    """
    reference_genome = config.get("REFERENCE")
    return config[reference_genome]["STRATIFICATION"]


def get_reference_trf_bed_for_hapdiff(reference):
    """Return the TRF/VNTR BED path for a reference, or None if unset.

    Used by:
        - final_targets/raw.smk
        - benchmarking/sv_comparison.smk
        - structural_variants.smk
    """
    reference_genome = config.get("REFERENCE")
    return config.get(reference_genome, {}).get("TRF_BED", None)


def _censat_flank_suffix():
    """Return a cenSat flank suffix for CHM13 benchmarking paths, or ''.

    Used by:
        - Snakefile
        - helpers.smk (get_truth_set_path, get_truth_set_label)
    """
    flank = int(config.get("CENSAT_FLANK", 0))
    if config.get("REFERENCE") == "CHM13" and flank > 0:
        return f"_censatF_{flank}"
    return ""


def get_truth_set_path(reference, variant_class):
    """Return the processed truth-set VCF path for a reference and variant class.

    Used by:
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking/sv_comparison_sveval.smk
        - benchmarking_regional.smk
    """
    if variant_class == "sv":
        which_truth_set = config.get("WHICH_TRUTH_SET_FOR_SVS")
    else:
        which_truth_set = config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")

    truth_set_path = config[reference][which_truth_set]["VCF"]
    censat_suffix = _censat_flank_suffix()

    if variant_class == "sv":
        if reference == "CHM13":
            return f"{truth_set_path.replace('.vcf.gz', '')}.nocensat{censat_suffix}.vcf.gz"
        elif reference == "GRCh38":
            return f"{truth_set_path.replace('.vcf.gz', '')}.vcf.gz"
        elif reference == "GRCh37":
            return f"{truth_set_path.replace('.vcf.gz', '')}.skip_chrs.vcf.gz"
        else:
            return truth_set_path
    else:
        if reference == "CHM13":
            return f"{truth_set_path.replace('.vcf.gz', '')}.smvars.nocensat{censat_suffix}.vcf.gz"
        elif reference == "GRCh38":
            return f"{truth_set_path.replace('.vcf.gz', '')}.smvars.vcf.gz"
        else:
            return truth_set_path


def get_truth_set_bed(reference, variant_class):
    """Return the truth-set benchmark BED path, or None if not configured.

    Used by:
        - Snakefile
        - final_targets/raw.smk
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking/sv_comparison_sveval.smk
        - benchmarking_regional.smk
    """
    if variant_class == "sv":
        which_truth_set = config.get("WHICH_TRUTH_SET_FOR_SVS")
    else:
        which_truth_set = config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")
    ref_cfg = config.get(reference, {}).get(which_truth_set, {})
    return ref_cfg.get("BED", None)


def get_truth_set_name(variant_class):
    """Return the raw config key for the active truth set (sv or smallvars).

    Used by:
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking_regional.smk
    """
    if variant_class == "sv":
        return config.get("WHICH_TRUTH_SET_FOR_SVS")
    else:
        return config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")


def get_truth_set_label(variant_class):
    """Return the truth-set label for output paths, including cenSat flank suffix.

    Used by:
        - final_targets/raw.smk
        - benchmarking/sv_comparison.smk
        - benchmarking/small_vars_comparison.smk
        - benchmarking/sv_comparison_sveval.smk
    """
    return get_truth_set_name(variant_class) + CENSAT_FLANK_DIR_SUFFIX

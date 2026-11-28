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


def get_marker_length_from_shasta2_conf(shasta2_conf, default=1):
    """Read the marker length (`k = N`) from a shasta2 config file.

    Used as the anchor width for shasta2-DEFAULT anchors, which are marker-based (unlike the
    external a0 anchors, which are variable-length vg paths represented as 1 bp points)."""
    try:
        with open(shasta2_conf) as fh:
            for line in fh:
                line = line.split("#", 1)[0].strip()
                if line.replace(" ", "").startswith("k="):
                    return int(line.split("=", 1)[1].strip())
    except (OSError, ValueError):
        pass
    return default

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
    keep_mask = ~chrs.isin(skip)
    # CHROMOSOME_FILTER: restrict to specific chromosomes (like CHUNKS_FILTER for chunks).
    # Applied at the source so every per-chunk rule follows it too. Composes with
    # SKIP_CHROMOSOMES (skip still drops) and CHUNKS_FILTER below (intersection).
    chrom_filter = config.get("CHROMOSOME_FILTER")
    if chrom_filter:
        keep_mask &= chrs.isin(set(chrom_filter))
    chunks = list(map(str, df.index[keep_mask]))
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
    # CHROMOSOME_FILTER: keep only these chromosomes (None -> all). Composes with
    # SKIP_CHROMOSOMES (skip wins) and CHUNKS_FILTER (intersection).
    chrom_filter = config.get("CHROMOSOME_FILTER")
    chrom_keep = set(chrom_filter) if chrom_filter else None
    cf = config.get("CHUNKS_FILTER")
    cf_set = set(map(int, cf)) if cf else None
    out = {}
    for cid, row in df.iterrows():
        chrom = row["path_name"].split("#")[2]
        if chrom in skip:
            continue
        if chrom_keep is not None and chrom not in chrom_keep:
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
    """Return the long-read source path for wildcards.sample_id from config.

    Which config section is read is selected by READ_TYPE_TECH (sequencing technology; this is
    SEPARATE from READ_TYPE, which stays raw-vs-error-corrected):
        READ_TYPE_TECH == "HIFI_READS" -> config["HIFI_READS"]    (PacBio HiFi; may be .bam/.cram)
        anything else / unset          -> config["ONT_R10_READS"] (ONT R10 FASTQ)

    The returned path is the RAW source, which for HiFi is typically an unaligned BAM.
    convert_fq_to_fasta handles both (samtools fasta for BAM/CRAM, awk for FASTQ). Tools that
    need FASTQ/FASTA specifically (e.g. vg giraffe) should use get_giraffe_reads() instead.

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
    if is_hifi_read_type():
        section_name, reads = "HIFI_READS", config.get("HIFI_READS", {}) or {}
    else:
        section_name, reads = "ONT_R10_READS", config.get("ONT_R10_READS", {}) or {}
    sample_id = wildcards.sample_id
    if sample_id not in reads:
        raise KeyError(
            f"No read path configured for sample '{sample_id}' in {section_name}"
        )
    return reads[sample_id]


def is_hifi_read_type():
    """True when the config selects PacBio HiFi reads (READ_TYPE_TECH: 'HIFI_READS').

    READ_TYPE_TECH is the sequencing technology; READ_TYPE remains raw-vs-error-corrected.
    """
    return config.get("READ_TYPE_TECH") == "HIFI_READS"


def get_giraffe_preset():
    """`vg giraffe --parameter-preset` matching the configured read type.

    vg offers: chaining-sr / default / fast / hifi / r10 / srold.
    """
    return "hifi" if is_hifi_read_type() else "r10"


def get_minimap2_read_preset():
    """minimap2 `-ax` preset for aligning READS to a linear reference.

    map-hifi for PacBio HiFi, map-ont otherwise. This is only for READ alignment -- assembly-to-
    reference alignments use config MINIMAP.asmPreset (asm10) and are unaffected.
    """
    return "map-hifi" if is_hifi_read_type() else "map-ont"


def get_reads_fastq(wildcards):
    """Reads as FASTQ for aligners (vg giraffe, minimap2).

    No aligner here reads a BAM directly, and the HiFi source IS an unaligned BAM, so return the
    converted results/reads/{sample}.fastq (rule convert_reads_to_fastq). FASTQ rather than FASTA
    so base qualities survive -- see get_giraffe_reads for why that matters to the GAF layout.
    ONT R10 is already FASTQ and is used directly, so that path is unchanged.
    """
    if is_hifi_read_type():
        return f"results/reads/{wildcards.sample_id}.fastq"
    return get_ont_r10_fastq(wildcards)


def get_giraffe_reads(wildcards):
    """Reads file handed to `vg giraffe -f`.

    giraffe's -f takes FASTQ/FASTA only -- it cannot read a BAM. The HiFi source is an unaligned
    BAM, so point giraffe at the converted results/reads/{sample}.FASTQ (convert_reads_to_fastq,
    via `samtools fastq`).

    It must be FASTQ, not FASTA: with no base qualities giraffe omits the bq:Z: GAF tag, the tag
    columns shift 16 -> 15, and vg_anchors' fixed CS_TAG_ID then reads the wrong column and fails
    every record with "ERROR IN CS LINE" (0 reads -> 0 snarls -> no anchors).

    ONT R10 is already FASTQ, so it is used directly and that path is unchanged.
    """
    if is_hifi_read_type():
        return f"results/reads/{wildcards.sample_id}.fastq"
    return get_ont_r10_fastq(wildcards)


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


def shasta2_external_conf(config):
    """The shasta2 conf for assemblies from external (vg-anchors / pangenome) anchors: SHASTA2.external_conf,
    or SHASTA2.conf where a config gives only one, as every config before 2026-10-19 did. SHASTA2.conf is the
    conf for shasta2's own (default) anchors, and the one their marker length is read from.

    Used by:
        - pga.smk
        - pga_combine_per_chrom.smk
    """
    shasta2 = config["SHASTA2"]
    return shasta2.get("external_conf") or shasta2["conf"]


def hg002_aligned_reads_fastq(wildcards):
    """The FASTQ of one chromosome's HG002-aligned reads: HG002_ALIGNED_READS.<sample_id>.fastq_glob in its
    fastq_dir, with {chromosome} filled in. For E821 these are Konstantinos's files, the reads whose PRIMARY
    alignment is on that chromosome (maternal or paternal) when all reads are aligned to HG002 v1.1 with
    `minimap2 -ax lr:hqae --secondary=no`, any MAPQ (E821_StdMix_<chr>:0-<Mb>.fastq). Exactly one file must match.

    Used by:
        - pga_combine_per_chrom.smk (rule hg002_aligned_reads_per_chromosome)
    """
    import glob
    from snakemake.exceptions import WorkflowError
    s = config["HG002_ALIGNED_READS"][wildcards.sample_id]
    pattern = f"{s['fastq_dir']}/{s['fastq_glob'].replace('{chromosome}', wildcards.chromosome)}"
    hits = glob.glob(pattern)
    if len(hits) == 1:
        return hits[0]
    # 2026-11-21: Konstantinos's per-chromosome FASTQs were deleted (by 2026-11-14; only the BAM is left). A read set
    # already made from one (results/reads/<sample>/hg002_aligned/<chr>.fasta + .fai + .source.txt, which records
    # the FASTQ) is kept as it is: no input, so the rule is not rerun.
    import os
    made = f"results/reads/{wildcards.sample_id}/hg002_aligned/{wildcards.chromosome}"
    if not hits and all(os.path.exists(made + x) for x in (".fasta", ".fasta.fai", ".source.txt")):
        return []
    raise WorkflowError(f"HG002-aligned reads for {wildcards.sample_id} {wildcards.chromosome}: {len(hits)} files match {pattern}")


def shasta2_default_reads(wildcards):
    """The reads the shasta2-DEFAULT per-chromosome assembly gets. SHASTA2.default_reads "hg002_aligned" (since
    2026-10-20, the user's rule): the chromosome's HG002-aligned reads, made once into results/reads/<sample>/
    hg002_aligned/<chr>.fasta and shared by every region and shasta2 build. "graph" (the default, and every
    config before): the region's reads from the graph, as the vg-anchors assemblies use.

    Used by:
        - pga_combine_per_chrom.smk (rule run_shasta2_assembly_default_per_chromosome)
    """
    if str(config["SHASTA2"].get("default_reads", "graph")) == "hg002_aligned":
        return f"results/reads/{wildcards.sample_id}/hg002_aligned/{wildcards.chromosome}.fasta"
    return (f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/"
            f"{wildcards.chromosome}/shasta/{wildcards.sample_id}.subregion.fasta")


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


def shasta2_default_min_read_length_arg(config):
    """The --min-read-length the shasta2-DEFAULT assembly is given. RUN_SHASTA2_PER_CHUNK.default_min_read_length:
    "conf" gives none, so the shasta2 conf's own min-read-length applies; a number gives that; unset gives
    RUN_SHASTA2_PER_CHUNK.min_read_length, as every config before 2026-10-19 did. None either where
    default_extra_args has its own, since shasta2 takes an option once.

    Used by:
        - pga_combine_per_chrom.smk
    """
    run = config.get("RUN_SHASTA2_PER_CHUNK", {}) or {}
    if "--min-read-length" in str(run.get("default_extra_args", "") or "").split():
        return ""
    value = run.get("default_min_read_length", run.get("min_read_length"))
    if value is None or str(value).strip().lower() == "conf":
        return ""
    return f"--min-read-length {int(value)}"


def shasta2_default_suffix(config):
    """Path-safe suffix for the shasta2-DEFAULT output dir, from RUN_SHASTA2_PER_CHUNK.default_extra_args
    (same token rules as shasta2_external_suffix). "" when unset, so the dir stays `shasta2_default`
    and existing default assemblies are reused. A numeric default_min_read_length adds its own token, so
    a cutoff given that way names the dir as one given in default_extra_args would."""
    import re, hashlib
    run = config.get("RUN_SHASTA2_PER_CHUNK", {}) or {}
    s = str(run.get("default_extra_args", "") or "").strip()
    mrl = run.get("default_min_read_length")
    if mrl is not None and str(mrl).strip().lower() != "conf":
        s = f"--min-read-length {int(mrl)} {s}".strip()
    if not s:
        return ""
    tok = "_".join(t.lstrip("-") for t in s.split())
    tok = re.sub(r"[^A-Za-z0-9._-]", "-", tok)
    if len(tok) > 80:
        tok = tok[:60] + "-" + hashlib.md5(s.encode()).hexdigest()[:8]
    return "_" + tok


def shasta2_default_dir(config):
    """combined/{chromosome}/<this>/ for the shasta2-default assembly. Used by pga_combine_per_chrom.smk,
    pga_sv_benchmark_per_chrom.smk and final_targets/raw.smk so their paths always agree. The profile
    reruns on mtime only, so new default_extra_args must change the dir to get a new assembly."""
    return "shasta2_default" + shasta2_default_suffix(config)


def get_shasta2_anchor_types():
    """Normalize RUN_SHASTA2_PER_CHUNK.anchor_type into a SET of {"external", "default"}.

    Accepts a single string ("external" / "default"), the string "both", or a list
    (e.g. ["external", "default"]) -- so a single run can build BOTH shasta2 flavors.

    Used by:
        - final_targets/raw.smk (per-chromosome combined assembly target gating)
    """
    at = (config.get("RUN_SHASTA2_PER_CHUNK", {}) or {}).get("anchor_type", "external")
    if isinstance(at, (list, tuple, set)):
        return {str(x).strip() for x in at if str(x).strip()}
    if str(at).strip().lower() == "both":
        return {"external", "default"}
    return {str(at).strip()}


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

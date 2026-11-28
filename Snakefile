# =====================================================================================
# vg-call anchor-set testing workflow
#
#   [vg call at a vg_commit, one job per chromosome -> anchors TSV + VCF]
#   raw vg-call anchors                                  per chromosome in `chroms`
#     -> [RBH finding, +/- binomial reliability]        per anchor_set x rbh_mode
#       -> quality filter (gqn / rel / RBH reliability)  x qual
#         -> coverage filter (mac)                       x mac   (minimum reads, or a keep-list policy: mac<tag>,
#                                                                 see "coverage policies" below)
#           -> shasta2 ExternalAnchors
#             -> shasta2 assembly                        x shasta2_params
#               -> align to HG002v1.1 -> metrics / uncovered BED / anchor funnel
#
# The path layout mirrors that nesting exactly, which is the point: every stage is shared by
# everything downstream of it. One RBH run (~10 min) serves all quals; one quality-filtered JSON
# serves all macs. Flattening the paths
# into a single config tag would silently recompute each of those per leaf.
#
# Usage:
#   snakemake --dry-run                       # ALWAYS check the job count first
#   snakemake --keep-going -j 20 \
#     --cluster 'sbatch -p {resources.slurm_partition} -c {threads} \
#                --mem {resources.mem_mb} -t {resources.runtime} \
#                -o logs/slurm/%x_%j.out -J vc_{rule}' \
#     --latency-wait 60
#
# --keep-going matters: an over-aggressive filter can leave a configuration with too few anchors
# to assemble, and that point failing should not take the rest of the sweep down with it.
# =====================================================================================

import glob
import os
import re
import sys
from itertools import product

configfile: "config.yaml"

RUN = config.get("run_name")
if not RUN:
    raise WorkflowError("config.yaml must set `run_name` -- it namespaces results/ and logs/ so "
                        "a second sweep cannot overwrite the first one's outputs.")

RESULTS = f"results/{RUN}"
LOGS = f"logs/{RUN}"
BENCH = f"benchmarks/{RUN}"   # per-job runtime, max RSS, CPU time (Snakemake benchmark TSVs)

# Every rule's `resources:` names one of these two logical partitions, never a literal SLURM
# partition name, so config.yaml's single `compute_mode` switch (cpu|gpu) moves the whole sweep
# with one edit instead of a Snakefile-wide find/replace.
_COMPUTE_MODES = {
    "cpu": {"short": "short", "medium": "medium", "long": "long"},
    "gpu": {"short": "gpu", "medium": "gpu", "long": "gpu"},
    # every rule on `long`, for when medium's and gpu's queues are far deeper (2026-10-20: 435 and 3,009 jobs
    # ahead of ours, against 50 on long)
    "long": {"short": "long", "medium": "long", "long": "long"},
    # every rule on `medium` (2026-11-05: long's estimated starts were 2 days out, medium's 3 h; medium allows 12 h)
    "medium": {"short": "medium", "medium": "medium", "long": "medium"},
}
_compute_mode = config.get("compute_mode", "cpu")
if _compute_mode not in _COMPUTE_MODES:
    raise WorkflowError(f"compute_mode {_compute_mode!r} must be one of {sorted(_COMPUTE_MODES)}")
PART = dict(_COMPUTE_MODES[_compute_mode])
# partitions: {short: <name>, medium: <name>, long: <name>} puts your cluster's partition names in place of the
# ones above (applied after compute_mode; optional).
_bad_parts = sorted(set(config.get("partitions") or {}) - set(PART))
if _bad_parts:
    raise WorkflowError(f"partitions: unknown keys {_bad_parts}; use short, medium and long")
PART.update({k: str(v) for k, v in (config.get("partitions") or {}).items()})

def _wf_path(p):
    """A config path: absolute, or relative to the workflow folder (the bundled scripts)."""
    return p if not p or os.path.isabs(p) else os.path.join(workflow.basedir, p)


# Node-local scratch for jobs that stage files (vg call's reads, shasta2's run, RBH, the container pull):
# $TMPDIR when the scheduler sets it, else config.yaml's tmp_dir.
TMP_FALLBACK = str(config.get("tmp_dir") or "/tmp")


ANCHOR_SETS = config["anchor_sets"]
S = {k: _wf_path(v) for k, v in config["scripts"].items()}
M = config["metrics"]
RBH = config["rbh"]
V = dict(config.get("vntr_pruning", {}))
V["scripts"] = _wf_path(V.get("scripts", ""))
# scripts/alignment_chain.sh takes its tools and reference from the environment
ALN_ENV = (f"PGA_MINIMAP2={config['minimap2']} PGA_ANALYZE_PAF={config['analyze_paf']} "
           f"PGA_CLIP_CENSAT={S['clip_censat']} PGA_CENSAT_BED={config['censat_bed']} "
           f"PGA_LASSEN={config['lassen']} PGA_REFERENCE={config['reference']} ")
# folders the shasta2 container must see (reads, outputs); config.yaml: singularity_binds
SING_BINDS = " ".join(f"-B {b}" for b in config.get("singularity_binds", []))
VC = config.get("vg_call", {})
CHROMS = [str(c) for c in config["chroms"]]

# A vg_commit set's whole-genome call lives outside results/<run>/: it takes hours, and every run
# naming the same set reuses it.
#
# vgcall_dir: the graph-derived files (node lengths, chromosome node ranges, VNTR walks) live in
# <vgcall_dir>/db/, so a run on another graph (vg_call.graph) needs its own directory; otherwise it
# would reuse the files made from this one. Logs and benchmarks follow it.
VGCALL = config.get("vgcall_dir", "results/vgcall")
_VG_SUB = os.path.relpath(VGCALL, "results")
VGLOGS = f"logs/{_VG_SUB}"
VGBENCH = f"benchmarks/{_VG_SUB}"

if "{chrom}" not in config["reads_fasta"] and len(CHROMS) > 1:
    raise WorkflowError("reads_fasta must contain {chrom} when `chroms` lists more than one chromosome")
# reads_fasta_by_chrom: {chrom: FASTA} overrides reads_fasta for the chromosomes it names, e.g. one chromosome
# on its reads by alignment (rule reads_from_gaf) while the others keep the reads their anchors name.
READS_BY_CHROM = {str(c): str(p) for c, p in (config.get("reads_fasta_by_chrom") or {}).items()}


def reads_fasta(chrom):
    if chrom in READS_BY_CHROM:
        return READS_BY_CHROM[chrom]
    return config["reads_fasta"].replace("{chrom}", chrom)


def stage7_extra(vmode):
    """Stage 7's extra options for a VNTR mode: H<n> -> --selfmatch-het-per-kb n, A<s> -> the array rule,
    S<n> -> --vntr-min-span n (a VNTR cluster is pruned from n bp instead of vntr_pruning.min_span; the H rule
    keeps min_span), a trailing X<d> -> --scatter-min-delta d (the anchors inside windows where reads agree on a
    length change of >= d bp but each read puts it in a different edge; XG<d>: the same, measured against the CHM13
    path distance instead of the edge median; XS<d>: the strict form -- >= 5 reads, window <= 15 kb). A final D<d> is
    not a stage-7 option: it
    adds rule vntr_readdrop (single read pins, not anchors)."""
    h = re.match(r"interiorH(\d+)", vmode)
    a = re.search(r"A(\d+)(?:S\d+)?(?:X[GS]?\d+)?(?:D\d+)?$", vmode)
    sp = re.search(r"(?<!X)S(\d+)(?:X[GS]?\d+)?(?:D\d+)?$", vmode)
    x = re.search(r"X([GS]?)(\d+)(?:D\d+)?$", vmode)
    opts = [f"--selfmatch-het-per-kb {h.group(1)}"] if h else []
    if a:
        opts.append(f"--array-min-stutter {a.group(1)} --array-bed {V['array_bed']} --censat-bed {V['censat_bed']}")
    if sp:
        opts.append(f"--vntr-min-span {sp.group(1)}")
    if x:
        opts.append(f"--scatter-min-delta {x.group(2)}" + (" --scatter-ref graph" if x.group(1) == "G" else "")
                    + (" --scatter-min-reads 5 --scatter-max-span 15000" if x.group(1) == "S" else "")
                    + ("" if a else f" --censat-bed {V['censat_bed']}"))
    return " ".join(opts)


def vntr_mode(aset):
    """The set's `vntr_prune:` mode (interior | interiorH<n> | interiorH<n>A<s>, each optionally ending S<n> | P<n>),
    or None when unset / `off`."""
    m = str(ANCHOR_SETS[aset].get("vntr_prune") or "off")
    if m == "off":
        return None
    if not re.fullmatch(r"interior(H\d+)?(A\d+)?(S\d+)?(X[GS]?\d+)?(D\d+)?|P\d+", m):
        raise WorkflowError(f"anchor set {aset}: vntr_prune must be interior, interiorH<n> (e.g. interiorH10), "
                            f"interiorH<n>A<s> (e.g. interiorH10A20), any of those + S<n> (e.g. interiorH10A20S0) and/or X<d> "
                            f"(e.g. interiorH10A20S0X50), any of those + D<d> (e.g. interiorH10A20S0X50D100), "
                            f"P<n> (e.g. P25) or off, not {m!r}")
    return m


for _a, _s in config["anchor_sets"].items():
    if bool(_s.get("raw_tsv")) == bool(_s.get("vg_commit")):
        raise WorkflowError(f"anchor set {_a}: give exactly one of `raw_tsv:` (an existing anchors TSV) "
                            f"or `vg_commit:` (anchors from vg call at that commit)")
    if _s.get("raw_tsv") and not _s.get("chrom"):
        raise WorkflowError(f"anchor set {_a}: a raw_tsv set needs `chrom:`, the chromosome its anchors cover")
    if _s.get("vg_commit") and not VC:
        raise WorkflowError(f"anchor set {_a} sets vg_commit but config.yaml has no `vg_call:` block")
    if _s.get("vg_commit") and _s.get("drop_anchors"):
        raise WorkflowError(f"anchor set {_a}: drop_anchors is a list for one chromosome's raw_tsv; "
                            f"a vg_commit set covers every chromosome in `chroms`")
    if _s.get("drop_anchors") and (_s.get("vntr_prune") or "off") != "off":
        raise WorkflowError(f"anchor set {_a}: give either `drop_anchors:` or `vntr_prune:`, not both")
    if (_s.get("vntr_prune") or "off") != "off" and not V:
        raise WorkflowError(f"anchor set {_a} sets vntr_prune but config.yaml has no `vntr_pruning:` block")
    if _s.get("wholegenome") and not _s.get("vg_commit"):
        raise WorkflowError(f"anchor set {_a}: `wholegenome: true` needs `vg_commit:` (it runs vg call)")

VG_SETS = {_a: _s for _a, _s in config["anchor_sets"].items() if _s.get("vg_commit")}
# `wholegenome: true` sets get their per-chromosome anchors and VCF by splitting one whole-genome vg call
# (rule split_wholegenome) rather than from one vg call per chromosome (rule vg_call).
WG_SETS = [_a for _a, _s in VG_SETS.items() if _s.get("wholegenome")]
PERCHROM_SETS = [_a for _a in VG_SETS if _a not in WG_SETS]


def any_of(names):
    """A wildcard pattern matching exactly these names (nothing, if there are none)."""
    return "|".join(re.escape(n) for n in names) if names else "$^"

# Where vg call reads the alignments from. gafbase: the GAF-base and GBZ-base databases (gbz_db, gaf_db),
# one `gbz-base query` per read window. tabix: the sorted, bgzipped GAF (reads_gaf_sorted) through its tabix
# index (reads_gaf_index), read in vg's own threads; the faster of the two for a whole-genome call.
READ_SOURCE = VC.get("read_source", "gafbase")
if READ_SOURCE not in ("gafbase", "tabix"):
    raise WorkflowError(f"vg_call.read_source must be gafbase or tabix, not {READ_SOURCE!r}")
if READ_SOURCE == "tabix" and not VC.get("reads_gaf_index"):
    raise WorkflowError("vg_call.read_source: tabix needs vg_call.reads_gaf_index (the .tbi of reads_gaf_sorted)")


def vg_build(commit, what):
    """The vg_<sha9> binary scripts/build_vg.sh installed for `commit`."""
    commit = str(commit)
    found = [f for f in glob.glob(os.path.join(VC["builds"], f"vg_{commit}*"))
             if not f.endswith((".info", ".partial"))]
    if len(found) != 1:
        raise WorkflowError(f"{what}: {len(found)} vg builds in {VC['builds']} match commit "
                            f"{commit} (need exactly 1). Build it with: scripts/build_vg.sh {commit}")
    return found[0]


def vg_bin(vgset):
    return vg_build(VG_SETS[vgset]["vg_commit"], f"anchor set {vgset}")


def graph_vg():
    """The vg build that reads the graph (node ranges, VNTR walks, node lengths). Any build gives the
    same files; vg_call.graph_vg_commit pins which, so adding or reordering anchor sets does not
    change this input and rerun everything downstream of it."""
    if VC.get("graph_vg_commit"):
        return vg_build(VC["graph_vg_commit"], "vg_call.graph_vg_commit")
    if not VG_SETS:
        raise WorkflowError("reading the graph needs a vg build: add an anchor set with `vg_commit:`")
    return vg_bin(next(iter(VG_SETS)))

# ---- VNTR pruning switch: vntr_prune_modes -------------------------------------------------
# Like rbh_modes, but applied to the anchor-set list. [off] (the default) leaves every set as
# configured. Each other mode adds a pruned copy `<set>_vntr<Mode>` of every set that does not
# already prune itself (interior -> _vntrInterior, interiorH10 -> _vntrInteriorH10, P25 -> _vntrP25);
# leaving `off` out drops the
# unpruned originals from the run. A copy reuses its source set's converted raw anchors through
# symlinks (rule link_raw_anchors), so the TSV -> JSON conversion runs once per raw TSV. An explicit
# anchor_sets entry with the same name as a copy wins.
# YAML reads a bare `off` as False, so accept that (and false/none) as off
VNTR_MODES = ["off" if (m is False or m is None or str(m).lower() in ("off", "false", "none")) else str(m)
              for m in (config.get("vntr_prune_modes") or ["off"])]
for _m in VNTR_MODES:
    if not re.fullmatch(r"off|interior(H\d+)?(A\d+)?(S\d+)?(X[GS]?\d+)?(D\d+)?|P\d+", _m):
        raise WorkflowError(f"vntr_prune_modes entry {_m!r} must be off, interior, interiorH<n>, interiorH<n>A<s> "
                            f"(any of these + S<n> and/or X<d>, e.g. interiorH10A20S0X50) or P<n> (e.g. P25)")
if any(_m != "off" for _m in VNTR_MODES) and not V:
    raise WorkflowError("vntr_prune_modes asks for pruning but config.yaml has no `vntr_pruning:` block")

DERIVED_FROM = {}      # pruned copy -> the configured set whose raw anchors it reuses
_expanded = {}
for _a, _s in config["anchor_sets"].items():
    _self_pruned = bool(_s.get("drop_anchors")) or (_s.get("vntr_prune") or "off") != "off"
    if _self_pruned or "off" in VNTR_MODES:
        _expanded[_a] = _s
    if _self_pruned:
        continue
    for _m in VNTR_MODES:
        _k = _a + "_vntr" + _m[:1].upper() + _m[1:]
        if _m == "off" or _k in config["anchor_sets"]:
            continue
        _expanded[_k] = {**_s, "vntr_prune": _m}
        DERIVED_FROM[_k] = _a
ANCHOR_SETS = _expanded


def source_spec(aset):
    """The configured anchor_sets entry behind a set (a vntr copy's is its source set's)."""
    return config["anchor_sets"][DERIVED_FROM.get(aset, aset)]


def set_chroms(aset):
    """Chromosomes this set runs on: `chroms`, cut to its own `chrom:` for a raw_tsv set."""
    spec = source_spec(aset)
    return [c for c in CHROMS if c == str(spec["chrom"])] if spec.get("raw_tsv") else CHROMS


def raw_tsv(aset, chrom):
    spec = source_spec(aset)
    if spec.get("raw_tsv"):
        return spec["raw_tsv"]
    return f"{VGCALL}/{DERIVED_FROM.get(aset, aset)}/chroms/{chrom}.anchors.tsv"


def vg_commit_of(aset):
    return str(source_spec(aset).get("vg_commit") or "external")


def aset_vcf(aset, chrom):
    """vg-call VCF of an anchor set on one chromosome. A vg_commit set's is cut from its whole-genome VCF;
    a raw_tsv set's is its `vcf:` if given, else the single *.vcf next to its raw_tsv. Needed only by the
    homozygous-anchor quals (keep_hom / desert_rescue), so a missing VCF is an error only when one of those runs."""
    spec = source_spec(aset)
    if spec.get("vg_commit"):
        return f"{VGCALL}/{DERIVED_FROM.get(aset, aset)}/chroms/{chrom}.vcf"
    if spec.get("vcf"):
        return spec["vcf"]
    d = os.path.dirname(spec["raw_tsv"])
    found = sorted(f for f in os.listdir(d) if f.endswith(".vcf")) if os.path.isdir(d) else []
    return os.path.join(d, found[0]) if len(found) == 1 else None


DERIVED_RE = "|".join(re.escape(_k) for _k in sorted(DERIVED_FROM, key=len, reverse=True)) or "$^"

VALID_RBH_MODES = ("norbh", "rbh", "rbhnobinom")
for m in config["rbh_modes"]:
    if m not in VALID_RBH_MODES:
        raise WorkflowError(f"rbh_mode {m!r} not one of {VALID_RBH_MODES}")



# ---- tags ---------------------------------------------------------------------------
def qual_tag(q):
    """{gqn: 0.3, rel: 8.0} -> 'gqn0.3_rel8.0'. `none` is rendered NONE because 'gqnnone'
    runs together into an unreadable word (same convention as the grid-search plots)."""
    g = "NONE" if str(q["gqn"]).lower() == "none" else str(q["gqn"])
    r = "NONE" if str(q["rel"]).lower() == "none" else str(q["rel"])
    tag = f"gqn{g}_rel{r}"
    if str(q.get("combine", "and")).lower() == "or":   # keep an anchor when gqn OR rel passes (norbh only)
        tag += "_or"
    svr = q.get("sv_rescue")
    if svr:   # {min_len: 50, min_reads: 3} -> _svr50r3: put back het SV sites' anchors after the filters (norbh only)
        tag += f"_svr{int(svr.get('min_len', 50))}r{int(svr.get('min_reads', 3))}"
    sr = q.get("sparse_rescue")
    if sr:   # {min_n: 6, max_dist: 10000} -> _sr6d10k (rbh mode only; see filter_rbh_merged_by_class.py)
        d = int(sr.get("max_dist", 10000))
        dist = str(d // 1000) + "k" if d % 1000 == 0 else str(d)
        tag += "_sr" + str(int(sr.get("min_n", 6))) + "d" + dist
    if q.get("keep_missing_gqn"):   # keep vg-call anchors with gqn '.' whose reliability passes (rbh mode only)
        tag += "_keepdot"
    if q.get("keep_hom"):   # {vcf: <vg-call VCF>}: keep every homozygous-snarl anchor regardless of gqn/rel (rbh mode only)
        tag += "_keephom"
    dr = q.get("desert_rescue")
    if dr:   # true | {min_step: 20000, vcf, exclude}: rescue dropped homozygous anchors only inside long anchor-free steps
        tag += "_desert" + str(int((dr if isinstance(dr, dict) else {}).get("min_step", 20000)) // 1000) + "k"
    lsr = q.get("long_step_rescue")
    if lsr:   # true | {min_step: 5000}: put back dropped homozygous anchors inside steps > min_step after the filters (norbh only)
        tag += "_lsr" + str(int((lsr if isinstance(lsr, dict) else {}).get("min_step", 5000)) // 1000) + "k"
    if q.get("keep_fill"):   # true: keep vg-call v10 fill anchors (snarl fill<node>.<pin>, no gqn/rel) past the gqn/rel filter (norbh only)
        tag += "_fill"
    cmc = q.get("cen_min_cov")
    if cmc:   # {min: 5, nodes: <node list>} -> _cen5: the coverage filter keeps anchors on the listed nodes with >= min reads
        tag += "_cen" + str(int(cmc["min"]))
    return tag


QUAL_BY_TAG = {qual_tag(q): q for q in config["quals"]}

# ---- coverage policies (2026-11-20, cov_select; backup Snakefile.bak_20261120_pre_covsel) ---------------------
# A coverage policy is a named keep-list. Wherever a mac number can stand (the {mac} wildcard, a `macs:` entry, a
# target path), a policy tag can too: .../<qual>/mac<tag>/ is the coverage stage that keeps EXACTLY the anchors named
# in the policy's list for that chromosome (one anchor_name per line; scripts/filter_anchors_json_by_keep_list.py)
# and applies no minimum. An integer mac is the absolute minimum it always was; with no policy declared nothing
# changes. Policies sit side by side under one quality stage, so a new one runs only filter_coverage ->
# convert_to_shasta2 -> shasta2_assembly. Declared in config, both keys optional:
#   cov_policies: {<tag>: {keep_list: "<path with {chrom}>"}}
#   cov_policy_dir: <dir>   every subfolder <dir>/<tag>/ is a policy with keep_list <dir>/<tag>/{chrom}.txt
#                           (cov_policies wins on a name clash; a subfolder whose name is not a tag is ignored)
# <keep_list>.gz is read when <keep_list> itself does not exist. A tag starts with a letter, so it never reads as a
# number, and is [A-Za-z0-9._-] without "__" (it is a path segment and a field of the "__"-joined labels).
_COV_TAG = re.compile(r"[A-Za-z][A-Za-z0-9._-]*")
COV_POLICIES = {}
if config.get("cov_policy_dir"):
    _d = str(config["cov_policy_dir"])
    if not os.path.isdir(_d):
        raise WorkflowError(f"cov_policy_dir {_d!r} is not a directory")
    COV_POLICIES = {_t: {"keep_list": os.path.join(_d, _t, "{chrom}.txt")} for _t in sorted(os.listdir(_d))
                    if _COV_TAG.fullmatch(_t) and "__" not in _t and os.path.isdir(os.path.join(_d, _t))}
for _t, _p in (config.get("cov_policies") or {}).items():
    if not _COV_TAG.fullmatch(str(_t)) or "__" in str(_t):
        raise WorkflowError(f"cov_policies tag {_t!r} must start with a letter and be [A-Za-z0-9._-] without '__'")
    if not isinstance(_p, dict) or not _p.get("keep_list"):
        raise WorkflowError(f"cov_policies entry {_t!r} needs `keep_list:` (a file of anchor names; {{chrom}} filled in)")
    if "{chrom}" not in str(_p["keep_list"]) and len(CHROMS) > 1:
        raise WorkflowError(f"cov_policies entry {_t!r}: keep_list must contain {{chrom}} when `chroms` lists more than one")
    COV_POLICIES[str(_t)] = {"keep_list": str(_p["keep_list"])}
for _m in (config.get("macs") or []):
    if not re.fullmatch(r"\d+", str(_m)) and str(_m) not in COV_POLICIES:
        raise WorkflowError(f"macs entry {_m!r} is neither a number nor a declared coverage policy "
                            f"(cov_policies / cov_policy_dir: {sorted(COV_POLICIES) or 'none'})")

# A shasta2 parameter set is an arbitrary list of {flag, short, value}. Both the command-line
# arguments and the directory tag are derived from that one list, so adding a shasta2 option is a
# config edit and nothing else -- no wildcard, rule or tag code has to learn about it.
_TAG_SAFE = re.compile(r"^[A-Za-z0-9._+-]+$")


def _flag_value(f):
    """Missing value, or `true`, means a valueless switch."""
    return f.get("value", True)


def _tag_value(f):
    """What a flag's value looks like inside the tag (the directory name).

    An explicit `tag:` wins. A value that is a file path is shortened to the file's name without
    folder or extension, since a '/' cannot be part of a path segment; the full path is still what
    shasta2 receives (shasta_args uses the raw value).
    """
    if "tag" in f:
        return str(f["tag"])
    v = _flag_value(f)
    if isinstance(v, str) and "/" in v:
        return os.path.splitext(os.path.basename(v.rstrip("/")))[0]
    return v


def _validate_flags(pset):
    """Both `flag` and `short` are required on every entry.

    Checked here rather than only where each is used: the tag is built before the arguments are,
    so a missing key would otherwise surface as a bare KeyError during DAG construction instead
    of saying which config entry is wrong.
    """
    flags = pset.get("flags", [])
    if not flags and not pset.get("name"):
        raise WorkflowError(f"shasta2_params entry has no `flags` and no `name`: {pset!r}")
    for f in flags:
        missing = [k for k in ("flag", "short") if k not in f]
        if missing:
            raise WorkflowError(
                f"shasta2_params flag entry is missing {missing}: {f!r}\n"
                f"  each entry needs the real shasta2 option (`flag`), a tag label (`short`), "
                f"and optionally a `value` (omit for a valueless switch).")


def shasta_tag(pset):
    """'sb100_ec0_ecfrac0.25' from the set's own flags, unless it carries an explicit `name`.

    Built in the order written in config -- the user controls the reading order, and two sets
    that differ only in flag ORDER would tag differently, which the duplicate check below turns
    into an error rather than two directories assembling the same thing.
    """
    _validate_flags(pset)
    if pset.get("name"):
        tag = str(pset["name"])
    else:
        parts = []
        for f in pset.get("flags", []):
            v = _tag_value(f)
            parts.append(str(f["short"]) if v is True else f"{f['short']}{v}")
        tag = "_".join(parts)
    if not tag:
        raise WorkflowError(f"shasta2_params entry produced an empty tag: {pset!r}")
    if not _TAG_SAFE.match(tag):
        raise WorkflowError(
            f"shasta2 tag {tag!r} is not filename-safe -- it becomes a path segment. "
            f"Keep `short` labels and values to [A-Za-z0-9._+-], or set an explicit `name`.")
    return tag


def shasta_args(pset):
    """The actual shasta2 command line for a set, flags verbatim as configured."""
    _validate_flags(pset)
    out = []
    for f in pset.get("flags", []):
        v = _flag_value(f)
        out.append(str(f["flag"]) if v is True else f"{f['flag']} {v}")
    return " ".join(out)


# A set may carry its own binary, `bin: <path>` (2026-11-20, cov_select: shasta2 source variants compared inside one
# run tree); without it the set runs config["shasta2_bin"]. The binary is not part of the tag, so such a set needs an
# explicit `name:` that says which binary it is.
def shasta_bin(pset):
    return pset.get("bin", config["shasta2_bin"])


SHASTA_BY_NAME = {}
for _pset in config["shasta2_params"]:
    if _pset.get("bin") and not _pset.get("name"):
        raise WorkflowError(f"shasta2_params entry with its own `bin` needs an explicit `name`: {_pset!r}")
    _tag = shasta_tag(_pset)
    if _tag in SHASTA_BY_NAME:
        raise WorkflowError(
            f"two shasta2_params sets both tag as {_tag!r}; they would share one output "
            f"directory. Give one an explicit `name:`.")
    SHASTA_BY_NAME[_tag] = _pset

wildcard_constraints:
    # Every wildcard is one path segment. Without this Snakemake's default `.+` swallows the
    # '/' separators and the deep paths below become ambiguous.
    chrom=r"[^/]+",
    vgset=r"[^/]+",
    aset=r"[^/]+",
    rbh=r"norbh|rbh|rbhnobinom",
    qual=r"[^/]+",
    # a number (minimum reads per anchor) or a declared coverage-policy tag (COV_POLICIES); r"\d+" when none is declared
    mac=r"\d+" + "".join("|" + re.escape(_t) for _t in sorted(COV_POLICIES, key=len, reverse=True)),
    shasta=r"[^/]+",


def set_chrom_pairs():
    """(chrom, aset) for every anchor set on every chromosome it runs on."""
    for aset in ANCHOR_SETS:
        for chrom in set_chroms(aset):
            yield chrom, aset


def all_points():
    """One entry per assembly: (chrom, aset, rbh, qual, mac, shasta)."""
    for (chrom, aset), rbh, qtag, mac, sname in product(
            set_chrom_pairs(), config["rbh_modes"], QUAL_BY_TAG, config["macs"], SHASTA_BY_NAME):
        yield dict(chrom=chrom, aset=aset, rbh=rbh, qual=qtag, mac=mac, shasta=sname)


all_assemblies = all_points


def point_out(p, rel):
    """A file inside one assembly's alignment directory (aln/.../<shasta>/raw/)."""
    return (f"{RESULTS}/{p['chrom']}/{p['aset']}/aln/{p['rbh']}/{p['qual']}/mac{p['mac']}/"
            f"{p['shasta']}/raw/{rel}")


def asm_out(p, rel):
    """A file inside one assembly's asm/ directory."""
    return f"{RESULTS}/{p['chrom']}/{p['aset']}/asm/{p['rbh']}/{p['qual']}/mac{p['mac']}/{p['shasta']}/{rel}"


def makes_pseudo(shasta):
    """True when this shasta2 parameter set also writes a pseudo-assembly (--create-pseudo-assembly)."""
    return any(f.get("flag") == "--create-pseudo-assembly" for f in SHASTA_BY_NAME[shasta].get("flags", []))


def pseudo_points():
    """The assemblies whose shasta2 run also writes ShastaRun/Assembly-Pseudo.fasta."""
    return [p for p in all_points() if makes_pseudo(p["shasta"])]


def pseudo_out(p, rel):
    """A file inside one pseudo-assembly's alignment directory (aln/.../<shasta>/pseudo/)."""
    return (f"{RESULTS}/{p['chrom']}/{p['aset']}/aln/{p['rbh']}/{p['qual']}/mac{p['mac']}/"
            f"{p['shasta']}/pseudo/{rel}")


rule all:
    input:
        f"{RESULTS}/summary.tsv",
        [f"{VGCALL}/{s}/wholegenome/anchors.tsv" for s in VG_SETS] if VC.get("wholegenome_test") else [],
        [point_out(p, "metrics/metrics.tsv") for p in all_points()],
        [point_out(p, "metrics/uncovered.bed") for p in all_points()],
        [point_out(p, "metrics/mismatches.bed") for p in all_points()],
        [point_out(p, "metrics/indels.bed") for p in all_points()],
        [pseudo_out(p, f"metrics/{f}") for p in pseudo_points()
         for f in ("metrics.tsv", "uncovered.bed", "mismatches.bed", "indels.bed")],
        [asm_out(p, "ShastaRun/Assembly-Pseudo-NoSequence.gfa") for p in pseudo_points()],
        [f"{RESULTS}/{p['chrom']}/{p['aset']}/funnel/{p['rbh']}__{p['qual']}__mac{p['mac']}.tsv"
         for p in all_points()],
        [f"{RESULTS}/{chrom}/{aset}/funnel/anchor_funnel.png" for chrom, aset in set_chrom_pairs()],
        [asm_out(p, f"anchor_annotations/all_anchors_{config['asm_preset']}.tsv")
         for p in all_assemblies()],
        [asm_out(p, f"anchor_annotations/all_anchors_{config['asm_preset']}.sorted.bed")
         for p in all_assemblies()],
        [asm_out(p, "contig_censat_bandage.csv") for p in all_assemblies()],


# =====================================================================================
# 00. vg call per chromosome (vg_commit sets) -> per-chromosome anchors TSV + VCF
# =====================================================================================
# One vg call per (vg_commit set, chromosome in `chroms`), in parallel, on the whole graph with -p, in
# results/vgcall/<set>/chroms/ outside results/<run>/ so every run naming the set reuses it.
GBZ_BASE = os.path.join(VC.get("gbz_base_bin_dir", ""), "gbz-base")
GAF_BASE = os.path.join(VC.get("gbz_base_bin_dir", ""), "gaf-base")


rule gbz_db:
    """GBZ-base database of the graph. vg call runs one `gbz-base query` per read window, and against the
    GBZ itself every query would load the whole graph (1:44 and 6.5 GB for one query on this graph)."""
    output:
        f"{VGCALL}/db/graph.gbz.db",
    input:
        graph = VC.get("graph", []),
    log:
        f"{VGLOGS}/gbz_db.log",
    benchmark:
        f"{VGBENCH}/gbz_db.tsv",
    resources:
        mem_mb = 64000, runtime = 720, slurm_partition = PART["long"],
    shell:
        "{GBZ_BASE} construct --overwrite --output {output} {input.graph} > {log} 2>&1"


rule gaf_db:
    """GAF-base of the read alignments, as the read-likelihood PR builds it: reference-free (-r graph), so
    the database stores the read sequences and a query returns reads without decoding them through the
    graph. The input must already be sorted (`gaf-base sort` or `vg gamsort`)."""
    output:
        f"{VGCALL}/db/reads.gaf.db",
    input:
        gaf   = VC.get("reads_gaf_sorted", []),
        graph = VC.get("graph", []),
    log:
        f"{VGLOGS}/gaf_db.log",
    benchmark:
        f"{VGBENCH}/gaf_db.tsv",
    resources:
        mem_mb = 128000, runtime = 2880, slurm_partition = PART["long"],
    shell:
        "{GAF_BASE} construct -r {input.graph} --overwrite --output {output} {input.gaf} > {log} 2>&1"


rule chrom_node_ranges:
    """chrom<TAB>first_node<TAB>last_node for each reference path of vg_call.ref_sample, from the graph.
    Fails if two chromosomes' blocks overlap, since a node ID would then not name one chromosome."""
    output:
        f"{VGCALL}/db/chrom_node_ranges.tsv",
    input:
        graph = VC.get("graph", []),
        vg    = lambda w: graph_vg(),
    params:
        ref_sample = VC.get("ref_sample", ""),
    log:
        f"{VGLOGS}/chrom_node_ranges.log",
    benchmark:
        f"{VGBENCH}/chrom_node_ranges.tsv",
    resources:
        mem_mb = 32000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "( set -o pipefail; {input.vg} paths -x {input.graph} -S {params.ref_sample} -A "
        "| python3 scripts/chrom_node_ranges.py > {output} ) 2> {log}"


rule graph_node_lengths:
    """node_id<TAB>length for every node of the graph, from its GFA S lines (haplotype paths left out)."""
    output:
        f"{VGCALL}/db/node_lengths.tsv",
    input:
        graph = VC.get("graph", []),
        vg    = lambda w: graph_vg(),
    log:
        f"{VGLOGS}/graph_node_lengths.log",
    benchmark:
        f"{VGBENCH}/graph_node_lengths.tsv",
    resources:
        mem_mb = 64000, runtime = 360, slurm_partition = PART["medium"],
    shell:
        r"""
        set -o pipefail
        {input.vg} convert -f -H {input.graph} 2> {log} | awk -F'\t' '$1=="S"{{print $2"\t"length($3)}}' > {output}
        """


rule vntr_resources:
    """VNTR pruning's per-chromosome inputs, from the graph: the reference path as a node walk, and the
    lengths of the nodes in the chromosome's node-ID block (see scripts/split_anchors_by_chrom.py:chrom_block)."""
    output:
        walk         = f"{VGCALL}/db/vntr/chm13_{{chrom}}_walk.txt",
        node_lengths = f"{VGCALL}/db/vntr/{{chrom}}_node_lengths.tsv",
    input:
        graph        = VC.get("graph", []),
        vg           = lambda w: graph_vg(),
        ranges       = rules.chrom_node_ranges.output,
        node_lengths = rules.graph_node_lengths.output,
    params:
        path = lambda w: f"{VC.get('ref_sample', '')}#0#{w.chrom}",
    log:
        f"{VGLOGS}/vntr_resources_{{chrom}}.log",
    benchmark:
        f"{VGBENCH}/vntr_resources_{{chrom}}.tsv",
    resources:
        mem_mb = 32000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "( set -o pipefail; {input.vg} paths -x {input.graph} -p <(echo {params.path}) -A | "
        "python3 scripts/vntr_resources.py --ranges {input.ranges} --chrom {wildcards.chrom} "
        "--node-lengths {input.node_lengths} --out-walk {output.walk} "
        "--out-node-lengths {output.node_lengths} ) > {log} 2>&1"


def read_stage_files():
    """The read files vg call copies to the node's local disk first, for vg_call.read_source."""
    if READ_SOURCE == "tabix":
        return [VC["reads_gaf_sorted"], VC["reads_gaf_index"]]
    return [f"{VGCALL}/db/graph.gbz.db", f"{VGCALL}/db/reads.gaf.db"]


def read_args():
    """vg call's read options, naming the staged copies ("$stage" is the shell's staging directory)."""
    if READ_SOURCE == "tabix":
        gaf, tbi = (os.path.basename(f) for f in read_stage_files())
        return f'--gaf-reads "$stage/{gaf}" --gaf-index "$stage/{tbi}"'
    gbz_db, gaf_db = (os.path.basename(f) for f in read_stage_files())
    return f'--gaf-base "$stage/{gaf_db}" --gbz-base "$stage/{gbz_db}" --gaf-base-binary {GBZ_BASE}'


# Shared by vg_call (one chromosome, -p) and vg_call_wholegenome (-S): each sets params.select (which
# reference paths to call) and params.tag (names the staging directory).
VG_CALL_SHELL = r"""
        set -euo pipefail
        export TMPDIR="${{TMPDIR:-{TMP_FALLBACK}}}"
        stage="$TMPDIR/vgcall_{params.tag}_${{SLURM_JOB_ID:-$$}}"
        need_kb=$(du -skL {input.stage} | awk '{{s += $1}} END {{print s + 20 * 1024 * 1024}}')
        avail_kb=$(df -Pk "$TMPDIR" | awk 'NR == 2 {{print $4}}')
        if [ "$avail_kb" -lt "$need_kb" ]; then
            echo "FATAL: $TMPDIR on $(hostname) has ${{avail_kb}} KB free; staging the reads needs ${{need_kb}} KB" > {log}
            exit 1
        fi
        mkdir -p "$stage"
        trap 'rm -rf "$stage"' EXIT
        echo "[$(date +%T)] staging {params.read_source} reads to $stage on $(hostname)" > {log}
        cp {input.stage} "$stage/"
        echo "[$(date +%T)] staged" >> {log}

        cmd=({input.vg} call {input.graph} {params.select} -s {params.sample} -t {threads} --progress
             --read-likelihood {params.args}
             {params.reads}
             --anchors-out {output.anchors})
        {{ cat {input.vg}.info; printf 'command\t%s\n' "${{cmd[*]}}";
           printf 'staged_from\t%s\n' "{input.stage}"; }} > {output.info}
        "${{cmd[@]}}" 2>> {log} > {output.vcf}
        echo "[$(date +%T)] vg call done" >> {log}
        if ! grep -q -v -m1 '^#' {output.vcf}; then
            echo "FATAL: {output.vcf} has no records" >> {log}; exit 1
        fi
        if ! grep -m1 '^#vg-version' {output.anchors} | grep -q "g{params.commit7}"; then
            echo "FATAL: anchors #vg-version does not name commit {params.commit7}" >> {log}; exit 1
        fi
        """


rule vg_call:
    """`vg call --read-likelihood` on one chromosome of the whole graph (-p <ref_sample>#0#<chrom>), with
    this set's vg build and vg_args. One job per chromosome in `chroms`, all in parallel, so only the
    chromosomes being scored are called and no per-chromosome graph is needed.

    <chrom>.vg.info records the build (copied from the binary's .info) and the exact command. The run is
    refused if the anchors' #vg-version does not name the set's vg_commit, or if the VCF has no records.

    The read files (vg_call.read_source) are copied to the node's local disk first and removed on exit:
    every read window is a random read (a `gbz-base query`, or a tabix seek), which over the shared
    filesystem would each pay network latency.

    `wholegenome: true` sets get these files from rule split_wholegenome instead.
    """
    wildcard_constraints:
        vgset = any_of(PERCHROM_SETS),
    output:
        anchors = f"{VGCALL}/{{vgset}}/chroms/{{chrom}}.anchors.tsv",
        vcf     = f"{VGCALL}/{{vgset}}/chroms/{{chrom}}.vcf",
        info    = f"{VGCALL}/{{vgset}}/chroms/{{chrom}}.vg.info",
    input:
        vg     = lambda w: vg_bin(w.vgset),
        graph  = VC.get("graph", []),
        stage  = read_stage_files(),
    params:
        read_source = READ_SOURCE,
        reads   = read_args(),
        args    = lambda w: VG_SETS[w.vgset].get("vg_args", ""),
        commit7 = lambda w: str(VG_SETS[w.vgset]["vg_commit"])[:7],
        select  = lambda w: f"-p {VC.get('ref_sample', '')}#0#{w.chrom}",
        tag     = lambda w: f"{w.vgset}_{w.chrom}",
        sample  = config["sample"],
    log:
        f"{VGLOGS}/{{vgset}}/vg_call_{{chrom}}.log",
    benchmark:
        f"{VGBENCH}/{{vgset}}/vg_call_{{chrom}}.tsv",
    threads: VC.get("threads", 16)
    resources:
        mem_mb = VC.get("mem_mb", 200000), runtime = VC.get("runtime", 720), slurm_partition = PART["long"],
    shell:
        VG_CALL_SHELL


rule vg_call_wholegenome:
    """Whole-genome `vg call` (-S <ref_sample>) with the same arguments as vg_call. For a `wholegenome: true`
    set this is the set's one vg call, which rule split_wholegenome cuts into chromosomes; for any other
    set it is a timing test (vg_call.wholegenome_test), whose benchmark TSV is the point."""
    output:
        anchors = f"{VGCALL}/{{vgset}}/wholegenome/anchors.tsv",
        vcf     = f"{VGCALL}/{{vgset}}/wholegenome/calls.vcf",
        info    = f"{VGCALL}/{{vgset}}/wholegenome/vg.info",
    input:
        vg     = lambda w: vg_bin(w.vgset),
        graph  = VC.get("graph", []),
        stage  = read_stage_files(),
    params:
        read_source = READ_SOURCE,
        reads   = read_args(),
        args    = lambda w: VG_SETS[w.vgset].get("vg_args", ""),
        commit7 = lambda w: str(VG_SETS[w.vgset]["vg_commit"])[:7],
        select  = f"-S {VC.get('ref_sample', '')}",
        tag     = lambda w: f"{w.vgset}_wholegenome",
        sample  = config["sample"],
    log:
        f"{VGLOGS}/{{vgset}}/vg_call_wholegenome.log",
    benchmark:
        f"{VGBENCH}/{{vgset}}/vg_call_wholegenome.tsv",
    threads: VC.get("wholegenome_threads", 128)
    resources:
        mem_mb = VC.get("wholegenome_mem_mb", 500000), runtime = VC.get("wholegenome_runtime", 2880),
        slurm_partition = PART["long"],
    shell:
        VG_CALL_SHELL


rule split_wholegenome:
    """A `wholegenome: true` set's per-chromosome anchors TSV and VCF, cut from its one whole-genome call,
    at the paths rule vg_call would write, so everything downstream is the same either way. All of
    `chroms` in one job: scripts/split_anchors_by_chrom.py reads the anchors twice in all, and checks every
    VCF record's snarl lies in its chromosome's node block. <chrom>.vg.info is the whole-genome call's,
    plus the line that says it was split."""
    wildcard_constraints:
        vgset = any_of(WG_SETS),
    output:
        anchors = [f"{VGCALL}/{{vgset}}/chroms/{c}.anchors.tsv" for c in CHROMS],
        vcf     = [f"{VGCALL}/{{vgset}}/chroms/{c}.vcf" for c in CHROMS],
        info    = [f"{VGCALL}/{{vgset}}/chroms/{c}.vg.info" for c in CHROMS],
    input:
        anchors = f"{VGCALL}/{{vgset}}/wholegenome/anchors.tsv",
        vcf     = f"{VGCALL}/{{vgset}}/wholegenome/calls.vcf",
        info    = f"{VGCALL}/{{vgset}}/wholegenome/vg.info",
        ranges  = rules.chrom_node_ranges.output,
    params:
        chroms = " ".join(f"--chrom {c}" for c in CHROMS),
        outdir = f"{VGCALL}/{{vgset}}/chroms",
    log:
        f"{VGLOGS}/{{vgset}}/split_wholegenome.log",
    benchmark:
        f"{VGBENCH}/{{vgset}}/split_wholegenome.tsv",
    resources:
        mem_mb = 16000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        r"""
        python3 scripts/split_anchors_by_chrom.py --anchors {input.anchors} --ranges {input.ranges} \
            {params.chroms} --out '{params.outdir}/{{chrom}}.anchors.tsv' \
            --vcf {input.vcf} --vcf-out '{params.outdir}/{{chrom}}.vcf' > {log} 2>&1
        for f in {output.info}; do
            {{ cat {input.info}; printf 'split_from	%s
' {input.anchors}; }} > "$f"
        done
        """


rule reads_from_anchors:
    """A whole-genome set's reads, per chromosome: the reads each chromosome's split anchors TSV names
    (its #read lines), pulled from vg_call.full_reads_fasta by scripts/reads_from_anchors.py in one
    sequential pass for all of `chroms`. For a run on a graph whose read placement differs from the
    per-chromosome read FASTAs (then some anchored reads are missing from them, which stops the
    conversion); point reads_fasta at {VGCALL}/<set>/chroms/{chrom}.reads.fasta. One pass, because
    fetching reads by name made a random read of the 137 GB file per read, ~20 reads a second on the
    shared filesystem, while the file reads through at ~390 MB/s. Fails unless every named read is
    found."""
    wildcard_constraints:
        vgset = any_of(WG_SETS),
    output:
        fasta = [f"{VGCALL}/{{vgset}}/chroms/{c}.reads.fasta" for c in CHROMS],
        fai   = [f"{VGCALL}/{{vgset}}/chroms/{c}.reads.fasta.fai" for c in CHROMS],
    input:
        anchors = [f"{VGCALL}/{{vgset}}/chroms/{c}.anchors.tsv" for c in CHROMS],
        full    = VC.get("full_reads_fasta", []),
    params:
        chroms = " ".join(f"--chrom {c}" for c in CHROMS),
        outdir = f"{VGCALL}/{{vgset}}/chroms",
    log:
        f"{VGLOGS}/{{vgset}}/reads_from_anchors.log",
    benchmark:
        f"{VGBENCH}/{{vgset}}/reads_from_anchors.tsv",
    resources:
        mem_mb = 16000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        r"""
        set -o pipefail
        python3 scripts/reads_from_anchors.py --full {input.full} \
            --anchors '{params.outdir}/{{chrom}}.anchors.tsv' --out '{params.outdir}/{{chrom}}.reads.fasta' \
            {params.chroms} > {log} 2>&1
        for f in {output.fasta}; do samtools faidx "$f"; done
        """


rule gaf_read_chroms:
    """Each chromosome's reads by alignment: the names of the reads whose record in vg_call.reads_gaf_sorted
    lies in the chromosome's node block. The blocks are split_anchors_by_chrom.py's, so reads and anchors are
    split alike: from chrom_node_ranges.tsv (the span of each CHM13 path's node IDs), each chromosome owns up
    to the next one's first node, and the lowest owns everything below it. On run13's graph
    (scripts/chrom_component_ranges.py, scripts/chrom_components_job.sh) each chromosome is one connected
    component, and these blocks place every one of its nodes; the CHM13 spans alone left 19,341 of them
    (non-reference nodes numbered past a span) on no chromosome, which lost reads its anchors name. The only
    nodes the blocks place that no reference path reaches are 32,293 in 30 small components, each numbered
    inside one chromosome's block, i.e. built into that chromosome's graph; their reads go to it. A path
    cannot leave its component, so a record is placed by its first node; its last node is looked up too, and
    a record whose two ends lie in different blocks is listed for both and counted in the log ("first and last
    node on different chromosomes"; none on run13's graph), so a graph numbered otherwise shows up there.
    One pass over the GAF for all of `chroms`."""
    output:
        names = [f"{VGCALL}/reads_by_gaf/{c}.names" for c in CHROMS],
    input:
        gaf    = VC.get("reads_gaf_sorted", []),
        ranges = rules.chrom_node_ranges.output,
    params:
        outdir = f"{VGCALL}/reads_by_gaf",
        chroms = " ".join(CHROMS),
    threads: 8
    log:
        f"{VGLOGS}/gaf_read_chroms.log",
    benchmark:
        f"{VGBENCH}/gaf_read_chroms.tsv",
    resources:
        mem_mb = 8000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        r"""
        set -o pipefail
        pigz -dc -p {threads} {input.gaf} | cut -f1,6 \
          | awk -F'\t' -v ranges={input.ranges} -v want="{params.chroms}" -v out={params.outdir} '
              BEGIN {{ n = split(want, w, " "); for (i = 1; i <= n; i++) wanted[w[i]] = 1
                       while ((getline line < ranges) > 0) {{ split(line, f, "\t"); k++; c[k] = f[1]; lo[k] = f[2] + 0; hi[k] = f[3] + 0 }}
                       for (i = 1; i < k; i++) {{ if (lo[i + 1] <= lo[i]) {{ print "ranges not sorted by first node" > "/dev/stderr"; exit 1 }}
                                                  hi[i] = lo[i + 1] - 1 }}   # owns up to the next chromosome
                       lo[1] = 0; hi[k] = 1e18 }}
              function block(node,   i) {{ for (i = 1; i <= k; i++) if (node >= lo[i] && node <= hi[i]) return c[i]; return "" }}
              {{ if (!match($2, /[0-9]+/)) {{ bad++; next }}
                 first = block(substr($2, RSTART, RLENGTH) + 0)
                 delete hits
                 if (first != "") {{ hits[first] = 1
                        tail = substr($2, length($2) - 23)   # a node ID fits; a regex over the whole path is ~200x slower
                        if (match(tail, /[0-9]+$/)) {{ last = block(substr(tail, RSTART, RLENGTH) + 0)
                                                     if (last != "" && last != first) {{ hits[last] = 1; ends_apart++ }} }} }}
                 else {{ scanned++; n = split($2, nodes, /[<>]/)
                        for (j = 2; j <= n; j++) {{ b = block(nodes[j] + 0); if (b != "") hits[b] = 1 }} }}
                 nh = 0
                 for (h in hits) {{ nh++; placed[h]++; if (h in wanted) print $1 > (out "/" h ".names.unsorted") }}
                 if (nh == 0) outside++; else if (nh > 1) multi++ }}
              END {{ for (h in placed) printf "%s\t%d records\n", h, placed[h] > "/dev/stderr"
                     printf "records scanned node by node: %d; placed on more than one chromosome: %d; " \
                            "first and last node on different chromosomes: %d; " \
                            "touching no chromosome block: %d; without a node: %d\n", scanned, multi, ends_apart, outside, bad > "/dev/stderr" }}' 2> {log}
        for c in {params.chroms}; do
            touch {params.outdir}/$c.names.unsorted
            sort -u {params.outdir}/$c.names.unsorted > {params.outdir}/$c.names
            rm -f {params.outdir}/$c.names.unsorted
            echo "$c: $(wc -l < {params.outdir}/$c.names) reads" >> {log}
        done
        """


rule reads_from_gaf:
    """One chromosome's reads by alignment (rule gaf_read_chroms), pulled from vg_call.full_reads_fasta.
    For a whole-genome set, point reads_fasta at {VGCALL}/reads_by_gaf/{chrom}.reads.fasta. The reads are
    pulled in the order they lie in the full FASTA, so the reads only seek forward: in name order each was
    a random read of the 137 GB file, about 20 reads a second on the shared filesystem. Fails unless
    every listed read is found."""
    output:
        fasta = f"{VGCALL}/reads_by_gaf/{{chrom}}.reads.fasta",
        fai   = f"{VGCALL}/reads_by_gaf/{{chrom}}.reads.fasta.fai",
    input:
        names = f"{VGCALL}/reads_by_gaf/{{chrom}}.names",
        full  = VC.get("full_reads_fasta", []),
    log:
        f"{VGLOGS}/reads_from_gaf_{{chrom}}.log",
    benchmark:
        f"{VGBENCH}/reads_from_gaf_{{chrom}}.tsv",
    resources:
        mem_mb = 8000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        r"""
        set -o pipefail
        awk -F'\t' 'NR == FNR {{ want[$1] = 1; next }} ($1 in want) {{ print $3 "\t" $1 }}' \
            {input.names} {input.full}.fai | sort -k1,1n | cut -f2 > {output.fasta}.order
        samtools faidx -r {output.fasta}.order {input.full} > {output.fasta}.partial 2> {log}
        mv {output.fasta}.partial {output.fasta}
        rm -f {output.fasta}.order
        samtools faidx {output.fasta}
        n=$(wc -l < {input.names}); m=$(wc -l < {output.fai})
        echo "reads aligned to {wildcards.chrom}: $n; extracted: $m" >> {log}
        [ "$n" -eq "$m" ]
        """


rule check_gaf_reads:
    """Every read a whole-genome set's chromosome anchors name is among that chromosome's reads by
    alignment (rule reads_from_gaf); writes the counts, fails otherwise."""
    wildcard_constraints:
        vgset = any_of(WG_SETS),
    output:
        f"{VGCALL}/{{vgset}}/chroms/{{chrom}}.gaf_reads_check.txt",
    input:
        anchors = f"{VGCALL}/{{vgset}}/chroms/{{chrom}}.anchors.tsv",
        fai     = f"{VGCALL}/reads_by_gaf/{{chrom}}.reads.fasta.fai",
    resources:
        mem_mb = 8000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        r"""
        set -o pipefail
        missing=$(awk -F'\t' 'NR == FNR {{ have[$1] = 1; next }} $1 == "#read" && !($3 in have) {{ m++ }} END {{ print m + 0 }}' \
                  {input.fai} {input.anchors})
        named=$(awk -F'\t' '$1 == "#read"' {input.anchors} | wc -l)
        printf 'reads named by the anchors: %s\nreads aligned to the chromosome: %s\nnamed but not aligned there: %s\n' \
            "$named" "$(wc -l < {input.fai})" "$missing" > {output}.partial
        mv {output}.partial {output}
        [ "$missing" -eq 0 ] || {{ echo "{wildcards.chrom}: $missing anchored reads missing" >&2; rm -f {output}; exit 1; }}
        """


# =====================================================================================
# 0. raw vg-call TSV -> anchor_oriented JSON
# =====================================================================================
rule read_lengths:
    """read_name<TAB>length for every read, from the reads FASTA index.

    vgcall_anchors_to_json.py needs this to put offsets in the `anchor_oriented` frame: a
    strand-1 offset is reflected to (length - 1 - offset), which is what makes the JSON's
    coordinates mean the same thing on both strands. Without --read-lengths the converter emits
    the `as_sequenced` frame instead, and every consumer downstream (RBH adapter included)
    refuses that frame rather than silently reflecting twice.

    Derived from the READ SET, not from any anchor version, so one file serves every anchor set
    on this chromosome.
    """
    output:
        f"{RESULTS}/{{chrom}}/read_lengths.tsv",
    params:
        fasta = lambda w: reads_fasta(w.chrom),
    benchmark:
        f"{BENCH}/{{chrom}}/read_lengths.tsv",
    resources:
        mem_mb = 8000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        "[ -s {params.fasta}.fai ] || samtools faidx {params.fasta} && "
        "cut -f1,2 {params.fasta}.fai > {output}"


def anchor_src(aset):
    """Directory prepare_anchors reads: `pruned` when the set is pruned, else `raw`.

    A set is pruned by either an explicit `drop_anchors:` list, or `vntr_prune: interior | P<n>`,
    which makes the workflow find the VNTR anchors itself (rules vntr_detect + vntr_droplist).
    Pruning happens right after conversion and BEFORE RBH finding, so RBH, the reliability filter
    and everything downstream treat the pruned set like any other anchor set.
    """
    return "pruned" if (ANCHOR_SETS[aset].get("drop_anchors") or vntr_mode(aset)) else "raw"


localrules: link_raw_anchors, contig_censat_csv


rule link_raw_anchors:
    """A vntr_prune_modes copy's raw anchors are symlinks to its source set's conversion."""
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.meta.json",
    input:
        jsonl       = lambda w: f"{RESULTS}/{w.chrom}/{DERIVED_FROM[w.aset]}/anchors/raw/anchors.jsonl",
        anchor_meta = lambda w: f"{RESULTS}/{w.chrom}/{DERIVED_FROM[w.aset]}/anchors/raw/anchors.anchor_meta.tsv",
        meta_json   = lambda w: f"{RESULTS}/{w.chrom}/{DERIVED_FROM[w.aset]}/anchors/raw/anchors.meta.json",
    wildcard_constraints:
        aset = DERIVED_RE,
    shell:
        "ln -sfn $(readlink -f {input.jsonl}) {output.jsonl} && "
        "ln -sfn $(readlink -f {input.anchor_meta}) {output.anchor_meta} && "
        "ln -sfn $(readlink -f {input.meta_json}) {output.meta_json}"


rule tsv_to_json:
    """vg-call's raw anchors TSV -> the anchor_oriented JSON triple the rest of the run uses."""
    wildcard_constraints:
        # vntr_prune_modes copies link instead; the name is followed by "/" inside the path regex
        aset = rf"(?!(?:{DERIVED_RE})(?:/|$))[^/]+",
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.meta.json",
    input:
        tsv      = lambda w: raw_tsv(w.aset, w.chrom),
        readlens = f"{RESULTS}/{{chrom}}/read_lengths.tsv",
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/tsv_to_json.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/tsv_to_json.tsv",
    resources:
        mem_mb = 120000, runtime = 360, slurm_partition = PART["medium"],
    shell:
        "python3 {S[tsv_to_json]} --in-tsv {input.tsv} --out-json {output.jsonl} "
        "--read-lengths {input.readlens} > {log} 2>&1"


# =====================================================================================
# 0b. VNTR anchor detection + drop lists (vntr_pruning_dev stages 1-3 and 7)
# =====================================================================================
# In long tandem repeats, reads place the same vg-call anchor whole repeat units apart and shasta2
# assembles through those wrong placements. These rules find such anchors from the set's RAW
# anchors alone (no filter output is used, so this can sit before RBH), and write the list that
# prune_raw removes. Enabled per set with `vntr_prune:`; on chr20 `interior` works best.
VNTR_DIR = f"{RESULTS}/{{chrom}}/{{aset}}/vntr"


rule vntr_detect:
    """Stages 1-3: per-read anchor journeys and edge statistics; 12-mer self-match around each
    anchor; background-calibrated distance stutter, CHM13 placement and VNTR clusters.
    ~2.5 min on chr20 plus stage 2's 48 threads."""
    output:
        clusters = f"{VNTR_DIR}/clusters.tsv",
        scored   = f"{VNTR_DIR}/anchors_scored.tsv",
        baseline = f"{VNTR_DIR}/baseline.tsv",
        inst     = f"{VNTR_DIR}/instances.npz",
        summary  = f"{VNTR_DIR}/summary.json",
    input:
        jsonl        = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.jsonl",
        meta_json    = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.meta.json",
        reads        = lambda w: reads_fasta(w.chrom),
        walk         = f"{VGCALL}/db/vntr/chm13_{{chrom}}_walk.txt",
        node_lengths = f"{VGCALL}/db/vntr/{{chrom}}_node_lengths.tsv",
    params:
        outdir = lambda w, output: os.path.dirname(output.clusters),
        sd     = V.get("scripts", ""),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/vntr_detect.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/vntr_detect.tsv",
    threads: V.get("threads", 48)
    resources:
        mem_mb = 96000, runtime = 180, slurm_partition = PART["medium"],
    shell:
        "( python3 {params.sd}/01_journeys_edges.py --anchors-jsonl {input.jsonl} "
        "--anchors-meta-json {input.meta_json} --out-dir {params.outdir} && "
        "python3 {params.sd}/02_self_match.py --in-dir {params.outdir} --reads-fasta {input.reads} "
        "--threads {threads} && "
        "VNTR_STRATA_DIR=" + V.get("strata_dir", "") + " "
        "python3 {params.sd}/03_score_cluster.py --in-dir {params.outdir} --walk {input.walk} "
        "--node-lengths {input.node_lengths} --chrom {wildcards.chrom} ) > {log} 2>&1"


rule vntr_droplist:
    """Stage 7: the drop list for one mode, from the long VNTR clusters (read or CHM13 span
    >= vntr_pruning.min_span). interior = every member anchor (flank anchors are never members);
    interiorH<n> = interior, plus the members of long self-match-only clusters with >= n het sites
    per kb of CHM13 span (where vg-call's het sites follow panel paths, not HG002);
    interiorH<n>A<s> = interiorH<n>, plus every anchor inside a long tandem-repeat array (vntr_pruning.array_bed,
    outside vntr_pruning.censat_bed) holding a cluster with stutter >= s (copy-number-variable arrays the
    assembly collapses);
    a trailing S<n> (e.g. interiorH10A20S0) counts a VNTR cluster as long from n bp instead of
    vntr_pruning.min_span (S0: every VNTR cluster), leaving the H rule's min_span as it is;
    a trailing X<d> (e.g. interiorH10A20S0X50) adds the anchors inside scattered-length windows (reads agree on a
    length change of >= d bp but each puts it in a different anchor edge, so shasta2's per-edge consensus loses it);
    a final D<d> leaves the anchor list as it is and adds rule vntr_readdrop (lone-outlier read pins);
    P<n> = members misplaced in >= n% of their evaluated read instances."""
    output:
        drop    = f"{VNTR_DIR}/drop_{{vmode}}.txt",
        summary = f"{VNTR_DIR}/prune_{{vmode}}/prune_summary.json",
    input:
        clusters = rules.vntr_detect.output.clusters,
        scored   = rules.vntr_detect.output.scored,
        baseline = rules.vntr_detect.output.baseline,
        inst     = rules.vntr_detect.output.inst,
    wildcard_constraints:
        vmode = r"interior(H\d+)?(A\d+)?(S\d+)?(X[GS]?\d+)?(D\d+)?|P\d+",
    params:
        indir  = lambda w, input: os.path.dirname(input.clusters),
        outdir = lambda w, output: os.path.dirname(output.summary),
        rate   = lambda w: 0.25 if w.vmode.startswith("interior") else int(w.vmode[1:]) / 100,
        tag    = lambda w: "L1" if w.vmode.startswith("interior") else w.vmode,
        pick   = lambda w: "interior" if w.vmode.startswith("interior") else w.vmode,
        # stage 7's extra options (the name is historical; an existing mode's value is unchanged)
        smhet  = lambda w: stage7_extra(w.vmode),
        sd     = V.get("scripts", ""),
        span   = V.get("min_span", 1000),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/vntr_droplist_{{vmode}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/vntr_droplist_{{vmode}}.tsv",
    resources:
        mem_mb = 32000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        "python3 {params.sd}/07_prune_candidates.py --in-dir {params.indir} --out-dir {params.outdir} "
        "--min-span {params.span} --drop-rate {params.rate} --tag {params.tag} {params.smhet} > {log} 2>&1 && "
        "cp {params.outdir}/drop_{params.pick}.txt {output.drop} && "
        "cp {params.outdir}/prune_summary_{params.tag}.json {output.summary}"


rule vntr_readdrop:
    """Stage 11, for a VNTR mode ending D<d> (e.g. interiorH10A20S0X50D100): a read that is alone (fewer than 3
    reads agreeing) in a length change of >= d bp on an edge loses its pins from two before to two after it, and a
    read with 2 such edges within 20 kb is dropped from every anchor -- one odd read in a long edge is what shasta2's
    long-edge consensus copies into the contig (chr12 MAT 118.04 Mb +206, chr6 PAT 101.06 Mb +564 in run15).
    prune_raw applies the lists after the anchor drop list. ~30 s, 4 GB on chr6."""
    output:
        pins    = f"{VNTR_DIR}/readdrop_{{vmode}}/drop_pins.tsv",
        reads   = f"{VNTR_DIR}/readdrop_{{vmode}}/drop_reads.txt",
        summary = f"{VNTR_DIR}/readdrop_{{vmode}}/summary.json",
    input:
        scored = rules.vntr_detect.output.scored,
        inst   = rules.vntr_detect.output.inst,
    wildcard_constraints:
        vmode = r"interior(H\d+)?(A\d+)?(S\d+)?(X[GS]?\d+)?D\d+",
    params:
        indir  = lambda w, input: os.path.dirname(input.scored),
        outdir = lambda w, output: os.path.dirname(output.pins),
        delta  = lambda w: re.search(r"D(\d+)$", w.vmode).group(1),
        censat = V.get("censat_bed", ""),
        sd     = V.get("scripts", ""),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/vntr_readdrop_{{vmode}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/vntr_readdrop_{{vmode}}.tsv",
    resources:
        mem_mb = 16000, runtime = 30, slurm_partition = PART["medium"],
    shell:
        "python3 {params.sd}/11_lone_outlier_reads.py --in-dir {params.indir} --out-dir {params.outdir} "
        "--censat-bed {params.censat} --chrom {wildcards.chrom} --min-delta {params.delta} > {log} 2>&1"


def readdrop_inputs(w):
    """A set pruned with a VNTR mode ending D<d> also reads rule vntr_readdrop's pin and read lists."""
    m = None if ANCHOR_SETS[w.aset].get("drop_anchors") else vntr_mode(w.aset)
    if not m or not re.search(r"D\d+$", m):
        return {}
    d = f"{RESULTS}/{w.chrom}/{w.aset}/vntr/readdrop_{m}"
    return {"drop_pins": f"{d}/drop_pins.tsv", "drop_reads": f"{d}/drop_reads.txt"}


rule prune_raw:
    """Remove the set's drop list (explicit `drop_anchors:`, or the vntr_droplist output for a
    `vntr_prune:` set) from the raw triple. Only runs for pruned sets.

    Refuses a drop list containing names absent from this raw set, so a list built from a different
    anchor set cannot silently prune nothing.
    """
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/pruned/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/pruned/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/pruned/anchors.meta.json",
    input:
        unpack(readdrop_inputs),
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/raw/anchors.meta.json",
        drop        = lambda w: (ANCHOR_SETS[w.aset].get("drop_anchors")
                                 or f"{RESULTS}/{w.chrom}/{w.aset}/vntr/drop_{vntr_mode(w.aset)}.txt"),
    params:
        in_prefix  = lambda w, input: input.jsonl[: -len(".jsonl")],
        out_prefix = lambda w, output: output.jsonl[: -len(".jsonl")],
        readdrop   = lambda w, input: (f" --drop-pins {input.drop_pins} --drop-reads {input.drop_reads}"
                                       if "drop_pins" in input.keys() else ""),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/prune_raw.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/prune_raw.tsv",
    resources:
        mem_mb = 64000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        "python3 {S[prune_anchors]} --in-prefix {params.in_prefix} --drop-list {input.drop} "
        "--out-prefix {params.out_prefix}{params.readdrop} > {log} 2>&1"


# =====================================================================================
# 1. RBH finding (or pass-through)
# =====================================================================================
def rbh_command(w, input, output, threads):
    """norbh symlinks the source triple through; rbh/rbhnobinom run the RBH engine.

    Symlink rather than copy: the source JSON is ~730 MB and every downstream stage reads it
    once. `-f` because Snakemake does not clear outputs before a rerun.

    Returns the command WITHOUT its log redirect -- the rule wraps it in `( ... ) > {log}`,
    because a params function cannot see `log`.
    """
    out_prefix = os.path.splitext(output.jsonl)[0]
    if w.rbh == "norbh":
        # readlink -f: a symlink's relative target resolves against the LINK's directory, not the
        # cwd, so `ln -s results/a/raw/x results/a/norbh/x` would be dangling. Absolute targets.
        return (
            f"mkdir -p $(dirname {output.jsonl}) && "
            f"ln -sf $(readlink -f {input.jsonl}) {output.jsonl} && "
            f"ln -sf $(readlink -f {input.anchor_meta}) {output.anchor_meta} && "
            f"ln -sf $(readlink -f {input.meta_json}) {output.meta_json} && "
            # A no-RBH run has no sites file; emit a header-only one so the qual-filter rule can
            # take it as a uniform input instead of branching its input function on rbh_mode.
            f"printf 'site_id\\tis_reliable\\tcorrected_pvalue\\n' > {output.reliable}"
        )
    binom = "--run-binomial-reliability-checking" if w.rbh == "rbh" else ""
    return (
        f"VG_ANCHORS_ROOT={config['vg_anchors_root']} python3 {S['find_rbh']} "
        f"--anchors-jsonl {input.jsonl} --anchor-meta {input.anchor_meta} "
        f"--meta-json {input.meta_json} --reads-fasta {reads_fasta(w.chrom)} "
        f"--out-prefix {out_prefix} "
        # RBH["threads"], not the scheduler's {threads}: a dry-run renders {threads} as 1, which made
        # every existing RBH output look "params changed" (recorded with 32) and queued a rebuild.
        # The rule's `threads:` directive is RBH["threads"] too, so the real value is identical.
        f"--threads {RBH['threads']} --abpoa-binary {config['abpoa_bin']} "
        f"--tmp-dir ${{TMPDIR:-{TMP_FALLBACK}}}/rbh_{w.chrom}_{w.aset}_{w.rbh}_$$ "
        f"--min-pair-reads {RBH['min_pair_reads']} --min-reads {RBH['min_reads']} "
        f"--min-gap {RBH['min_gap']} --min-allele-frac {RBH['min_allele_frac']} "
        f"--min-allele-reads {RBH['min_allele_reads']} --max-other-frac {RBH['max_other_frac']} "
        f"--min-anchor-reads {RBH['min_anchor_reads']} "
        f"--sv-indel-min-bp {RBH['sv_indel_min_bp']} "
        f"--max-interval-bp {RBH['max_interval_bp']} "
        f"--binomial-pvalue-threshold {RBH['binomial_pvalue_threshold']} "
        f"{binom} && "
        # rbhnobinom writes no reliable_sites.tsv; make one so the DAG shape is identical.
        f"( [ -s {output.reliable} ] || "
        f"printf 'site_id\\tis_reliable\\tcorrected_pvalue\\n' > {output.reliable} )"
    )


rule prepare_anchors:
    """Anchor set as handed to the quality filter: either the raw vg-call set, or it plus RBH."""
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.meta.json",
        reliable    = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.reliable_sites.tsv",
    input:
        jsonl       = lambda w: f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{anchor_src(w.aset)}/anchors.jsonl",
        anchor_meta = lambda w: f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{anchor_src(w.aset)}/anchors.anchor_meta.tsv",
        meta_json   = lambda w: f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{anchor_src(w.aset)}/anchors.meta.json",
    params:
        cmd = rbh_command,
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/prepare_anchors_{{rbh}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/prepare_anchors_{{rbh}}.tsv",
    threads: RBH["threads"]
    resources:
        mem_mb = RBH.get("mem_mb", 400000), runtime = 480, slurm_partition = PART["long"],
    shell:
        "( {params.cmd} ) > {log} 2>&1"


rule verify_rbh:
    """Non-blocking sanity report on an RBH set: journey invariant, conservation, strand frame.

    Not an input to anything -- it is a report, and a failure here should be read, not silently
    stop the sweep. Build it explicitly when you want it.
    """
    output:
        f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/verify.txt",
    input:
        merged = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.jsonl",
        meta   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.anchor_meta.tsv",
        orig   = lambda w: f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{anchor_src(w.aset)}/anchors.jsonl",
    params:
        stats = lambda w, input: os.path.splitext(input.merged)[0] + ".rbh_pair_stats.tsv",
    resources:
        mem_mb = 64000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "python3 {S[verify_rbh]} --merged-jsonl {input.merged} --merged-meta {input.meta} "
        "--original-jsonl {input.orig} "
        "$( [ -s {params.stats} ] && echo --pair-stats {params.stats} ) > {output} 2>&1 || true"


# =====================================================================================
# 2. quality filter (gqn / reliability, class-aware when RBH is present)
# =====================================================================================
def sparse_args(q, chrom):
    """Extra class-aware-filter args for a qual with `sparse_rescue:` (empty otherwise, so existing quals'
    commands are unchanged). Rescues rejected RBH sites with a perfect partner in het-sparse stretches."""
    sr = q.get("sparse_rescue")
    if not sr:
        return ""
    return (f" --sparse-rescue --sparse-min-n {int(sr.get('min_n', 6))} --sparse-max-dist {int(sr.get('max_dist', 10000))}"
            f" --read-lengths {RESULTS}/{chrom}/read_lengths.tsv")


def keepdot_args(q, aset, chrom):
    """Extra class-aware-filter args (empty when unused, so existing quals' commands are unchanged):
    keep_missing_gqn: true                  -> --keep-missing-gqn
    keep_hom: true | {vcf: ...}             -> --keep-hom-vcf <VCF>
    desert_rescue: {min_step: 20000, ...}   -> --desert-rescue-vcf <VCF> --desert-min-step ... --read-lengths ...
    <VCF> is the qual's own `vcf:` if given, else the anchor set's (anchor_sets.<set>.vcf, or the one *.vcf
    next to its raw_tsv)."""
    def vcf_for(opt):
        v = opt.get("vcf") if isinstance(opt, dict) else None
        v = v or aset_vcf(aset, chrom)
        if not v:
            raise ValueError(f"anchor set {aset}: needs a vg-call VCF for keep_hom/desert_rescue -- add `vcf:` under "
                             f"anchor_sets.{DERIVED_FROM.get(aset, aset)} (found none, or several, next to its raw_tsv)")
        return v
    out = " --keep-missing-gqn" if q.get("keep_missing_gqn") else ""
    if q.get("keep_hom"):
        out += f" --keep-hom-vcf {vcf_for(q['keep_hom'])}"
    dr = q.get("desert_rescue")
    if dr:
        dr = dr if isinstance(dr, dict) else {}
        out += (f" --desert-rescue-vcf {vcf_for(dr)} --desert-min-step {int(dr.get('min_step', 20000))}"
                f" --read-lengths {RESULTS}/{chrom}/read_lengths.tsv" + (f" --desert-exclude {dr['exclude']}" if dr.get("exclude") else ""))
    return out


def qual_command(w, input, output):
    """Three genuinely different filters, picked by rbh_mode -- see config.yaml's rbh_modes note.

    The distinction that matters: an RBH anchor has no gqn/reliability at all (it was never
    genotyped by vg-call, so those columns are '.'). Only the class-aware filter can threshold
    vg-call anchors on gqn/rel while judging RBH anchors on their own binomial statistic.

    Returns the command WITHOUT its log redirect (params functions cannot see `log`).
    """
    q = QUAL_BY_TAG[w.qual]
    gqn, rel = str(q["gqn"]).lower(), str(q["rel"]).lower()
    combine = str(q.get("combine", "and")).lower()
    if combine not in ("and", "or"):
        raise ValueError(f"qual {w.qual}: combine must be 'and' or 'or', not {q['combine']!r}")
    if q.get("sv_rescue") and w.rbh != "norbh":
        raise ValueError(f"qual {w.qual}: sv_rescue only works with rbh_mode 'norbh', not '{w.rbh}'")
    if q.get("long_step_rescue") and w.rbh != "norbh":
        raise ValueError(f"qual {w.qual}: long_step_rescue only works with rbh_mode 'norbh', not '{w.rbh}'")
    if q.get("long_step_rescue") and q.get("sv_rescue"):
        raise ValueError(f"qual {w.qual}: give sv_rescue or long_step_rescue, not both")
    if combine == "or" and w.rbh != "norbh":
        # the class-aware filter has no OR, and rbhnobinom's --missing pass would keep every gqn '.' anchor
        raise ValueError(f"qual {w.qual}: combine 'or' only works with rbh_mode 'norbh', not '{w.rbh}'")
    if q.get("keep_fill") and w.rbh != "norbh":
        # only filter_anchors_json_by_meta.py has --always-keep; the class-aware filter would drop fill anchors (gqn '.')
        raise ValueError(f"qual {w.qual}: keep_fill only works with rbh_mode 'norbh', not '{w.rbh}'")
    out_prefix = os.path.splitext(output.jsonl)[0]
    rm = f"rm -f {output.jsonl} {output.anchor_meta} {output.meta_json}"   # filters refuse to overwrite

    if gqn == "none" and rel == "none":
        # No thresholds at all -> pass through. readlink -f so we point at the real source file
        # rather than making a symlink to the previous stage's symlink.
        return (f"mkdir -p $(dirname {output.jsonl}) && {rm} && "
                f"ln -sf $(readlink -f {input.jsonl}) {output.jsonl} && "
                f"ln -sf $(readlink -f {input.anchor_meta}) {output.anchor_meta} && "
                f"ln -sf $(readlink -f {input.meta_json}) {output.meta_json}")

    if w.rbh == "rbh":
        # class-aware: vg-call on gqn/rel, RBH on its binomial is_reliable
        args = []
        if gqn != "none":
            args.append(f"--min-gqn {q['gqn']}")
        if rel != "none":
            args.append(f"--min-reliability {q['rel']}")
        return (f"{rm} && python3 {S['filter_by_class']} --in-json {input.jsonl} "
                f"--anchor-meta {input.anchor_meta} --reliable-sites {input.reliable} "
                f"--out-prefix {out_prefix} {' '.join(args)}" + sparse_args(q, w.chrom) + keepdot_args(q, w.aset, w.chrom))

    extra = [k for k in ("sparse_rescue", "keep_missing_gqn", "keep_hom", "desert_rescue") if q.get(k)]
    if extra:   # these live in the class-aware filter only; elsewhere they would be silently ignored
        raise ValueError(f"qual {w.qual}: {', '.join(extra)} only work with rbh_mode 'rbh', not '{w.rbh}'")

    # norbh, or rbhnobinom (no binomial statistic exists to judge RBH anchors by).
    # --missing pass is REQUIRED for rbhnobinom or every RBH anchor is dropped for having
    # gqn='.'; it means "keep all RBH anchors unconditionally", which is the honest reading.
    mins = []
    if gqn != "none":
        mins.append(f"--min gqn={q['gqn']}")
    if rel != "none":
        mins.append(f"--min reliability={q['rel']}")
    missing = "pass" if w.rbh == "rbhnobinom" else "fail"
    # keep_fill: vg-call v10 fill anchors (points every ~1 kb in unbranched stretches, e.g. centromeric arrays) have
    # no site quality (gqn, reliability '.'), so --missing fail would drop every one; keep them all here (the mac
    # filter still applies) while site anchors are thresholded exactly as without it.
    return (f"{rm} && python3 {S['filter_by_meta']} --in-json {input.jsonl} "
            f"--out-prefix {out_prefix} {' '.join(mins)} --missing {missing}"
            + (" --combine or" if combine == "or" else "")
            + (" --always-keep snarl=fill" if q.get("keep_fill") else ""))


rule filter_quality:
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.meta.json",
    input:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.meta.json",
        reliable    = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.reliable_sites.tsv",
    params:
        cmd = qual_command,
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/filter_quality_{{rbh}}_{{qual}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/filter_quality_{{rbh}}_{{qual}}.tsv",
    resources:
        mem_mb = 120000, runtime = 240, slurm_partition = PART["medium"],
    shell:
        "( {params.cmd} ) > {log} 2>&1"


# =====================================================================================
# 3. coverage filter (mac) + shasta2 conversion
# =====================================================================================
def sv_rescue_inputs(w):
    """A qual with `sv_rescue:` also reads the triple the filters started from and the anchor set's VCF; one with
    `long_step_rescue:` reads that triple and the set's VNTR placement (vntr/anchors_scored.tsv, so the set must be
    VNTR-pruned) for its cenSat exclusion."""
    q = QUAL_BY_TAG[w.qual]
    if not (q.get("sv_rescue") or q.get("long_step_rescue")):
        return {}
    src = {"src_jsonl": f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{w.rbh}/anchors.jsonl",
           "src_meta": f"{RESULTS}/{w.chrom}/{w.aset}/anchors/{w.rbh}/anchors.anchor_meta.tsv"}
    if q.get("long_step_rescue"):
        if not vntr_mode(w.aset):
            raise ValueError(f"anchor set {w.aset}: long_step_rescue needs a VNTR-pruned set (it reads vntr/anchors_scored.tsv)")
        return {**src, "scored": f"{RESULTS}/{w.chrom}/{w.aset}/vntr/anchors_scored.tsv"}
    vcf = aset_vcf(w.aset, w.chrom)
    if not vcf:
        raise ValueError(f"anchor set {w.aset}: sv_rescue needs its vg-call VCF (anchor_sets.<set>.vcf for a raw_tsv set)")
    return {**src, "vcf": vcf}


def cov_policy_inputs(w):
    """A coverage-policy stage (mac<tag>, tag in COV_POLICIES) also reads the policy's keep-list for this chromosome
    (<keep_list>.gz when the plain file does not exist). Nothing for an integer mac, whose inputs are unchanged."""
    pol = COV_POLICIES.get(w.mac)
    if not pol:
        return {}
    path = pol["keep_list"].replace("{chrom}", w.chrom)
    return {"keep_list": path + ".gz" if not os.path.exists(path) and os.path.exists(path + ".gz") else path}


def coverage_command(w, input, output):
    """The mac filter; for a coverage policy (mac<tag>, COV_POLICIES) scripts/filter_anchors_json_by_keep_list.py
    instead: exactly the anchors named in the policy's keep-list, no minimum, none of the rescues below;
    for a qual with `long_step_rescue: {min_step}`, followed by scripts/rescue_long_step_anchors.py
    (dropped homozygous anchors with >= mac reads put back inside anchor steps > min_step, outside cenSat +/- 30 kb; the
    mac-only triple is kept as mac.before_long_step_rescue.*, its JSON removed); for a qual with
    `sv_rescue: {min_len, min_reads}`, followed by scripts/rescue_sv_anchors.py,
    which adds back the het SV sites' anchors (alleles differing by >= min_len bp, >= min_reads reads, reliability
    >= the qual's rel) that the quality and coverage filters dropped. The mac-only triple is kept as
    mac.before_sv_rescue.{anchor_meta.tsv,meta.json} (its JSON is removed)."""
    prefix = os.path.splitext(output.jsonl)[0]
    # filter_anchors_json_by_coverage.py refuses to overwrite an existing output, and
    # Snakemake does not clear outputs before a rerun -- so clear them here.
    rm = f"rm -f {output.jsonl} {output.anchor_meta} {output.meta_json}"
    svr = QUAL_BY_TAG[w.qual].get("sv_rescue")
    lsr = QUAL_BY_TAG[w.qual].get("long_step_rescue")
    cmc = QUAL_BY_TAG[w.qual].get("cen_min_cov")
    if w.mac in COV_POLICIES:
        # coverage policy (2026-11-20, cov_select): the keep-list alone decides, so a list of the names with
        # n_reads >= 10 gives a JSON and anchor_meta byte-identical to mac10's (checked on run35 chr20,
        # cov_select/pipeline_test/LOG.md).
        if svr or lsr or cmc:
            raise ValueError(f"qual {w.qual}: a coverage policy (mac{w.mac}) does not combine with sv_rescue, "
                             f"long_step_rescue or cen_min_cov")
        return (f"{rm} && python3 -I scripts/filter_anchors_json_by_keep_list.py --in-json {input.jsonl} "
                f"--out-prefix {prefix} --keep-list {input.keep_list}")
    if cmc:
        # cen_min_cov: {min: M, nodes: <node list>} (2026-11-19, opt_chr20): anchors on the listed nodes (the chr20
        # centromere's parent-specific nodes, opt_chr20/resources/cen_nodes.py) need >= M reads, all others >= mac.
        # With M = mac the output is byte-identical to the plain filter (checked on run33 preset S0 mac10).
        if svr or lsr:
            raise ValueError(f"qual {w.qual}: cen_min_cov does not combine with sv_rescue or long_step_rescue")
        return (f"{rm} && python3 scripts/filter_anchors_json_by_coverage_nodes.py --in-json {input.jsonl} "
                f"--out-prefix {prefix} --min-coverage {w.mac} --nodes {cmc['nodes']} "
                f"--nodes-min-coverage {int(cmc['min'])}")
    if lsr:
        lsr = lsr if isinstance(lsr, dict) else {}
        tmp = prefix + ".before_long_step_rescue"
        return (f"{rm} {tmp}.jsonl {tmp}.anchor_meta.tsv {tmp}.meta.json && "
                f"python3 {S['filter_by_cov']} --in-json {input.jsonl} --out-prefix {tmp} --min-coverage {w.mac} && "
                f"python3 scripts/rescue_long_step_anchors.py --source {os.path.splitext(input.src_jsonl)[0]} --kept {tmp} "
                f"--out-prefix {prefix} --min-step {int(lsr.get('min_step', 5000))} --min-reads {w.mac} "
                f"--anchors-scored {input.scored} --censat-bed {V['censat_bed']} --chrom {w.chrom} && "
                f"rm -f {tmp}.jsonl")
    if not svr:
        return f"{rm} && python3 {S['filter_by_cov']} --in-json {input.jsonl} --out-prefix {prefix} --min-coverage {w.mac}"
    svr = svr if isinstance(svr, dict) else {}
    rel = str(QUAL_BY_TAG[w.qual]["rel"]).lower()
    tmp = prefix + ".before_sv_rescue"
    return (f"{rm} {tmp}.jsonl {tmp}.anchor_meta.tsv {tmp}.meta.json && "
            f"python3 {S['filter_by_cov']} --in-json {input.jsonl} --out-prefix {tmp} --min-coverage {w.mac} && "
            f"python3 scripts/rescue_sv_anchors.py --source {os.path.splitext(input.src_jsonl)[0]} --kept {tmp} "
            f"--vcf {input.vcf} --out-prefix {prefix} --min-len {int(svr.get('min_len', 50))} "
            f"--min-reads {int(svr.get('min_reads', 3))} --min-reliability {0 if rel == 'none' else rel} && "
            f"rm -f {tmp}.jsonl")


rule filter_coverage:
    output:
        jsonl       = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.jsonl",
        anchor_meta = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.anchor_meta.tsv",
        meta_json   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.meta.json",
    input:
        unpack(sv_rescue_inputs),
        unpack(cov_policy_inputs),
        jsonl = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.jsonl",
        meta  = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.anchor_meta.tsv",
    params:
        cmd = coverage_command,
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/filter_coverage_{{rbh}}_{{qual}}_mac{{mac}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/filter_coverage_{{rbh}}_{{qual}}_mac{{mac}}.tsv",
    resources:
        mem_mb = 120000, runtime = 240, slurm_partition = PART["medium"],
    shell:
        "( {params.cmd} ) > {log} 2>&1"


rule pull_container:
    """Pull the shasta2 container from its registry into this run's own SIF, once.

    --disable-cache: the image comes from quay.io itself, never from a cached copy, so a tag that
    has been re-pushed is what the run uses. Every convert_to_shasta2 job of the run then runs this
    one file, rather than each converting the docker:// image itself. Changing shasta2_container
    re-pulls.
    """
    output:
        f"{RESULTS}/shasta2.sif",
    params:
        image = config["shasta2_container"],
    log:
        f"{LOGS}/pull_container.log",
    benchmark:
        f"{BENCH}/pull_container.tsv",
    resources:
        mem_mb = 8000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "SINGULARITY_TMPDIR=${{TMPDIR:-{TMP_FALLBACK}}} "
        "singularity pull --disable-cache --force {output} {params.image} > {log} 2>&1"


rule convert_to_shasta2:
    output:
        data  = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/shasta2_anchors.data",
        names = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/shasta2_anchors-Names.data",
    input:
        jsonl  = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.jsonl",
        sif    = f"{RESULTS}/shasta2.sif",
    params:
        prefix = lambda w, output: output.data[: -len(".data")],
        reads  = lambda w: reads_fasta(w.chrom),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/convert_{{rbh}}_{{qual}}_mac{{mac}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/convert_{{rbh}}_{{qual}}_mac{{mac}}.tsv",
    resources:
        mem_mb = 120000, runtime = 240, slurm_partition = PART["medium"],
    shell:
        "singularity exec " + SING_BINDS + " {input.sif} "
        "python3 /workspace/test_shasta2.py convert "
        "--anchors-json $(readlink -f {input.jsonl}) "
        "--reads-fasta {params.reads} "
        "--output-name $(readlink -f $(dirname {params.prefix}))/$(basename {params.prefix}) "
        "> {log} 2>&1"


rule anchors_from_json:
    """name,i+,i- per JSON array index -- shasta2's AnchorId convention (index i -> i+/i-).

    Needed by the hom/het funnel's in_assembly stage. The container's convert step does not emit it.
    """
    output:
        f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/AnchorsFromJson.csv",
    input:
        jsonl = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.jsonl",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/anchors_from_json_{{rbh}}_{{qual}}_mac{{mac}}.tsv",
    resources:
        mem_mb = 120000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        """python3 -c '
import json, sys
src, dst = sys.argv[1], sys.argv[2]
with open(src) as fh:
    data = json.load(fh)
with open(dst, "w") as out:
    for i, rec in enumerate(data):
        name = rec[0] if isinstance(rec, (list, tuple)) else rec
        out.write(f"{{name}},{{i}}+,{{i}}-\\n")
print(f"wrote {{len(data)}} rows")
' {input.jsonl} {output}"""


# =====================================================================================
# 4. shasta2 assembly
# =====================================================================================
rule shasta2_assembly:
    output:
        fasta   = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Final.fasta",
        details = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/AssemblyDetails-Final.csv",
    input:
        data  = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/shasta2_anchors.data",
        names = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/shasta2_anchors-Names.data",
    params:
        anchors    = lambda w, input: input.data[: -len(".data")],
        extra      = lambda w: shasta_args(SHASTA_BY_NAME[w.shasta]),
        bin        = lambda w: shasta_bin(SHASTA_BY_NAME[w.shasta]),
        outdir     = lambda w, output: os.path.dirname(os.path.dirname(output.fasta)),
        scratch_id = lambda w: f"{w.chrom}_{w.aset}_{w.rbh}_{w.qual}_mac{w.mac}_{w.shasta}",
        reads      = lambda w: reads_fasta(w.chrom),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/shasta2_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/shasta2_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.tsv",
    threads: 16
    resources:
        mem_mb = 400000, runtime = 720, slurm_partition = PART["long"],
    shell:
        # shasta2 mmaps its binary data and mmap on ceph gives SIGBUS, so the run happens on the
        # compute node's LOCAL disk and is copied back. Same pattern as every manual run here.
        # --write-intermediate-assembly-stages takes a level from shasta2 970dcea on, and the bare
        # flag no longer parses there; level 1 writes stages A and B, as the bare flag did, and
        # c109c2d reads =1 as on.
        r"""
        set -uo pipefail
        asm_dir="{params.outdir}/ShastaRun"
        rm -rf "$asm_dir"
        local_run="${{TMPDIR:-{TMP_FALLBACK}}}/shasta2_{params.scratch_id}_${{SLURM_JOB_ID:-$$}}"
        rm -rf "$local_run"; trap 'rm -rf "$local_run"' EXIT
        mkdir -p "$local_run"

        status=0
        {params.bin} --input {params.reads} --config {config[shasta2_conf]} \
            --threads {threads} \
            --external-anchors-name $(readlink -f {params.anchors}) \
            --k 0 --min-read-length 0 --write-assembly-details \
            {params.extra} \
            --memory-mode filesystem --memory-backing disk --keep-binary-data \
            --write-intermediate-assembly-stages=1 \
            --output "$local_run/ShastaRun" > {log} 2>&1 || status=$?

        if [ ! -d "$local_run/ShastaRun" ]; then
            echo "FATAL: shasta2 left no ShastaRun to copy back (exit $status)" >> {log}; exit 1
        fi
        mkdir -p "$asm_dir"
        cp -a "$local_run/ShastaRun/." "$asm_dir/" || {{ echo "FATAL: copy-back" >> {log}; exit 1; }}
        [ -s "{output.fasta}" ] || {{ echo "FATAL: no Assembly-Final.fasta" >> {log}; exit 1; }}
        printf '%s\n' "{params.extra}" > "{params.outdir}/params.txt"
        exit $status
        """


rule anchors_to_ref:
    """Project this assembly's anchors onto HG002 v1.1 reference coordinates.

    Reuses anchors_to_ref_bed_for_shasta2.py unchanged from test_lr_giraffe_assembly (same tool
    that already does this for the shasta2-external assemblies there) -- it only needs
    AssemblyDetails-Final.csv, the assembly's PAF, and (optionally) an anchor-id -> name mapping,
    none of which are vg-call-specific. Each AssemblyDetails-Final.csv step contributes two
    anchor instances (anchorA at the step's start, anchorB at its end); the script projects each
    instance's contig offset through the PAF's CIGAR.

    No --anchor-snarl-tsv: that flag exists to translate a vg-anchors node-path into its
    separate numeric snarl_id (a vg-anchors-only indirection). A vg-call anchor name already
    contains its own snarl as a substring (`<snarl>@s<slot>@n<node>`), so AnchorsFromJson.csv's
    id->name mapping alone is enough; the output's name column carries the full vg-call anchor
    name rather than a bare numeric id.
    """
    output:
        tsv        = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/anchor_annotations/all_anchors_{config['asm_preset']}.tsv",
        bed        = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/anchor_annotations/all_anchors_{config['asm_preset']}.bed",
        sorted_bed = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/anchor_annotations/all_anchors_{config['asm_preset']}.sorted.bed",
    input:
        script           = S["anchors_to_ref"],
        assembly_details = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/AssemblyDetails-Final.csv",
        paf              = lambda w: (f"{RESULTS}/{w.chrom}/{w.aset}/aln/{w.rbh}/{w.qual}/mac{w.mac}/{w.shasta}/raw/"
                                       f"{config['sample']}_{w.aset}_{w.chrom}_ZOOMED_shasta_to_hg002_"
                                       f"minimap_{config['asm_preset']}.paf"),
        anchors_from_json = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/AnchorsFromJson.csv",
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/anchors_to_ref_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/anchors_to_ref_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.tsv",
    resources:
        mem_mb = 16000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        """
        python3 {input.script} \
            --assembly-details {input.assembly_details} \
            --paf {input.paf} \
            --anchor-length 1 \
            --anchors-from-json {input.anchors_from_json} \
            --out-tsv {output.tsv} --out-bed {output.bed} > {log} 2>&1
        head -1 {output.bed} > {output.sorted_bed}
        tail -n +2 {output.bed} | sort -k1,1 -k2,2n >> {output.sorted_bed}
        """


rule contig_censat_csv:
    """Bandage CSV for this assembly's GFA (ShastaRun/Assembly-Final*.gfa; File > Load CSV data): colours each
    contig by where its primary alignments to HG002 land relative to cenSat -- red (>= 50% of the aligned
    reference span is cenSat), light red (some cenSat), amber (within metrics.censat_flank of cenSat, i.e. the
    metrics' exclusion), blue (outside), grey (unaligned). Uses the RAW PAF: the GFA's segments are the raw
    assembly's contigs. Extra columns (cenSat bp, fraction, classes, alignments) show up as Bandage labels.
    """
    output:
        csv = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/contig_censat_bandage.csv",
    input:
        script = S["contig_censat_csv"],
        fasta  = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Final.fasta",
        paf    = lambda w: (f"{RESULTS}/{w.chrom}/{w.aset}/aln/{w.rbh}/{w.qual}/mac{w.mac}/{w.shasta}/raw/"
                            f"{config['sample']}_{w.aset}_{w.chrom}_ZOOMED_shasta_to_hg002_"
                            f"minimap_{config['asm_preset']}.paf"),
        censat = config["censat_bed"],
    params:
        flank = M["censat_flank"],
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/contig_censat_csv_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/contig_censat_csv_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.tsv",
    shell:
        "python3 {input.script} --fasta {input.fasta} --paf {input.paf} --censat-bed {input.censat} "
        "--flank {params.flank} --out {output.csv} > {log} 2>&1"


# =====================================================================================
# 5. alignment to HG002v1.1
# =====================================================================================
rule align_assembly:
    output:
        paf = (f"{RESULTS}/{{chrom}}/{{aset}}/aln/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/raw/"
               f"{config['sample']}_{{aset}}_{{chrom}}_ZOOMED_shasta_to_hg002_"
               f"minimap_{config['asm_preset']}.paf"),
    input:
        asm = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Final.fasta",
    params:
        outdir = lambda w, output: os.path.dirname(output.paf),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/align_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/align_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.tsv",
    threads: 8
    resources:
        mem_mb = 60000, runtime = 360, slurm_partition = PART["medium"],
    shell:
        ALN_ENV + "bash scripts/alignment_chain.sh {input.asm} {params.outdir} {output.paf} {threads} "
        "> {log} 2>&1"


# =====================================================================================
# 6. metrics
# =====================================================================================
def point_paf(w):
    return (f"{RESULTS}/{w.chrom}/{w.aset}/aln/{w.rbh}/{w.qual}/mac{w.mac}/{w.shasta}/raw/"
            f"{config['sample']}_{w.aset}_{w.chrom}_ZOOMED_shasta_to_hg002_"
            f"minimap_{config['asm_preset']}.paf")


# Per-run outputs: each shasta2 assembly's alignment gets its own metrics/ dir holding the
# metrics TSV and the three BEDs, so everything about one run sits together. summary.tsv
# aggregates across them.
RUNDIR = (f"{RESULTS}/{{chrom}}/{{aset}}/aln/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/raw")


rule metrics:
    output:
        f"{RUNDIR}/metrics/metrics.tsv",
    input:
        paf = point_paf,
    params:
        # tracked by the params rerun trigger: changing metrics.censat_flank re-scores every run
        censat_flank = M["censat_flank"],
        vg_commit    = lambda w: vg_commit_of(w.aset),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/metrics_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/metrics_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.tsv",
    resources:
        mem_mb = 32000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "python3 {S[paf_metrics]} --paf {input.paf} --fai {config[fai]} "
        "--censat-bed {config[censat_bed]} --chrom {wildcards.chrom} "
        "--censat-flank {params.censat_flank} --min-mapq {M[min_mapq]} "
        "--min-contig-len {M[min_contig_len]} --min-mismatch-q {M[min_mismatch_q]} "
        "--label {wildcards.chrom}__{wildcards.aset}__{wildcards.rbh}__{wildcards.qual}__mac{wildcards.mac}__"
        "{wildcards.shasta}__raw "
        "--extra-col chrom={wildcards.chrom} --extra-col anchor_set={wildcards.aset} "
        "--extra-col vg_commit={params.vg_commit} --extra-col rbh_mode={wildcards.rbh} "
        "--extra-col qual={wildcards.qual} --extra-col mac={wildcards.mac} "
        "--extra-col shasta2={wildcards.shasta} --extra-col polish=raw "   # polish column kept: existing metrics.tsv and aggregate_summary.py use it
        "--out {output} > {log} 2>&1"


rule uncovered_bed:
    output:
        f"{RUNDIR}/metrics/uncovered.bed",
    input:
        paf = point_paf,
    params:
        # tracked by the params rerun trigger: changing metrics.censat_flank re-scores every run
        censat_flank = M["censat_flank"],
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/uncovered_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/uncovered_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.tsv",
    resources:
        mem_mb = 32000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "python3 {S[uncovered_bed]} --paf {input.paf} --fai {config[fai]} "
        "--censat-bed {config[censat_bed]} --chrom {wildcards.chrom} "
        "--censat-flank {params.censat_flank} --min-mapq {M[min_mapq]} "
        "--min-contig-len {M[min_contig_len]} --min-mismatch-q {M[min_mismatch_q]} "
        "--haplotype BOTH --out-bed {output} > {log} 2>&1"


rule error_beds:
    """Reference positions of every mismatch and indel counted in metrics.tsv.

    Same mask and same kept-contig selection as the metrics, and the script cross-checks its
    emitted totals against paf_metrics.masked_cs_counts before exiting -- so these BEDs cannot
    silently drift from the numbers they are supposed to explain.

    INS rows are 1 bp markers at the insertion point (an insertion has no reference span); the
    real size is the `len` column, so sum that, not the interval width.
    """
    output:
        mismatches = f"{RUNDIR}/metrics/mismatches.bed",
        indels     = f"{RUNDIR}/metrics/indels.bed",
    input:
        paf = point_paf,
    params:
        # emit_error_beds.py writes <prefix>.mismatches.bed / <prefix>.indels.bed. The old prefix
        # stripped ".mismatches.bed" from ".../metrics/mismatches.bed" -- which ends in
        # "/mismatches.bed" -- giving ".../raw/metrics", so the BEDs landed beside metrics/ as
        # metrics.mismatches.bed and the rule failed with missing outputs. Write under a named
        # prefix inside metrics/ and rename onto the declared outputs.
        prefix = lambda w, output: os.path.join(os.path.dirname(output.mismatches), "errors"),
        censat_flank = M["censat_flank"],
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/errorbeds_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/errorbeds_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_raw.tsv",
    resources:
        mem_mb = 32000, runtime = 120, slurm_partition = PART["medium"],
    shell:
        "python3 {S[error_beds]} --paf {input.paf} --fai {config[fai]} "
        "--censat-bed {config[censat_bed]} --chrom {wildcards.chrom} "
        "--censat-flank {params.censat_flank} --min-mapq {M[min_mapq]} "
        "--min-contig-len {M[min_contig_len]} --min-mismatch-q {M[min_mismatch_q]} "
        "--out-prefix {params.prefix} > {log} 2>&1 && "
        "mv {params.prefix}.mismatches.bed {output.mismatches} && "
        "mv {params.prefix}.indels.bed {output.indels}"


# =====================================================================================
# 6b. pseudo-assemblies
# =====================================================================================
# With --create-pseudo-assembly, shasta2 also writes ShastaRun/Assembly-Pseudo.fasta beside the final
# assembly. It is evaluated exactly as the final one is (the alignment chain, with lassen, then the
# metrics and the three BEDs), in .../<shasta>/pseudo/ next to .../<shasta>/raw/, and its metrics row
# carries polish=pseudo. Only the parameter sets with that flag get these targets (pseudo_points).
#
# Assembly-Pseudo.fasta is not an output of shasta2_assembly, because only some parameter sets write
# it. The alignment depends on Assembly-Final.fasta instead, which the same shasta2 run writes, and
# checks that the pseudo-assembly is there before aligning it.
PSEUDO_RUNDIR = (f"{RESULTS}/{{chrom}}/{{aset}}/aln/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/pseudo")


def point_paf_pseudo(w):
    return (f"{RESULTS}/{w.chrom}/{w.aset}/aln/{w.rbh}/{w.qual}/mac{w.mac}/{w.shasta}/pseudo/"
            f"{config['sample']}_{w.aset}_{w.chrom}_ZOOMED_shasta_to_hg002_"
            f"minimap_{config['asm_preset']}.paf")


rule align_assembly_pseudo:
    output:
        paf = (f"{PSEUDO_RUNDIR}/{config['sample']}_{{aset}}_{{chrom}}_ZOOMED_shasta_to_hg002_"
               f"minimap_{config['asm_preset']}.paf"),
    input:
        final = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Final.fasta",
    params:
        asm    = lambda w, input: os.path.join(os.path.dirname(input.final), "Assembly-Pseudo.fasta"),
        outdir = lambda w, output: os.path.dirname(output.paf),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/align_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/align_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.tsv",
    threads: 8
    resources:
        # the final assemblies' alignment chain took ~10 min and peaked at 18.2-18.7 GB (minimap2's
        # index of the diploid reference)
        mem_mb = 24000, runtime = 40, slurm_partition = PART["medium"],
    shell:
        "if [ ! -s {params.asm} ]; then "
        "echo 'FATAL: no {params.asm} (does this shasta2 parameter set have --create-pseudo-assembly?)' > {log}; "
        "exit 1; fi; "
        + ALN_ENV + "bash scripts/alignment_chain.sh {params.asm} {params.outdir} {output.paf} {threads} "
        "> {log} 2>&1"


# The pseudo-assembly's graph without sequences, small enough to open in Bandage, like shasta2's own
# Assembly-Final-NoSequence.gfa. Segment lengths come from Assembly-Pseudo.fasta, since shasta2
# writes only an estimated LN:i: for the long pseudo-contigs.
rule pseudo_nosequence_gfa:
    output:
        f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Pseudo-NoSequence.gfa",
    input:
        final = f"{RESULTS}/{{chrom}}/{{aset}}/asm/{{rbh}}/{{qual}}/mac{{mac}}/{{shasta}}/ShastaRun/Assembly-Final.fasta",
        script = "scripts/gfa_to_nosequence.py",
    params:
        gfa   = lambda w, input: os.path.join(os.path.dirname(input.final), "Assembly-Pseudo.gfa"),
        fasta = lambda w, input: os.path.join(os.path.dirname(input.final), "Assembly-Pseudo.fasta"),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/pseudo_nosequence_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}.log",
    resources:
        mem_mb = 1000, runtime = 10, slurm_partition = PART["short"],
    shell:
        "if [ ! -s {params.gfa} ] || [ ! -s {params.fasta} ]; then "
        "echo 'FATAL: no {params.gfa} or {params.fasta} (does this shasta2 parameter set have --create-pseudo-assembly?)' > {log}; "
        "exit 1; fi; "
        "python3 {input.script} {params.gfa} {output} {params.fasta} > {log} 2>&1"


rule metrics_pseudo:
    # The metrics rule's command with the pseudo label and polish=pseudo; keep the two in step.
    output:
        f"{PSEUDO_RUNDIR}/metrics/metrics.tsv",
    input:
        paf = point_paf_pseudo,
    params:
        censat_flank = M["censat_flank"],
        vg_commit    = lambda w: vg_commit_of(w.aset),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/metrics_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/metrics_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.tsv",
    resources:
        # seconds on one PAF
        mem_mb = 4000, runtime = 15, slurm_partition = PART["medium"],
    shell:
        "python3 {S[paf_metrics]} --paf {input.paf} --fai {config[fai]} "
        "--censat-bed {config[censat_bed]} --chrom {wildcards.chrom} "
        "--censat-flank {params.censat_flank} --min-mapq {M[min_mapq]} "
        "--min-contig-len {M[min_contig_len]} --min-mismatch-q {M[min_mismatch_q]} "
        "--label {wildcards.chrom}__{wildcards.aset}__{wildcards.rbh}__{wildcards.qual}__mac{wildcards.mac}__"
        "{wildcards.shasta}__pseudo "
        "--extra-col chrom={wildcards.chrom} --extra-col anchor_set={wildcards.aset} "
        "--extra-col vg_commit={params.vg_commit} --extra-col rbh_mode={wildcards.rbh} "
        "--extra-col qual={wildcards.qual} --extra-col mac={wildcards.mac} "
        "--extra-col shasta2={wildcards.shasta} --extra-col polish=pseudo "
        "--out {output} > {log} 2>&1"


use rule uncovered_bed as uncovered_bed_pseudo with:
    output:
        f"{PSEUDO_RUNDIR}/metrics/uncovered.bed",
    input:
        paf = point_paf_pseudo,
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/uncovered_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/uncovered_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.tsv",
    resources:
        mem_mb = 4000, runtime = 15, slurm_partition = PART["medium"],



use rule error_beds as error_beds_pseudo with:
    output:
        mismatches = f"{PSEUDO_RUNDIR}/metrics/mismatches.bed",
        indels     = f"{PSEUDO_RUNDIR}/metrics/indels.bed",
    input:
        paf = point_paf_pseudo,
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/errorbeds_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/errorbeds_{{rbh}}_{{qual}}_mac{{mac}}_{{shasta}}_pseudo.tsv",
    resources:
        mem_mb = 4000, runtime = 15, slurm_partition = PART["medium"],


rule anchor_funnel:
    """hom/het site counts at every filter stage, including how many reach the assembler.

    Reported for every configuration by standing request: aggregate anchor counts can look
    healthy while the het signal that actually drives phasing has been filtered away.
    """
    output:
        f"{RESULTS}/{{chrom}}/{{aset}}/funnel/{{rbh}}__{{qual}}__mac{{mac}}.tsv",
    input:
        merged = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/anchors.anchor_meta.tsv",
        qual   = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/qual.anchor_meta.tsv",
        mac    = f"{RESULTS}/{{chrom}}/{{aset}}/anchors/{{rbh}}/{{qual}}/mac{{mac}}/mac.anchor_meta.tsv",
    params:
        raw = lambda w: raw_tsv(w.aset, w.chrom),
        # pruned sets report the pruning as its own stage, first, so the funnel shows it
        pruned = lambda w: (f"--stage 'vntr_pruned={RESULTS}/{w.chrom}/{w.aset}/anchors/pruned/anchors.anchor_meta.tsv'"
                            if anchor_src(w.aset) == "pruned" else ""),
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/funnel_{{rbh}}_{{qual}}_mac{{mac}}.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/funnel_{{rbh}}_{{qual}}_mac{{mac}}.tsv",
    resources:
        mem_mb = 64000, runtime = 240, slurm_partition = PART["medium"],
    shell:
        # No --run-dir: the in_assembly stage needs AnchorsFromJson.csv beside
        # ShastaRun/AssemblyDetails-Final.csv, but this funnel is per (rbh,qual,mac) and is
        # shared across shasta2 param sets, so there is no single assembly to point at. Stages
        # stop at "handed to the assembler", which is what the filter comparison is about.
        "python3 {S[anchor_funnel]} --label {wildcards.rbh}__{wildcards.qual}__mac{wildcards.mac} "
        "--raw-tsv {params.raw} {params.pruned} "
        "--stage 'anchors={input.merged}' --stage 'qual={input.qual}' "
        "--stage 'mac{wildcards.mac}={input.mac}' --out {output} > {log} 2>&1"


rule funnel_plot:
    """Anchor counts surviving each filter stage, per anchor set: plot + a readable long TSV.

    The per-config funnel TSV is wide (four numbers per stage on one row) because that shape joins
    cleanly into summary.tsv. This reshapes every config for that anchor set into one row per
    (stage, metric) and plots the progression, which is what you actually read.
    """
    output:
        png  = f"{RESULTS}/{{chrom}}/{{aset}}/funnel/anchor_funnel.png",
        tidy = f"{RESULTS}/{{chrom}}/{{aset}}/funnel/anchor_funnel.tidy.tsv",
    input:
        lambda w: sorted({f"{RESULTS}/{w.chrom}/{w.aset}/funnel/{p['rbh']}__{p['qual']}__mac{p['mac']}.tsv"
                          for p in all_points() if p["aset"] == w.aset and p["chrom"] == w.chrom}),
    params:
        prefix = lambda w, output: output.png[: -len(".png")],
    log:
        f"{LOGS}/{{chrom}}/{{aset}}/funnel_plot.log",
    benchmark:
        f"{BENCH}/{{chrom}}/{{aset}}/funnel_plot.tsv",
    resources:
        mem_mb = 8000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        "Rscript scripts/plot_anchor_funnel.R {params.prefix} {input} > {log} 2>&1"


rule summary:
    output:
        f"{RESULTS}/summary.tsv",
    input:
        metrics = ([point_out(p, "metrics/metrics.tsv") for p in all_points()]
                   + [pseudo_out(p, "metrics/metrics.tsv") for p in pseudo_points()]),
        funnels = [f"{RESULTS}/{p['chrom']}/{p['aset']}/funnel/"
                   f"{p['rbh']}__{p['qual']}__mac{p['mac']}.tsv" for p in all_points()],
    log:
        f"{LOGS}/summary.log",
    benchmark:
        f"{BENCH}/summary.tsv",
    resources:
        mem_mb = 8000, runtime = 60, slurm_partition = PART["medium"],
    shell:
        "python3 scripts/aggregate_summary.py --out {output} "
        "--metrics {input.metrics} --funnels {input.funnels} > {log} 2>&1"

"""Shared helpers for the VNTR anchor-cluster analysis.

The anchor JSON reader, name parser and coordinate-frame check are borrowed from the vg-call RBH
adapter rather than re-implemented: they already handle the one-line 700 MB JSON array and refuse
the `as_sequenced` frame, and a second copy would be a second place for those to drift.
"""

import gzip
import os
import re
import sys
import time

import numpy as np

# the RBH helpers are bundled next to this folder (scripts/rbh)
_RBH = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "rbh")
sys.path.insert(0, _RBH)
from vgcall_adapter import (_iter_json_array as iter_json_array,  # noqa: E402,F401
                            check_coordinate_frame, parse_anchor_name)

_T0 = time.time()


def log(msg):
    sys.stderr.write(f"[{time.time() - _T0:7.1f}s] {msg}\n")
    sys.stderr.flush()


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


_NODE_RE = re.compile(r"[<>](\d+)")


def snarl_nodes(snarl):
    """'>96335358>96335360' -> [96335358, 96335360]."""
    return [int(x) for x in _NODE_RE.findall(snarl)]


# ---- CHM13 coordinates for graph nodes ---------------------------------------------------

def load_chm13_node_positions(walk_path, node_len_path):
    """node id -> 0-based start on CHM13#0#chr20.

    The walk is the CHM13 reference path's node sequence (from `vg paths -Q CHM13#0#chr20 -A`),
    node lengths come from the chr20 subgraph GFA. Checked when built: the walk visits no node
    twice and its lengths sum to exactly 66,210,255 bp, CHM13v2.0 chr20's length.
    """
    lengths = {}
    with open(node_len_path) as fh:
        for line in fh:
            a, b = line.split("\t")
            lengths[int(a)] = int(b)
    with open(walk_path) as fh:
        walk = fh.read().strip()
    pos, cur = {}, 0
    for s in _NODE_RE.findall(walk):
        n = int(s)
        pos[n] = cur
        cur += lengths[n]
    return pos, lengths, cur


# ---- BED strata --------------------------------------------------------------------------

def load_bed(path, chrom):
    """Merged, sorted (starts, ends) numpy arrays for one chromosome of a (gzipped) BED."""
    opener = gzip.open if path.endswith(".gz") else open
    ivs = []
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.startswith(chrom + "\t"):
                continue
            f = line.split("\t", 3)
            ivs.append((int(f[1]), int(f[2])))
    ivs.sort()
    merged = []
    for s, e in ivs:
        if merged and s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    a = np.array(merged, dtype=np.int64).reshape(-1, 2)
    return a[:, 0].copy(), a[:, 1].copy()


def points_in(starts, ends, pts):
    """Boolean array: is each 0-based point inside any interval (half-open)?"""
    pts = np.asarray(pts)
    i = np.searchsorted(starts, pts, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(pts), dtype=bool)
    out[ok] = pts[ok] < ends[i[ok]]
    return out


def overlap_bp(starts, ends, s, e):
    """bp of [s, e) covered by the merged intervals."""
    if e <= s:
        return 0
    i = max(int(np.searchsorted(ends, s, side="right")), 0)
    tot = 0
    while i < len(starts) and starts[i] < e:
        tot += max(0, min(ends[i], e) - max(starts[i], s))
        i += 1
    return tot


# GIAB CHM13 v3.6 strata used both as a validation track and to choose the background edges the
# stutter baseline is learned from. Merged into 6 classes on purpose: the plot colours a class per
# cluster, and more than ~6 categorical colours stops being readable.
# The GIAB genome-stratifications v3.6 CHM13@all folder, from VNTR_STRATA_DIR (the workflow sets it from
# config.yaml: vntr_pruning.strata_dir).
STRATA_DIR = os.environ.get("VNTR_STRATA_DIR", "")
STRATA = {
    "not_tr_hp": "LowComplexity/CHM13_notinAllTandemRepeatsandHomopolymers_slop5.bed.gz",
    "homopolymer": "LowComplexity/CHM13_AllHomopolymers_ge7bp_imperfectge11bp_slop5.bed.gz",
    "tr_le50": "LowComplexity/CHM13_AllTandemRepeats_le50bp_slop5.bed.gz",
    "tr_51_200": "LowComplexity/CHM13_AllTandemRepeats_51to200bp_slop5.bed.gz",
    "tr_201_10k": "LowComplexity/CHM13_AllTandemRepeats_201to10000bp_slop5.bed.gz",
    "tr_ge10k": "LowComplexity/CHM13_AllTandemRepeats_ge10001bp_slop5.bed.gz",
    "satellite": "LowComplexity/CHM13_satellites_slop5.bed.gz",
    "segdup": "SegmentalDuplications/CHM13_segdups.bed.gz",
}

# Priority when a cluster overlaps several strata: the most repeat-like class wins, so a cluster
# half in a satellite and half in a short TR is labelled satellite.
CLASS_ORDER = ["satellite_or_tr_ge10k", "tr_201_10k", "tr_51_200", "short_tr_or_hp", "segdup", "none"]


def strata_class(frac):
    """Collapse per-stratum overlap fractions to one display class."""
    if frac.get("satellite", 0) > 0 or frac.get("tr_ge10k", 0) > 0:
        return "satellite_or_tr_ge10k"
    if frac.get("tr_201_10k", 0) > 0:
        return "tr_201_10k"
    if frac.get("tr_51_200", 0) > 0:
        return "tr_51_200"
    if frac.get("tr_le50", 0) > 0 or frac.get("homopolymer", 0) > 0:
        return "short_tr_or_hp"
    if frac.get("segdup", 0) > 0:
        return "segdup"
    return "none"


def load_strata(chrom="chr20"):
    if not STRATA_DIR:
        sys.exit("VNTR_STRATA_DIR is not set: point it at the GIAB genome-stratifications v3.6 CHM13@all folder "
                 "(config.yaml: vntr_pruning.strata_dir)")
    return {k: load_bed(os.path.join(STRATA_DIR, v), chrom) for k, v in STRATA.items()}


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("." if x is None else str(x) for x in r) + "\n")

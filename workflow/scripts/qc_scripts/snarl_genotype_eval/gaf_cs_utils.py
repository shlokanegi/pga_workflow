#!/usr/bin/env python3
"""
Shared GAF / cs-tag walking utilities used by both place_variants_in_snarls.py (assembly-segment
placement) and place_rbh_sites.py (read-based-het placement). Kept in one module so the coordinate
walk logic -- the trickiest, most bug-prone part of this framework -- is written and tested once.
"""
import re

PATH_TOKEN = re.compile(r"([<>])(\d+)")
CS_TOKEN = re.compile(r"(:\d+|=[A-Za-z]+|\*[A-Za-z][A-Za-z]|\+[A-Za-z]+|-[A-Za-z]+|~[a-z]{2}\d+[a-z]{2})")


def load_node_lengths(path):
    nl = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                nl[f[0]] = int(f[1])
    return nl


def get_tag(fields, key):
    for t in fields[12:]:
        if t.startswith(key):
            return t[len(key):]
    return None


def node_boundary_query_map(nodes, node_len, pstart, pend, qstart, qend, strand, cs):
    """Walk the cs tag and return ({node_index: (q_at_node_start, q_at_node_end)}, path_total) on
    the forward query, for the portion of each node inside the aligned region [pstart, pend).

    ppos advances along the path (forward). For strand '+', query advances with ppos; for '-',
    the forward-query coordinate DECREASES as ppos advances (query cursor starts at qend).
    Returns ({}, 0) if cs missing/unparseable.
    """
    if cs is None:
        return {}, 0
    # cumulative path offsets of node starts
    node_start = []
    acc = 0
    for _, nid in nodes:
        node_start.append(acc)
        acc += node_len.get(nid, 0)
    path_total = acc
    # boundaries we care about: start & end of every node, clamped to aligned region
    boundaries = set()
    for i in range(len(nodes)):
        boundaries.add(node_start[i])
        boundaries.add(node_start[i] + node_len.get(nodes[i][1], 0))
    targets = sorted(b for b in boundaries if pstart <= b <= pend)
    qmap = {}  # path_position -> forward-query coordinate

    ppos = pstart
    if strand == "+":
        qcur = qstart
        qsign = 1
    else:
        qcur = qend
        qsign = -1

    # `ti` is a monotonic pointer into `targets`: both ppos and the targets we still need to hit
    # only move forward, so each target is visited at most once across the whole cs walk --
    # O(tokens + targets) total. (A naive "rescan every target on every token" is O(tokens *
    # targets), which is fine for a <=100kb assembly segment but explodes for a raw ONT read
    # spanning tens of thousands of graph nodes/targets.)
    ti = 0
    n_targets = len(targets)

    def record_upto(new_ppos, both_consume):
        nonlocal qcur, ti
        while ti < n_targets and targets[ti] <= new_ppos:
            b = targets[ti]
            if b > ppos:
                qmap[b] = qcur + qsign * (b - ppos) if both_consume else qcur
            ti += 1

    if pstart in targets:
        qmap[pstart] = qcur
        while ti < n_targets and targets[ti] <= pstart:
            ti += 1

    for tok in CS_TOKEN.findall(cs):
        op = tok[0]
        if op == ":":
            ln = int(tok[1:]); both = True; dp = ln; dq = ln
        elif op == "=":
            ln = len(tok) - 1; both = True; dp = ln; dq = ln
        elif op == "*":
            both = True; dp = 1; dq = 1
        elif op == "+":
            ln = len(tok) - 1; both = False; dp = 0; dq = ln
        elif op == "-":
            ln = len(tok) - 1; both = False; dp = ln; dq = 0
        elif op == "~":
            m = re.match(r"~[a-z]{2}(\d+)[a-z]{2}", tok)
            ln = int(m.group(1)) if m else 0; both = False; dp = ln; dq = 0
        else:
            continue
        if dp > 0:
            record_upto(ppos + dp, both)
            ppos += dp
            if both:
                qcur += qsign * dp
        else:
            qcur += qsign * dq
        if ppos >= pend:
            break

    result = {}
    for i in range(len(nodes)):
        ns = node_start[i]
        ne = node_start[i] + node_len.get(nodes[i][1], 0)
        qa = qmap.get(min(max(ns, pstart), pend))
        qb = qmap.get(min(max(ne, pstart), pend))
        if qa is None or qb is None:
            continue
        result[i] = (qa, qb)
    return result, path_total


def node_at_query_pos(nodes, node_len, pstart, pend, qstart, qend, strand, cs, q_target):
    """Inverse of node_boundary_query_map: given a single forward-query coordinate `q_target`,
    return the node id whose placed [qa,qb) query span contains it (None if not covered, e.g.
    q_target falls in a gap/indel region with no node boundary bracketing it cleanly)."""
    qmap_by_index, _ = node_boundary_query_map(nodes, node_len, pstart, pend, qstart, qend, strand, cs)
    for i, (_, nid) in enumerate(nodes):
        if i not in qmap_by_index:
            continue
        qa, qb = qmap_by_index[i]
        lo, hi = (qa, qb) if qa <= qb else (qb, qa)
        if lo <= q_target <= hi:
            return nid
    return None

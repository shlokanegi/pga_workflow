#!/usr/bin/env python3
"""Step 5: render the interactive comparison report from the Step 2/3 outputs.

Reads sites.tsv.gz and the summary_*.tsv tables and writes a single self-contained report.html
with the data embedded. It recomputes nothing from the raw anchors, so adding a panel means
adding a grouping in summarise_comparison.py, not another pass over 1.6 GB of JSON.

Palette: validated with the dataviz validator in both themes (all five checks PASS).
  light  #0072B2 #D55E00 #A0439B #009E73   dark  #3585BC #CC6526 #9B62C4 #2A9A76
"CATEGORY_NEITHER" is a deliberate neutral -- it means "no method anchored this site", i.e. an
absence -- and every chart carrying it also carries direct labels and a table, which is the
relief the contrast rule requires for a low-chroma step.
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter

CATS = ["shared", "vgcall_only_leaf", "vgcall_only_nonleaf", "vganchors_only", "neither"]
CAT_LABEL = {
    "shared": "Both methods",
    "vgcall_only_leaf": "vg-call only (leaf snarl)",
    "vgcall_only_nonleaf": "vg-call only (not a leaf snarl)",
    "vganchors_only": "vg-anchors only",
    "neither": "Neither",
}


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_tsv(path):
    with opener(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(h):
                yield dict(zip(h, f))


def fnum(x, d=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-explorer-sites", type=int, default=200000,
                    help="cap on sites embedded for the explorer panel")
    args = ap.parse_args()
    d = args.in_dir

    keys, cat, vcn, vcs, vas, var, vah, span, gqn, rel, vaz, vcz = ([] for _ in range(12))
    cat_count = Counter()
    zygmap = {"hom": 1, "het": 2}

    for s in read_tsv(os.path.join(d, "sites.tsv.gz")):
        c = s["category"]
        cat_count[c] += 1
        sp = int(s["node_hi"]) - int(s["node_lo"])
        if len(keys) < args.max_explorer_sites:
            keys.append(s["site_key"])
            cat.append(CATS.index(c))
            vcn.append(int(s["vc_n_anchors"]))
            vcs.append(int(s["vc_n_slots"]))
            vas.append(int(s["va_n_snarl_anchors"]))
            var.append(int(s["va_n_rbh_anchors"]))
            vah.append(int(s["va_n_homflank_anchors"]))
            span.append(sp)
            g = fnum(s["vc_gqn"]); r = fnum(s["vc_reliability"])
            gqn.append(round(g, 3) if g is not None else -1)
            rel.append(round(r, 2) if r is not None else -1)
            vaz.append(zygmap.get(s["va_zyg_class"], 0))
            vcz.append(zygmap.get(s["vc_zyg_class"], 0))

    # ---- per-category diagnostic rollup, from site_diagnostics.tsv.gz -------------------
    # This is what makes a category clickable: for each one, where its sites died in the
    # vg-anchors pipeline and what they looked like when they did.
    drill = {c: {"stage": Counter(), "relzyg": Counter(), "vtype": Counter(),
                 "cov": [], "nint": [], "examples": []} for c in CATS}
    diag_path = os.path.join(d, "site_diagnostics.tsv.gz")
    if os.path.exists(diag_path):
        site_cat = {}
        for row in read_tsv(os.path.join(d, "sites.tsv.gz")):
            site_cat[row["site_key"]] = row["category"]
        for r in read_tsv(diag_path):
            c = site_cat.get(r["site_key"])
            if c is None:
                continue
            b = drill[c]
            b["stage"][r["last_stage"]] += 1
            z = r["zygosity"]
            zc = "het" if (z.isdigit() and int(z) >= 2) else ("hom" if z == "1" else "?")
            b["relzyg"][f'{r["is_reliable"] or "?"}|{zc}'] += 1
            b["vtype"][r["variant_type"] or "?"] += 1
            cv = fnum(r["coverage"]); ni = fnum(r["n_interior"])
            if cv is not None:
                b["cov"].append(cv)
            if ni is not None:
                b["nint"].append(ni)
            if len(b["examples"]) < 12:
                b["examples"].append([r["site_key"], r["last_stage"], r["is_reliable"],
                                      z, r["coverage"], r["n_interior"], r["variant_type"]])
    def q(v, f):
        if not v:
            return None
        v = sorted(v)
        return v[min(len(v) - 1, int(len(v) * f))]
    for c in CATS:
        b = drill[c]
        b["covq"] = [q(b["cov"], f) for f in (0.1, 0.5, 0.9)]
        b["nintq"] = [q(b["nint"], f) for f in (0.1, 0.5, 0.9)]
        b["stage"] = dict(b["stage"]); b["relzyg"] = dict(b["relzyg"])
        b["vtype"] = dict(b["vtype"].most_common(6))
        del b["cov"], b["nint"]

    def load(name):
        p = os.path.join(d, name)
        return list(read_tsv(p)) if os.path.exists(p) else []

    payload = {
        "cats": CATS,
        "catLabel": CAT_LABEL,
        "catCount": {c: cat_count[c] for c in CATS},
        "overlap": load("summary_overlap.tsv"),
        "byType": load("summary_by_vganchors_type.tsv"),
        "zyg": load("summary_zygosity_crosstab.tsv"),
        "quality": load("summary_by_quality.tsv"),
        "anchorCounts": load("summary_anchor_counts.tsv"),
        "siteDef": load("summary_site_definition.tsv"),
        "drill": drill,
        "stageOrder": ["never_proposed","proposed","seq_matched","pre_reliable","extended"],
        "sites": {"keys": keys, "cat": cat, "vcn": vcn, "vcs": vcs, "vas": vas, "var": var,
                  "vah": vah, "span": span, "gqn": gqn, "rel": rel, "vaz": vaz, "vcz": vcz},
    }

    html = TEMPLATE.replace("/*__DATA__*/", json.dumps(payload, separators=(",", ":")))
    with open(args.out, "w") as fh:
        fh.write(html)
    sys.stderr.write(f"wrote {args.out} ({os.path.getsize(args.out) / 1e6:.1f} MB, "
                     f"{len(keys):,} sites embedded)\n")


TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>vg-anchors vs vg-call</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,400;8..60,600&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap">
<style>
:root{
  --bg:#fcfcfb; --panel:#ffffff; --line:#e4e2dd; --line-soft:#efedE8;
  --ink:#1b1a18; --ink-2:#55524c; --ink-3:#88847c;
  --c-shared:#0072B2; --c-vcleaf:#D55E00; --c-vcnon:#A0439B; --c-vaonly:#009E73; --c-neither:#9a968d;
  --accent:#0072B2; --warn:#8a5a00;
}
@media (prefers-color-scheme: dark){ :root:not([data-theme="light"]){
  --bg:#1a1a19; --panel:#232322; --line:#37373a; --line-soft:#2c2c2b;
  --ink:#f0eeea; --ink-2:#b6b2aa; --ink-3:#85817a;
  --c-shared:#3585BC; --c-vcleaf:#CC6526; --c-vcnon:#9B62C4; --c-vaonly:#2A9A76; --c-neither:#7d7a74;
  --accent:#3585BC; --warn:#d3a24a;
}}
:root[data-theme="dark"]{
  --bg:#1a1a19; --panel:#232322; --line:#37373a; --line-soft:#2c2c2b;
  --ink:#f0eeea; --ink-2:#b6b2aa; --ink-3:#85817a;
  --c-shared:#3585BC; --c-vcleaf:#CC6526; --c-vcnon:#9B62C4; --c-vaonly:#2A9A76; --c-neither:#7d7a74;
  --accent:#3585BC; --warn:#d3a24a;
}
*{box-sizing:border-box}
body{background:var(--bg);color:var(--ink);font-family:"IBM Plex Sans",system-ui,sans-serif;
  line-height:1.55;padding-block:0;padding-left:20px;padding-right:20px;margin:0}
.wrap{max-width:1180px;margin:0 auto;padding-block:36px 72px}
h1{font-family:"Source Serif 4",Georgia,serif;font-weight:600;font-size:2rem;letter-spacing:-.015em;
  margin:0 0 6px;text-wrap:balance}
h2{font-family:"Source Serif 4",Georgia,serif;font-weight:600;font-size:1.3rem;margin:0 0 4px;text-wrap:balance}
.sub{color:var(--ink-2);font-size:.93rem;margin:0 0 28px;max-width:74ch}
.eyebrow{font-size:.7rem;letter-spacing:.13em;text-transform:uppercase;color:var(--ink-3);
  font-weight:600;margin-bottom:7px}
section{background:var(--panel);border:1px solid var(--line);border-radius:9px;
  padding:22px 24px;margin-bottom:18px}
.note{font-size:.86rem;color:var(--ink-2);margin:10px 0 0;max-width:78ch}
.note strong{color:var(--ink);font-weight:600}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(158px,1fr));gap:11px;margin-bottom:18px}
.tile{background:var(--panel);border:1px solid var(--line);border-radius:9px;padding:14px 15px}
.tile .k{font-size:.7rem;letter-spacing:.09em;text-transform:uppercase;color:var(--ink-3);font-weight:600}
.tile .v{font-family:"IBM Plex Mono",monospace;font-size:1.5rem;font-weight:500;
  font-variant-numeric:tabular-nums;margin-top:3px;letter-spacing:-.02em}
.tile .d{font-size:.78rem;color:var(--ink-2);margin-top:1px}
table{border-collapse:collapse;width:100%;font-size:.87rem}
.scroll{overflow-x:auto}
th,td{text-align:left;padding:6px 11px 6px 0;border-bottom:1px solid var(--line-soft)}
th{font-size:.71rem;letter-spacing:.07em;text-transform:uppercase;color:var(--ink-3);font-weight:600}
td.n,th.n{text-align:right;font-family:"IBM Plex Mono",monospace;font-variant-numeric:tabular-nums}
.sw{display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:7px;vertical-align:baseline}
.legend{display:flex;flex-wrap:wrap;gap:14px;margin:0 0 14px;font-size:.83rem;color:var(--ink-2)}
svg{display:block;max-width:100%;overflow:visible}
.gridline{stroke:var(--line-soft);stroke-width:1}
.axis{fill:var(--ink-3);font-size:10.5px;font-family:"IBM Plex Mono",monospace}
.barlab{fill:var(--ink);font-size:11px;font-family:"IBM Plex Mono",monospace;font-weight:500}
.controls{display:flex;flex-wrap:wrap;gap:9px;align-items:center;margin-bottom:13px}
input,select{background:var(--bg);color:var(--ink);border:1px solid var(--line);border-radius:6px;
  padding:6px 9px;font:inherit;font-size:.85rem}
input:focus-visible,select:focus-visible,button:focus-visible{outline:2px solid var(--accent);outline-offset:1px}
button{background:var(--bg);color:var(--ink);border:1px solid var(--line);border-radius:6px;
  padding:6px 11px;font:inherit;font-size:.85rem;cursor:pointer}
button[aria-pressed=true]{background:var(--accent);color:#fff;border-color:var(--accent)}
.mono{font-family:"IBM Plex Mono",monospace;font-size:.83rem}
.hint{font-size:.79rem;color:var(--ink-3)}
.matrix td.cell{font-family:"IBM Plex Mono",monospace;text-align:right;font-variant-numeric:tabular-nums}
.toggle{position:fixed;top:12px;right:12px;z-index:9}
tr.pick{cursor:pointer}
tr.pick:hover td{background:var(--line-soft)}
tr.pick[aria-selected=true] td{background:var(--line-soft);font-weight:500}
.drill{border:1px solid var(--line);border-left:4px solid var(--accent);border-radius:8px;
  padding:16px 18px;margin-top:14px;background:var(--bg)}
.drill h3{font-family:"Source Serif 4",Georgia,serif;font-size:1.05rem;margin:0 0 3px;font-weight:600}
.verdict{font-size:.9rem;margin:0 0 14px;max-width:80ch;color:var(--ink-2)}
.verdict b{color:var(--ink)}
.dgrid{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:18px}
.dgrid h4{font-size:.71rem;letter-spacing:.08em;text-transform:uppercase;color:var(--ink-3);
  font-weight:600;margin:0 0 7px}
.funnel{display:flex;flex-direction:column;gap:4px}
.fbar{display:grid;grid-template-columns:104px 1fr 92px;align-items:center;gap:8px;font-size:.8rem}
.fbar .track{height:15px;background:var(--line-soft);border-radius:3px;overflow:hidden}
.fbar .fill{height:100%;border-radius:3px}
.fbar .num{text-align:right;font-family:"IBM Plex Mono",monospace;font-size:.78rem;
  font-variant-numeric:tabular-nums;color:var(--ink-2)}
.fbar .nm{font-family:"IBM Plex Mono",monospace;font-size:.75rem;color:var(--ink-2)}
@media(max-width:640px){.wrap{padding-block:22px 48px}h1{font-size:1.5rem}}
</style>
</head>
<body>
<button class="toggle" id="themeBtn" aria-label="Toggle colour theme">◐</button>
<div class="wrap">

<div class="eyebrow">E821 · chr20 · anchor method comparison</div>
<h1>vg-anchors vs vg-call</h1>
<p class="sub">Every anchor either method generated on chr20, joined on the canonical snarl
boundary-node pair. No coverage filter is applied to either side. Sites are scored against the
graph's complete leaf-snarl decomposition, so "one method only" separates into a genuine
anchoring difference and a disagreement about what the snarls are.</p>

<div class="tiles" id="tiles"></div>

<section>
  <div class="eyebrow">Overview</div>
  <h2>Where the two methods land</h2>
  <div id="ovLegend" class="legend"></div>
  <div id="ovChart"></div>
  <div class="scroll"><table id="ovTable"></table></div>
  <p class="hint" style="margin:9px 0 0">Select a category for a breakdown of why its sites
  ended up there.</p>
  <div id="drill"></div>
  <p class="note"><strong>The leaf-snarl universe is the denominator.</strong> Without it,
  "vg-call found this and vg-anchors did not" is ambiguous. Splitting on whether the site is a leaf
  snarl separates <em>vg-anchors saw this snarl and built no anchor on it</em> from
  <em>this snarl is not in vg-anchors' decomposition at all</em>.</p>
</section>

<section>
  <div class="eyebrow">Contribution</div>
  <h2>What vg-anchors put at each site</h2>
  <p class="note" style="margin-top:0;margin-bottom:14px">vg-anchors emits three anchor types. A
  snarl anchor sits <em>on</em> the site; an RBH anchor <em>attaches to</em> it; a hom node anchor
  sits <em>between</em> two snarls and so <em>flanks</em> it. Only a snarl anchor counts as
  vg-anchors having anchored the site — the other two are shown because they reveal how often
  vg-anchors was present at a site it is scored as missing.</p>
  <div class="controls">
    <button id="tvWhich" aria-pressed="true">Which types are present</button>
    <button id="tvHow" aria-pressed="false">How many types</button>
  </div>
  <div id="typeChart"></div>
  <div class="scroll"><table id="typeTable"></table></div>
  <p class="note" id="typeNote"></p>
</section>

<section>
  <div class="eyebrow">Concordance</div>
  <h2>Zygosity agreement on shared sites</h2>
  <p class="note" style="margin-top:0;margin-bottom:14px">vg-call's zygosity is its
  <em>slot count</em> — one settled phased allele per slot, so 1 slot = hom and 2 = het.
  vg-anchors reports <span class="mono">zygosity</span> directly (1 = hom, ≥2 = het).</p>
  <div class="scroll"><table class="matrix" id="zygTable"></table></div>
  <p class="note" id="zygNote"></p>
</section>

<section>
  <div class="eyebrow">Anchor density</div>
  <h2>How many anchors each method puts on a site</h2>
  <div id="acLegend" class="legend"></div>
  <div id="acChart"></div>
  <p class="note">vg-call emits <span class="mono">pins × slots</span> anchors per site: a snarl has
  two boundary nodes, and each is pinned once per slot. So 2 is a hom site pinned at both ends and
  4 is a het site pinned at both ends with both alleles.</p>
</section>

<section>
  <div class="eyebrow">Quality</div>
  <h2>Do the exclusives look different?</h2>
  <div class="controls">
    <label for="qMetric" class="hint">Metric</label>
    <select id="qMetric"></select>
  </div>
  <div id="qChart"></div>
  <p class="note">Shown as share within each category, so categories of very different size stay
  comparable. Counts are in the tooltip.</p>
</section>

<section>
  <div class="eyebrow">Explorer</div>
  <h2>Look up any snarl</h2>
  <div class="controls">
    <input id="q" type="search" placeholder="site key, e.g. 96335665-96335669" size="30">
    <select id="fCat"></select>
    <select id="fZyg">
      <option value="">any zygosity</option>
      <option value="hom">vg-anchors hom</option>
      <option value="het">vg-anchors het</option>
    </select>
    <button id="fRbh" aria-pressed="false">has RBH</button>
    <button id="fHom" aria-pressed="false">has hom flanking</button>
    <button id="fDisc" aria-pressed="false">zygosity disagrees</button>
    <span class="hint" id="count"></span>
  </div>
  <div class="scroll"><table id="expTable"></table></div>
  <p class="note">First 200 matches. The full table is
  <span class="mono">sites.tsv.gz</span>; read sets per site are in
  <span class="mono">site_reads.tsv.gz</span>.</p>
</section>

</div>
<script>
const D = /*__DATA__*/;
const CC = {shared:"--c-shared", vgcall_only_leaf:"--c-vcleaf", vgcall_only_nonleaf:"--c-vcnon",
            vganchors_only:"--c-vaonly", neither:"--c-neither"};
const col = c => getComputedStyle(document.documentElement).getPropertyValue(CC[c]).trim();
const fmt = n => (+n).toLocaleString();
const pct = (a,b) => b ? (100*a/b).toFixed(1)+"%" : "—";
const el = (t,a={},...k)=>{const n=document.createElement(t);
  for(const[p,v] of Object.entries(a)){if(p==="class")n.className=v;else if(p==="html")n.innerHTML=v;else n.setAttribute(p,v);}
  k.flat().forEach(c=>n.append(c));return n;};
const SVGNS="http://www.w3.org/2000/svg";
const s = (t,a={})=>{const n=document.createElementNS(SVGNS,t);
  for(const[p,v] of Object.entries(a))n.setAttribute(p,v);return n;};

const TOTAL = D.cats.reduce((a,c)=>a+D.catCount[c],0);
const LEAF = TOTAL - D.catCount.vgcall_only_nonleaf;

/* ---------- tiles ---------- */
(function(){
  const vcSites = D.catCount.shared + D.catCount.vgcall_only_leaf + D.catCount.vgcall_only_nonleaf;
  const vaSites = D.catCount.shared + D.catCount.vganchors_only;
  const t=[
    ["Sites compared", fmt(TOTAL), "leaf universe ∪ vg-call sites"],
    ["Both methods", fmt(D.catCount.shared),
      pct(D.catCount.shared,vcSites)+" of vg-call · "+pct(D.catCount.shared,vaSites)+" of vg-anchors"],
    ["vg-call only", fmt(D.catCount.vgcall_only_leaf+D.catCount.vgcall_only_nonleaf),
      fmt(D.catCount.vgcall_only_leaf)+" leaf + "+fmt(D.catCount.vgcall_only_nonleaf)+" non-leaf"],
    ["vg-anchors only", fmt(D.catCount.vganchors_only), pct(D.catCount.vganchors_only,vaSites)+" of its sites"],
    ["Neither", fmt(D.catCount.neither), "leaf snarls left unanchored"],
  ];
  document.getElementById("tiles").append(...t.map(([k,v,d])=>
    el("div",{class:"tile"}, el("div",{class:"k"},k), el("div",{class:"v"},v), el("div",{class:"d"},d))));
})();

/* ---------- overview ---------- */
(function(){
  document.getElementById("ovLegend").append(...D.cats.map(c=>
    el("span",{}, el("span",{class:"sw",style:`background:${col(c)}`}), D.catLabel[c])));
  const W=900,H=54,g=s("svg",{viewBox:`0 0 ${W} ${H}`,role:"img",
    "aria-label":"Share of sites by category"});
  let x=0;
  D.cats.forEach(c=>{
    const w=W*D.catCount[c]/TOTAL;
    const r=s("rect",{x:x+(x?1:0),y:0,width:Math.max(0,w-(x?1:0)),height:26,fill:col(c),rx:3});
    r.append(s("title",{}));
    r.lastChild.textContent=`${D.catLabel[c]}: ${fmt(D.catCount[c])} (${pct(D.catCount[c],TOTAL)})`;
    g.append(r);
    if(w>52){const t=s("text",{x:x+w/2,y:44,"text-anchor":"middle",class:"barlab"});
      t.textContent=pct(D.catCount[c],TOTAL); g.append(t);}
    x+=w;
  });
  document.getElementById("ovChart").append(g);

  const tb=document.getElementById("ovTable");
  tb.append(el("tr",{}, el("th",{},"Category"), el("th",{class:"n"},"Sites"),
    el("th",{class:"n"},"% of all"), el("th",{},"Meaning")));
  const mean={shared:"both methods built an anchor on this snarl",
    vgcall_only_leaf:"vg-anchors had the snarl, built no anchor on it",
    vgcall_only_nonleaf:"not in vg-anchors' leaf decomposition at all",
    vganchors_only:"vg-call produced no anchor here",
    neither:"leaf snarl, neither method anchored it"};
  D.cats.forEach(c=>{
    const tr=el("tr",{class:"pick",tabindex:"0",role:"button","aria-selected":"false"},
      el("td",{html:`<span class="sw" style="background:${col(c)}"></span>${D.catLabel[c]}`}),
      el("td",{class:"n"},fmt(D.catCount[c])), el("td",{class:"n"},pct(D.catCount[c],TOTAL)),
      el("td",{},mean[c]));
    const pick=()=>{
      [...tb.querySelectorAll("tr.pick")].forEach(r=>r.setAttribute("aria-selected","false"));
      tr.setAttribute("aria-selected","true"); drawDrill(c);
    };
    tr.addEventListener("click",pick);
    tr.addEventListener("keydown",e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();pick();}});
    tb.append(tr);
  });
})();

/* ---------- category drill-down ---------- */
const STAGE_DESC={
  never_proposed:"no anchor was ever proposed on this snarl",
  proposed:"an anchor was proposed, then lost when reads were matched to alleles",
  seq_matched:"survived read matching, lost before the reliability stage",
  pre_reliable:"reached the reliability stage with an anchor, and was dropped there",
  extended:"kept its anchor all the way through"};
function drawDrill(c){
  const b=(D.drill||{})[c]; const host=document.getElementById("drill");
  host.textContent="";
  if(!b){host.append(el("p",{class:"note"},"No diagnostics available — run diagnose_sites.py."));return;}
  const tot=D.catCount[c]||1;
  const box=el("div",{class:"drill"});
  box.append(el("h3",{},D.catLabel[c]+" — "+fmt(tot)+" sites"));

  // verdict, computed from the numbers rather than asserted
  const stages=D.stageOrder.filter(s=>b.stage[s]);
  const top=stages.slice().sort((x,y)=>b.stage[y]-b.stage[x])[0];
  const topN=b.stage[top]||0;
  let verdict="";
  if(c==="vgcall_only_nonleaf"){
    verdict=`These snarls are <b>not in vg-anchors' leaf decomposition at all</b>, so it never `+
      `had the chance to anchor them — there is no pipeline stage to point at. vg-call is `+
      `anchoring a snarl boundary that vg-anchors resolved into different leaves.`;
  } else if(top==="extended"){
    verdict=`<b>${pct(topN,tot)}</b> of these kept an anchor through every stage — as expected `+
      `for a category defined by vg-anchors having anchored the site.`;
  } else {
    const rz=Object.entries(b.relzyg).sort((a,d)=>d[1]-a[1])[0];
    const [rel,zc]=rz?rz[0].split("|"):["?","?"];
    verdict=`<b>${pct(topN,tot)} died at the same step</b>: their last stage is `+
      `<span class="mono">${top}</span> — ${STAGE_DESC[top]}. `+
      (rz && rel==="False" && zc==="het"
        ? `And <b>${pct(rz[1],tot)}</b> of the category is the single combination `+
          `<span class="mono">is_reliable=False</span> + <span class="mono">het</span>: `+
          `vg-anchors built an anchor, called the site heterozygous, then its own reliability `+
          `filter rejected the het call. These were not missed for want of reads or an anchor — `+
          `they were <b>deliberately discarded</b>.`
        : `The largest is_reliable/zygosity combination is `+
          `<span class="mono">${rz?rz[0]:"n/a"}</span> at ${rz?pct(rz[1],tot):"—"}.`);
  }
  box.append(el("p",{class:"verdict",html:verdict}));

  const grid=el("div",{class:"dgrid"});

  const fn=el("div",{}); fn.append(el("h4",{},"Last pipeline stage reached"));
  const fl=el("div",{class:"funnel"});
  D.stageOrder.forEach(st=>{
    const n=b.stage[st]||0; if(!n && st==="never_proposed") return;
    const row=el("div",{class:"fbar"});
    row.append(el("span",{class:"nm"},st));
    const tr2=el("div",{class:"track"});
    tr2.append(el("div",{class:"fill",style:`width:${(100*n/tot).toFixed(2)}%;background:${col(c)}`}));
    row.append(tr2);
    row.append(el("span",{class:"num"},fmt(n)+"  "+pct(n,tot)));
    row.title=STAGE_DESC[st]||st;
    fl.append(row);
  });
  fn.append(fl); grid.append(fn);

  const rz=el("div",{}); rz.append(el("h4",{},"vg-anchors reliability × zygosity"));
  const rt=el("table",{});
  rt.append(el("tr",{}, el("th",{},"is_reliable"), el("th",{},"zygosity"),
    el("th",{class:"n"},"sites"), el("th",{class:"n"},"%")));
  Object.entries(b.relzyg).sort((a,d)=>d[1]-a[1]).slice(0,6).forEach(([k,n])=>{
    const [r,z]=k.split("|");
    rt.append(el("tr",{}, el("td",{class:"mono"},r), el("td",{class:"mono"},z),
      el("td",{class:"n"},fmt(n)), el("td",{class:"n"},pct(n,tot))));
  });
  rz.append(rt); grid.append(rz);

  const sp=el("div",{}); sp.append(el("h4",{},"What these snarls look like"));
  const st2=el("table",{});
  const fq=v=>v&&v[1]!=null?`${v[0]} / ${v[1]} / ${v[2]}`:"—";
  st2.append(el("tr",{}, el("td",{},"read depth (p10/med/p90)"), el("td",{class:"n mono"},fq(b.covq))));
  st2.append(el("tr",{}, el("td",{},"interior nodes (p10/med/p90)"), el("td",{class:"n mono"},fq(b.nintq))));
  Object.entries(b.vtype).forEach(([k,n])=>st2.append(el("tr",{},
    el("td",{},"variant type "+k), el("td",{class:"n mono"},fmt(n)+"  "+pct(n,tot)))));
  sp.append(st2); grid.append(sp);

  box.append(grid);

  if(b.examples && b.examples.length){
    box.append(el("h4",{style:"margin:16px 0 7px"},"Example sites"));
    const et=el("table",{});
    et.append(el("tr",{}, el("th",{},"site"), el("th",{},"last stage"), el("th",{},"is_reliable"),
      el("th",{class:"n"},"zyg"), el("th",{class:"n"},"depth"), el("th",{class:"n"},"interior"),
      el("th",{},"type")));
    b.examples.slice(0,8).forEach(r=>et.append(el("tr",{},
      el("td",{class:"mono"},r[0]), el("td",{class:"mono"},r[1]), el("td",{class:"mono"},r[2]),
      el("td",{class:"n"},r[3]), el("td",{class:"n"},r[4]), el("td",{class:"n"},r[5]),
      el("td",{},r[6]))));
    box.append(el("div",{class:"scroll"},et));
  }
  const jump=el("button",{style:"margin-top:14px"},"Show these in the explorer");
  jump.addEventListener("click",()=>{
    const sel=document.getElementById("fCat"); sel.value=String(D.cats.indexOf(c));
    sel.dispatchEvent(new Event("input"));
    document.getElementById("q").scrollIntoView({behavior:"smooth",block:"center"});
  });
  box.append(jump);
  host.append(box);
}

/* ---------- contribution by type ---------- */
(function(){
  // Two views over the same byType rows. "Which" asks, per category, what share of its sites
  // carry each anchor type -- the three are NOT mutually exclusive, so they are drawn as three
  // separate labelled bars rather than one stack. "How many" asks how many distinct types
  // co-occur on a site, which IS a partition and so stacks.
  const TYPES=[["snarl","snarl anchor","sits ON the site"],
               ["rbh","RBH anchor","attaches TO the site"],
               ["homflank","hom node anchor","FLANKS the site"]];
  const which={}, howmany={};
  D.cats.forEach(c=>{ which[c]={snarl:0,rbh:0,homflank:0}; howmany[c]={0:0,1:0,2:0,3:0}; });
  D.byType.forEach(r=>{
    const c=r.category, n=+r.sites, combo=r.vganchors_types_present;
    const parts = combo==="none" ? [] : combo.split("+");
    parts.forEach(t=>{ if(t in which[c]) which[c][t]+=n; });
    howmany[c][parts.length]+=n;
  });

  const W=900,rowH=34,padL=200;
  function drawWhich(){
    const H=D.cats.length*rowH+38;
    const g=s("svg",{viewBox:`0 0 ${W} ${H}`,role:"img",
      "aria-label":"Share of each category's sites carrying each vg-anchors anchor type"});
    const colW=(W-padL)/3, barMax=colW-46;
    TYPES.forEach(([k,label],j)=>{
      const t=s("text",{x:padL+j*colW,y:12,class:"axis"}); t.textContent=label; g.append(t);
    });
    D.cats.forEach((c,i)=>{
      const y=i*rowH+24, tot=D.catCount[c]||1;
      const lab=s("text",{x:0,y:y+14,class:"axis"}); lab.textContent=D.catLabel[c]; g.append(lab);
      TYPES.forEach(([k],j)=>{
        const n=which[c][k], frac=n/tot, x0=padL+j*colW;
        g.append(s("rect",{x:x0,y:y+2,width:barMax,height:16,rx:3,fill:"var(--line-soft)"}));
        if(frac>0){
          const r=s("rect",{x:x0,y:y+2,width:Math.max(1.5,barMax*frac),height:16,rx:3,fill:col(c)});
          r.append(s("title",{}));
          r.lastChild.textContent=`${D.catLabel[c]} · ${k}: ${fmt(n)} of ${fmt(tot)} sites (${pct(n,tot)})`;
          g.append(r);
        }
        const v=s("text",{x:x0+barMax+6,y:y+15,class:"barlab"});
        v.textContent = frac>0 ? pct(n,tot) : "0%";
        g.append(v);
      });
    });
    return g;
  }
  function drawHow(){
    const H=D.cats.length*rowH+40;
    const g=s("svg",{viewBox:`0 0 ${W} ${H}`,role:"img",
      "aria-label":"How many distinct vg-anchors anchor types co-occur per site"});
    D.cats.forEach((c,i)=>{
      const y=i*rowH+20, tot=D.catCount[c]||1;
      const lab=s("text",{x:0,y:y+14,class:"axis"}); lab.textContent=D.catLabel[c]; g.append(lab);
      let x=padL;
      [0,1,2,3].forEach(k=>{
        const n=howmany[c][k]||0, w=(W-padL-60)*n/tot;
        if(w>0.5){
          const r=s("rect",{x,y:y+2,width:Math.max(1,w-1),height:16,rx:2.5,fill:col(c),
            "fill-opacity":(0.22+0.26*k).toFixed(2)});
          r.append(s("title",{}));
          r.lastChild.textContent=`${D.catLabel[c]} · ${k} type${k===1?"":"s"}: ${fmt(n)} (${pct(n,tot)})`;
          g.append(r);
          if(w>34){const t=s("text",{x:x+w/2,y:y+14,"text-anchor":"middle",class:"barlab"});
            t.textContent=k; g.append(t);}
        }
        x+=w;
      });
    });
    const key=s("text",{x:padL,y:H-6,class:"axis"});
    key.textContent="segments left to right = 0, 1, 2, 3 distinct anchor types on the site";
    g.append(key);
    return g;
  }
  const host=document.getElementById("typeChart");
  const bW=document.getElementById("tvWhich"), bH=document.getElementById("tvHow");
  function render(which_){
    bW.setAttribute("aria-pressed", which_?"true":"false");
    bH.setAttribute("aria-pressed", which_?"false":"true");
    host.textContent=""; host.append(which_?drawWhich():drawHow());
  }
  bW.addEventListener("click",()=>render(true));
  bH.addEventListener("click",()=>render(false));
  render(true);

  const tb=document.getElementById("typeTable");
  tb.append(el("tr",{}, el("th",{},"Category"), el("th",{},"vg-anchors types present"),
    el("th",{class:"n"},"Sites"), el("th",{class:"n"},"% of category")));
  D.byType.forEach(r=>{
    const c=r.category, n=+r.sites;
    tb.append(el("tr",{},
      el("td",{html:`<span class="sw" style="background:${col(c)}"></span>${D.catLabel[c]}`}),
      el("td",{class:"mono"},r.vganchors_types_present),
      el("td",{class:"n"},fmt(n)), el("td",{class:"n"},pct(n,D.catCount[c]))));
  });
  const sd={}; D.siteDef.forEach(r=>sd[r.category+"|"+r.va_site_def]=+r.sites);
  const touched=sd["vgcall_only_leaf|any_anchor"]||0, none=sd["vgcall_only_leaf|none"]||0;
  document.getElementById("typeNote").innerHTML =
    `<strong>vg-anchors was present at most of the sites it is scored as missing.</strong> Of the `+
    `${fmt(D.catCount.vgcall_only_leaf)} leaf snarls only vg-call anchored, ${fmt(touched)} `+
    `(${pct(touched,D.catCount.vgcall_only_leaf)}) still carry a vg-anchors RBH or hom-flanking `+
    `anchor; only ${fmt(none)} are untouched by vg-anchors entirely.`;
})();

/* ---------- zygosity ---------- */
(function(){
  const m={}; let tot=0;
  D.zyg.forEach(r=>{m[r.vgcall_zyg+"|"+r.vganchors_zyg]=+r.shared_sites; tot+=+r.shared_sites;});
  const tb=document.getElementById("zygTable");
  tb.append(el("tr",{}, el("th",{},"vg-call ↓ / vg-anchors →"), el("th",{class:"n"},"hom"),
    el("th",{class:"n"},"het"), el("th",{class:"n"},"row total")));
  ["hom","het"].forEach(a=>{
    const h=m[a+"|hom"]||0, t=m[a+"|het"]||0;
    tb.append(el("tr",{}, el("td",{},a),
      el("td",{class:"cell"+(a==="hom"?"":""),style:a==="hom"?"font-weight:600":""},fmt(h)),
      el("td",{class:"cell",style:a==="het"?"font-weight:600":""},fmt(t)),
      el("td",{class:"cell"},fmt(h+t))));
  });
  const agree=(m["hom|hom"]||0)+(m["het|het"]||0);
  document.getElementById("zygNote").innerHTML =
    `<strong>${pct(agree,tot)} agreement</strong> — ${fmt(agree)} of ${fmt(tot)} shared sites. `+
    `The ${fmt(tot-agree)} disagreements are lopsided: ${fmt(m["hom|het"]||0)} are hom to vg-call `+
    `but het to vg-anchors, against only ${fmt(m["het|hom"]||0)} the other way. Filter the `+
    `explorer to <em>zygosity disagrees</em> to inspect them.`;
})();

/* ---------- anchors per site ---------- */
(function(){
  const byM={}; D.anchorCounts.forEach(r=>{(byM[r.method]=byM[r.method]||{});
    const k=+r.n_anchors_on_site; byM[r.method][k]=(byM[r.method][k]||0)+ +r.sites;});
  const methods=[["vgcall","vg-call anchors on the site","--c-shared"],
                 ["vganchors_snarl","vg-anchors snarl anchors on the site","--c-vaonly"]];
  document.getElementById("acLegend").append(...methods.map(([m,l,v])=>
    el("span",{}, el("span",{class:"sw",style:`background:var(${v})`}), l)));
  const maxK=6,W=900,H=210,padL=44,padB=30,bw=(W-padL)/(maxK+1);
  const g=s("svg",{viewBox:`0 0 ${W} ${H}`,role:"img","aria-label":"Anchors per site"});
  const max=Math.max(...methods.flatMap(([m])=>Object.entries(byM[m]||{})
    .filter(([k])=>+k<=maxK).map(([,v])=>v)));
  [0,.25,.5,.75,1].forEach(f=>{
    const y=H-padB-(H-padB-14)*f;
    g.append(s("line",{x1:padL,x2:W,y1:y,y2:y,class:"gridline"}));
    const t=s("text",{x:0,y:y+3.5,class:"axis"}); t.textContent=fmt(Math.round(max*f)); g.append(t);
  });
  for(let k=0;k<=maxK;k++){
    methods.forEach(([m,l,v],mi)=>{
      const n=(byM[m]||{})[k]||0; if(!n) return;
      const h=(H-padB-14)*n/max, x=padL+k*bw+mi*(bw/2-3)+4;
      const r=s("rect",{x,y:H-padB-h,width:bw/2-7,height:h,rx:3,fill:`var(${v})`});
      r.append(s("title",{})); r.lastChild.textContent=`${l} = ${k}: ${fmt(n)} sites`;
      g.append(r);
    });
    const t=s("text",{x:padL+k*bw+bw/2-6,y:H-padB+15,class:"axis"});
    t.textContent=k===maxK?`${k}+`:k; g.append(t);
  }
  document.getElementById("acChart").append(g);
})();

/* ---------- quality ---------- */
(function(){
  const metrics=[...new Set(D.quality.map(r=>r.metric))];
  const sel=document.getElementById("qMetric");
  const nice={vc_gqn:"vg-call gqn",vc_reliability:"vg-call reliability",
    va_corrected_pvalue:"vg-anchors corrected p-value",va_is_reliable:"vg-anchors is_reliable",
    va_variant_type:"vg-anchors variant type"};
  metrics.forEach(m=>sel.append(el("option",{value:m},nice[m]||m)));
  const draw=()=>{
    const m=sel.value, rows=D.quality.filter(r=>r.metric===m);
    const bins=[...new Set(rows.map(r=>r.bin))].sort();
    const W=900,rowH=32,padL=200,H=D.cats.length*rowH+30;
    const g=s("svg",{viewBox:`0 0 ${W} ${H}`,role:"img","aria-label":"Quality by category"});
    D.cats.forEach((c,i)=>{
      const mine=rows.filter(r=>r.category===c);
      const tot=mine.reduce((a,r)=>a+ +r.sites,0)||1, y=i*rowH+6;
      const lab=s("text",{x:0,y:y+15,class:"axis"}); lab.textContent=D.catLabel[c]; g.append(lab);
      let x=padL;
      bins.forEach((b,j)=>{
        const n=+((mine.find(r=>r.bin===b)||{}).sites||0);
        const w=(W-padL)*n/tot;
        if(w>0.4){
          const r=s("rect",{x,y,width:Math.max(0.6,w-0.6),height:19,fill:col(c),rx:1.5,
            "fill-opacity":(0.28+0.72*(j/Math.max(1,bins.length-1))).toFixed(2)});
          r.append(s("title",{})); r.lastChild.textContent=`${D.catLabel[c]} · ${b}: ${fmt(n)} (${pct(n,tot)})`;
          g.append(r);
        }
        x+=w;
      });
    });
    let lx=padL;
    bins.forEach((b,j)=>{const t=s("text",{x:lx,y:H-4,class:"axis",
      "fill-opacity":(0.5+0.5*(j/Math.max(1,bins.length-1))).toFixed(2)});
      t.textContent=b; g.append(t); lx+=(W-padL)/bins.length;});
    const host=document.getElementById("qChart"); host.textContent=""; host.append(g);
  };
  sel.addEventListener("change",draw); draw();
  window.__redrawQuality = draw;
})();

/* ---------- explorer ---------- */
(function(){
  const S=D.sites, N=S.keys.length;
  const fc=document.getElementById("fCat");
  fc.append(el("option",{value:""},"any category"));
  D.cats.forEach((c,i)=>fc.append(el("option",{value:i},D.catLabel[c])));
  const q=document.getElementById("q"), fz=document.getElementById("fZyg"),
    fr=document.getElementById("fRbh"), fh=document.getElementById("fHom"),
    fd=document.getElementById("fDisc"), cnt=document.getElementById("count"),
    tb=document.getElementById("expTable");
  [fr,fh,fd].forEach(b=>b.addEventListener("click",()=>{
    b.setAttribute("aria-pressed", b.getAttribute("aria-pressed")==="true"?"false":"true"); run();}));
  [q,fc,fz].forEach(e=>e.addEventListener("input",run));

  function run(){
    const needle=q.value.trim(), c=fc.value===""?-1:+fc.value, z=fz.value;
    const rbh=fr.getAttribute("aria-pressed")==="true",
      hom=fh.getAttribute("aria-pressed")==="true",
      disc=fd.getAttribute("aria-pressed")==="true";
    const out=[]; let n=0;
    for(let i=0;i<N;i++){
      if(c>=0 && S.cat[i]!==c) continue;
      if(needle && S.keys[i].indexOf(needle)<0) continue;
      if(z==="hom" && S.vaz[i]!==1) continue;
      if(z==="het" && S.vaz[i]!==2) continue;
      if(rbh && !S.var[i]) continue;
      if(hom && !S.vah[i]) continue;
      if(disc && !(S.vcz[i] && S.vaz[i] && S.vcz[i]!==S.vaz[i])) continue;
      n++; if(out.length<200) out.push(i);
    }
    cnt.textContent = fmt(n)+" matching site"+(n===1?"":"s");
    tb.textContent="";
    tb.append(el("tr",{}, el("th",{},"Site"), el("th",{},"Category"), el("th",{class:"n"},"Span"),
      el("th",{class:"n"},"vg-call anch"), el("th",{class:"n"},"slots"),
      el("th",{class:"n"},"va snarl"), el("th",{class:"n"},"va RBH"), el("th",{class:"n"},"va homflank"),
      el("th",{},"zyg vc/va"), el("th",{class:"n"},"gqn"), el("th",{class:"n"},"rel")));
    const zl=["—","hom","het"];
    out.forEach(i=>{
      const c2=D.cats[S.cat[i]];
      tb.append(el("tr",{},
        el("td",{class:"mono"},S.keys[i]),
        el("td",{html:`<span class="sw" style="background:${col(c2)}"></span>${D.catLabel[c2]}`}),
        el("td",{class:"n"},fmt(S.span[i])),
        el("td",{class:"n"},S.vcn[i]), el("td",{class:"n"},S.vcs[i]),
        el("td",{class:"n"},S.vas[i]), el("td",{class:"n"},S.var[i]), el("td",{class:"n"},S.vah[i]),
        el("td",{class:"mono"},zl[S.vcz[i]]+" / "+zl[S.vaz[i]]),
        el("td",{class:"n"},S.gqn[i]<0?"—":S.gqn[i].toFixed(3)),
        el("td",{class:"n"},S.rel[i]<0?"—":S.rel[i].toFixed(2))));
    });
  }
  run();
})();

/* ---------- theme ---------- */
document.getElementById("themeBtn").addEventListener("click",()=>{
  const cur=document.documentElement.getAttribute("data-theme");
  const isDark = cur ? cur==="dark"
    : window.matchMedia("(prefers-color-scheme: dark)").matches;
  document.documentElement.setAttribute("data-theme", isDark?"light":"dark");
  location.reload();
});
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Render a self-contained interactive HTML phylogenetic tree viewer for My Data.

Compatible with Python 3.6+ (runs inside quay.io/biocontainers/matplotlib:3.1.2--2).
Produces a single HTML file with zero external network/CDN dependencies, safe JSON
data embedding, and pure DOM/SVG textContent rendering compatible with sandboxed CSP.
"""
import argparse
import html
import importlib.util
import json
import pathlib
import sys
from typing import Any, Dict, List, Optional

UTF8 = "utf-8"

HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__PAGE_TITLE__</title>
<style>
  :root {
    --bg: #f8fafc;
    --panel: #ffffff;
    --border: #e2e8f0;
    --ink: #0f172a;
    --muted: #475569;
    --accent: #0f766e;
    --warn-bg: #fffbeb;
    --warn-border: #f59e0b;
    --warn-ink: #92400e;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg);
    color: var(--ink);
  }
  .header {
    background: var(--panel);
    border-bottom: 1px solid var(--border);
    padding: 12px 18px;
    display: flex;
    flex-wrap: wrap;
    gap: 12px;
    align-items: center;
    justify-content: space-between;
  }
  .title-block h1 { margin: 0; font-size: 16px; font-weight: 600; }
  .stats { font-size: 12px; color: var(--muted); margin-top: 3px; }
  .controls {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
  }
  .controls label { font-size: 12px; color: var(--muted); display: flex; align-items: center; gap: 4px; }
  select, input[type="search"], button {
    font-size: 12px;
    padding: 5px 8px;
    border: 1px solid var(--border);
    border-radius: 6px;
    background: #fff;
    color: var(--ink);
  }
  button { cursor: pointer; }
  button:hover { background: #f1f5f9; }
  .banner {
    background: var(--warn-bg);
    border-bottom: 1px solid var(--warn-border);
    color: var(--warn-ink);
    padding: 8px 18px;
    font-size: 12px;
  }
  .workspace {
    display: grid;
    grid-template-columns: 1fr 290px;
    height: calc(100vh - 68px);
    min-height: 520px;
  }
  .canvas-wrap {
    position: relative;
    overflow: hidden;
    background: #fff;
    cursor: grab;
  }
  .canvas-wrap:active { cursor: grabbing; }
  svg { width: 100%; height: 100%; display: block; user-select: none; }
  .sidebar {
    background: var(--panel);
    border-left: 1px solid var(--border);
    padding: 14px;
    overflow-y: auto;
    font-size: 12px;
  }
  .sidebar h2 { font-size: 13px; margin: 0 0 8px 0; border-bottom: 1px solid var(--border); padding-bottom: 6px; }
  .legend-item { display: flex; align-items: center; gap: 7px; margin: 4px 0; }
  .swatch { width: 10px; height: 10px; border-radius: 50%; flex: 0 0 auto; border: 1px solid rgba(15,23,42,0.25); }
  .detail-grid { display: grid; grid-template-columns: 112px 1fr; gap: 4px 8px; margin-top: 8px; }
  .detail-key { color: var(--muted); }
  .detail-val { font-weight: 500; word-break: break-word; }
  @media (max-width: 820px) {
    .workspace { grid-template-columns: 1fr; height: auto; }
    .canvas-wrap { height: 520px; }
  }
</style>
</head>
<body>
  <header class="header">
    <div class="title-block">
      <h1 id="hdr-title"></h1>
      <div class="stats" id="hdr-stats"></div>
    </div>
    <div class="controls">
      <label>Layout
        <select id="sel-layout">
          <option value="rectangular">Rectangular</option>
          <option value="circular">Circular</option>
        </select>
      </label>
      <label>Color by
        <select id="sel-color">
          <option value="lineage">Lineage</option>
          <option value="drtype">Drug resistance</option>
          <option value="cluster_5snp">Cluster &lt;= 5 SNP</option>
          <option value="cluster_12snp">Cluster &lt;= 12 SNP</option>
        </select>
      </label>
      <input id="search-box" type="search" placeholder="Search isolate...">
      <button id="btn-zoom-in" type="button">+</button>
      <button id="btn-zoom-out" type="button">-</button>
      <button id="btn-reset" type="button">Reset</button>
    </div>
  </header>
  <div class="banner" id="warn-banner" hidden></div>
  <main class="workspace">
    <div class="canvas-wrap" id="canvas-wrap">
      <svg id="tree-svg" viewBox="0 0 1000 720" xmlns="http://www.w3.org/2000/svg"></svg>
    </div>
    <aside class="sidebar">
      <h2>Legend</h2>
      <div id="legend-box"></div>
      <h2 style="margin-top:16px;">Selected Isolate</h2>
      <div id="inspector-box">Click or hover a tip circle to inspect QC, lineage, DR status, cluster, and nearest SNP neighbor.</div>
    </aside>
  </main>
  <script type="application/json" id="tbphy-data">__PAYLOAD_JSON__</script>
  <script>
  (function () {
    "use strict";
    var SVG_NS = "http://www.w3.org/2000/svg";
    var data = JSON.parse(document.getElementById("tbphy-data").textContent);
    var PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#8B5CF6", "#0F766E", "#DC2626", "#2563EB"];
    var FIXED_COLORS = {
      "Susceptible": "#10B981",
      "HR-TB": "#F59E0B",
      "RR-TB": "#D97706",
      "MDR-TB": "#EF4444",
      "Pre-XDR-TB": "#991B1B",
      "XDR-TB": "#7C3AED",
      "Reference": "#111827",
      "singleton": "#94A3B8",
      "reference": "#111827",
      "Unknown": "#6B7280"
    };

    var state = {
      layout: data.default_layout || "rectangular",
      colorBy: "lineage",
      search: "",
      selected: null,
      vb: { x: 0, y: 0, w: 1000, h: 720 },
      baseVb: { x: 0, y: 0, w: 1000, h: 720 },
      drag: null
    };

    var svg = document.getElementById("tree-svg");
    var wrap = document.getElementById("canvas-wrap");
    var selLayout = document.getElementById("sel-layout");
    var selColor = document.getElementById("sel-color");
    var searchBox = document.getElementById("search-box");
    var legendBox = document.getElementById("legend-box");
    var inspectorBox = document.getElementById("inspector-box");

    selLayout.value = state.layout;
    document.getElementById("hdr-title").textContent = data.title;
    var cs = data.cluster_summary || {};
    var qc = data.qc_summary || {};
    var c5 = (cs.threshold_5snp && cs.threshold_5snp.n_clusters) || 0;
    var c12 = (cs.threshold_12snp && cs.threshold_12snp.n_clusters) || 0;
    var qcc = qc.counts || {};
    document.getElementById("hdr-stats").textContent =
      data.n_taxa + " taxa | SNP sites: " + (data.snp_sites || 0) +
      " | QC pass/warn/fail: " + (qcc.pass || 0) + "/" + (qcc.warn || 0) + "/" + (qcc.fail || 0) +
      " | Clusters <=5 SNP: " + c5 + ", <=12 SNP: " + c12;

    if (qc.depth_mask_unavailable_count && qc.depth_mask_unavailable_count > 0) {
      var banner = document.getElementById("warn-banner");
      banner.hidden = false;
      banner.textContent = "Warning: " + qc.depth_mask_unavailable_count +
        " sample(s) had variant-only VCFs without low-coverage BED or BAM depth masks; uncovered positions outside shared_mask.bed could not be masked as N.";
    }

    function clearEl(el) {
      while (el.firstChild) el.removeChild(el.firstChild);
    }

    function categoryOf(name) {
      var info = (data.samples && data.samples[name]) || {};
      if (state.colorBy === "drtype") return info.drtype || "Unknown";
      if (state.colorBy === "cluster_5snp") return info.cluster_5snp || "singleton";
      if (state.colorBy === "cluster_12snp") return info.cluster_12snp || "singleton";
      return info.main_lineage || "Unknown";
    }

    function buildColorMap() {
      var map = {};
      var idx = 0;
      data.nodes.forEach(function (node) {
        if (!node.leaf) return;
        var cat = categoryOf(node.name);
        if (!Object.prototype.hasOwnProperty.call(map, cat)) {
          if (Object.prototype.hasOwnProperty.call(FIXED_COLORS, cat)) {
            map[cat] = FIXED_COLORS[cat];
          } else {
            map[cat] = PALETTE[idx % PALETTE.length];
            idx += 1;
          }
        }
      });
      return map;
    }

    function renderLegend(colorMap) {
      clearEl(legendBox);
      Object.keys(colorMap).sort().forEach(function (label) {
        var row = document.createElement("div");
        row.className = "legend-item";
        var sw = document.createElement("span");
        sw.className = "swatch";
        sw.style.background = colorMap[label];
        var txt = document.createElement("span");
        txt.textContent = label;
        row.appendChild(sw);
        row.appendChild(txt);
        legendBox.appendChild(row);
      });
    }

    function showInspector(name) {
      state.selected = name;
      clearEl(inspectorBox);
      var info = (data.samples && data.samples[name]) || {};
      var title = document.createElement("div");
      title.style.fontWeight = "600";
      title.textContent = name;
      inspectorBox.appendChild(title);
      var grid = document.createElement("div");
      grid.className = "detail-grid";
      var rows = [
        ["Lineage", info.main_lineage || "-"],
        ["Sub-lineage", info.sub_lineage || "-"],
        ["Drug resistance", info.drtype || "-"],
        ["QC status", info.qc_status || "-"],
        ["Depth mask", info.depth_mask_source || "-"],
        ["Breadth >=10x", info.breadth_pct != null ? info.breadth_pct.toFixed(2) + "%" : "-"],
        ["Callable N%", info.missing_pct != null ? info.missing_pct.toFixed(2) + "%" : "-"],
        ["Cluster <=5 SNP", info.cluster_5snp || "-"],
        ["Cluster <=12 SNP", info.cluster_12snp || "-"],
        ["Nearest neighbor", info.nearest_neighbor ? (info.nearest_neighbor + " (" + info.nearest_snp_distance + " SNP)") : "-"]
      ];
      rows.forEach(function (pair) {
        var k = document.createElement("div");
        k.className = "detail-key";
        k.textContent = pair[0];
        var v = document.createElement("div");
        v.className = "detail-val";
        v.textContent = String(pair[1]);
        grid.appendChild(k);
        grid.appendChild(v);
      });
      inspectorBox.appendChild(grid);
    }

    function applyViewBox() {
      svg.setAttribute("viewBox", state.vb.x + " " + state.vb.y + " " + state.vb.w + " " + state.vb.h);
    }

    function renderTree(resetZoom) {
      clearEl(svg);
      var colorMap = buildColorMap();
      renderLegend(colorMap);
      var nodes = data.nodes;
      var nTaxa = Math.max(1, data.n_taxa);
      var maxDepth = Math.max(1e-6, data.max_depth || 1.0);
      var pathCmds = [];
      var tips = [];
      var childrenByParent = {};
      nodes.forEach(function (node) {
        if (node.parent >= 0) {
          if (!childrenByParent[node.parent]) childrenByParent[node.parent] = [];
          childrenByParent[node.parent].push(node);
        }
      });

      if (state.layout === "rectangular") {
        var w = 1000, rowH = Math.max(9, Math.min(20, 660 / nTaxa));
        var h = Math.max(660, nTaxa * rowH + 60);
        var padL = 40, padT = 30, treeW = 720;
        var sx = treeW / maxDepth;
        nodes.forEach(function (node) {
          node._px = padL + node.x * sx;
          node._py = padT + node.y * rowH;
        });
        nodes.forEach(function (node) {
          var ch = childrenByParent[node.id];
          if (ch && ch.length) {
            var ymin = ch[0]._py, ymax = ch[0]._py;
            ch.forEach(function (c) {
              if (c._py < ymin) ymin = c._py;
              if (c._py > ymax) ymax = c._py;
              pathCmds.push("M" + node._px.toFixed(1) + "," + c._py.toFixed(1) + "H" + c._px.toFixed(1));
            });
            pathCmds.push("M" + node._px.toFixed(1) + "," + ymin.toFixed(1) + "V" + ymax.toFixed(1));
          } else if (node.leaf) {
            tips.push(node);
          }
        });
        state.baseVb = { x: 0, y: 0, w: w, h: h };
      } else {
        var size = 900, cx = size / 2, cy = size / 2, maxR = 320;
        var sr = maxR / maxDepth;
        var twoPi = Math.PI * 2;
        nodes.forEach(function (node) {
          var theta = twoPi * (node.y / nTaxa);
          node._theta = theta;
          node._r = node.x * sr;
          node._px = cx + node._r * Math.cos(theta);
          node._py = cy + node._r * Math.sin(theta);
        });
        nodes.forEach(function (node) {
          var ch = childrenByParent[node.id];
          if (ch && ch.length) {
            var tMin = ch[0]._theta, tMax = ch[0]._theta;
            ch.forEach(function (c) {
              if (c._theta < tMin) tMin = c._theta;
              if (c._theta > tMax) tMax = c._theta;
              var rx0 = cx + node._r * Math.cos(c._theta), ry0 = cy + node._r * Math.sin(c._theta);
              pathCmds.push("M" + rx0.toFixed(1) + "," + ry0.toFixed(1) + "L" + c._px.toFixed(1) + "," + c._py.toFixed(1));
            });
            if (node._r > 0 && tMax > tMin) {
              var steps = Math.max(2, Math.min(36, Math.round((tMax - tMin) * 20)));
              var arc = "M" + (cx + node._r * Math.cos(tMin)).toFixed(1) + "," + (cy + node._r * Math.sin(tMin)).toFixed(1);
              for (var s = 1; s <= steps; s += 1) {
                var th = tMin + (tMax - tMin) * (s / steps);
                arc += "L" + (cx + node._r * Math.cos(th)).toFixed(1) + "," + (cy + node._r * Math.sin(th)).toFixed(1);
              }
              pathCmds.push(arc);
            }
          } else if (node.leaf) {
            tips.push(node);
          }
        });
        state.baseVb = { x: 0, y: 0, w: size, h: size };
      }

      if (resetZoom) {
        state.vb = { x: state.baseVb.x, y: state.baseVb.y, w: state.baseVb.w, h: state.baseVb.h };
      }
      applyViewBox();

      var treePath = document.createElementNS(SVG_NS, "path");
      treePath.setAttribute("d", pathCmds.join(" "));
      treePath.setAttribute("fill", "none");
      treePath.setAttribute("stroke", "#334155");
      treePath.setAttribute("stroke-width", nTaxa > 300 ? "0.7" : "1.1");
      svg.appendChild(treePath);

      var q = state.search.trim().toLowerCase();
      var showText = state.layout === "rectangular" ? nTaxa <= 250 : nTaxa <= 150;
      tips.forEach(function (node) {
        var matched = q && node.name.toLowerCase().indexOf(q) !== -1;
        var color = colorMap[categoryOf(node.name)] || "#6B7280";
        var dot = document.createElementNS(SVG_NS, "circle");
        dot.setAttribute("cx", node._px.toFixed(1));
        dot.setAttribute("cy", node._py.toFixed(1));
        dot.setAttribute("r", matched ? "5.5" : (nTaxa > 300 ? "2.4" : "3.6"));
        dot.setAttribute("fill", color);
        dot.setAttribute("stroke", matched ? "#0f172a" : "#ffffff");
        dot.setAttribute("stroke-width", matched ? "1.6" : "0.7");
        dot.style.cursor = "pointer";
        dot.addEventListener("click", function () { showInspector(node.name); });
        dot.addEventListener("mouseenter", function () { if (!state.selected) showInspector(node.name); });
        svg.appendChild(dot);

        if (showText || matched) {
          var lbl = document.createElementNS(SVG_NS, "text");
          lbl.textContent = node.name;
          lbl.setAttribute("font-size", nTaxa > 120 ? "7" : "9.5");
          lbl.setAttribute("fill", matched ? "#0f172a" : "#1e293b");
          lbl.setAttribute("font-weight", matched ? "700" : "400");
          if (state.layout === "rectangular") {
            lbl.setAttribute("x", (node._px + 7).toFixed(1));
            lbl.setAttribute("y", (node._py + 3).toFixed(1));
          } else {
            var deg = node._theta * 180 / Math.PI;
            var flip = deg > 90 && deg < 270;
            var rPad = node._r + 7;
            var tx = 450 + rPad * Math.cos(node._theta);
            var ty = 450 + rPad * Math.sin(node._theta);
            lbl.setAttribute("x", tx.toFixed(1));
            lbl.setAttribute("y", ty.toFixed(1));
            lbl.setAttribute("text-anchor", flip ? "end" : "start");
            lbl.setAttribute("dominant-baseline", "central");
            lbl.setAttribute("transform", "rotate(" + (flip ? deg + 180 : deg).toFixed(1) + " " + tx.toFixed(1) + " " + ty.toFixed(1) + ")");
          }
          lbl.style.cursor = "pointer";
          lbl.addEventListener("click", function () { showInspector(node.name); });
          svg.appendChild(lbl);
        }
      });
    }

    function zoomBy(factor) {
      var nw = state.vb.w * factor, nh = state.vb.h * factor;
      state.vb.x += (state.vb.w - nw) / 2;
      state.vb.y += (state.vb.h - nh) / 2;
      state.vb.w = nw;
      state.vb.h = nh;
      applyViewBox();
    }

    selLayout.addEventListener("change", function () { state.layout = selLayout.value; renderTree(true); });
    selColor.addEventListener("change", function () { state.colorBy = selColor.value; renderTree(false); });
    searchBox.addEventListener("input", function () { state.search = searchBox.value; renderTree(false); });
    document.getElementById("btn-zoom-in").addEventListener("click", function () { zoomBy(0.75); });
    document.getElementById("btn-zoom-out").addEventListener("click", function () { zoomBy(1.33); });
    document.getElementById("btn-reset").addEventListener("click", function () { renderTree(true); });
    wrap.addEventListener("wheel", function (ev) {
      ev.preventDefault();
      zoomBy(ev.deltaY < 0 ? 0.85 : 1.18);
    }, { passive: false });
    wrap.addEventListener("mousedown", function (ev) {
      state.drag = { x: ev.clientX, y: ev.clientY, vx: state.vb.x, vy: state.vb.y };
    });
    window.addEventListener("mousemove", function (ev) {
      if (!state.drag) return;
      var rect = wrap.getBoundingClientRect();
      var dx = (ev.clientX - state.drag.x) * (state.vb.w / Math.max(1, rect.width));
      var dy = (ev.clientY - state.drag.y) * (state.vb.h / Math.max(1, rect.height));
      state.vb.x = state.drag.vx - dx;
      state.vb.y = state.drag.vy - dy;
      applyViewBox();
    });
    window.addEventListener("mouseup", function () { state.drag = null; });

    renderTree(true);
  })();
  </script>
</body>
</html>
"""


def _load_render_helper(helper_path: pathlib.Path):
    spec = importlib.util.spec_from_file_location("iqtree_render_helper", str(helper_path))
    if spec is None or spec.loader is None:
        raise ValueError("Unable to load tree layout helper from '{}'".format(helper_path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _serialize_tree_nodes(preorder: List[Any]) -> List[Dict[str, Any]]:
    index_by_id = {id(node): idx for idx, node in enumerate(preorder)}
    parent_by_id: Dict[int, int] = {}
    for node in preorder:
        parent_idx = index_by_id[id(node)]
        for child in node.children:
            parent_by_id[id(child)] = parent_idx
    serialized: List[Dict[str, Any]] = []
    for node in preorder:
        idx = index_by_id[id(node)]
        serialized.append(
            {
                "id": idx,
                "parent": parent_by_id.get(id(node), -1),
                "name": node.name,
                "x": round(float(node.x), 8),
                "y": round(float(node.y), 4),
                "leaf": bool(node.is_leaf),
            }
        )
    return serialized


def render_tree_html(
    *,
    treefile: pathlib.Path,
    annotations_path: pathlib.Path,
    out_html: pathlib.Path,
    title: str,
    snp_sites: Optional[int],
    render_helper: pathlib.Path,
) -> pathlib.Path:
    helper = _load_render_helper(render_helper)
    root = helper.parse_newick(treefile.read_text(encoding=UTF8))
    meta = helper.compute_layout(root)
    ann_doc = json.loads(annotations_path.read_text(encoding=UTF8))

    payload = {
        "title": title or treefile.stem,
        "n_taxa": meta["n_taxa"],
        "max_depth": meta["max_depth"],
        "default_layout": meta["layout"],
        "snp_sites": snp_sites,
        "nodes": _serialize_tree_nodes(meta["preorder"]),
        "samples": ann_doc.get("samples") or {},
        "qc_summary": ann_doc.get("qc_summary") or {},
        "cluster_summary": ann_doc.get("cluster_summary") or {},
    }
    safe_json = json.dumps(payload, separators=(",", ":"), sort_keys=True).replace("</", "<\\/")
    page_title = html.escape(title or treefile.stem, quote=True)
    rendered = HTML_TEMPLATE.replace("__PAGE_TITLE__", page_title).replace("__PAYLOAD_JSON__", safe_json)

    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(rendered, encoding=UTF8)
    return out_html


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Generate self-contained interactive HTML tree viewer.")
    parser.add_argument("--treefile", required=True)
    parser.add_argument("--annotations", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--title", default="")
    parser.add_argument("--snp-sites", type=int, default=None)
    parser.add_argument(
        "--render-helper",
        default=str(pathlib.Path(__file__).resolve().parents[2] / "iqtree_phylogeny" / "bin" / "render_tree.py"),
    )
    args = parser.parse_args(argv)

    render_tree_html(
        treefile=pathlib.Path(args.treefile),
        annotations_path=pathlib.Path(args.annotations),
        out_html=pathlib.Path(args.output),
        title=args.title,
        snp_sites=args.snp_sites,
        render_helper=pathlib.Path(args.render_helper),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

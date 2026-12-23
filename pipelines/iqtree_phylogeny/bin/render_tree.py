#!/usr/bin/env python3
"""Render a Newick phylogenetic tree to SVG, PDF, and PNG with adaptive layout.

Compatible with Python 3.6+ and quay.io/biocontainers/matplotlib:3.1.2--2.
Uses an iterative stack-based Newick parser and iterative tree traversals so
deeply nested 1,000+ isolate outbreak trees never hit Python's recursion limit.

Layout rules:
  - n_taxa <= 60: rectangular phylogram with tip labels and bootstrap values.
  - 60 < n_taxa <= 300: circular (polar) phylogram with rotated tip labels.
  - n_taxa > 300: circular (polar) phylogram with tip labels suppressed to
    keep large trees legible and fast (inspect full labels in .treefile/.nwk).
"""
import argparse
import json
import math
import pathlib
import sys

RECTANGULAR_MAX_TAXA = 60
CIRCULAR_LABEL_MAX_TAXA = 300
MIN_BRANCH_FOR_SCALE = 1e-9
UTF8 = "utf-8"
BRANCH_COLOR = "#1f2937"
LABEL_COLOR = "#111827"
SUPPORT_COLOR = "#0f766e"
ARC_SEGMENTS_MAX = 48


LINEAGE_PALETTE = {
    "lineage1": "#E69F00",
    "lineage2": "#0072B2",
    "lineage3": "#009E73",
    "lineage4": "#D55E00",
    "lineage5": "#CC79A7",
    "lineage6": "#56B4E9",
    "lineage7": "#F0E442",
    "lineage8": "#8B5CF6",
    "lineage9": "#0F766E",
    "Reference": LABEL_COLOR,
}
DR_MARKERS = {
    "Susceptible": ("#10B981", "o"),
    "HR-TB": ("#F59E0B", "s"),
    "RR-TB": ("#F59E0B", "D"),
    "MDR-TB": ("#EF4444", "^"),
    "Pre-XDR-TB": ("#991B1B", "v"),
    "XDR-TB": ("#7C3AED", "P"),
    "Reference": (LABEL_COLOR, "*"),
}
DEFAULT_LINEAGE_COLOR = "#6B7280"
UNKNOWN_LABEL = "Unknown"
FALLBACK_CYCLE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")


def _load_annotations(path_str):
    if not path_str:
        return {}
    path = pathlib.Path(path_str)
    if not path.is_file():
        return {}
    payload = json.loads(path.read_text(encoding=UTF8))
    samples = payload.get("samples") if isinstance(payload, dict) else None
    return samples if isinstance(samples, dict) else {}


def _lineage_color(lineage, unknown_cache):
    key = (lineage or "").strip() or UNKNOWN_LABEL
    if key in LINEAGE_PALETTE:
        return LINEAGE_PALETTE[key]
    low = key.lower()
    for base, color in LINEAGE_PALETTE.items():
        if low.startswith(base.lower()):
            return color
    if key not in unknown_cache:
        unknown_cache[key] = FALLBACK_CYCLE[len(unknown_cache) % len(FALLBACK_CYCLE)]
    return unknown_cache[key]


def _draw_tip_annotations(ax, tip_coords, annotations):
    if not annotations or not tip_coords:
        return
    unknown_cache = {}
    legend_entries = {}
    dr_legend_entries = {}
    for name, tx, ty in tip_coords:
        info = annotations.get(name) or {}
        lin = (info.get("main_lineage") or UNKNOWN_LABEL).strip() or UNKNOWN_LABEL
        dr = (info.get("drtype") or UNKNOWN_LABEL).strip() or UNKNOWN_LABEL
        lin_color = _lineage_color(lin, unknown_cache)
        dr_edge, marker = DR_MARKERS.get(dr, (lin_color, "o"))
        legend_entries[lin] = lin_color
        if dr in DR_MARKERS or dr != UNKNOWN_LABEL:
            dr_legend_entries[dr] = (dr_edge, marker)
        if hasattr(ax, "scatter"):
            ax.scatter(
                [tx],
                [ty],
                s=22.0,
                c=[lin_color],
                edgecolors=[dr_edge],
                linewidths=0.9,
                marker=marker,
                zorder=4,
            )
        else:
            ax.plot([tx], [ty], marker="o", linestyle="None", color=lin_color, markersize=4.5)

    if (legend_entries or dr_legend_entries) and hasattr(ax, "plot") and hasattr(ax, "legend"):
        handles = []
        for label in sorted(legend_entries.keys()):
            color = legend_entries[label]
            line_obj = ax.plot([], [], marker="o", linestyle="None", color=color, markersize=6, label=label)
            if line_obj:
                handles.append(line_obj[0])
        for dr_label in sorted(dr_legend_entries.keys()):
            dr_edge, marker = dr_legend_entries[dr_label]
            line_obj = ax.plot(
                [],
                [],
                marker=marker,
                linestyle="None",
                markerfacecolor="white",
                markeredgecolor=dr_edge,
                color=dr_edge,
                markersize=6,
                label="DR: {}".format(dr_label),
            )
            if line_obj:
                handles.append(line_obj[0])
        if handles:
            ax.legend(handles=handles, title="Lineage & DR", loc="upper right", frameon=True, fontsize=7.0, title_fontsize=7.5)


class TreeNode(object):
    """Lightweight Newick tree node."""

    __slots__ = ("name", "length", "children", "x", "y")

    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.x = 0.0
        self.y = 0.0

    @property
    def is_leaf(self):
        return not self.children


def _parse_label_and_length(raw_token):
    token = raw_token.strip()
    if not token:
        return "", 0.0
    if token.startswith("'"):
        end_quote = token.find("'", 1)
        if end_quote != -1:
            name = token[1:end_quote]
            rest = token[end_quote + 1 :].strip()
            length_str = rest[1:].strip() if rest.startswith(":") else ""
            return name, _parse_length(length_str)
    if ":" in token:
        name, length_str = token.rsplit(":", 1)
        return name.strip().strip("'\""), _parse_length(length_str)
    return token.strip("'\""), 0.0


def _parse_length(raw_length):
    cleaned = raw_length.strip()
    if not cleaned:
        return 0.0
    value = float(cleaned)
    if math.isnan(value) or math.isinf(value):
        return 0.0
    return max(0.0, value)


def _strip_newick_comments(text):
    out = []
    depth = 0
    in_quote = False
    for ch in text:
        if ch == "'" and depth == 0:
            in_quote = not in_quote
            out.append(ch)
        elif not in_quote and ch == "[":
            depth += 1
        elif not in_quote and ch == "]":
            if depth == 0:
                raise ValueError("Unmatched ']' in Newick string")
            depth -= 1
        elif depth == 0:
            out.append(ch)
    if depth != 0:
        raise ValueError("Unterminated '[' comment in Newick string")
    return "".join(out)


def parse_newick(text):
    """Parse a single Newick tree iteratively (handles arbitrary depth)."""
    cleaned = _strip_newick_comments(text).strip()
    if not cleaned:
        raise ValueError("Newick tree file is empty")
    if cleaned.endswith(";"):
        cleaned = cleaned[:-1].strip()
    if not cleaned:
        raise ValueError("Newick tree has no nodes")

    root = TreeNode()
    current = root
    stack = []
    buf = []
    in_quote = False
    i = 0
    n = len(cleaned)

    def flush_token(node):
        if not buf:
            return
        raw = "".join(buf).strip()
        del buf[:]
        if raw:
            node.name, node.length = _parse_label_and_length(raw)

    while i < n:
        ch = cleaned[i]
        if ch == "'":
            in_quote = not in_quote
            buf.append(ch)
        elif in_quote:
            buf.append(ch)
        elif ch == "(":
            child = TreeNode()
            current.children.append(child)
            stack.append(current)
            current = child
        elif ch == ",":
            flush_token(current)
            if not stack:
                raise ValueError("Unexpected ',' outside parentheses in Newick string")
            sibling = TreeNode()
            stack[-1].children.append(sibling)
            current = sibling
        elif ch == ")":
            flush_token(current)
            if not stack:
                raise ValueError("Unmatched ')' in Newick string")
            current = stack.pop()
        elif ch == ";":
            break
        elif ch not in "\r\n":
            buf.append(ch)
        i += 1

    if in_quote:
        raise ValueError("Unterminated single quote in Newick string")
    if stack:
        raise ValueError("Unclosed '(' in Newick string")
    flush_token(current)
    return root


def _traversal_orders(root):
    """Return (preorder, postorder) node lists using an explicit stack."""
    preorder = []
    postorder = []
    stack = [(root, False)]
    while stack:
        node, visited = stack.pop()
        if visited:
            postorder.append(node)
        else:
            preorder.append(node)
            stack.append((node, True))
            for child in reversed(node.children):
                stack.append((child, False))
    return preorder, postorder


def compute_layout(root):
    """Assign (x=depth, y=leaf_index) coordinates; return layout metadata."""
    preorder, postorder = _traversal_orders(root)

    # Ladderize iteratively so smaller clades sit consistently at the top.
    leaf_counts = {}
    for node in postorder:
        if node.is_leaf:
            leaf_counts[id(node)] = 1
        else:
            node.children.sort(key=lambda child: (leaf_counts[id(child)], child.name))
            leaf_counts[id(node)] = sum(leaf_counts[id(child)] for child in node.children)

    preorder, postorder = _traversal_orders(root)
    has_lengths = any(node.length > MIN_BRANCH_FOR_SCALE for node in preorder if node is not root)

    root.x = 0.0
    max_x = 0.0
    for node in preorder:
        for child in node.children:
            step = child.length if has_lengths else 1.0
            child.x = node.x + step
            if child.x > max_x:
                max_x = child.x

    leaf_idx = 0
    for node in postorder:
        if node.is_leaf:
            node.y = float(leaf_idx)
            leaf_idx += 1
        else:
            ys = [child.y for child in node.children]
            node.y = 0.5 * (min(ys) + max(ys))

    n_taxa = leaf_idx
    if n_taxa <= 0:
        raise ValueError("Parsed Newick tree contains zero leaves")
    if n_taxa <= RECTANGULAR_MAX_TAXA:
        layout_name = "rectangular"
        show_labels = True
    elif n_taxa <= CIRCULAR_LABEL_MAX_TAXA:
        layout_name = "circular"
        show_labels = True
    else:
        layout_name = "circular"
        show_labels = False

    return {
        "n_taxa": n_taxa,
        "max_depth": max_x if max_x > MIN_BRANCH_FOR_SCALE else 1.0,
        "has_branch_lengths": has_lengths,
        "layout": layout_name,
        "show_tip_labels": show_labels,
        "preorder": preorder,
    }


def _nice_scale_length(max_depth):
    if max_depth <= MIN_BRANCH_FOR_SCALE:
        return 0.1
    target = max_depth * 0.2
    exponent = math.floor(math.log10(target))
    base = 10.0 ** exponent
    for mult in (1.0, 2.0, 5.0, 10.0):
        candidate = mult * base
        if candidate >= target:
            return candidate
    return base


def _format_support(label):
    if not label:
        return ""
    cleaned = label.strip()
    first = cleaned.split("/", 1)[0]
    try:
        val = float(first)
    except ValueError:
        return ""
    if 0.0 <= val <= 100.0:
        return "{:.0f}".format(val)
    return ""


def _build_rectangular_segments(preorder):
    segments = []
    for node in preorder:
        if node.is_leaf:
            continue
        ys = [child.y for child in node.children]
        segments.append([(node.x, min(ys)), (node.x, max(ys))])
        for child in node.children:
            segments.append([(node.x, child.y), (child.x, child.y)])
    return segments


def _build_circular_segments(preorder, n_taxa):
    segments = []
    two_pi = 2.0 * math.pi
    for node in preorder:
        if node.is_leaf:
            continue
        angles = [two_pi * (child.y / n_taxa) for child in node.children]
        a_min = min(angles)
        a_max = max(angles)
        if node.x > 0.0 and a_max > a_min:
            steps = max(2, min(ARC_SEGMENTS_MAX, int((a_max - a_min) * 24.0) + 2))
            arc = []
            for idx in range(steps + 1):
                theta = a_min + (a_max - a_min) * (idx / float(steps))
                arc.append((node.x * math.cos(theta), node.x * math.sin(theta)))
            segments.append(arc)
        for child, theta in zip(node.children, angles):
            segments.append([
                (node.x * math.cos(theta), node.x * math.sin(theta)),
                (child.x * math.cos(theta), child.x * math.sin(theta)),
            ])
    return segments


def _draw_rectangular(plt, line_collection_cls, meta, title, annotations=None):
    n_taxa = meta["n_taxa"]
    max_depth = meta["max_depth"]
    fig_height = max(5.0, min(40.0, n_taxa * 0.24 + 1.8))
    fig, ax = plt.subplots(figsize=(11.0, fig_height))
    segments = _build_rectangular_segments(meta["preorder"])
    ax.add_collection(line_collection_cls(segments, colors=BRANCH_COLOR, linewidths=1.0))

    label_pad = max_depth * 0.025 if annotations else max_depth * 0.015
    support_pad = max_depth * 0.008
    font_size = 8.5 if n_taxa <= 35 else 7.0
    tip_coords = []
    for node in meta["preorder"]:
        if node.is_leaf:
            tip_coords.append((node.name, node.x, node.y))
            ax.text(
                node.x + label_pad,
                node.y,
                node.name,
                va="center",
                ha="left",
                fontsize=font_size,
                color=LABEL_COLOR,
            )
        else:
            support = _format_support(node.name)
            if support:
                ax.text(
                    node.x + support_pad,
                    node.y + 0.18,
                    support,
                    va="bottom",
                    ha="left",
                    fontsize=max(5.5, font_size - 2.0),
                    color=SUPPORT_COLOR,
                )

    if annotations:
        _draw_tip_annotations(ax, tip_coords, annotations)

    if meta["has_branch_lengths"]:
        bar = _nice_scale_length(max_depth)
        y_bar = -0.9
        ax.plot([0.0, bar], [y_bar, y_bar], color=BRANCH_COLOR, linewidth=1.4)
        ax.text(
            bar * 0.5,
            y_bar - 0.35,
            "{:g} subst/site".format(bar),
            ha="center",
            va="top",
            fontsize=8.0,
            color=LABEL_COLOR,
        )

    ax.set_xlim(-max_depth * 0.03, max_depth * 1.38)
    ax.set_ylim(-1.6, n_taxa - 0.2)
    ax.axis("off")
    ax.set_title(title, fontsize=11.0, loc="left", pad=10.0)
    fig.tight_layout()
    return fig


def _draw_circular(plt, line_collection_cls, meta, title, annotations=None):
    n_taxa = meta["n_taxa"]
    max_depth = meta["max_depth"]
    show_labels = meta["show_tip_labels"]
    side = min(18.0, max(9.5, 7.5 + n_taxa / 250.0))
    fig, ax = plt.subplots(figsize=(side, side))
    segments = _build_circular_segments(meta["preorder"], n_taxa)
    lw = 0.7 if n_taxa <= 300 else (0.45 if n_taxa <= 1000 else 0.3)
    ax.add_collection(line_collection_cls(segments, colors=BRANCH_COLOR, linewidths=lw))

    two_pi = 2.0 * math.pi
    tip_coords = []
    if annotations:
        for node in meta["preorder"]:
            if node.is_leaf:
                theta = two_pi * (node.y / n_taxa)
                tip_coords.append((node.name, node.x * math.cos(theta), node.x * math.sin(theta)))
        _draw_tip_annotations(ax, tip_coords, annotations)

    if show_labels:
        radius_pad = max_depth * 1.035 if annotations else max_depth * 1.02
        font_size = max(3.5, min(6.5, 750.0 / float(n_taxa)))
        for node in meta["preorder"]:
            if not node.is_leaf:
                continue
            theta = two_pi * (node.y / n_taxa)
            deg = math.degrees(theta)
            if 90.0 < deg < 270.0:
                deg += 180.0
                ha = "right"
            else:
                ha = "left"
            ax.text(
                radius_pad * math.cos(theta),
                radius_pad * math.sin(theta),
                node.name,
                rotation=deg,
                rotation_mode="anchor",
                va="center",
                ha=ha,
                fontsize=font_size,
                color=LABEL_COLOR,
            )
        limit = max_depth * 1.28
    else:
        limit = max_depth * 1.08

    if meta["has_branch_lengths"]:
        bar = _nice_scale_length(max_depth)
        x0 = -limit * 0.92
        y0 = -limit * 0.94
        ax.plot([x0, x0 + bar], [y0, y0], color=BRANCH_COLOR, linewidth=1.2)
        ax.text(
            x0 + bar * 0.5,
            y0 - limit * 0.025,
            "{:g} subst/site".format(bar),
            ha="center",
            va="top",
            fontsize=8.0,
            color=LABEL_COLOR,
        )

    subtitle = ""
    if not show_labels:
        subtitle = " (tip labels hidden for >{} taxa; open .treefile/.nwk in iTOL/FigTree)".format(
            CIRCULAR_LABEL_MAX_TAXA
        )
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.set_title(title + subtitle, fontsize=10.5, pad=10.0)
    fig.tight_layout()
    return fig


def render_tree_files(treefile, out_prefix, title_prefix="", out_meta=None, annotations=None):
    text = pathlib.Path(treefile).read_text(encoding=UTF8)
    root = parse_newick(text)
    meta = compute_layout(root)

    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.collections import LineCollection

    base_title = title_prefix.strip() if title_prefix else pathlib.Path(treefile).stem
    title = "{} — {} isolates ({})".format(base_title, meta["n_taxa"], meta["layout"])

    if meta["layout"] == "rectangular":
        fig = _draw_rectangular(plt, LineCollection, meta, title, annotations=annotations)
    else:
        fig = _draw_circular(plt, LineCollection, meta, title, annotations=annotations)

    prefix_path = pathlib.Path(out_prefix)
    prefix_path.parent.mkdir(parents=True, exist_ok=True)
    written = {}
    for ext, dpi in (("svg", 150), ("pdf", 150), ("png", 200)):
        target = "{}.{}".format(out_prefix, ext)
        fig.savefig(target, format=ext, dpi=dpi, bbox_inches="tight")
        written[ext] = pathlib.Path(target).name
    plt.close(fig)

    summary = {
        "n_taxa": meta["n_taxa"],
        "layout": meta["layout"],
        "show_tip_labels": meta["show_tip_labels"],
        "has_branch_lengths": meta["has_branch_lengths"],
        "max_depth": meta["max_depth"],
        "annotated": bool(annotations),
        "files": written,
    }
    if out_meta:
        meta_path = pathlib.Path(out_meta)
        meta_path.parent.mkdir(parents=True, exist_ok=True)
        meta_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding=UTF8)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description="Render Newick tree to SVG, PDF, and PNG.")
    parser.add_argument("--treefile", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--title", default="")
    parser.add_argument("--out-meta", default="")
    parser.add_argument("--annotations", default="")
    args = parser.parse_args(argv)
    try:
        annotations = _load_annotations(args.annotations)
        render_tree_files(
            args.treefile,
            args.out_prefix,
            title_prefix=args.title,
            out_meta=args.out_meta or None,
            annotations=annotations or None,
        )
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

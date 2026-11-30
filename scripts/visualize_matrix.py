#!/usr/bin/env python3
# Copyright 2026 The Authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Pairwise Percent Identity Matrix (PIM) heatmap and Newick dendrogram generator.

Parses Newick phylogenetic guide trees and Clustal Omega PIM files, computes
hierarchical cladogram SVG coordinates, and provides DESIGN.md-compliant
HTML5/SVG components for interactive pairwise similarity exploration.
"""

from __future__ import annotations

import argparse
import html
import json
import logging
import os
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional, Tuple

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("visualize_matrix")

SEMANTIC_SERIES_PALETTE = (
    "#059669",  # Functional Emerald
    "#0D9488",  # Vibrant Teal
    "#4F46E5",  # Vivid Indigo
    "#D97706",  # Energetic Amber
    "#E11D48",  # Deep Rose
)


def parse_pim_file(pim_path: Optional[Path]) -> Optional[Dict[str, Any]]:
    """Parse a Percent Identity Matrix from JSON or Clustal Omega text format."""
    if pim_path is None or not pim_path.is_file():
        return None
    raw = pim_path.read_text(encoding="utf-8").strip()
    if not raw:
        return None

    if raw.startswith("{"):
        try:
            data = json.loads(raw)
            if "matrix" in data and "sequence_ids" in data:
                return data
        except json.JSONDecodeError:
            pass

    # Parse Clustal text PIM format:
    # 1: sp|P69905|HBA_HUMAN 100.00 43.66 ...
    seq_ids: List[str] = []
    matrix: List[List[float]] = []
    for line in raw.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        cleaned = re.sub(r"^\d+\s*:\s*", "", s)
        tokens = cleaned.split()
        if len(tokens) < 2:
            continue
        seq_id = tokens[0]
        row_vals: List[float] = []
        for tok in tokens[1:]:
            try:
                row_vals.append(round(float(tok), 2))
            except ValueError:
                continue
        if row_vals:
            seq_ids.append(seq_id)
            matrix.append(row_vals)

    if seq_ids and matrix:
        return {
            "description": "Parsed Clustal Omega Percent Identity Matrix",
            "sequence_ids": seq_ids,
            "matrix": matrix,
            "raw_pim_text": raw,
        }
    return None


def parse_newick(newick_str: str) -> Dict[str, Any]:
    """Parse a Newick tree string into a nested dictionary hierarchy.

    Returns a dictionary node:
        {"name": str, "length": float, "children": List[node]}
    """
    cleaned = "".join(newick_str.strip().split())
    if cleaned.endswith(";"):
        cleaned = cleaned[:-1]
    if not cleaned:
        return {"name": "root", "length": 0.0, "children": []}

    pos = 0
    n = len(cleaned)

    def _parse_subtree() -> Dict[str, Any]:
        nonlocal pos
        children: List[Dict[str, Any]] = []
        if pos < n and cleaned[pos] == "(":
            pos += 1  # consume '('
            while True:
                children.append(_parse_subtree())
                if pos < n and cleaned[pos] == ",":
                    pos += 1
                elif pos < n and cleaned[pos] == ")":
                    pos += 1
                    break
                else:
                    break

        label_chars: List[str] = []
        while pos < n and cleaned[pos] not in (",", ")", ":", ";"):
            label_chars.append(cleaned[pos])
            pos += 1
        name = "".join(label_chars).strip()

        branch_len = 0.0
        if pos < n and cleaned[pos] == ":":
            pos += 1
            len_chars: List[str] = []
            while pos < n and cleaned[pos] not in (",", ")", ";"):
                len_chars.append(cleaned[pos])
                pos += 1
            try:
                branch_len = max(0.0, float("".join(len_chars)))
            except ValueError:
                branch_len = 0.0

        return {
            "name": name,
            "length": round(branch_len, 5),
            "children": children,
        }

    tree = _parse_subtree()
    if not tree.get("name") and tree.get("children"):
        tree["name"] = "root"
    return tree


def compute_tree_layout(root: Dict[str, Any]) -> Dict[str, Any]:
    """Assign cumulative X distances and leaf Y indices to a parsed Newick tree."""
    leaves: List[str] = []
    leaf_counter = 0

    def _assign(node: Dict[str, Any], parent_dist: float, is_root: bool = False) -> Tuple[float, float]:
        nonlocal leaf_counter
        own_len = 0.0 if is_root else float(node.get("length", 0.0))
        effective_len = own_len if own_len > 0.0 else (0.0 if is_root else 0.05)
        cum_x = round(parent_dist + effective_len, 5)
        node["x_dist"] = cum_x

        children = node.get("children", [])
        if not children:
            y_pos = float(leaf_counter)
            leaf_counter += 1
            node["y_pos"] = y_pos
            node["is_leaf"] = True
            leaves.append(str(node.get("name", f"Leaf_{leaf_counter}")))
            return y_pos, cum_x

        child_ys: List[float] = []
        max_x = cum_x
        for child in children:
            cy, cx = _assign(child, cum_x, is_root=False)
            child_ys.append(cy)
            if cx > max_x:
                max_x = cx

        y_pos = sum(child_ys) / len(child_ys)
        node["y_pos"] = round(y_pos, 4)
        node["is_leaf"] = False
        return y_pos, max_x

    _, max_dist = _assign(root, 0.0, is_root=True)
    return {
        "root": root,
        "leaves": leaves,
        "num_leaves": max(1, leaf_counter),
        "max_distance": max(0.01, round(max_dist, 5)),
    }


def render_tree_svg(
    newick_str: str,
    width: int = 640,
    row_height: int = 56,
    node_colors: Optional[Dict[str, str]] = None,
) -> str:
    """Render a detailed, uncluttered SVG curved phylogram with scale bar and radial nodes."""
    parsed = parse_newick(newick_str)
    layout = compute_tree_layout(parsed)
    num_leaves = int(layout["num_leaves"])
    max_dist = float(layout["max_distance"])

    top_pad = 34
    bottom_pad = 50
    left_pad = 30
    right_label_pad = 248
    height = max(240, top_pad + bottom_pad + max(1, num_leaves - 1) * row_height + 20)
    plot_width = max(180, width - left_pad - right_label_pad)

    def _scale_x(dist: float) -> float:
        return round(left_pad + (dist / max_dist) * plot_width, 2)

    def _scale_y(y_idx: float) -> float:
        if num_leaves <= 1:
            return round(height / 2.0, 2)
        return round(top_pad + y_idx * row_height, 2)

    # Collect unique palette colors for radial sphere gradients
    palette_colors = set(SEMANTIC_SERIES_PALETTE)
    if node_colors:
        palette_colors.update(node_colors.values())

    defs_parts: List[str] = ["<defs>"]
    color_grad_id: Dict[str, str] = {}
    for idx_c, hex_c in enumerate(sorted(palette_colors)):
        gid = f"treeNodeGrad{idx_c}"
        color_grad_id[hex_c] = gid
        light_c = interpolate_hex_color(hex_c, "#FFFFFF", 0.42)
        dark_c = interpolate_hex_color(hex_c, "#0D0E11", 0.28)
        defs_parts.append(
            f'<radialGradient id="{gid}" cx="35%" cy="30%" r="70%">'
            f'<stop offset="0%" stop-color="{light_c}" />'
            f'<stop offset="55%" stop-color="{hex_c}" />'
            f'<stop offset="100%" stop-color="{dark_c}" />'
            f"</radialGradient>"
        )
    defs_parts.append("</defs>")

    elements: List[str] = [
        f'<svg id="phylotree-svg" xmlns="http://www.w3.org/2000/svg" '
        f'viewBox="0 0 {width} {height}" width="100%" height="{height}" '
        f'class="phylotree-svg">',
        *defs_parts,
        '<g id="phylotree-world">',
    ]

    leaf_idx_counter = 0

    def _resolve_subtree_color(node: Dict[str, Any]) -> str:
        if node.get("is_leaf"):
            leaf_name = str(node.get("name", ""))
            if node_colors and leaf_name in node_colors:
                return node_colors[leaf_name]
            return "#0D9488"
        children = node.get("children", [])
        if children:
            return _resolve_subtree_color(children[0])
        return "#0D9488"

    def _draw_node(node: Dict[str, Any], depth: int = 0) -> None:
        nonlocal leaf_idx_counter
        nx = _scale_x(float(node["x_dist"]))
        ny = _scale_y(float(node["y_pos"]))
        children = node.get("children", [])

        for child in children:
            cx = _scale_x(float(child["x_dist"]))
            cy = _scale_y(float(child["y_pos"]))
            branch_hex = _resolve_subtree_color(child)
            span_x = cx - nx
            c1x = round(nx + span_x * 0.48, 2)
            c2x = round(nx + span_x * 0.52, 2)
            stroke_w = round(max(1.6, 2.6 - depth * 0.25), 2)

            elements.append(
                f'<path class="tree-branch-edge" data-branch-color="{branch_hex}" '
                f'd="M {nx} {ny} C {c1x} {ny}, {c2x} {cy}, {cx} {cy}" '
                f'fill="none" stroke="{branch_hex}" stroke-opacity="0.72" '
                f'stroke-width="{stroke_w}" stroke-linecap="round" />'
            )

            branch_len = float(child.get("length", 0.0))
            # Only stamp numeric branch length when horizontal span avoids crowding
            if branch_len > 0 and span_x >= 44.0:
                mid_x = round(nx + span_x * 0.56, 2)
                mid_y = round(cy - 9.5 if abs(cy - ny) < 8 else (ny + cy) * 0.5 - 6.0, 2)
                lbl_text = f"{branch_len:.3f}"
                pill_w = 38
                elements.append(
                    f'<g class="tree-branch-label-group">'
                    f'<rect x="{mid_x - pill_w / 2:.1f}" y="{mid_y - 9.5:.1f}" width="{pill_w}" height="14" rx="4" '
                    f'fill="var(--bg-surface, #FFFFFF)" fill-opacity="0.90" '
                    f'stroke="var(--border-color, #E7E5E4)" stroke-width="0.75" />'
                    f'<text class="tree-branch-label" x="{mid_x}" y="{mid_y + 0.5:.1f}" text-anchor="middle" '
                    f'font-size="9.5" fill="var(--text-secondary, #787774)" '
                    f'font-family="IBM Plex Mono, monospace">{lbl_text}</text>'
                    f"</g>"
                )
            _draw_node(child, depth + 1)

        if node.get("is_leaf"):
            leaf_name = str(node.get("name", "Leaf"))
            short_name = leaf_name.split("|")[-1]
            escaped_full = html.escape(leaf_name)
            escaped_short = html.escape(short_name)
            color = (
                node_colors[leaf_name]
                if (node_colors and leaf_name in node_colors)
                else SEMANTIC_SERIES_PALETTE[leaf_idx_counter % len(SEMANTIC_SERIES_PALETTE)]
            )
            grad_ref = f"url(#{color_grad_id.get(color, 'treeNodeGrad0')})"
            leaf_idx_counter += 1
            elements.append(
                f'<g class="tree-leaf-node" data-seq-id="{escaped_full}" '
                f'data-node-color="{color}" style="cursor:pointer;">'
                f'<circle cx="{nx}" cy="{ny}" r="9.5" fill="{color}" fill-opacity="0.14" />'
                f'<circle class="tree-leaf-circle" cx="{nx}" cy="{ny}" r="6.0" '
                f'fill="{grad_ref}" stroke="var(--bg-surface, #FFFFFF)" stroke-width="1.6" />'
                f'<text class="tree-leaf-text" x="{nx + 14}" y="{ny + 4}" font-size="11.5" font-weight="500" '
                f'font-family="IBM Plex Mono, monospace" fill="var(--text-primary, #1C1917)">{escaped_short}</text>'
                f"</g>"
            )
        else:
            elements.append(
                f'<g class="tree-internal-node-group">'
                f'<circle class="tree-internal-node" cx="{nx}" cy="{ny}" r="3.6" '
                f'fill="var(--bg-surface, #FFFFFF)" stroke="var(--text-secondary, #787774)" stroke-width="1.5" />'
                f"</g>"
            )

    _draw_node(layout["root"], 0)

    # Evolutionary distance scale bar
    nice_unit = 0.1 if max_dist >= 0.25 else (0.05 if max_dist >= 0.1 else 0.02)
    bar_w = max(28.0, round((nice_unit / max_dist) * plot_width, 2))
    sb_x = left_pad
    sb_y = height - 18
    elements.append(
        f'<g class="tree-scale-bar">'
        f'<line x1="{sb_x}" y1="{sb_y}" x2="{sb_x + bar_w:.1f}" y2="{sb_y}" '
        f'stroke="var(--text-secondary, #787774)" stroke-width="1.5" />'
        f'<line x1="{sb_x}" y1="{sb_y - 3.5}" x2="{sb_x}" y2="{sb_y + 3.5}" '
        f'stroke="var(--text-secondary, #787774)" stroke-width="1.5" />'
        f'<line x1="{sb_x + bar_w:.1f}" y1="{sb_y - 3.5}" x2="{sb_x + bar_w:.1f}" y2="{sb_y + 3.5}" '
        f'stroke="var(--text-secondary, #787774)" stroke-width="1.5" />'
        f'<text x="{sb_x + bar_w + 8:.1f}" y="{sb_y + 3.5}" font-size="10" '
        f'font-family="IBM Plex Mono, monospace" fill="var(--text-secondary, #787774)">'
        f"{nice_unit:.2f} subst./site</text>"
        f"</g>"
    )

    elements.append("</g></svg>")
    return "\n".join(elements)


def _hex_to_rgb(hex_code: str) -> Tuple[int, int, int]:
    h = hex_code.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def interpolate_hex_color(hex_a: str, hex_b: str, t: float) -> str:
    """Linearly interpolate between two 6-digit hex colors."""
    ratio = max(0.0, min(1.0, t))
    ra, ga, ba = _hex_to_rgb(hex_a)
    rb, gb, bb = _hex_to_rgb(hex_b)
    r = round(ra + (rb - ra) * ratio)
    g = round(ga + (gb - ga) * ratio)
    b = round(ba + (bb - ba) * ratio)
    return f"#{r:02X}{g:02X}{b:02X}"


def get_identity_cell_color(pct: float, theme: str = "light") -> str:
    """Return DESIGN.md heatmap hex color for a pairwise identity percentage (0..100%).

    Transitions smoothly from the active surface background tone (#FFFFFF in light mode,
    #16171D in dark mode) through Vibrant Teal (#0D9488) and Vivid Indigo (#4F46E5)
    to Deep Rose (#E11D48).
    """
    surface = "#16171D" if theme == "dark" else "#FFFFFF"
    t = max(0.0, min(100.0, pct)) / 100.0
    if t <= 1.0 / 3.0:
        return interpolate_hex_color(surface, "#0D9488", t * 3.0)
    if t <= 2.0 / 3.0:
        return interpolate_hex_color("#0D9488", "#4F46E5", (t - 1.0 / 3.0) * 3.0)
    return interpolate_hex_color("#4F46E5", "#E11D48", (t - 2.0 / 3.0) * 3.0)


def generate_matrix_and_tree_component_html(tree_svg: str) -> str:
    """Return single-level bento HTML5 markup for the PIM heatmap and phylogenetic cladogram."""
    return f"""
<div class="bento-grid-2col">
  <section id="pim-heatmap-section" class="bento-pane">
    <div class="pane-header">
      <div class="pane-heading-group">
        <h2 class="pane-title">Pairwise Identity Matrix</h2>
        <p class="pane-subtitle">Interactive vector homology heatmap with cursor-anchored zoom and adaptive cell telemetry</p>
      </div>
      <div class="toolbar-controls">
        <label class="control-label" for="pim-metric-select">Denominator
          <select id="pim-metric-select" class="control-input">
            <option value="global" selected>Global Identity (Matches / L)</option>
            <option value="coverage">Coverage Identity (Matches / Min Len)</option>
            <option value="overlap">Overlap Identity (Excl. Terminal Gaps)</option>
            <option value="external">Clustal Omega PIM</option>
          </select>
        </label>
        <div class="zoom-ctrl-group" role="group" aria-label="Matrix Zoom Controls">
          <button id="pim-zoom-out-btn" type="button" class="zoom-icon-btn" title="Zoom Out Matrix" aria-label="Zoom Out Matrix">-</button>
          <button id="pim-zoom-in-btn" type="button" class="zoom-icon-btn" title="Zoom In Matrix" aria-label="Zoom In Matrix">+</button>
          <button id="pim-zoom-fit-btn" type="button" class="zoom-icon-btn zoom-fit-btn" title="Reset Matrix View" aria-label="Reset Matrix View">Fit</button>
        </div>
        <button id="export-pim-csv-btn" type="button" class="action-btn action-btn-secondary">CSV</button>
        <button id="export-pim-json-btn" type="button" class="action-btn action-btn-secondary">JSON</button>
      </div>
    </div>

    <div class="pim-meta-bar">
      <div class="pim-stat-item">
        <span class="meta-label">Conservation Index</span>
        <strong id="pim-conservation-index-val" class="mono-inline">--</strong>
      </div>
      <div class="pim-stat-item">
        <span class="meta-label">Off-Diagonal Mean</span>
        <strong id="pim-active-mean-val" class="mono-inline">--</strong>
      </div>
      <div class="pim-gradient-legend" aria-label="Identity Color Scale">
        <span class="mono-inline">0%</span>
        <span id="pim-scale-bar" class="pim-scale-bar"></span>
        <span class="mono-inline">100%</span>
      </div>
    </div>

    <div id="pim-heatmap-container" class="viewport-stage viewport-stage-matrix">
      <svg id="pim-heatmap-svg" viewBox="0 0 640 360" preserveAspectRatio="xMidYMid meet"></svg>
      <div class="viewport-hud">
        <span>Scroll: Focal Zoom | Drag: Pan | Click Tile: Highlight</span>
        <span id="pim-zoom-hud" class="hud-pill">100% · Standard</span>
      </div>
    </div>
    <div id="pim-tooltip" class="pane-substrip">
      Hover or click any matrix tile to inspect pairwise residue matches, terminal gaps, and denominator-specific identity scores.
    </div>
  </section>

  <section id="phylotree-section" class="bento-pane">
    <div class="pane-header">
      <div class="pane-heading-group">
        <h2 class="pane-title">Phylogenetic Guide Tree</h2>
        <p class="pane-subtitle">Interactive Newick phylogram with clade illumination, cursor-anchored zoom, and adaptive labels</p>
      </div>
      <div class="toolbar-controls">
        <label class="control-label" for="tree-style-select">Branch Style
          <select id="tree-style-select" class="control-input">
            <option value="curved" selected>Curved Phylogram</option>
            <option value="orthogonal">Orthogonal Cladogram</option>
          </select>
        </label>
        <div class="zoom-ctrl-group" role="group" aria-label="Tree Zoom Controls">
          <button id="tree-zoom-out-btn" type="button" class="zoom-icon-btn" title="Zoom Out Tree" aria-label="Zoom Out Tree">-</button>
          <button id="tree-zoom-in-btn" type="button" class="zoom-icon-btn" title="Zoom In Tree" aria-label="Zoom In Tree">+</button>
          <button id="tree-zoom-fit-btn" type="button" class="zoom-icon-btn zoom-fit-btn" title="Reset Tree View" aria-label="Reset Tree View">Fit</button>
        </div>
      </div>
    </div>
    <div id="phylotree-container" class="viewport-stage viewport-stage-tree">
      {tree_svg}
      <div class="viewport-hud">
        <span>Scroll: Focal Zoom | Drag: Pan | Double-Click: Focus Clade</span>
        <span id="tree-zoom-hud" class="hud-pill">100% · Standard</span>
      </div>
    </div>
    <details class="newick-raw-details">
      <summary>Raw Newick Topology String</summary>
      <pre id="newick-raw-pre" class="newick-raw-pre"></pre>
    </details>
  </section>
</div>
""".strip()


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate pairwise identity heatmap and Newick phylogenetic tree SVG/HTML."
    )
    parser.add_argument(
        "--tree",
        type=Path,
        required=True,
        help="Path to Newick guide tree (.dnd) file.",
    )
    parser.add_argument(
        "--pim",
        type=Path,
        default=None,
        help="Optional path to Clustal PIM or JSON file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Output path (.svg or .html).",
    )
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if not args.tree.is_file():
        logger.error("Newick tree file not found: %s", args.tree.name)
        return 1

    newick_str = args.tree.read_text(encoding="utf-8")
    tree_svg = render_tree_svg(newick_str)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    if args.output.suffix.lower() == ".svg":
        args.output.write_text(tree_svg + "\n", encoding="utf-8")
    else:
        html_content = generate_matrix_and_tree_component_html(tree_svg)
        args.output.write_text(html_content + "\n", encoding="utf-8")

    try:
        rel_out = os.path.relpath(args.output, Path.cwd())
    except ValueError:
        rel_out = args.output.name
    logger.info("Saved matrix/tree visualization to %s", rel_out)
    return 0


if __name__ == "__main__":
    sys.exit(main())

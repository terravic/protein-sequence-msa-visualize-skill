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
import math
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


def _validate_pim_structure(
    seq_ids: Any,
    matrix: Any,
    source_desc: str,
) -> Tuple[List[str], List[List[float]]]:
    """Validate that PIM sequence_ids and matrix form a clean square N x N numeric matrix."""
    if not isinstance(seq_ids, list) or len(seq_ids) < 2:
        raise ValueError(f"{source_desc}: 'sequence_ids' must be a list of at least 2 IDs.")
    clean_ids: List[str] = []
    seen: set[str] = set()
    for item in seq_ids:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"{source_desc}: every sequence_id must be a non-empty string.")
        sid = item.strip()
        if sid in seen:
            raise ValueError(f"{source_desc}: duplicate sequence_id '{sid}' in PIM.")
        seen.add(sid)
        clean_ids.append(sid)

    n = len(clean_ids)
    if not isinstance(matrix, list) or len(matrix) != n:
        raise ValueError(
            f"{source_desc}: matrix row count ({len(matrix) if isinstance(matrix, list) else 'invalid'}) "
            f"does not match sequence_ids count ({n})."
        )
    clean_matrix: List[List[float]] = []
    for r_idx, row in enumerate(matrix):
        if not isinstance(row, list) or len(row) != n:
            raise ValueError(
                f"{source_desc}: matrix row {r_idx} has length "
                f"{len(row) if isinstance(row, list) else 'invalid'}, expected {n}."
            )
        clean_row: List[float] = []
        for c_idx, val in enumerate(row):
            if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                raise ValueError(
                    f"{source_desc}: non-numeric PIM value at ({r_idx}, {c_idx}): {val!r}."
                )
            clean_row.append(round(float(val), 2))
        clean_matrix.append(clean_row)
    return clean_ids, clean_matrix


def validate_and_align_pim(
    pim_data: Dict[str, Any],
    target_seq_ids: List[str],
) -> List[List[float]]:
    """Validate an external PIM dict and reorder its rows/columns to match target_seq_ids."""
    pim_ids, pim_matrix = _validate_pim_structure(
        pim_data.get("sequence_ids"),
        pim_data.get("matrix"),
        "External PIM",
    )
    if len(pim_ids) != len(target_seq_ids) or set(pim_ids) != set(target_seq_ids):
        missing = sorted(set(target_seq_ids) - set(pim_ids))
        extra = sorted(set(pim_ids) - set(target_seq_ids))
        raise ValueError(
            f"External PIM sequence_ids do not match alignment sequences "
            f"(expected {len(target_seq_ids)}, got {len(pim_ids)}; "
            f"missing={missing[:5]}, extra={extra[:5]})."
        )
    idx_by_id = {sid: idx for idx, sid in enumerate(pim_ids)}
    order = [idx_by_id[sid] for sid in target_seq_ids]
    return [[pim_matrix[i][j] for j in order] for i in order]


def parse_pim_file(pim_path: Optional[Path]) -> Optional[Dict[str, Any]]:
    """Parse and validate a Percent Identity Matrix from JSON or Clustal Omega text format."""
    if pim_path is None:
        return None
    if not pim_path.is_file():
        raise FileNotFoundError(f"PIM file not found: {pim_path}")
    try:
        raw = pim_path.read_text(encoding="utf-8-sig").strip()
    except UnicodeDecodeError as exc:
        raise ValueError(f"PIM file '{pim_path.name}' is not valid UTF-8: {exc}") from exc
    if not raw:
        raise ValueError(f"PIM file '{pim_path.name}' is empty.")

    if raw.startswith("{"):
        try:
            data = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise ValueError(f"Invalid JSON in PIM file '{pim_path.name}': {exc}") from exc
        if not isinstance(data, dict) or "matrix" not in data or "sequence_ids" not in data:
            raise ValueError(
                f"PIM JSON file '{pim_path.name}' must be an object with 'sequence_ids' and 'matrix'."
            )
        clean_ids, clean_matrix = _validate_pim_structure(
            data["sequence_ids"], data["matrix"], f"PIM file '{pim_path.name}'"
        )
        return {
            **data,
            "sequence_ids": clean_ids,
            "matrix": clean_matrix,
        }

    # Parse Clustal text PIM format:
    # 1: sp|P69905|HBA_HUMAN 100.00 43.66 ...
    seq_ids: List[str] = []
    matrix: List[List[float]] = []
    for line_num, line in enumerate(raw.splitlines(), start=1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        cleaned = re.sub(r"^\d+\s*:\s*", "", s)
        tokens = cleaned.split()
        if len(tokens) < 2:
            raise ValueError(
                f"Malformed PIM line {line_num} in '{pim_path.name}': expected sequence ID and scores."
            )
        seq_id = tokens[0]
        row_vals: List[float] = []
        for tok in tokens[1:]:
            try:
                num = float(tok)
            except ValueError as exc:
                raise ValueError(
                    f"Non-numeric PIM entry {tok!r} on line {line_num} of '{pim_path.name}'."
                ) from exc
            if not math.isfinite(num):
                raise ValueError(
                    f"Non-finite PIM entry {tok!r} on line {line_num} of '{pim_path.name}'."
                )
            row_vals.append(round(num, 2))
        seq_ids.append(seq_id)
        matrix.append(row_vals)

    clean_ids, clean_matrix = _validate_pim_structure(
        seq_ids, matrix, f"PIM file '{pim_path.name}'"
    )
    return {
        "description": "Parsed Clustal Omega Percent Identity Matrix",
        "sequence_ids": clean_ids,
        "matrix": clean_matrix,
        "raw_pim_text": raw,
    }


def parse_newick(newick_str: str) -> Dict[str, Any]:
    """Iteratively parse a Newick tree string into a nested dictionary hierarchy.

    Supports single-quoted labels (with '' escape), enforces balanced parentheses,
    and avoids recursion limits for large trees (>= 4,000 leaves).
    """
    s = newick_str.lstrip("\ufeff").strip()
    if s.endswith(";"):
        s = s[:-1].rstrip()
    if not s:
        return {"name": "root", "length": 0.0, "children": []}

    pos = 0
    n = len(s)

    def _skip_ws() -> None:
        nonlocal pos
        while pos < n and s[pos].isspace():
            pos += 1

    def _read_label() -> str:
        nonlocal pos
        _skip_ws()
        if pos >= n:
            return ""
        if s[pos] == "'":
            pos += 1
            chars: List[str] = []
            while pos < n:
                ch = s[pos]
                if ch == "'":
                    if pos + 1 < n and s[pos + 1] == "'":
                        chars.append("'")
                        pos += 2
                        continue
                    pos += 1
                    return "".join(chars)
                chars.append(ch)
                pos += 1
            raise ValueError("Unterminated single-quoted label in Newick string.")
        start = pos
        while pos < n and s[pos] not in (",", ")", "(", ":", ";") and not s[pos].isspace():
            pos += 1
        return s[start:pos].strip()

    def _read_length() -> float:
        nonlocal pos
        _skip_ws()
        if pos >= n or s[pos] != ":":
            return 0.0
        pos += 1
        _skip_ws()
        start = pos
        while pos < n and s[pos] not in (",", ")", "(", ";") and not s[pos].isspace():
            pos += 1
        tok = s[start:pos]
        if not tok:
            raise ValueError(f"Missing branch length after ':' at position {start} in Newick string.")
        try:
            val = float(tok)
        except ValueError as exc:
            raise ValueError(f"Invalid branch length {tok!r} in Newick string.") from exc
        if not math.isfinite(val):
            raise ValueError(f"Non-finite branch length {tok!r} in Newick string.")
        return round(max(0.0, val), 5)

    root: Dict[str, Any] = {"name": "", "length": 0.0, "children": []}
    current = root
    stack: List[Dict[str, Any]] = []
    expect_node = True

    while True:
        _skip_ws()
        if pos >= n:
            break
        ch = s[pos]
        if expect_node:
            if ch == "(":
                pos += 1
                _skip_ws()
                if pos < n and s[pos] == ")":
                    pos += 1
                    label = _read_label()
                    if label:
                        current["name"] = label
                    current["length"] = _read_length()
                    expect_node = False
                    continue
                child: Dict[str, Any] = {"name": "", "length": 0.0, "children": []}
                current["children"].append(child)
                stack.append(current)
                current = child
            elif ch in (")", ","):
                expect_node = False
            else:
                current["name"] = _read_label()
                current["length"] = _read_length()
                expect_node = False
        else:
            if ch == ",":
                if not stack:
                    raise ValueError("Unexpected ',' outside parentheses in Newick string.")
                pos += 1
                sibling: Dict[str, Any] = {"name": "", "length": 0.0, "children": []}
                stack[-1]["children"].append(sibling)
                current = sibling
                expect_node = True
            elif ch == ")":
                if not stack:
                    raise ValueError("Unmatched ')' in Newick string.")
                pos += 1
                current = stack.pop()
                label = _read_label()
                if label:
                    current["name"] = label
                current["length"] = _read_length()
                expect_node = False
            else:
                raise ValueError(f"Unexpected token {ch!r} at position {pos} in Newick string.")

    if stack:
        raise ValueError("Unmatched '(' in Newick string.")

    if not root.get("name") and root.get("children"):
        root["name"] = "root"
    elif not root.get("name") and not root.get("children"):
        root["name"] = "root"
    return root


def compute_tree_layout(root: Dict[str, Any]) -> Dict[str, Any]:
    """Iteratively assign cumulative X distances and leaf Y indices to a parsed Newick tree."""
    leaves: List[str] = []
    leaf_counter = 0
    max_dist = 0.0

    # Explicit stack frames: (node, parent_dist, is_root, children_processed)
    stack: List[Tuple[Dict[str, Any], float, bool, bool]] = [(root, 0.0, True, False)]
    while stack:
        node, parent_dist, is_root, visited = stack.pop()
        if not visited:
            own_len = 0.0 if is_root else float(node.get("length", 0.0))
            effective_len = own_len if own_len > 0.0 else (0.0 if is_root else 0.05)
            cum_x = round(parent_dist + effective_len, 5)
            node["x_dist"] = cum_x
            if cum_x > max_dist:
                max_dist = cum_x

            children = node.get("children", [])
            if not children:
                y_pos = float(leaf_counter)
                leaf_counter += 1
                node["y_pos"] = y_pos
                node["is_leaf"] = True
                leaves.append(str(node.get("name", f"Leaf_{leaf_counter}")))
            else:
                stack.append((node, parent_dist, is_root, True))
                for child in reversed(children):
                    stack.append((child, cum_x, False, False))
        else:
            children = node.get("children", [])
            y_pos = sum(float(child["y_pos"]) for child in children) / len(children)
            node["y_pos"] = round(y_pos, 4)
            node["is_leaf"] = False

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
        cur = node
        while not cur.get("is_leaf"):
            children = cur.get("children", [])
            if not children:
                return "#0D9488"
            cur = children[0]
        leaf_name = str(cur.get("name", ""))
        if node_colors and leaf_name in node_colors:
            return node_colors[leaf_name]
        return "#0D9488"

    edge_elements: List[str] = []
    label_elements: List[str] = []
    node_elements: List[str] = []

    draw_stack: List[Tuple[Dict[str, Any], int]] = [(layout["root"], 0)]
    while draw_stack:
        node, depth = draw_stack.pop()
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

            edge_elements.append(
                f'<path class="tree-branch-edge" data-branch-color="{branch_hex}" '
                f'data-nx="{nx}" data-ny="{ny}" data-cx="{cx}" data-cy="{cy}" '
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
                label_elements.append(
                    f'<g class="tree-branch-label-group">'
                    f'<rect x="{mid_x - pill_w / 2:.1f}" y="{mid_y - 9.5:.1f}" width="{pill_w}" height="14" rx="4" '
                    f'fill="var(--bg-surface, #FFFFFF)" fill-opacity="0.90" '
                    f'stroke="var(--border-color, #E7E5E4)" stroke-width="0.75" />'
                    f'<text class="tree-branch-label" x="{mid_x}" y="{mid_y + 0.5:.1f}" text-anchor="middle" '
                    f'font-size="9.5" fill="var(--text-secondary, #787774)" '
                    f'font-family="IBM Plex Mono, monospace">{lbl_text}</text>'
                    f"</g>"
                )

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
            node_elements.append(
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
            node_elements.append(
                f'<g class="tree-internal-node-group">'
                f'<circle class="tree-internal-node" cx="{nx}" cy="{ny}" r="3.6" '
                f'fill="var(--bg-surface, #FFFFFF)" stroke="var(--text-secondary, #787774)" stroke-width="1.5" />'
                f"</g>"
            )
            for child in reversed(children):
                draw_stack.append((child, depth + 1))

    elements.extend(edge_elements)
    elements.extend(label_elements)
    elements.extend(node_elements)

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


def _derive_node_colors_from_pim(
    seq_ids: List[str], matrix: List[List[float]]
) -> Dict[str, str]:
    """Derive DESIGN.md semantic node colors from off-diagonal max pairwise identity."""
    colors: Dict[str, str] = {}
    for i, sid in enumerate(seq_ids):
        off_diag = [matrix[i][j] for j in range(len(seq_ids)) if j != i]
        max_id = max(off_diag) if off_diag else 100.0
        if max_id >= 40.0:
            colors[sid] = "#0D9488"
        elif max_id >= 25.0:
            colors[sid] = "#4F46E5"
        elif max_id >= 18.0:
            colors[sid] = "#D97706"
        else:
            colors[sid] = "#E11D48"
    return colors


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if not args.tree.is_file():
        logger.error("Newick tree file not found: %s", args.tree.name)
        return 1

    try:
        newick_str = args.tree.read_text(encoding="utf-8-sig").strip()
        if not newick_str:
            raise ValueError(f"Newick tree file '{args.tree.name}' is empty.")
        parsed_tree = parse_newick(newick_str)
        layout = compute_tree_layout(parsed_tree)

        node_colors: Optional[Dict[str, str]] = None
        if args.pim is not None:
            pim_data = parse_pim_file(args.pim)
            assert pim_data is not None
            aligned_matrix = validate_and_align_pim(pim_data, layout["leaves"])
            node_colors = _derive_node_colors_from_pim(layout["leaves"], aligned_matrix)

        tree_svg = render_tree_svg(newick_str, node_colors=node_colors)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        if args.output.suffix.lower() == ".svg":
            args.output.write_text(tree_svg + "\n", encoding="utf-8")
        else:
            html_content = generate_matrix_and_tree_component_html(tree_svg)
            args.output.write_text(html_content + "\n", encoding="utf-8")
    except (FileNotFoundError, OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        logger.error("Failed to generate matrix/tree visualization: %s", exc)
        return 1

    try:
        rel_out = os.path.relpath(args.output, Path.cwd())
    except ValueError:
        rel_out = args.output.name
    logger.info("Saved matrix/tree visualization to %s", rel_out)
    return 0


if __name__ == "__main__":
    sys.exit(main())

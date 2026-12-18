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
"""Interactive multi-track sequence alignment visualizer module.

Provides biochemical color palettes (Semantic, ClustalX, Zappo, Taylor,
Hydrophobicity, Monochromatic), SVG/HTML conservation bar track generators,
and synchronized dual-axis alignment viewer markup adhering to DESIGN.md.
"""

from __future__ import annotations

import argparse
import html
import json
import logging
import os
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Tuple

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("visualize_alignment")

COLOR_PALETTES: Dict[str, Dict[str, str]] = {
    "Semantic": {
        "A": "#0D9488",
        "I": "#0D9488",
        "L": "#0D9488",
        "M": "#0D9488",
        "F": "#0D9488",
        "W": "#0D9488",
        "V": "#0D9488",
        "Y": "#0D9488",
        "N": "#059669",
        "Q": "#059669",
        "S": "#059669",
        "T": "#059669",
        "K": "#4F46E5",
        "R": "#4F46E5",
        "H": "#4F46E5",
        "D": "#E11D48",
        "E": "#E11D48",
        "C": "#D97706",
        "G": "#D97706",
        "P": "#D97706",
        "-": "#787774",
        ".": "#787774",
        "X": "#787774",
    },
    "ClustalX": {
        "A": "#1F77B4",
        "I": "#1F77B4",
        "L": "#1F77B4",
        "M": "#1F77B4",
        "F": "#1F77B4",
        "W": "#1F77B4",
        "V": "#1F77B4",
        "N": "#2CA02C",
        "Q": "#2CA02C",
        "S": "#2CA02C",
        "T": "#2CA02C",
        "G": "#2CA02C",
        "D": "#E377C2",
        "E": "#E377C2",
        "K": "#D62728",
        "R": "#D62728",
        "C": "#FF7F0E",
        "P": "#FF7F0E",
        "H": "#17BECF",
        "Y": "#17BECF",
        "-": "#787774",
        ".": "#787774",
        "X": "#787774",
    },
    "Zappo": {
        "I": "#FFA07A",
        "L": "#FFA07A",
        "V": "#FFA07A",
        "A": "#FFA07A",
        "M": "#FFA07A",
        "F": "#FFA07A",
        "W": "#FFA07A",
        "Y": "#FFA07A",
        "K": "#4F46E5",
        "R": "#4F46E5",
        "H": "#4F46E5",
        "D": "#E11D48",
        "E": "#E11D48",
        "S": "#059669",
        "T": "#059669",
        "N": "#059669",
        "Q": "#059669",
        "P": "#D97706",
        "G": "#D97706",
        "C": "#0D9488",
        "-": "#787774",
        ".": "#787774",
        "X": "#787774",
    },
    "Taylor": {
        "A": "#CCFF00",
        "R": "#0000FF",
        "N": "#CC00FF",
        "D": "#FF0000",
        "C": "#FFFF00",
        "Q": "#FF00CC",
        "E": "#FF0066",
        "G": "#FF9900",
        "H": "#0066FF",
        "I": "#66FF00",
        "L": "#33FF00",
        "K": "#6600FF",
        "M": "#00FF00",
        "F": "#00FF66",
        "P": "#FFCC00",
        "S": "#FF3300",
        "T": "#FF6600",
        "W": "#00CCFF",
        "Y": "#00FFCC",
        "V": "#99FF00",
        "-": "#787774",
        ".": "#787774",
        "X": "#787774",
    },
    "Hydrophobicity": {
        "I": "#E11D48",
        "V": "#D9465F",
        "L": "#D97706",
        "F": "#DF8B16",
        "C": "#E59F26",
        "M": "#059669",
        "A": "#0D9488",
        "G": "#149E92",
        "T": "#2587A8",
        "S": "#3375BE",
        "W": "#3D67CD",
        "Y": "#455ADA",
        "P": "#4A50E1",
        "H": "#4F46E5",
        "E": "#4F46E5",
        "Q": "#4F46E5",
        "D": "#4F46E5",
        "N": "#4F46E5",
        "K": "#4338CA",
        "R": "#3730A3",
        "-": "#787774",
        ".": "#787774",
        "X": "#787774",
    },
    "Monochromatic": {
        aa: "#787774"
        for aa in "ACDEFGHIKLMNPQRSTVWY"
    }
    | {"-": "#9A9895", ".": "#9A9895", "X": "#9A9895"},
}

KYTE_DOOLITTLE_SCORES: Dict[str, float] = {
    "I": 4.5,
    "V": 4.2,
    "L": 3.8,
    "F": 2.8,
    "C": 2.5,
    "M": 1.9,
    "A": 1.8,
    "G": -0.4,
    "T": -0.7,
    "S": -0.8,
    "W": -0.9,
    "Y": -1.3,
    "P": -1.6,
    "H": -3.2,
    "E": -3.5,
    "Q": -3.5,
    "D": -3.5,
    "N": -3.5,
    "K": -3.9,
    "R": -4.5,
    "-": 0.0,
}


def get_residue_color(residue: str, scheme: str = "Semantic") -> str:
    """Return hex color code for an amino acid character under the requested scheme."""
    palette = COLOR_PALETTES.get(scheme, COLOR_PALETTES["Semantic"])
    return palette.get(residue.upper(), "#787774")


def get_conservation_bar_color(score: float) -> str:
    """Return DESIGN.md semantic hex color code for conservation score in [0.0, 1.0]."""
    if score >= 0.75:
        return "#059669"  # Functional Emerald (validated / highly conserved)
    if score >= 0.45:
        return "#0D9488"  # Vibrant Teal (nominal conservation)
    if score >= 0.25:
        return "#D97706"  # Energetic Amber (intermediate / warning threshold)
    return "#E11D48"  # Deep Rose (high divergence / critical variability)


def extract_accession_and_label(seq_id: str) -> Dict[str, str]:
    """Parse UniProt-style 'sp|P69905|HBA_HUMAN' or generic FASTA identifiers."""
    parts = seq_id.split("|")
    if len(parts) >= 3:
        return {
            "db": parts[0],
            "accession": parts[1],
            "name": parts[2],
            "full_id": seq_id,
        }
    return {
        "db": "seq",
        "accession": seq_id[:12],
        "name": seq_id,
        "full_id": seq_id,
    }


def render_static_alignment_svg(
    sequences: List[Dict[str, Any]],
    columns: List[Dict[str, Any]],
    scheme: str = "Semantic",
    cell_width: int = 16,
    cell_height: int = 22,
    theme: str = "light",
) -> str:
    """Generate a high-resolution standalone SVG of the alignment and conservation track."""
    is_dark = theme == "dark"
    bg_surface = "#16171D" if is_dark else "#FFFFFF"
    bg_header = "#0D0E11" if is_dark else "#FAFAF9"
    text_primary = "#ECE8E2" if is_dark else "#1C1917"
    text_secondary = "#9A9895" if is_dark else "#787774"
    grid_line = "#292A30" if is_dark else "#E7E5E4"

    max_label_chars = max(
        (len(f"{seq_obj['id']} ({int(seq_obj.get('unaligned_length', 0))}aa)") for seq_obj in sequences),
        default=24,
    )
    label_width = max(224, min(360, int(max_label_chars * 7.6) + 28))
    top_margin = 82
    bottom_margin = 38
    align_len = len(columns)
    num_seqs = len(sequences)

    total_width = label_width + (align_len * cell_width) + 28
    total_height = top_margin + (num_seqs * cell_height) + bottom_margin

    svg_parts: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {total_width} {total_height}" '
        f'width="{total_width}" height="{total_height}" '
        f'font-family="IBM Plex Mono, monospace" font-size="12">',
        f'<rect width="{total_width}" height="{total_height}" fill="{bg_surface}" />',
        f'<rect x="0" y="0" width="{total_width}" height="78" fill="{bg_header}" />',
        f'<line x1="0" y1="50" x2="{total_width}" y2="50" stroke="{grid_line}" stroke-width="1" />',
        f'<line x1="0" y1="78" x2="{total_width}" y2="78" stroke="{grid_line}" stroke-width="1" />',
        f'<line x1="{label_width - 8}" y1="0" x2="{label_width - 8}" y2="{total_height}" stroke="{grid_line}" stroke-width="1" />',
        f'<text x="14" y="30" font-weight="600" fill="{text_primary}">Conservation</text>',
        f'<text x="14" y="68" font-weight="500" font-size="11" fill="{text_secondary}">Position</text>',
    ]

    # Render ruler and conservation bars
    for col in columns:
        idx = int(col["index"])
        pos = int(col["position"])
        score = float(col["conservation_score"])
        x = label_width + idx * cell_width
        bar_h = max(3, int(round(score * 36)))
        bar_y = 46 - bar_h
        bar_color = get_conservation_bar_color(score)
        svg_parts.append(
            f'<rect x="{x + 1.5}" y="{bar_y}" width="{max(2, cell_width - 3)}" height="{bar_h}" '
            f'fill="{bar_color}" fill-opacity="0.88" rx="1.5" />'
        )
        if pos == 1 or pos % 10 == 0:
            svg_parts.append(
                f'<text x="{x + (cell_width // 2)}" y="68" text-anchor="middle" font-size="10" fill="{text_secondary}">{pos}</text>'
            )
        elif pos % 5 == 0:
            svg_parts.append(
                f'<line x1="{x + (cell_width // 2)}" y1="62" x2="{x + (cell_width // 2)}" y2="68" stroke="{grid_line}" stroke-width="1" />'
            )

    # Render sequence rows
    palette = COLOR_PALETTES.get(scheme, COLOR_PALETTES["Semantic"])
    half_cell_w = cell_width // 2
    rect_w = cell_width - 1.5
    rect_h = cell_height - 3
    cell_cache: Dict[str, Tuple[str, str]] = {}
    for row_idx, seq_obj in enumerate(sequences):
        y = top_margin + row_idx * cell_height
        rect_y = y + 1.5
        text_y = y + 15
        seq_id = html.escape(str(seq_obj["id"]))
        unaligned_len = int(seq_obj.get("unaligned_length", 0))
        if row_idx % 2 == 1:
            svg_parts.append(
                f'<rect x="0" y="{y}" width="{total_width}" height="{cell_height}" fill="{bg_header}" fill-opacity="0.45" />'
            )
        svg_parts.append(
            f'<text x="14" y="{text_y}" fill="{text_primary}" font-weight="500">'
            f"{seq_id} ({unaligned_len}aa)</text>"
        )
        aligned_str = str(seq_obj["aligned_sequence"])
        for col_idx, aa in enumerate(aligned_str):
            x = label_width + col_idx * cell_width
            is_gap = aa in ("-", ".")
            if is_gap:
                svg_parts.append(
                    f'<text x="{x + half_cell_w}" y="{text_y}" text-anchor="middle" '
                    f'fill="{text_secondary}">{aa}</text>'
                )
                continue
            cached = cell_cache.get(aa)
            if cached is None:
                cached = (palette.get(aa.upper(), "#787774"), html.escape(aa))
                cell_cache[aa] = cached
            bg, escaped_aa = cached
            svg_parts.append(
                f'<rect x="{x + 0.5}" y="{rect_y}" width="{rect_w}" '
                f'height="{rect_h}" fill="{bg}" fill-opacity="0.24" '
                f'stroke="{bg}" stroke-opacity="0.28" stroke-width="0.6" rx="2.5" />'
            )
            svg_parts.append(
                f'<text x="{x + half_cell_w}" y="{text_y}" text-anchor="middle" '
                f'fill="{text_primary}">{escaped_aa}</text>'
            )

    # Consensus row
    cons_y = top_margin + num_seqs * cell_height + 6
    svg_parts.append(
        f'<rect x="0" y="{cons_y - 4}" width="{total_width}" height="28" fill="{bg_header}" />'
    )
    svg_parts.append(
        f'<line x1="0" y1="{cons_y - 4}" x2="{total_width}" y2="{cons_y - 4}" stroke="{grid_line}" stroke-width="1" />'
    )
    svg_parts.append(
        f'<text x="14" y="{cons_y + 14}" font-weight="600" fill="{text_primary}">Consensus</text>'
    )
    for col in columns:
        idx = int(col["index"])
        cons_aa = html.escape(str(col["consensus_aa"]))
        x = label_width + idx * cell_width
        svg_parts.append(
            f'<text x="{x + (cell_width // 2)}" y="{cons_y + 14}" text-anchor="middle" '
            f'font-weight="600" fill="{text_primary}">{cons_aa}</text>'
        )

    svg_parts.append("</svg>")
    return "\n".join(svg_parts)


def generate_alignment_component_html() -> str:
    """Return single-level bento HTML5 markup for the interactive alignment viewer."""
    return """
<section id="alignment-viewer-section" class="bento-pane">
  <div class="pane-header">
    <div class="pane-heading-group">
      <h2 class="pane-title">Multi-Track Sequence Alignment</h2>
      <p class="pane-subtitle">Synchronized residue matrix, Shannon conservation bars, dynamic consensus, and cursor-anchored zoom (Ctrl+Scroll)</p>
    </div>
    <div class="toolbar-controls">
      <label class="control-label" for="color-scheme-select">Palette
        <select id="color-scheme-select" class="control-input">
          <option value="Semantic" selected>Semantic Biochemical</option>
          <option value="ClustalX">ClustalX</option>
          <option value="Zappo">Zappo</option>
          <option value="Taylor">Taylor</option>
          <option value="Hydrophobicity">Hydrophobicity</option>
          <option value="Monochromatic">Monochromatic</option>
        </select>
      </label>
      <label class="control-label" for="consensus-threshold-slider">Consensus <span id="consensus-threshold-val" class="mono-inline">80%</span>
        <input id="consensus-threshold-slider" type="range" min="50" max="100" step="5" value="80" class="control-slider" />
      </label>
      <label class="control-label" for="font-size-slider">Zoom <span id="font-size-val" class="mono-inline">18px · Standard</span>
        <input id="font-size-slider" type="range" min="6" max="32" step="1" value="18" class="control-slider" />
      </label>
      <div class="zoom-ctrl-group" role="group" aria-label="Alignment Zoom Controls">
        <button id="msa-zoom-out-btn" type="button" class="zoom-icon-btn" title="Zoom Out Alignment" aria-label="Zoom Out Alignment">-</button>
        <button id="msa-zoom-in-btn" type="button" class="zoom-icon-btn" title="Zoom In Alignment" aria-label="Zoom In Alignment">+</button>
        <button id="msa-zoom-fit-btn" type="button" class="zoom-icon-btn zoom-fit-btn" title="Fit Alignment Overview" aria-label="Fit Alignment Overview">Fit</button>
      </div>
      <label class="control-label" for="jump-position-input">Column
        <input id="jump-position-input" type="number" min="1" placeholder="Col #" class="control-input control-input-sm" />
      </label>
      <label class="control-label" for="motif-search-input">Motif Regex
        <input id="motif-search-input" type="text" placeholder="e.g. H..H or L..H" class="control-input" />
      </label>
      <button id="clear-highlights-btn" type="button" class="action-btn action-btn-secondary">Reset Filter</button>
    </div>
  </div>

  <div id="motif-match-banner" class="status-strip hidden" role="status" aria-live="polite"></div>

  <div class="msa-viewport-wrapper">
    <div id="msa-fixed-headers" class="msa-fixed-headers">
      <div class="msa-header-cell msa-ruler-label">Position</div>
      <div class="msa-header-cell msa-conservation-label">Conservation</div>
      <div id="msa-sequence-labels" class="msa-sequence-labels"></div>
      <div class="msa-header-cell msa-consensus-label">Consensus</div>
    </div>
    <div id="msa-scroll-viewport" class="msa-scroll-viewport">
      <div id="msa-ruler-track" class="msa-ruler-track"></div>
      <div id="msa-conservation-track" class="msa-conservation-track"></div>
      <div id="msa-sequence-tracks" class="msa-sequence-tracks"></div>
      <div id="msa-consensus-track" class="msa-consensus-track"></div>
    </div>
  </div>

  <div id="column-inspector-drawer" class="pane-substrip">
    <div class="inspector-header">
      <span id="inspector-title" class="inspector-title">Column Telemetry Inspector - Select any alignment column or conservation bar</span>
      <span id="inspector-badge" class="state-token state-nominal">READY</span>
    </div>
    <div id="inspector-body" class="inspector-body">
      Click any column in the alignment matrix or positional conservation chart to inspect Shannon entropy (bits), normalized conservation score, gap frequency, and residue breakdown across homologs.
    </div>
  </div>
</section>
""".strip()


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate standalone alignment SVG or HTML fragment from MSA metrics."
    )
    parser.add_argument(
        "--metrics",
        type=Path,
        required=True,
        help="Path to computed metrics.json from analyze_msa.py.",
    )
    parser.add_argument(
        "--scheme",
        type=str,
        default="Semantic",
        choices=list(COLOR_PALETTES.keys()),
        help="Biochemical color scheme (default: Semantic).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Output file path (.svg or .html).",
    )
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        if args.metrics.is_dir():
            raise IsADirectoryError(args.metrics)
        with args.metrics.open("r", encoding="utf-8-sig") as fh:
            metrics_data = json.load(fh)
        if not isinstance(metrics_data, dict):
            raise ValueError("Metrics JSON root must be an object.")
        if args.output.suffix.lower() == ".svg":
            sequences = metrics_data.get("sequences")
            columns = metrics_data.get("columns")
            if not isinstance(sequences, list) or not isinstance(columns, list):
                raise ValueError("Metrics JSON must contain 'sequences' and 'columns' lists.")
            output_text = render_static_alignment_svg(
                sequences=sequences,
                columns=columns,
                scheme=args.scheme,
            )
        else:
            output_text = generate_alignment_component_html() + "\n"
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output_text, encoding="utf-8")
    except (FileNotFoundError, IsADirectoryError):
        logger.error("Metrics JSON file not found: %s", args.metrics.name)
        return 1
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
        logger.error("Failed to generate alignment visualization: %s", exc)
        return 1

    try:
        rel_out = os.path.relpath(args.output, Path.cwd())
    except ValueError:
        rel_out = args.output.name
    logger.info("Wrote alignment visualization artifact to %s", rel_out)
    return 0


if __name__ == "__main__":
    sys.exit(main())

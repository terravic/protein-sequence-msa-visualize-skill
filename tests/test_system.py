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
"""End-to-end system, compliance, and synthetic data verification tests."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import sys

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SKILL_SUBDIR = PROJECT_ROOT / "skills" / "protein_sequence_msa_visualize"
_STRIPPED_ENV_KEYS = frozenset(
    {"USER_EMAIL", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "NO_PROXY"}
)


def _run_cli(args: list[str]) -> subprocess.CompletedProcess[str]:
    env = {
        k: v
        for k, v in os.environ.items()
        if k.upper() not in _STRIPPED_ENV_KEYS
    }
    return subprocess.run(
        [sys.executable, "-B", *args],
        cwd=str(PROJECT_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def _assert_dashboard_controls_bound_in_js(html_content: str) -> None:
    scripts = re.findall(r"<script>(.*?)</script>", html_content, flags=re.DOTALL)
    assert scripts, "Dashboard HTML must contain an inline controller <script>"
    js_code = scripts[-1]

    # Render PIM inside SVG instead of wiping #pim-heatmap-container with <table class='pim-table'>
    assert "pim-heatmap-svg" in js_code
    assert "<table class='pim-table'>" not in js_code

    html_markup = re.sub(
        r"<script\b[^>]*>.*?</script>", "", html_content, flags=re.DOTALL
    )
    interactive_ids: set[str] = set()
    for m in re.finditer(
        r"<(?:button|input|select|canvas|svg|tbody|pre)\b[^>]*\bid=\"([a-zA-Z0-9_-]+)\"",
        html_markup,
    ):
        interactive_ids.add(m.group(1))
    for m in re.finditer(
        r"\bid=\"([a-zA-Z0-9_-]+(?:hud|tooltip|val|banner|stage|grid|body|title|badge|details|status))\"",
        html_markup,
    ):
        interactive_ids.add(m.group(1))

    missing = sorted(
        ctrl_id
        for ctrl_id in interactive_ids
        if ctrl_id not in js_code and not ctrl_id.startswith("theme-btn-")
    )
    assert missing == [], f"Unbound interactive HTML control IDs in JS: {missing}"


def test_end_to_end_pipeline_globins_with_features(tmp_path: Path) -> None:
    out_dir = tmp_path / "globin_e2e"
    features_arg = json.dumps(
        {
            "reference_id": "sp|P69905|HBA_HUMAN",
            "features": [
                {"name": "Distal Histidine (E7)", "position": 59, "type": "active_site"},
                {"name": "Proximal Histidine (F8)", "position": 88, "type": "binding_site"},
            ],
        }
    )
    proc = _run_cli(
        [
            "scripts/run_pipeline.py",
            "sample_data/sample_globins.fasta",
            "--features",
            features_arg,
            "-o",
            str(out_dir),
            "--mock",
        ]
    )
    assert proc.returncode == 0, proc.stderr
    assert "EXECUTIVE SUMMARY" in proc.stdout
    assert "Distal Histidine (E7): Unaligned Pos 59 (H) -> Aligned Col 66 [INVARIANT" in proc.stdout
    assert "Proximal Histidine (F8): Unaligned Pos 88 (H) -> Aligned Col 95 [INVARIANT" in proc.stdout

    for filename in ("aligned.fa", "matrix.pim", "tree.dnd", "metrics.json", "dashboard.html"):
        artifact = out_dir / filename
        assert artifact.is_file() and artifact.stat().st_size > 0

    html_content = (out_dir / "dashboard.html").read_text(encoding="utf-8")
    assert "#1F77B4" in html_content  # ClustalX hydrophobic blue
    assert "10.1038/msb.2011.75" in html_content
    assert "10.1093/nar/gkae241" in html_content
    assert "10.1093/nar/gkq313" in html_content
    assert "AS-IS Scientific Disclaimer" in html_content
    assert "input-data-profile-section" in html_content
    assert "Input Sequences &amp; Residue Composition" in html_content
    assert "homology-3d-viewport" in html_content
    assert "3D Sequence Homology Network" in html_content
    assert "Offline Deterministic Mock" in html_content
    assert "1.0 QPS polite-http" not in html_content
    _assert_dashboard_controls_bound_in_js(html_content)


def test_root_dashboard_and_ui_requirements() -> None:
    root_dashboard = PROJECT_ROOT / "dashboard.html"
    assert root_dashboard.is_file() and root_dashboard.stat().st_size > 0
    html_content = root_dashboard.read_text(encoding="utf-8")

    # Verify DESIGN.md Section 3 Three-Icon Theme Selector (textless SVG buttons)
    expected_theme_buttons = [
        ("theme-btn-light", "Light Theme", "light"),
        ("theme-btn-dark", "Dark Theme", "dark"),
        ("theme-btn-system", "System Theme", "system"),
    ]
    for btn_id, label, mode in expected_theme_buttons:
        btn_match = re.search(
            rf'<button[^>]*id="{btn_id}"[^>]*>(.*?)</button>',
            html_content,
            flags=re.DOTALL,
        )
        assert btn_match is not None, f"Missing #{btn_id} in dashboard.html"
        tag_open = btn_match.group(0).split(">", 1)[0]
        assert f'title="{label}"' in tag_open
        assert f'aria-label="{label}"' in tag_open
        assert f'data-theme-mode="{mode}"' in tag_open
        btn_inner = btn_match.group(1)
        assert "<svg" in btn_inner
        stripped_text = re.sub(r"<[^>]+>", "", btn_inner).strip()
        assert stripped_text == "", f"Theme button #{btn_id} must be icon-only"

    # Verify DESIGN.md Section 3 Light & Dark exact color tokens
    for hex_token in (
        "#FAFAF9",
        "#FFFFFF",
        "#E7E5E4",
        "#1C1917",
        "#787774",
        "#0D0E11",
        "#16171D",
        "#292A30",
        "#ECE8E2",
        "#9A9895",
    ):
        assert hex_token in html_content, f"Missing DESIGN.md theme token {hex_token}"

    # Verify DESIGN.md Section 5 semantic data visualization palette
    for viz_hex in ("#0D9488", "#D97706", "#4F46E5", "#059669", "#E11D48"):
        assert viz_hex in html_content, f"Missing DESIGN.md viz color {viz_hex}"

    # Verify DESIGN.md Typography & Component Hierarchy
    assert "DM Sans" in html_content
    assert "Instrument Serif" in html_content
    assert "IBM Plex Mono" in html_content
    assert 'id="input-data-profile-section"' in html_content
    assert 'id="homology-3d-viewport"' in html_content
    assert "Structural Data Diagram" in html_content
    assert "Interactive Relationship Node Map" in html_content
    assert "3D Sequence Homology Network" in html_content
    assert "3D Conservation Landscape" in html_content
    _assert_dashboard_controls_bound_in_js(html_content)


def test_root_and_skill_subdir_script_mirror_parity() -> None:
    root_scripts = sorted(p.name for p in (PROJECT_ROOT / "scripts").glob("*.py"))
    skill_scripts = sorted(p.name for p in (SKILL_SUBDIR / "scripts").glob("*.py"))
    assert root_scripts == skill_scripts
    for name in root_scripts:
        root_bytes = (PROJECT_ROOT / "scripts" / name).read_bytes()
        skill_bytes = (SKILL_SUBDIR / "scripts" / name).read_bytes()
        assert root_bytes == skill_bytes, f"Mirror drift detected in scripts/{name}"


def test_end_to_end_pipeline_ubiquitin_and_skill_subdir_parity(tmp_path: Path) -> None:
    out_dir = tmp_path / "skill_subdir_e2e"
    proc = _run_cli(
        [
            "skills/protein_sequence_msa_visualize/scripts/run_pipeline.py",
            "skills/protein_sequence_msa_visualize/sample_data/sample_ubiquitin.fasta",
            "-o",
            str(out_dir),
            "--mock",
        ]
    )
    assert proc.returncode == 0, proc.stderr
    metrics = json.loads((out_dir / "metrics.json").read_text(encoding="utf-8"))
    assert metrics["summary"]["num_sequences"] == 4
    assert metrics["summary"]["alignment_length"] >= 76
    assert (out_dir / "dashboard.html").is_file()


def test_pipeline_error_handling_on_invalid_input(tmp_path: Path) -> None:
    bad_fasta = tmp_path / "only_one.fasta"
    bad_fasta.write_text(">seq1\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH\n", encoding="utf-8")
    proc = _run_cli(
        [
            "scripts/run_pipeline.py",
            str(bad_fasta),
            "-o",
            str(tmp_path / "fail_out"),
            "--mock",
        ]
    )
    assert proc.returncode != 0


def test_legal_and_documentation_compliance() -> None:
    license_guard = PROJECT_ROOT / ".licenses" / "protein_sequence_msa_visualize_LICENSE.txt"
    assert license_guard.is_file()
    skill_licenses = (PROJECT_ROOT / "SKILL_LICENSES.md").read_text(encoding="utf-8")
    assert "protein-sequence-msa-visualize-skill | https://www.ebi.ac.uk/about/terms-of-use/ and https://www.ebi.ac.uk/jdispatcher/msa/clustalo" in skill_licenses

    script_dirs = [
        PROJECT_ROOT / "scripts",
        SKILL_SUBDIR / "scripts",
    ]
    for sdir in script_dirs:
        for py_file in sdir.glob("*.py"):
            content = py_file.read_text(encoding="utf-8")
            assert "Licensed under the Apache License, Version 2.0" in content, f"Missing Apache header in {py_file}"

    doc_files = [
        PROJECT_ROOT / "README.md",
        PROJECT_ROOT / "SKILL.md",
        PROJECT_ROOT / "SKILL_LICENSES.md",
        PROJECT_ROOT / "documents" / "prd.md",
        PROJECT_ROOT / "references" / "color_schemes.md",
        PROJECT_ROOT / "references" / "dashboard_schema.md",
        SKILL_SUBDIR / "SKILL.md",
    ]
    for doc in doc_files:
        assert doc.is_file(), f"Missing documentation file: {doc}"

    overview_img = PROJECT_ROOT / "assets" / "skill_overview.png"
    assert overview_img.is_file() and overview_img.stat().st_size > 0
    readme_text = (PROJECT_ROOT / "README.md").read_text(encoding="utf-8")
    assert "assets/skill_overview.png" in readme_text

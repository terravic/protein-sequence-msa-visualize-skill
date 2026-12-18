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
"""Command-line smoke tests verifying every CLI script entrypoint."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

PROJECT_ROOT = Path(__file__).resolve().parent.parent
_STRIPPED_ENV_KEYS = frozenset(
    {"USER_EMAIL", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "NO_PROXY"}
)


def _clean_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    env = {
        k: v
        for k, v in os.environ.items()
        if k.upper() not in _STRIPPED_ENV_KEYS
    }
    if extra:
        env.update(extra)
    return env


def _run_cli(
    args: list[str],
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-B", *args],
        cwd=str(PROJECT_ROOT),
        env=_clean_env(extra_env),
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )


def test_msa_align_dry_run_smoke() -> None:
    proc = _run_cli(
        [
            "scripts/msa_align.py",
            "sample_data/sample_globins.fasta",
            "--dry-run",
        ]
    )
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(proc.stdout)
    assert payload["num_sequences"] == 5
    assert "sp|P69905|HBA_HUMAN" in payload["sequence_ids"]


def test_msa_align_mock_smoke(tmp_path: Path) -> None:
    out_fa = tmp_path / "aligned.fa"
    out_pim = tmp_path / "matrix.pim"
    out_tree = tmp_path / "tree.dnd"
    proc = _run_cli(
        [
            "scripts/msa_align.py",
            "sample_data/sample_globins.fasta",
            "-o",
            str(out_fa),
            "--output-pim",
            str(out_pim),
            "--output-tree",
            str(out_tree),
            "--mock",
        ]
    )
    assert proc.returncode == 0, proc.stderr
    assert out_fa.is_file() and out_fa.stat().st_size > 0
    assert out_pim.is_file() and out_pim.stat().st_size > 0
    assert out_tree.is_file() and out_tree.stat().st_size > 0


def test_analyze_msa_smoke(tmp_path: Path) -> None:
    out_json = tmp_path / "metrics.json"
    proc = _run_cli(
        [
            "scripts/analyze_msa.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--features",
            '{"reference_id": "sp|P69905|HBA_HUMAN", "features": [{"name": "Distal His", "position": 59}]}',
            "--output-json",
            str(out_json),
        ]
    )
    assert proc.returncode == 0, proc.stderr
    assert out_json.is_file()
    metrics = json.loads(out_json.read_text(encoding="utf-8"))
    assert metrics["summary"]["num_sequences"] == 5
    assert metrics["summary"]["alignment_length"] == 165
    assert metrics["features"]["mapped_features"][0]["status"] == "mapped"


def test_visualize_modules_smoke(tmp_path: Path) -> None:
    metrics_json = tmp_path / "metrics.json"
    _run_cli(
        [
            "scripts/analyze_msa.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--output-json",
            str(metrics_json),
        ]
    )
    aln_svg = tmp_path / "alignment.svg"
    proc_aln = _run_cli(
        [
            "scripts/visualize_alignment.py",
            "--metrics",
            str(metrics_json),
            "--scheme",
            "ClustalX",
            "-o",
            str(aln_svg),
        ]
    )
    assert proc_aln.returncode == 0, proc_aln.stderr
    assert aln_svg.is_file() and "<svg" in aln_svg.read_text(encoding="utf-8")

    tree_svg = tmp_path / "tree.svg"
    proc_tree = _run_cli(
        [
            "scripts/visualize_matrix.py",
            "--tree",
            "sample_data/sample_phylotree.dnd",
            "--pim",
            "sample_data/sample_pim.json",
            "-o",
            str(tree_svg),
        ]
    )
    assert proc_tree.returncode == 0, proc_tree.stderr
    assert tree_svg.is_file() and "<svg" in tree_svg.read_text(encoding="utf-8")


def test_generate_dashboard_smoke(tmp_path: Path) -> None:
    metrics_json = tmp_path / "metrics.json"
    _run_cli(
        [
            "scripts/analyze_msa.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--output-json",
            str(metrics_json),
        ]
    )
    dashboard_html = tmp_path / "dashboard.html"
    proc = _run_cli(
        [
            "scripts/generate_dashboard.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--metrics",
            str(metrics_json),
            "--pim",
            "sample_data/sample_pim.json",
            "--tree",
            "sample_data/sample_phylotree.dnd",
            "-o",
            str(dashboard_html),
        ]
    )
    assert proc.returncode == 0, proc.stderr
    assert dashboard_html.is_file()
    html_text = dashboard_html.read_text(encoding="utf-8")
    assert 'id="msa-data"' in html_text
    assert 'id="homology-3d-viewport"' in html_text
    assert "Sievers, F. et al." in html_text
    assert "Madeira, F. et al." in html_text


def test_visualize_cli_fail_closed_without_tracebacks(tmp_path: Path) -> None:
    # Missing --pim in visualize_matrix.py must fail closed (exit != 0)
    proc_missing_pim = _run_cli(
        [
            "scripts/visualize_matrix.py",
            "--tree",
            "sample_data/sample_phylotree.dnd",
            "--pim",
            str(tmp_path / "DOES_NOT_EXIST.pim"),
            "-o",
            str(tmp_path / "out.svg"),
        ]
    )
    assert proc_missing_pim.returncode != 0
    assert "Traceback" not in proc_missing_pim.stderr

    # Malformed JSON in visualize_alignment.py fails cleanly without raw traceback
    bad_json = tmp_path / "bad.json"
    bad_json.write_text("{not valid json", encoding="utf-8")
    proc_bad_aln = _run_cli(
        [
            "scripts/visualize_alignment.py",
            "--metrics",
            str(bad_json),
            "-o",
            str(tmp_path / "aln.svg"),
        ]
    )
    assert proc_bad_aln.returncode != 0
    assert "Traceback" not in proc_bad_aln.stderr

    # Degenerate leaf-less Newick "();" fails closed in visualize_matrix.py without traceback
    empty_tree = tmp_path / "empty.dnd"
    empty_tree.write_text("();\n", encoding="utf-8")
    proc_empty_tree = _run_cli(
        [
            "scripts/visualize_matrix.py",
            "--tree",
            str(empty_tree),
            "-o",
            str(tmp_path / "empty_tree.svg"),
        ]
    )
    assert proc_empty_tree.returncode != 0
    assert "Traceback" not in proc_empty_tree.stderr


def test_generate_dashboard_fail_closed_on_bad_pim_tree_and_alignment(tmp_path: Path) -> None:
    metrics_json = tmp_path / "metrics.json"
    _run_cli(
        [
            "scripts/analyze_msa.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--output-json",
            str(metrics_json),
        ]
    )

    # Explicit missing --pim fails closed
    proc_pim = _run_cli(
        [
            "scripts/generate_dashboard.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--metrics",
            str(metrics_json),
            "--pim",
            str(tmp_path / "missing.pim"),
            "-o",
            str(tmp_path / "dash1.html"),
        ]
    )
    assert proc_pim.returncode != 0

    # Explicit missing --tree fails closed
    proc_tree = _run_cli(
        [
            "scripts/generate_dashboard.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--metrics",
            str(metrics_json),
            "--tree",
            str(tmp_path / "missing.dnd"),
            "-o",
            str(tmp_path / "dash2.html"),
        ]
    )
    assert proc_tree.returncode != 0

    # Mismatched 2x2 PIM for 5-sequence alignment fails closed
    small_pim = tmp_path / "small_pim.json"
    small_pim.write_text(
        json.dumps(
            {
                "sequence_ids": ["sp|P69905|HBA_HUMAN", "sp|P68871|HBB_HUMAN"],
                "matrix": [[100.0, 43.66], [43.66, 100.0]],
            }
        ),
        encoding="utf-8",
    )
    proc_dim = _run_cli(
        [
            "scripts/generate_dashboard.py",
            "--alignment",
            "sample_data/sample_alignment_result.fa",
            "--metrics",
            str(metrics_json),
            "--pim",
            str(small_pim),
            "-o",
            str(tmp_path / "dash3.html"),
        ]
    )
    assert proc_dim.returncode != 0

    # Mismatched --alignment vs --metrics fails closed
    wrong_fa = tmp_path / "wrong.fa"
    wrong_fa.write_text(">a\nACDEFG\n>b\nACDEFG\n", encoding="utf-8")
    proc_aln_mismatch = _run_cli(
        [
            "scripts/generate_dashboard.py",
            "--alignment",
            str(wrong_fa),
            "--metrics",
            str(metrics_json),
            "-o",
            str(tmp_path / "dash4.html"),
        ]
    )
    assert proc_aln_mismatch.returncode != 0


def test_run_pipeline_dry_run_and_ascii_stdout_safety(tmp_path: Path) -> None:
    dry_out = tmp_path / "should_not_exist"
    proc_dry = _run_cli(
        [
            "scripts/run_pipeline.py",
            "sample_data/sample_globins.fasta",
            "-o",
            str(dry_out),
            "--dry-run",
        ]
    )
    assert proc_dry.returncode == 0, proc_dry.stderr
    assert not dry_out.exists()
    payload = json.loads(proc_dry.stdout)
    assert payload["email"] == "<USER_EMAIL_NOT_SET>"

    # Non-ASCII feature label under ASCII stdout encoding must not crash
    ascii_out = tmp_path / "ascii_e2e"
    features_unicode = json.dumps(
        {
            "reference_id": "sp|P69905|HBA_HUMAN",
            "features": [{"name": "Catalytic α-His β", "position": 59}],
        }
    )
    proc_ascii = _run_cli(
        [
            "scripts/run_pipeline.py",
            "sample_data/sample_globins.fasta",
            "--features",
            features_unicode,
            "-o",
            str(ascii_out),
            "--mock",
        ],
        extra_env={"PYTHONIOENCODING": "ascii"},
    )
    assert proc_ascii.returncode == 0, proc_ascii.stderr
    assert (ascii_out / "dashboard.html").is_file()

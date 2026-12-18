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
"""Unit tests for quantitative MSA metrics, parsers, visualizers, and validation guards."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import pytest

from scripts.analyze_msa import (
    LOG2_20,
    analyze_alignment,
    compute_column_metrics,
    compute_identity_matrices,
    load_features_spec,
    project_functional_features,
    validate_aligned_records,
)
from scripts.generate_dashboard import compile_dashboard, detect_host_system_theme
from scripts.msa_align import (
    MAX_FILE_SIZE_BYTES,
    MSAApiError,
    MSAValidationError,
    PoliteHttpClient,
    _parse_env_file,
    build_newick_from_pim,
    ensure_license_guard,
    execute_mock_alignment,
    format_fasta,
    load_user_email,
    parse_fasta_records,
    submit_and_poll_ebi,
    validate_input_fasta,
)
from scripts.visualize_alignment import (
    COLOR_PALETTES,
    extract_accession_and_label,
    get_conservation_bar_color,
    get_residue_color,
    render_static_alignment_svg,
)
from scripts.visualize_matrix import (
    compute_tree_layout,
    get_identity_cell_color,
    load_newick_file,
    parse_newick,
    parse_pim_file,
    render_tree_svg,
    validate_and_align_pim,
)


def test_parse_fasta_records_valid() -> None:
    fasta = ">seq1 First sequence\nACDEFG\nHIKLMN\n>seq2 Second sequence\nACDEFGHIKLMN\n"
    records = parse_fasta_records(fasta)
    assert len(records) == 2
    assert records[0] == ("seq1", "seq1 First sequence", "ACDEFGHIKLMN")
    assert records[1] == ("seq2", "seq2 Second sequence", "ACDEFGHIKLMN")


def test_parse_fasta_records_malformed() -> None:
    with pytest.raises(MSAValidationError, match="precedes header"):
        parse_fasta_records("ACDEFG\n>seq1\nACDEFG")

    with pytest.raises(MSAValidationError, match="missing sequence identifier"):
        parse_fasta_records(">   \nACDEFG\n")

    with pytest.raises(MSAValidationError, match="Empty sequence"):
        parse_fasta_records(">seq1\n>seq2\nACDEFG\n")


def test_validate_input_fasta_guards(tmp_path: Path) -> None:
    # Missing file
    with pytest.raises(FileNotFoundError):
        validate_input_fasta(tmp_path / "nonexistent.fasta")

    # Single sequence (< 2)
    single_fa = tmp_path / "single.fasta"
    single_fa.write_text(">seq1\nACDEFGHIKLMNPQRSTVWY\n", encoding="utf-8")
    with pytest.raises(MSAValidationError, match="at least 2 sequences"):
        validate_input_fasta(single_fa)

    # Gap-only sequence
    gap_fa = tmp_path / "gaps.fasta"
    gap_fa.write_text(">seq1\n------\n>seq2\nACDEFG\n", encoding="utf-8")
    with pytest.raises(MSAValidationError, match="no amino acid residues"):
        validate_input_fasta(gap_fa)

    # Oversized file (> 4 MB)
    large_fa = tmp_path / "oversized.fasta"
    large_fa.write_bytes(b">s1\n" + (b"A" * (MAX_FILE_SIZE_BYTES + 100)))
    with pytest.raises(MSAValidationError, match="exceeds maximum limit"):
        validate_input_fasta(large_fa)


def test_validate_aligned_records_length_mismatch() -> None:
    records = [
        ("seq1", "seq1", "ACDEFG"),
        ("seq2", "seq2", "ACDEF"),
    ]
    with pytest.raises(MSAValidationError, match="Alignment length mismatch"):
        validate_aligned_records(records)


def test_shannon_entropy_and_conservation_math() -> None:
    # Column 0: Invariant 'H' across 4 sequences -> H=0.0, Conservation=1.0, Consensus='H'
    # Column 1: 3 'A', 1 'V' (75% A) -> Consensus='a' (>=50% and <80%)
    # Column 2: 2 'A', 2 'V' (50% A) -> H=1.0 bit, Conservation = 1 - 1/log2(20)
    # Column 3: 4 distinct hydrophobic ('I', 'L', 'V', 'F') -> 25% each -> H=2.0 bits, Consensus='+'
    # Column 4: 4 unrelated ('A', 'D', 'K', 'C') -> 25% each -> Consensus='.'
    # Column 5: All gaps '-' -> H=log2(20), Conservation=0.0, GapRate=1.0, Consensus='-'
    records = [
        ("s1", "s1", "HAAIA-"),
        ("s2", "s2", "HAALD-"),
        ("s3", "s3", "HAVVK-"),
        ("s4", "s4", "HVVFC-"),
    ]
    cols, consensus, invariant_count = compute_column_metrics(records)

    assert invariant_count == 1
    assert consensus == "Haa+.-"

    # Column 0 (Invariant H)
    assert cols[0]["shannon_entropy"] == 0.0
    assert cols[0]["conservation_score"] == 1.0
    assert cols[0]["is_invariant"] is True
    assert cols[0]["consensus_aa"] == "H"

    # Column 2 (2 A, 2 V -> 1.0 bit entropy)
    assert math.isclose(cols[2]["shannon_entropy"], 1.0, abs_tol=1e-4)
    expected_cons_col2 = round(1.0 - (1.0 / LOG2_20), 4)
    assert math.isclose(cols[2]["conservation_score"], expected_cons_col2, abs_tol=1e-4)

    # Column 5 (All gaps)
    assert cols[5]["gap_rate"] == 1.0
    assert cols[5]["conservation_score"] == 0.0
    assert cols[5]["consensus_aa"] == "-"


def test_four_identity_metrics_definitions() -> None:
    # Sequence A: --ACDEFG-- (unaligned len = 6, aligned len L = 10, nongap bounds 2..7)
    # Sequence B: MKACDWFG-- (unaligned len = 8, aligned len L = 10, nongap bounds 0..7)
    # Overlap region between A and B: start=max(2,0)=2, end=min(7,7)=7 -> 6 cols (terminal_gaps = 4)
    # Matches between A and B in cols 2..7: A, C, D, F, G = 5 matches (E vs W mismatch)
    records = [
        ("seqA", "seqA", "--ACDEFG--"),
        ("seqB", "seqB", "MKACDWFG--"),
    ]
    id_mats = compute_identity_matrices(records)

    # Global Identity: 5 / 10 = 50.0%
    assert id_mats["global"][0][1] == 50.0
    # Coverage Identity: 5 / min(6, 8) = 5 / 6 = 83.33%
    assert id_mats["coverage"][0][1] == 83.33
    # Overlap Identity: 5 / (10 - 4) = 5 / 6 = 83.33%
    assert id_mats["overlap"][0][1] == 83.33


def test_feature_coordinate_mapping_and_edge_cases() -> None:
    # seq1 has leading gap and internal gap: "-M-ACDEF"
    # Unaligned pos 1 = 'M' -> col index 1 (position 2)
    # Unaligned pos 2 = 'A' -> col index 3 (position 4)
    # Unaligned pos 4 = 'D' -> col index 5 (position 6)
    records = [
        ("sp|P12345|REF_SEQ", "sp|P12345|REF_SEQ", "-M-ACDEF"),
        ("sp|P67890|HOMOLOG", "sp|P67890|HOMOLOG", "MMKACEEF"),
    ]
    cols, _, _ = compute_column_metrics(records)
    spec = load_features_spec(
        json.dumps(
            {
                "reference_id": "P12345",
                "features": [
                    {"name": "Initiator Met", "position": 1, "type": "site"},
                    {"name": "Catalytic Asp", "position": 4, "type": "active_site"},
                    {"name": "Out of Bounds", "position": 99, "type": "invalid"},
                ],
            }
        )
    )
    projected = project_functional_features(records, cols, spec)
    assert projected["resolved_reference_id"] == "sp|P12345|REF_SEQ"
    mapped = projected["mapped_features"]
    assert len(mapped) == 3

    # Feature 1: Met at unaligned pos 1 -> col index 1 (pos 2), invariant M
    assert mapped[0]["status"] == "mapped"
    assert mapped[0]["alignment_column_index"] == 1
    assert mapped[0]["alignment_column_position"] == 2
    assert mapped[0]["reference_aa"] == "M"
    assert mapped[0]["is_invariant"] is True
    assert mapped[0]["conservation_state"] == "invariant"

    # Feature 2: Asp at unaligned pos 4 -> col index 5 (pos 6), D vs E
    assert mapped[1]["status"] == "mapped"
    assert mapped[1]["alignment_column_index"] == 5
    assert mapped[1]["alignment_column_position"] == 6
    assert mapped[1]["reference_aa"] == "D"
    assert mapped[1]["residues_across_msa"]["sp|P67890|HOMOLOG"] == "E"

    # Feature 3: Out of bounds position 99 -> gracefully marked unmapped
    assert mapped[2]["status"] == "unmapped"
    assert mapped[2]["alignment_column_index"] is None


def test_newick_parser_and_tree_svg() -> None:
    newick = "(((A:0.15,B:0.20):0.05,C:0.30):0.10,(D:0.25,E:0.35):0.08);"
    tree = parse_newick(newick)
    layout = compute_tree_layout(tree)
    assert layout["num_leaves"] == 5
    assert layout["leaves"] == ["A", "B", "C", "D", "E"]
    svg = render_tree_svg(newick)
    assert "<svg" in svg
    assert 'data-seq-id="A"' in svg
    assert 'data-seq-id="E"' in svg


def test_color_schemes_and_alignment_svg() -> None:
    for scheme in ("Semantic", "ClustalX", "Zappo", "Taylor", "Hydrophobicity", "Monochromatic"):
        assert scheme in COLOR_PALETTES
        color = get_residue_color("H", scheme=scheme)
        assert color.startswith("#") and len(color) == 7

    assert get_conservation_bar_color(0.90) == "#059669"
    assert get_conservation_bar_color(0.55) == "#0D9488"
    assert get_conservation_bar_color(0.30) == "#D97706"
    assert get_conservation_bar_color(0.10) == "#E11D48"

    info = extract_accession_and_label("sp|P69905|HBA_HUMAN")
    assert info["accession"] == "P69905"
    assert info["name"] == "HBA_HUMAN"

    assert get_identity_cell_color(0.0, theme="light") == "#FFFFFF"
    assert get_identity_cell_color(0.0, theme="dark") == "#16171D"
    assert get_identity_cell_color(100.0, theme="light") == "#E11D48"


def test_license_guard_creation(tmp_path: Path) -> None:
    lic_path = ensure_license_guard(workspace_root=tmp_path)
    assert lic_path.is_file()
    text = lic_path.read_text(encoding="utf-8")
    assert "https://www.ebi.ac.uk/about/terms-of-use/" in text
    assert "Timestamp:" in text


def test_mock_ebi_submission_and_polling() -> None:
    class MockResponse:
        def __init__(self, status_code: int, text: str) -> None:
            self.status_code = status_code
            self.text = text

        def raise_for_status(self) -> None:
            if self.status_code >= 400:
                raise MSAApiError(f"HTTP {self.status_code}")

    class MockHttpClient:
        def __init__(self) -> None:
            self.status_calls = 0

        def post(self, url: str, data: dict) -> MockResponse:
            assert url.endswith("/run")
            assert data["email"] == "test@example.org"
            return MockResponse(200, "clustalo-R20261005-123456")

        def get(self, url: str) -> MockResponse:
            if "/status/" in url:
                self.status_calls += 1
                if self.status_calls == 1:
                    return MockResponse(200, "RUNNING")
                return MockResponse(200, "FINISHED")
            if url.endswith("/fa"):
                return MockResponse(200, ">s1\nACDEFG\n>s2\nACDEFG\n")
            if url.endswith("/pim"):
                return MockResponse(200, "1: s1 100.00 100.00\n2: s2 100.00 100.00\n")
            if url.endswith("/phylotree"):
                return MockResponse(200, "(s1:0.01,s2:0.01);")
            return MockResponse(404, "Not found")

    client = MockHttpClient()
    fa, pim, tree = submit_and_poll_ebi(
        raw_fasta=">s1\nACDEFG\n>s2\nACDEFG\n",
        email="test@example.org",
        http_client=client,
        poll_interval=0.01,
    )
    assert client.status_calls == 2
    assert ">s1" in fa
    assert "100.00" in pim
    assert "s1:0.01" in tree


def test_fasta_bom_duplicates_gap_only_and_non_iupac_guards(tmp_path: Path) -> None:
    # UTF-8 BOM FASTA succeeds cleanly across validation and analysis
    bom_fa = tmp_path / "bom.fasta"
    bom_fa.write_bytes("\ufeff>seq1\nACDEFG\n>seq2\nACDEFG\n".encode("utf-8"))
    _, records = validate_input_fasta(bom_fa)
    assert [r[0] for r in records] == ["seq1", "seq2"]
    metrics = analyze_alignment(bom_fa)
    assert metrics["summary"]["num_sequences"] == 2

    # Duplicate sequence IDs rejected by both input and aligned validators
    dup_fa = tmp_path / "dup.fasta"
    dup_fa.write_text(">dup\nACDEFG\n>dup\nVCDEFG\n", encoding="utf-8")
    with pytest.raises(MSAValidationError, match="Duplicate sequence identifier"):
        validate_input_fasta(dup_fa)
    with pytest.raises(MSAValidationError, match="Duplicate sequence identifier"):
        validate_aligned_records([("dup", "dup", "ACDEFG"), ("dup", "dup", "VCDEFG")])

    # Non-IUPAC characters rejected by both input and aligned validators
    bad_chars_fa = tmp_path / "badchars.fasta"
    bad_chars_fa.write_text(">s1\nACD123<script>\n>s2\nACDEFG\n", encoding="utf-8")
    with pytest.raises(MSAValidationError, match="non-IUPAC"):
        validate_input_fasta(bad_chars_fa)
    with pytest.raises(MSAValidationError, match="non-IUPAC"):
        validate_aligned_records([("s1", "s1", "ACD12!"), ("s2", "s2", "ACDEFG")])

    # Gap-only aligned sequence rejected (matches metrics_schema.json minimum 1)
    with pytest.raises(MSAValidationError, match="only gap characters"):
        validate_aligned_records([("s1", "s1", "------"), ("s2", "s2", "ACDEFG")])


def test_non_standard_iupac_column_invariance_consistency() -> None:
    records = [
        ("s1", "s1", "XUAA"),
        ("s2", "s2", "XUAA"),
    ]
    cols, _, invariant_count = compute_column_metrics(records)
    assert cols[0]["conservation_score"] == 0.0
    assert cols[0]["is_invariant"] is False
    assert cols[1]["conservation_score"] == 0.0
    assert cols[1]["is_invariant"] is False
    assert cols[2]["is_invariant"] is True
    assert invariant_count == 2


def test_features_bool_null_nondict_and_long_json_edge_cases() -> None:
    # Long non-'{' JSON array does not crash Path.is_file() with ENAMETOOLONG
    long_array_json = "[" + ",".join(["1"] * 250) + "]"
    with pytest.raises(MSAValidationError, match="root must be an object"):
        load_features_spec(long_array_json)

    records = [("s1", "s1", "ACDEF"), ("s2", "s2", "ACDEF")]
    cols, _, _ = compute_column_metrics(records)

    # reference_id: null resolves to first sequence instead of string "None"
    # position: true (bool) is rejected as invalid, not mapped to residue 1
    spec = {
        "reference_id": None,
        "features": [
            {"name": "Bool Pos", "position": True},
            {"name": "Valid Pos", "position": 2},
        ],
    }
    projected = project_functional_features(records, cols, spec)
    assert projected["resolved_reference_id"] == "s1"
    assert projected["mapped_features"][0]["status"] == "unmapped"
    assert projected["mapped_features"][0]["alignment_column_index"] is None
    assert projected["mapped_features"][1]["status"] == "mapped"
    assert projected["mapped_features"][1]["alignment_column_position"] == 2

    # Non-dict feature entries fail closed instead of being silently dropped
    with pytest.raises(MSAValidationError, match="must be a JSON object"):
        project_functional_features(records, cols, {"reference_id": "s1", "features": ["bad"]})


def test_pim_parser_validation_and_reordering(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        parse_pim_file(tmp_path / "missing.pim")

    # Non-numeric token in Clustal PIM fails closed
    jagged_pim = tmp_path / "bad.pim"
    jagged_pim.write_text("1: s1 100.00 NOT_A_NUM\n2: s2 50.00 100.00\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Non-numeric PIM entry"):
        parse_pim_file(jagged_pim)

    # Reordered PIM aligns cleanly to target sequence order
    reordered_pim = tmp_path / "reordered.json"
    reordered_pim.write_text(
        json.dumps(
            {
                "sequence_ids": ["s2", "s1"],
                "matrix": [[100.0, 25.0], [25.0, 100.0]],
            }
        ),
        encoding="utf-8",
    )
    parsed = parse_pim_file(reordered_pim)
    assert parsed is not None
    aligned = validate_and_align_pim(parsed, ["s1", "s2"])
    assert aligned == [[100.0, 25.0], [25.0, 100.0]]

    # Mismatched dimensions / IDs fail closed
    with pytest.raises(ValueError, match="do not match"):
        validate_and_align_pim(parsed, ["s1", "s2", "s3"])


def test_newick_quoting_roundtrip_validation_and_deep_caterpillar() -> None:
    special_ids = ["pdb:1A2B", "seq(1),a'b", "plain_id"]
    mat = [
        [100.0, 60.0, 20.0],
        [60.0, 100.0, 20.0],
        [20.0, 20.0, 100.0],
    ]
    nwk = build_newick_from_pim(special_ids, mat)
    parsed = parse_newick(nwk)
    layout = compute_tree_layout(parsed)
    assert set(layout["leaves"]) == set(special_ids)
    assert "pdb:1A2B" in layout["leaves"]
    assert "seq(1),a'b" in layout["leaves"]

    # Unbalanced parens and unterminated quotes fail closed
    with pytest.raises(ValueError, match="Unmatched"):
        parse_newick("((A:0.1,B:0.2):0.1;")
    with pytest.raises(ValueError, match="Unmatched"):
        parse_newick("(A:0.1,B:0.2));")
    with pytest.raises(ValueError, match="Unterminated"):
        parse_newick("('unterminated:0.1,B:0.2);")

    # 1,500-leaf caterpillar tree (exceeds default recursion limit 1,000) succeeds iteratively
    n_leaves = 1500
    caterpillar = "L0:0.01"
    for idx in range(1, n_leaves):
        caterpillar = f"({caterpillar},L{idx}:0.01):0.01"
    caterpillar += ";"
    tree = parse_newick(caterpillar)
    cat_layout = compute_tree_layout(tree)
    assert cat_layout["num_leaves"] == n_leaves
    svg = render_tree_svg(caterpillar)
    assert 'data-seq-id="L0"' in svg
    assert f'data-seq-id="L{n_leaves - 1}"' in svg


def test_ebi_validation_nan_unknown_status_and_html200_rejected() -> None:
    with pytest.raises(ValueError, match="finite positive"):
        PoliteHttpClient(qps=float("nan"))
    with pytest.raises(ValueError, match="finite positive"):
        PoliteHttpClient(timeout=float("inf"))
    with pytest.raises(ValueError, match="finite positive"):
        PoliteHttpClient(qps=True)  # type: ignore[arg-type]

    class FakeResp:
        def __init__(self, status_code: int, text: str) -> None:
            self.status_code = status_code
            self.text = text

        def raise_for_status(self) -> None:
            if self.status_code >= 400:
                raise MSAApiError(f"HTTP {self.status_code}")

    # NaN poll_interval / timeout_seconds rejected
    with pytest.raises(ValueError, match="finite positive"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", poll_interval=float("nan"))

    # Invalid job_id (HTML error page with HTTP 200) rejected
    class BadJobClient:
        def post(self, url: str, data: dict) -> FakeResp:
            return FakeResp(200, "<html>503 Maintenance</html>")

    with pytest.raises(MSAApiError, match="invalid job_id"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=BadJobClient(), poll_interval=0.01)

    # Unknown status fails closed immediately without polling until timeout
    class UnknownStatusClient:
        def __init__(self) -> None:
            self.calls = 0

        def post(self, url: str, data: dict) -> FakeResp:
            return FakeResp(200, "clustalo-R2026-1")

        def get(self, url: str) -> FakeResp:
            self.calls += 1
            return FakeResp(200, "<html>503</html>")

    unk_client = UnknownStatusClient()
    with pytest.raises(MSAApiError, match="unexpected status"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=unk_client, poll_interval=0.01)
    assert unk_client.calls == 1

    # HTTP 200 HTML alignment body rejected even when pim & phylotree are non-empty
    class HtmlAlignmentClient:
        def post(self, url: str, data: dict) -> FakeResp:
            return FakeResp(200, "clustalo-R2026-2")

        def get(self, url: str) -> FakeResp:
            if "/status/" in url:
                return FakeResp(200, "FINISHED")
            if url.endswith("/fa"):
                return FakeResp(200, "<html><body>Service Unavailable</body></html>")
            if url.endswith("/pim"):
                return FakeResp(200, "1: s1 100.00 50.00\n2: s2 50.00 100.00\n")
            if url.endswith("/phylotree"):
                return FakeResp(200, "(s1:0.1,s2:0.1);")
            return FakeResp(404, "Not found")

    with pytest.raises(MSAApiError, match="malformed aligned FASTA"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=HtmlAlignmentClient(), poll_interval=0.01)


def test_license_guard_dry_run_and_readonly_workspace(tmp_path: Path) -> None:
    dry_root = tmp_path / "dry_root"
    dry_root.mkdir()
    ensure_license_guard(workspace_root=dry_root, allow_write=False)
    assert not (dry_root / ".licenses").exists()

    ro_root = tmp_path / "ro_root"
    ro_root.mkdir()
    os.chmod(ro_root, 0o555)
    try:
        lic_path = ensure_license_guard(workspace_root=ro_root, allow_write=True)
        assert lic_path.name == "protein_sequence_msa_visualize_LICENSE.txt"
    finally:
        os.chmod(ro_root, 0o755)


def test_parse_env_file_bom_inline_comments_and_quotes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    env_file = tmp_path / ".env"
    env_file.write_bytes(
        (
            "\ufeffUSER_EMAIL=bom@example.org  # contact email\n"
            "QUOTED_HASH=\"user#1@example.org\" # comment after quote\n"
            "SINGLE_Q='single@example.org'\n"
            "UNBALANCED=\"keep_me\n"
        ).encode("utf-8")
    )
    for k in ("USER_EMAIL", "QUOTED_HASH", "SINGLE_Q", "UNBALANCED"):
        monkeypatch.delenv(k, raising=False)

    _parse_env_file(env_file)
    assert os.environ["USER_EMAIL"] == "bom@example.org"
    assert os.environ["QUOTED_HASH"] == "user#1@example.org"
    assert os.environ["SINGLE_Q"] == "single@example.org"
    assert os.environ["UNBALANCED"] == '"keep_me'


def test_dashboard_xss_escaping_falsy_zero_and_csv_quoting(tmp_path: Path) -> None:
    xss_id = "s1'tabindex='0'autofocus='1'onfocus='alert(1)"
    script_id = "s2</script><!--"
    aln_path = tmp_path / "adv.fa"
    # Column 0 is all 'X' (conservation_score == 0.0); sequences have 0.0% coverage identity on cols 1..2
    aln_path.write_text(
        f">{xss_id}\n-AC\n>{script_id}\nXWD\n",
        encoding="utf-8",
    )
    metrics_path = tmp_path / "metrics.json"
    analyze_alignment(
        alignment_path=aln_path,
        features_arg=json.dumps(
            {
                "reference_id": script_id,
                "features": [{"name": "Zero Cons Site", "position": 1}],
            }
        ),
        output_json_path=metrics_path,
    )
    out_html = tmp_path / "dashboard.html"
    compile_dashboard(
        alignment_path=aln_path,
        metrics_path=metrics_path,
        output_html_path=out_html,
        title="XSS & Zero-Score Test",
        execution_mode="mock",
    )
    html_text = out_html.read_text(encoding="utf-8")

    # Embedded JSON must escape <, >, & so </script> and <!-- cannot break out
    data_match = re.search(
        r'<script id="msa-data" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert data_match is not None
    raw_json_block = data_match.group(1)
    assert "</script>" not in raw_json_block
    assert "<!--" not in raw_json_block
    payload = json.loads(raw_json_block)
    assert payload["execution_mode"] == "mock"
    assert payload["features"]["mapped_features"][0]["column_conservation"] == 0.0
    assert payload["identity_matrices"]["coverage"][0][1] == 0.0

    # Verify JS syntax and runtime helpers via Node.js if available
    script_match = re.findall(r"<script>(.*?)</script>", html_text, flags=re.DOTALL)
    assert script_match
    js_code = script_match[-1]
    assert "feat.column_conservation || 1.0" not in js_code
    assert "(mat[i] && mat[i][j]) ? mat[i][j] : 18.0" not in js_code
    assert "replace(/'/g, \"&#39;\")" in js_code

    node_bin = shutil.which("node")
    if node_bin:
        chk = subprocess.run(
            [node_bin, "--check", "--input-type=commonjs"],
            input=js_code,
            text=True,
            capture_output=True,
            timeout=15,
            check=False,
        )
        assert chk.returncode == 0, chk.stderr

        # Extract the actual emitted escapeHtml and csvCell functions from js_code and test them
        esc_fn = re.search(r"function escapeHtml\(val\)\s*\{.*?\n  \}", js_code, flags=re.DOTALL)
        csv_fn = re.search(r"function csvCell\(val\)\s*\{.*?\n  \}", js_code, flags=re.DOTALL)
        assert esc_fn is not None and csv_fn is not None
        probe_js = (
            esc_fn.group(0) + "\n"
            + csv_fn.group(0) + "\n"
            + "const esc = escapeHtml(\"s1'tabindex='0'autofocus='1'\");\n"
            + "if (esc.includes(\"'\") || !esc.includes('&#39;')) process.exit(2);\n"
            + "if (csvCell('a,b\"c') !== '\"a,b\"\"c\"') process.exit(3);\n"
            + "if (/^\\/(?!\\/)/.test('https://evil.example/sse')) process.exit(4);\n"
            + "if (/^\\/(?!\\/)/.test('//evil.example/sse')) process.exit(5);\n"
            + "if (!/^\\/(?!\\/)/.test('/events')) process.exit(6);\n"
        )
        run_probe = subprocess.run(
            [node_bin, "-e", probe_js],
            text=True,
            capture_output=True,
            timeout=15,
            check=False,
        )
        assert run_probe.returncode == 0, run_probe.stderr


def test_windows_theme_registry_path_and_svg_hit_coord_helper(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sys
    import types

    seen_keys: list[str] = []

    class _FakeKey:
        def __enter__(self) -> "_FakeKey":
            return self

        def __exit__(self, *args: object) -> None:
            return None

    fake_winreg = types.SimpleNamespace(
        HKEY_CURRENT_USER=object(),
        OpenKey=lambda root, subkey: (seen_keys.append(subkey) or _FakeKey()),
        QueryValueEx=lambda key, name: (0, 4),
    )
    with monkeypatch.context() as mp:
        mp.setattr(sys, "platform", "win32")
        mp.setitem(sys.modules, "winreg", fake_winreg)
        assert detect_host_system_theme() == "dark"
    assert seen_keys == [r"Software\Microsoft\Windows\CurrentVersion\Themes\Personalize"]

    # Verify clientToSvgPoint handles xMidYMid meet horizontal letterboxing accurately
    node_bin = shutil.which("node")
    if node_bin:
        from scripts.generate_dashboard import _build_dashboard_js

        js_code = _build_dashboard_js()
        fn_match = re.search(
            r"function clientToSvgPoint\(svgEl, clientX, clientY, vbW, vbH\)\s*\{.*?\n  \}",
            js_code,
            flags=re.DOTALL,
        )
        assert fn_match is not None
        probe = (
            fn_match.group(0)
            + "\n"
            + "const fakeSvg = { getBoundingClientRect: () => ({ left: 100, top: 50, width: 800, height: 440 }) };\n"
            + "const p = clientToSvgPoint(fakeSvg, 180, 50, 640, 440);\n"
            + "if (Math.abs(p.x - 0) > 1e-6 || Math.abs(p.y - 0) > 1e-6 || Math.abs(p.scale - 1) > 1e-6) process.exit(2);\n"
        )
        chk = subprocess.run([node_bin, "-e", probe], text=True, capture_output=True, timeout=15, check=False)
        assert chk.returncode == 0, chk.stderr


def test_degenerate_newick_directory_guards_and_unmapped_feature_parity(tmp_path: Path) -> None:
    # Degenerate Newick strings yield 0 real leaves and fail closed when require_leaves=True
    for empty_nwk in (";", "();"):
        nwk_file = tmp_path / "empty.dnd"
        nwk_file.write_text(empty_nwk, encoding="utf-8")
        layout = compute_tree_layout(parse_newick(empty_nwk))
        assert layout["leaves"] == []
        with pytest.raises(ValueError, match="contains no leaves"):
            load_newick_file(nwk_file, require_leaves=True)

    # Directory paths fail closed cleanly across file loaders
    sub_dir = tmp_path / "a_directory"
    sub_dir.mkdir()
    with pytest.raises(MSAValidationError, match="not a regular file"):
        validate_input_fasta(sub_dir)
    with pytest.raises(FileNotFoundError, match="directory"):
        analyze_alignment(sub_dir)
    with pytest.raises(MSAValidationError, match="directory"):
        load_features_spec(str(sub_dir))
    with pytest.raises(FileNotFoundError, match="directory"):
        parse_pim_file(sub_dir)
    with pytest.raises(FileNotFoundError, match="directory"):
        load_newick_file(sub_dir)

    # Unmapped features on unresolved reference keep full schema and avoid "None" stringification
    records = [("s1", "s1", "ACDEF"), ("s2", "s2", "ACDEF")]
    cols, _, _ = compute_column_metrics(records)
    projected = project_functional_features(
        records,
        cols,
        {
            "reference_id": "NO_SUCH_REF",
            "features": [{"name": None, "type": None, "description": None, "position": 2}],
        },
    )
    unmapped = projected["mapped_features"][0]
    assert unmapped["status"] == "unmapped"
    assert unmapped["name"] == "Unnamed Feature"
    assert unmapped["type"] == "functional_site"
    assert unmapped["description"] == ""
    assert unmapped["conservation_state"] == "unmapped"
    assert unmapped["residues_across_msa"] == {}


def test_ebi_http_error_wrapping_dotenv_bom_and_metrics_validation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import scripts.msa_align as msa_align_mod
    import scripts.visualize_alignment as vis_aln_mod

    # Tuple import is present in visualize_alignment
    assert hasattr(vis_aln_mod, "Tuple")

    # Third-party HTTPError and status_code>=400 responses wrap into MSAApiError
    class ThirdPartyErrResp:
        status_code = 503
        text = "Service Unavailable"

        def raise_for_status(self) -> None:
            raise RuntimeError("503 Server Error")

    class ErrClient:
        def post(self, url: str, data: dict) -> ThirdPartyErrResp:
            return ThirdPartyErrResp()

    with pytest.raises(MSAApiError, match="503 Server Error"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=ErrClient())

    class StatusOnlyErrResp:
        status_code = 500
        text = "Internal Error"

    class StatusOnlyClient:
        def post(self, url: str, data: dict) -> StatusOnlyErrResp:
            return StatusOnlyErrResp()

    with pytest.raises(MSAApiError, match="HTTP 500"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=StatusOnlyClient())

    # Duplicate sequence IDs in EBI /fa result fail closed with MSAApiError
    class DupFastaClient:
        def post(self, url: str, data: dict) -> object:
            return type("R", (), {"status_code": 200, "text": "clustalo-R2026-dup"})()

        def get(self, url: str) -> object:
            if "/status/" in url:
                return type("R", (), {"status_code": 200, "text": "FINISHED"})()
            return type("R", (), {"status_code": 200, "text": ">dup\nACD\n>dup\nACD\n"})()

    with pytest.raises(MSAApiError, match="Duplicate sequence identifier"):
        submit_and_poll_ebi(">s1\nACD\n>s2\nACD\n", "a@b.org", http_client=DupFastaClient())

    # load_user_email handles python-dotenv encoding="utf-8-sig" and swallows unreadable .env
    env_file = tmp_path / ".env"
    env_file.write_text("USER_EMAIL=bom@example.org\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("USER_EMAIL", raising=False)
    captured_kwargs: list[dict] = []

    def fake_dotenv_ok(path: Path, override: bool = False, encoding: str = "utf-8") -> bool:
        captured_kwargs.append({"override": override, "encoding": encoding})
        raise UnicodeDecodeError("utf-8", b"\xff", 0, 1, "bad byte")

    monkeypatch.setattr(msa_align_mod, "_dotenv_load", fake_dotenv_ok)
    assert load_user_email() is None
    assert captured_kwargs and captured_kwargs[0]["encoding"] == "utf-8-sig"

    # compile_dashboard rejects malformed metrics shapes and accepts null features cleanly
    aln_fa = tmp_path / "aln.fa"
    aln_fa.write_text(">s1\nACDEF\n>s2\nACDEF\n", encoding="utf-8")
    bad_metrics = tmp_path / "bad_metrics.json"
    bad_metrics.write_text(
        json.dumps({"summary": None, "sequences": ["bad"], "columns": [], "identity_matrices": {}}),
        encoding="utf-8",
    )
    with pytest.raises(MSAValidationError, match="summary"):
        compile_dashboard(aln_fa, bad_metrics, tmp_path / "out.html")

    good_metrics_path = tmp_path / "good_metrics.json"
    metrics_obj = analyze_alignment(aln_fa)
    metrics_obj["features"] = None
    good_metrics_path.write_text(json.dumps(metrics_obj), encoding="utf-8")
    out_html = tmp_path / "null_feat_dash.html"
    compile_dashboard(aln_fa, good_metrics_path, out_html, execution_mode="mock")
    assert out_html.is_file()

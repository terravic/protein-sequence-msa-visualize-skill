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
"""Quantitative Multiple Sequence Alignment (MSA) metrics and feature mapper.

Computes per-column Shannon entropy, normalized conservation scores, gap rates,
consensus sequences, four sequence identity definitions (Sequence Coverage,
Global Identity, Overlap Identity, Conservation Index), and projects 1-based
unaligned reference sequence feature coordinates onto aligned MSA columns.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import logging
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Tuple

try:
    from scripts.msa_align import (
        MSAValidationError,
        format_rel_path,
        parse_fasta_records,
        validate_protein_records,
    )
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from msa_align import (  # type: ignore
        MSAValidationError,
        format_rel_path,
        parse_fasta_records,
        validate_protein_records,
    )

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("analyze_msa")

STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_GAP_STRIP_CHARS = "-. "
GAP_CHARS = frozenset(_GAP_STRIP_CHARS)
LOG2_20 = math.log2(20.0)

BIOCHEMICAL_GROUPS: Dict[str, frozenset[str]] = {
    "hydrophobic": frozenset("AVLIMFWY"),
    "polar": frozenset("STNQ"),
    "acidic": frozenset("DE"),
    "basic": frozenset("KRH"),
    "special": frozenset("CGP"),
}


def validate_aligned_records(
    records: List[Tuple[str, str, str]]
) -> Tuple[int, int, List[Tuple[str, str, str]]]:
    """Verify >= 2 unique non-empty sequences with uniform aligned length L."""
    normalized = validate_protein_records(
        records,
        source_label="Aligned FASTA",
        require_uniform_length=True,
        gap_chars=GAP_CHARS,
        gap_only_message="Aligned sequence '{seq_id}' contains only gap characters (unaligned length 0).",
    )
    return len(normalized), len(normalized[0][2]), normalized


def _has_physicochemical_similarity(aa_counts: Counter[str], total_nongap: int) -> bool:
    """Return True if >= 50% of non-gap residues fall into a single biochemical class."""
    for group_set in BIOCHEMICAL_GROUPS.values():
        group_count = sum(cnt for aa, cnt in aa_counts.items() if aa in group_set)
        if (group_count / total_nongap) >= 0.50:
            return True
    return False


def compute_column_metrics(
    aligned_records: List[Tuple[str, str, str]]
) -> Tuple[List[Dict[str, Any]], str, int]:
    """Compute per-column Shannon entropy, conservation, gap rate, and consensus."""
    seqs = [seq for _, _, seq in aligned_records]
    num_seqs = len(seqs)
    gap_chars = GAP_CHARS
    std_aas = STANDARD_AMINO_ACIDS
    columns: List[Dict[str, Any]] = []
    consensus_chars: List[str] = []
    invariant_count = 0

    for col_idx, col in enumerate(zip(*seqs)):
        aa_counts: Counter[str] = Counter(col)
        gap_count = sum(aa_counts.pop(g, 0) for g in gap_chars)
        num_nongap = num_seqs - gap_count
        std_counts = [cnt for aa, cnt in aa_counts.items() if aa in std_aas]
        num_std = sum(std_counts)
        gap_rate = round(gap_count / num_seqs, 4)

        if num_std == 0:
            entropy = round(LOG2_20, 4)
            raw_conservation = 0.0
            conservation = 0.0
        else:
            raw_h = 0.0
            for count in std_counts:
                p_a = count / num_std
                raw_h -= p_a * math.log2(p_a)
            entropy = round(max(0.0, raw_h), 4)
            raw_cons = max(0.0, min(1.0, 1.0 - (raw_h / LOG2_20)))
            raw_conservation = round(raw_cons, 4)
            conservation = round(raw_cons * (1.0 - (gap_count / num_seqs)), 4)

        sorted_aa = sorted(aa_counts.items())
        if num_nongap == 0:
            modal_aa = "-"
            modal_freq = 0.0
            nongap_modal_freq = 0.0
            consensus_aa = "-"
            is_invariant = False
        else:
            # sorted_aa is alphabetical, so max() breaks count ties deterministically.
            modal_aa, modal_count = max(sorted_aa, key=lambda kv: kv[1])
            modal_freq = round(modal_count / num_seqs, 4)
            nongap_modal_freq = round(modal_count / num_nongap, 4)
            is_invariant = (gap_count == 0) and (num_std == num_seqs) and (modal_count == num_seqs)
            if is_invariant:
                invariant_count += 1

            if modal_freq >= 0.80:
                consensus_aa = modal_aa.upper()
            elif modal_freq >= 0.50:
                consensus_aa = modal_aa.lower()
            elif _has_physicochemical_similarity(aa_counts, num_nongap):
                consensus_aa = "+"
            else:
                consensus_aa = "."

        consensus_chars.append(consensus_aa)
        columns.append(
            {
                "index": col_idx,
                "position": col_idx + 1,
                "shannon_entropy": entropy,
                "conservation_score": conservation,
                "raw_conservation_score": raw_conservation,
                "gap_rate": gap_rate,
                "consensus_aa": consensus_aa,
                "modal_aa": modal_aa,
                "modal_frequency": modal_freq,
                "nongap_modal_frequency": nongap_modal_freq,
                "is_invariant": is_invariant,
                "aa_counts": dict(sorted_aa),
            }
        )

    return columns, "".join(consensus_chars), invariant_count


def _nongap_bounds(seq: str) -> Tuple[int, int, int]:
    """Return (first_nongap_idx, last_nongap_idx, unaligned_length) for aligned sequence."""
    stripped_left = seq.lstrip(_GAP_STRIP_CHARS)
    if not stripped_left:
        return -1, -1, 0
    seq_len = len(seq)
    first = seq_len - len(stripped_left)
    last = len(seq.rstrip(_GAP_STRIP_CHARS)) - 1
    unaligned_len = seq_len - sum(seq.count(ch) for ch in _GAP_STRIP_CHARS)
    return first, last, unaligned_len


def compute_identity_matrices(
    aligned_records: List[Tuple[str, str, str]]
) -> Dict[str, Any]:
    """Compute Global, Sequence Coverage, and Overlap identity matrices."""
    num_seqs = len(aligned_records)
    align_len = len(aligned_records[0][2])
    seq_ids = [sid for sid, _, _ in aligned_records]
    seqs = [seq for _, _, seq in aligned_records]
    bounds = [_nongap_bounds(seq) for seq in seqs]

    global_mat = [[0.0] * num_seqs for _ in range(num_seqs)]
    coverage_mat = [[0.0] * num_seqs for _ in range(num_seqs)]
    overlap_mat = [[0.0] * num_seqs for _ in range(num_seqs)]
    pairwise_details: List[Dict[str, Any]] = []

    gap_chars = GAP_CHARS
    denom_global = max(1, align_len)
    for i in range(num_seqs):
        global_mat[i][i] = 100.0
        coverage_mat[i][i] = 100.0
        overlap_mat[i][i] = 100.0
        first_i, last_i, len_i = bounds[i]
        seq_i = seqs[i]
        for j in range(i + 1, num_seqs):
            first_j, last_j, len_j = bounds[j]
            matches = 0
            internal_gaps = 0

            overlap_start = max(first_i, first_j) if (first_i >= 0 and first_j >= 0) else 0
            overlap_end = min(last_i, last_j) if (last_i >= 0 and last_j >= 0) else -1

            if overlap_end >= overlap_start:
                terminal_gaps = overlap_start + (align_len - 1 - overlap_end)
                overlap_len = align_len - terminal_gaps
                for ca, cb in zip(
                    seq_i[overlap_start : overlap_end + 1],
                    seqs[j][overlap_start : overlap_end + 1],
                ):
                    if ca in gap_chars or cb in gap_chars:
                        internal_gaps += 1
                    elif ca == cb:
                        matches += 1
            else:
                terminal_gaps = align_len
                overlap_len = 0

            global_id = round(100.0 * matches / denom_global, 2)
            min_len = min(len_i, len_j)
            coverage_id = round(100.0 * matches / min_len, 2) if min_len > 0 else 0.0
            overlap_id = (
                round(100.0 * matches / overlap_len, 2) if overlap_len > 0 else 0.0
            )

            global_mat[i][j] = global_mat[j][i] = global_id
            coverage_mat[i][j] = coverage_mat[j][i] = coverage_id
            overlap_mat[i][j] = overlap_mat[j][i] = overlap_id
            pairwise_details.append(
                {
                    "seq_a": seq_ids[i],
                    "seq_b": seq_ids[j],
                    "matches": matches,
                    "aligned_length": align_len,
                    "min_unaligned_length": min_len,
                    "overlap_length": overlap_len,
                    "terminal_gaps": terminal_gaps,
                    "internal_gaps": internal_gaps,
                    "global_identity": global_id,
                    "coverage_identity": coverage_id,
                    "overlap_identity": overlap_id,
                }
            )

    return {
        "sequence_ids": seq_ids,
        "global": global_mat,
        "coverage": coverage_mat,
        "overlap": overlap_mat,
        "pairwise_details": pairwise_details,
    }


def _resolve_reference_sequence(
    reference_id: str, aligned_records: List[Tuple[str, str, str]]
) -> Optional[Tuple[str, str, str]]:
    """Find reference sequence by exact ID, UniProt token, or case-insensitive substring."""
    ref_clean = reference_id.strip()
    if not ref_clean:
        return aligned_records[0] if aligned_records else None

    for rec in aligned_records:
        if rec[0] == ref_clean:
            return rec
    for rec in aligned_records:
        tokens = rec[0].split("|")
        if ref_clean in tokens:
            return rec
    ref_lower = ref_clean.lower()
    for rec in aligned_records:
        if ref_lower in rec[0].lower() or ref_lower in rec[1].lower():
            return rec
    return None


def _resolve_features_json_text(stripped: str) -> str:
    """Return raw JSON text from an inline JSON literal or an existing file path."""
    if stripped.startswith(("{", "[")):
        return stripped
    candidate_path = Path(stripped)
    try:
        if candidate_path.is_dir():
            raise MSAValidationError(
                f"Features path '{stripped}' is a directory, not a JSON file."
            )
        if not candidate_path.is_file():
            return stripped
    except OSError:
        return stripped
    try:
        return candidate_path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError as exc:
        raise MSAValidationError(
            f"Features file '{stripped}' is not valid UTF-8: {exc}"
        ) from exc
    except OSError as exc:
        raise MSAValidationError(
            f"Could not read features file '{stripped}': {exc}"
        ) from exc


def load_features_spec(features_arg: Optional[str]) -> Optional[Dict[str, Any]]:
    """Parse --features from either a JSON string or a JSON file path."""
    if not features_arg:
        return None
    stripped = features_arg.strip()
    if not stripped:
        return None

    raw_json = _resolve_features_json_text(stripped)
    try:
        parsed = json.loads(raw_json)
    except json.JSONDecodeError as exc:
        raise MSAValidationError(
            f"Invalid JSON provided to --features: {exc}"
        ) from exc

    if not isinstance(parsed, dict):
        raise MSAValidationError("--features JSON root must be an object.")
    return parsed


def _extract_feature_meta(feat: Dict[str, Any], default_name: str) -> Tuple[str, str, str]:
    """Return normalized (name, type, description) strings for a feature entry."""
    raw_name = feat.get("name")
    raw_type = feat.get("type")
    raw_desc = feat.get("description")
    return (
        default_name if raw_name is None else str(raw_name),
        "functional_site" if raw_type is None else str(raw_type),
        "" if raw_desc is None else str(raw_desc),
    )


def project_functional_features(
    aligned_records: List[Tuple[str, str, str]],
    columns: List[Dict[str, Any]],
    features_spec: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    """Map 1-based unaligned residue positions on a reference sequence to MSA columns."""
    if not features_spec:
        return {
            "reference_id": None,
            "resolved_reference_id": None,
            "mapped_features": [],
        }

    raw_ref = features_spec.get("reference_id")
    if raw_ref is not None and not isinstance(raw_ref, str):
        raise MSAValidationError("'reference_id' key in --features must be a string or null.")
    ref_query = "" if raw_ref is None else raw_ref.strip()

    raw_features = features_spec.get("features", [])
    if not isinstance(raw_features, list):
        raise MSAValidationError("'features' key in --features must be a list.")
    for idx, feat in enumerate(raw_features):
        if not isinstance(feat, dict):
            raise MSAValidationError(
                f"Feature entry at index {idx} in --features must be a JSON object."
            )

    def _unmapped_record(
        feat: Dict[str, Any],
        default_name: str,
        err_msg: str,
    ) -> Dict[str, Any]:
        name, feat_type, desc = _extract_feature_meta(feat, default_name)
        return {
            "name": name,
            "type": feat_type,
            "description": desc,
            "unaligned_position": feat.get("position"),
            "alignment_column_index": None,
            "alignment_column_position": None,
            "reference_aa": None,
            "column_conservation": None,
            "column_entropy": None,
            "is_invariant": False,
            "conservation_state": "unmapped",
            "status": "unmapped",
            "error": err_msg,
            "residues_across_msa": {},
        }

    resolved = _resolve_reference_sequence(ref_query, aligned_records)
    if resolved is None:
        err_msg = f"Reference sequence '{ref_query}' not found in alignment."
        return {
            "reference_id": ref_query,
            "resolved_reference_id": None,
            "mapped_features": [
                _unmapped_record(feat, "Unnamed Feature", err_msg)
                for feat in raw_features
            ],
        }

    ref_id, _, ref_aligned_seq = resolved
    # Build 1-based unaligned coordinate -> 0-based MSA column index lookup
    unaligned_to_col: Dict[int, int] = {}
    unaligned_counter = 0
    for col_idx, ch in enumerate(ref_aligned_seq):
        if ch not in GAP_CHARS:
            unaligned_counter += 1
            unaligned_to_col[unaligned_counter] = col_idx

    mapped_list: List[Dict[str, Any]] = []
    for feat in raw_features:
        pos = feat.get("position")
        if isinstance(pos, bool) or not isinstance(pos, int):
            mapped_list.append(
                _unmapped_record(
                    feat,
                    "Functional Site",
                    f"Invalid position {pos!r}: must be a positive integer.",
                )
            )
            continue
        if pos not in unaligned_to_col:
            mapped_list.append(
                _unmapped_record(
                    feat,
                    "Functional Site",
                    f"Position {pos} is out of bounds for reference '{ref_id}' "
                    f"(unaligned length {unaligned_counter}).",
                )
            )
            continue

        name, feat_type, desc = _extract_feature_meta(feat, "Functional Site")
        col_idx = unaligned_to_col[pos]
        col_meta = columns[col_idx]
        ref_aa = ref_aligned_seq[col_idx]
        residues_across = {
            sid: seq[col_idx] for sid, _, seq in aligned_records
        }

        if col_meta["is_invariant"]:
            cons_state = "invariant"
        elif col_meta["conservation_score"] >= 0.65:
            cons_state = "conserved"
        else:
            cons_state = "divergent"

        mapped_list.append(
            {
                "name": name,
                "type": feat_type,
                "description": desc,
                "unaligned_position": pos,
                "alignment_column_index": col_idx,
                "alignment_column_position": col_idx + 1,
                "reference_aa": ref_aa,
                "column_conservation": col_meta["conservation_score"],
                "column_entropy": col_meta["shannon_entropy"],
                "is_invariant": col_meta["is_invariant"],
                "conservation_state": cons_state,
                "status": "mapped",
                "residues_across_msa": residues_across,
            }
        )

    return {
        "reference_id": ref_query or ref_id,
        "resolved_reference_id": ref_id,
        "mapped_features": mapped_list,
    }


def analyze_alignment(
    alignment_path: Path,
    features_arg: Optional[str] = None,
    output_json_path: Optional[Path] = None,
) -> Dict[str, Any]:
    """Run full quantitative MSA analysis and return structured dictionary."""
    if alignment_path.is_dir():
        raise FileNotFoundError(f"Aligned FASTA path is a directory, not a file: {alignment_path}")
    try:
        raw_text = alignment_path.read_text(encoding="utf-8-sig")
    except (FileNotFoundError, IsADirectoryError) as exc:
        raise FileNotFoundError(f"Aligned FASTA file not found: {alignment_path}") from exc
    except UnicodeDecodeError as exc:
        raise MSAValidationError(
            f"Aligned FASTA file '{alignment_path.name}' is not valid UTF-8: {exc}"
        ) from exc
    raw_records = parse_fasta_records(raw_text)
    num_seqs, align_len, aligned_records = validate_aligned_records(raw_records)

    columns, consensus_seq, invariant_cols = compute_column_metrics(aligned_records)
    identity_matrices = compute_identity_matrices(aligned_records)
    features_spec = load_features_spec(features_arg)
    projected_features = project_functional_features(
        aligned_records, columns, features_spec
    )

    pairwise = identity_matrices["pairwise_details"]
    num_pairs = len(pairwise)
    sum_global = 0.0
    sum_coverage = 0.0
    sum_overlap = 0.0
    for pair in pairwise:
        sum_global += pair["global_identity"]
        sum_coverage += pair["coverage_identity"]
        sum_overlap += pair["overlap_identity"]
    mean_global = round(sum_global / num_pairs, 2)
    mean_coverage = round(sum_coverage / num_pairs, 2)
    mean_overlap = round(sum_overlap / num_pairs, 2)
    mean_cons = round(sum(c["conservation_score"] for c in columns) / align_len, 4)
    mean_gap = round(sum(c["gap_rate"] for c in columns) / align_len, 4)
    cons_index_pct = round(100.0 * invariant_cols / align_len, 2)

    sequences_meta = []
    for sid, desc, seq in aligned_records:
        gaps = seq.count("-") + seq.count(".") + seq.count(" ")
        sequences_meta.append(
            {
                "id": sid,
                "description": desc,
                "aligned_sequence": seq,
                "unaligned_length": align_len - gaps,
                "aligned_length": align_len,
                "gap_count": gaps,
            }
        )

    result = {
        "summary": {
            "num_sequences": num_seqs,
            "alignment_length": align_len,
            "invariant_columns": invariant_cols,
            "conservation_index": cons_index_pct,
            "conservation_index_ratio": round(invariant_cols / align_len, 4),
            "mean_conservation_score": mean_cons,
            "mean_gap_rate": mean_gap,
            "mean_global_identity": mean_global,
            "mean_coverage_identity": mean_coverage,
            "mean_overlap_identity": mean_overlap,
            "consensus_sequence": consensus_seq,
        },
        "sequences": sequences_meta,
        "columns": columns,
        "identity_matrices": identity_matrices,
        "features": projected_features,
    }

    if output_json_path is not None:
        output_json_path.parent.mkdir(parents=True, exist_ok=True)
        with output_json_path.open("w", encoding="utf-8") as fh:
            json.dump(result, fh, indent=2)
            fh.write("\n")
        logger.info("Saved MSA analytical metrics to %s", format_rel_path(output_json_path))

    return result


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Compute quantitative conservation, Shannon entropy, pairwise identity "
            "metrics, and functional feature coordinate projections from an aligned FASTA."
        )
    )
    parser.add_argument(
        "--alignment",
        type=Path,
        required=True,
        help="Path to aligned FASTA file.",
    )
    parser.add_argument(
        "--features",
        type=str,
        default=None,
        help="Optional JSON string or JSON file path specifying functional sites on a reference sequence.",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        required=True,
        help="Path to save computed analytical metrics in JSON format.",
    )
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        analyze_alignment(
            alignment_path=args.alignment,
            features_arg=args.features,
            output_json_path=args.output_json,
        )
        return 0
    except (FileNotFoundError, MSAValidationError, OSError) as exc:
        logger.error("%s", exc)
        return 1
    except Exception as exc:  # pragma: no cover
        logger.error("Unexpected error in analyze_msa: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())

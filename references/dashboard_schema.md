# Dashboard and Analytical Metrics JSON Schema Specification

This document defines the JSON contract produced by `scripts/analyze_msa.py` (`metrics.json`) and embedded inside `<script id="msa-data" type="application/json">` by `scripts/generate_dashboard.py`.

---

## 1. Top-Level `metrics.json` Contract

```json
{
  "summary": {
    "num_sequences": 5,
    "alignment_length": 165,
    "invariant_columns": 6,
    "conservation_index": 3.64,
    "conservation_index_ratio": 0.0364,
    "mean_conservation_score": 0.4278,
    "mean_gap_rate": 0.12,
    "mean_global_identity": 24.42,
    "mean_coverage_identity": 27.62,
    "mean_overlap_identity": 25.08,
    "consensus_sequence": "MV-LSPADKTNVKAAWGKVG..."
  },
  "sequences": [
    {
      "id": "sp|P69905|HBA_HUMAN",
      "description": "sp|P69905|HBA_HUMAN Hemoglobin subunit alpha OS=Homo sapiens",
      "aligned_sequence": "MV-LSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF-DLS-----HGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR------",
      "unaligned_length": 142,
      "aligned_length": 165,
      "gap_count": 23
    }
  ],
  "columns": [
    {
      "index": 0,
      "position": 1,
      "shannon_entropy": 0.0,
      "conservation_score": 1.0,
      "raw_conservation_score": 1.0,
      "gap_rate": 0.0,
      "consensus_aa": "M",
      "modal_aa": "M",
      "modal_frequency": 1.0,
      "nongap_modal_frequency": 1.0,
      "is_invariant": true,
      "aa_counts": {
        "M": 5
      }
    }
  ],
  "identity_matrices": {
    "sequence_ids": [
      "sp|P69905|HBA_HUMAN",
      "sp|P68871|HBB_HUMAN"
    ],
    "global": [
      [100.0, 38.18],
      [38.18, 100.0]
    ],
    "coverage": [
      [100.0, 44.37],
      [44.37, 100.0]
    ],
    "overlap": [
      [100.0, 39.62],
      [39.62, 100.0]
    ],
    "pairwise_details": [
      {
        "seq_a": "sp|P69905|HBA_HUMAN",
        "seq_b": "sp|P68871|HBB_HUMAN",
        "matches": 63,
        "aligned_length": 165,
        "min_unaligned_length": 142,
        "overlap_length": 159,
        "terminal_gaps": 6,
        "internal_gaps": 20,
        "global_identity": 38.18,
        "coverage_identity": 44.37,
        "overlap_identity": 39.62
      }
    ]
  },
  "features": {
    "reference_id": "sp|P69905|HBA_HUMAN",
    "resolved_reference_id": "sp|P69905|HBA_HUMAN",
    "mapped_features": [
      {
        "name": "Distal Histidine (E7)",
        "type": "active_site",
        "unaligned_position": 59,
        "alignment_column_index": 65,
        "alignment_column_position": 66,
        "reference_aa": "H",
        "column_conservation": 1.0,
        "column_entropy": 0.0,
        "is_invariant": true,
        "conservation_state": "invariant",
        "status": "mapped",
        "residues_across_msa": {
          "sp|P69905|HBA_HUMAN": "H",
          "sp|P68871|HBB_HUMAN": "H",
          "sp|P02144|MYG_HUMAN": "H",
          "sp|P02238|LGB1_SOYBN": "H",
          "sp|Q9NPG2|NGB_HUMAN": "H"
        }
      }
    ]
  }
}
```

---

## 2. Embedded Dashboard Data Payload (`#msa-data`)

When `scripts/generate_dashboard.py` compiles `dashboard.html`, it embeds a single JSON document inside `<script id="msa-data" type="application/json">` with the following top-level keys (also accepted incrementally via `window.MSA_DASHBOARD.applyStateUpdate(payload)` or SSE `msa_update` events):

| Key | Type | Description |
| :--- | :--- | :--- |
| `title` | `string` | Human-readable dashboard title. |
| `generated_at` | `string` | ISO 8601 UTC generation timestamp. |
| `system_theme` | `string` | Host operating system fallback theme (`"light"` or `"dark"`). |
| `summary` | `object` | Summary statistics from `metrics.json`. |
| `node_states` | `array` | Per-sequence semantic classification (`id`, `color`, `category`, `severity`, `max_pairwise_identity`). |
| `nodes_3d` | `array` | Deterministic 3D spring-embedded homology coordinates (`x`, `y`, `z`, `color`, `label`, `length`). |
| `validation_records` | `array` | Empirical workspace validation guards (`ALIGNMENT_PARITY`, `INVARIANT_SITES`, `FEATURE_PROJECTION`, `SOURCE_PROVENANCE`, `HOST_THEME_FALLBACK`). |
| `input_profiles` | `array` | Unaligned input sequence lengths, gap insertions, GRAVY hydropathy, and biochemical class percentages. |
| `sequences` | `array` | Ordered array of aligned sequence objects. |
| `columns` | `array` | Compact per-column tuples (`[index, position, shannon_entropy, conservation_score, gap_rate, consensus_aa, modal_aa, modal_frequency, is_invariant, aa_counts]`) normalized on load. |
| `identity_matrices` | `object` | `global`, `coverage`, `overlap`, and `external_pim` $N \times N$ matrices plus `pairwise_details`. |
| `features` | `object` | Reference coordinate mappings and per-sequence residue projections. |
| `phylotree` | `object` | Raw Newick string (`newick`) and parsed hierarchical tree layout (`layout`). |
| `color_palettes` | `object` | Biochemical color scheme dictionaries (`Semantic`, `ClustalX`, `Zappo`, `Taylor`, `Hydrophobicity`, `Monochromatic`). |
| `kyte_doolittle` | `object` | Kyte-Doolittle hydropathy score lookup table per amino acid. |
| `citations` | `array` | Mandatory academic citations (Sievers et al. 2011; Madeira et al. 2024; Goujon et al. 2010). |
| `disclaimer` | `string` | Scientific AS-IS disclaimer text. |

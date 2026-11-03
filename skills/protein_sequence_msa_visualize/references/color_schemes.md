# Biochemical Amino Acid Color Schemes Reference

This document specifies the hex color codes and physicochemical groupings implemented by `scripts/visualize_alignment.py` and rendered in `dashboard.html`.

---

## 1. Semantic Biochemical Palette (Default)

Maps side-chain physicochemical classes onto the five semantic data visualization tokens defined in `DESIGN.md` Section 5.

| Group | Amino Acids (1-Letter Codes) | Hex Color | Semantic Token |
| :--- | :--- | :--- | :--- |
| **Hydrophobic / Aromatic** | `A`, `I`, `L`, `M`, `F`, `W`, `V`, `Y` | `#0D9488` | Vibrant Teal |
| **Polar / Uncharged** | `N`, `Q`, `S`, `T` | `#059669` | Functional Emerald |
| **Basic (Positively Charged)** | `K`, `R`, `H` | `#4F46E5` | Vivid Indigo |
| **Acidic (Negatively Charged)** | `D`, `E` | `#E11D48` | Deep Rose |
| **Conformationally Special** | `C`, `G`, `P` | `#D97706` | Energetic Amber |
| **Gap / Unknown** | `-`, `.`, `X` | `#787774` | Muted Neutral |

---

## 2. ClustalX Palette

Groups amino acids by classical ClustalX side-chain physicochemical classes.

| Group | Amino Acids (1-Letter Codes) | Hex Color | Visual Hue |
| :--- | :--- | :--- | :--- |
| **Hydrophobic / Aliphatic** | `A`, `I`, `L`, `M`, `F`, `W`, `V` | `#1F77B4` | Blue |
| **Polar / Uncharged / Glycine** | `N`, `Q`, `S`, `T`, `G` | `#2CA02C` | Green |
| **Acidic (Negatively Charged)** | `D`, `E` | `#E377C2` | Magenta |
| **Basic (Positively Charged)** | `K`, `R` | `#D62728` | Red |
| **Cysteine / Proline** | `C`, `P` | `#FF7F0E` | Orange |
| **Aromatic / Histidine / Tyrosine** | `H`, `Y` | `#17BECF` | Cyan |
| **Gap / Unknown** | `-`, `.`, `X` | `#787774` | Muted Gray |

---

## 3. Zappo Palette

Highlights physicochemical classes for secondary structure and domain inspection.

| Group | Amino Acids (1-Letter Codes) | Hex Color | Visual Hue |
| :--- | :--- | :--- | :--- |
| **Aliphatic / Aromatic** | `I`, `L`, `V`, `A`, `M`, `F`, `W`, `Y` | `#FFA07A` | Light Salmon |
| **Positively Charged (Basic)** | `K`, `R`, `H` | `#4F46E5` | Vivid Indigo |
| **Negatively Charged (Acidic)** | `D`, `E` | `#E11D48` | Deep Rose |
| **Hydrophilic / Polar** | `S`, `T`, `N`, `Q` | `#059669` | Functional Emerald |
| **Conformationally Special** | `P`, `G` | `#D97706` | Energetic Amber |
| **Cysteine (Disulfide Capable)** | `C` | `#0D9488` | Vibrant Teal |
| **Gap / Unknown** | `-`, `.`, `X` | `#787774` | Muted Gray |

---

## 4. Taylor Palette

Assigns a distinct hue to each of the 20 standard amino acids ordered by steric and hydrophobic similarity (Taylor, 1997).

| Amino Acid | Name | Hex Color |
| :--- | :--- | :--- |
| `A` | Alanine | `#CCFF00` |
| `R` | Arginine | `#0000FF` |
| `N` | Asparagine | `#CC00FF` |
| `D` | Aspartic Acid | `#FF0000` |
| `C` | Cysteine | `#FFFF00` |
| `Q` | Glutamine | `#FF00CC` |
| `E` | Glutamic Acid | `#FF0066` |
| `G` | Glycine | `#FF9900` |
| `H` | Histidine | `#0066FF` |
| `I` | Isoleucine | `#66FF00` |
| `L` | Leucine | `#33FF00` |
| `K` | Lysine | `#6600FF` |
| `M` | Methionine | `#00FF00` |
| `F` | Phenylalanine | `#00FF66` |
| `P` | Proline | `#FFCC00` |
| `S` | Serine | `#FF3300` |
| `T` | Threonine | `#FF6600` |
| `W` | Tryptophan | `#00CCFF` |
| `Y` | Tyrosine | `#00FFCC` |
| `V` | Valine | `#99FF00` |
| `-` | Gap | `#787774` |

---

## 5. Kyte-Doolittle Hydrophobicity Scale

Maps each residue along a hydrophilic (Vivid Indigo, score `-4.5`) to hydrophobic (Deep Rose, score `+4.5`) gradient based on the Kyte and Doolittle (1982) hydropathy index.

| Amino Acid | Hydropathy Index | Hex Color | Polarity Regime |
| :--- | :--- | :--- | :--- |
| `I` | `+4.5` | `#E11D48` | Strongly Hydrophobic |
| `V` | `+4.2` | `#D9465F` | Strongly Hydrophobic |
| `L` | `+3.8` | `#D97706` | Strongly Hydrophobic |
| `F` | `+2.8` | `#DF8B16` | Moderately Hydrophobic |
| `C` | `+2.5` | `#E59F26` | Moderately Hydrophobic |
| `M` | `+1.9` | `#059669` | Weakly Hydrophobic |
| `A` | `+1.8` | `#0D9488` | Weakly Hydrophobic |
| `G` | `-0.4` | `#149E92` | Neutral |
| `T` | `-0.7` | `#2587A8` | Neutral / Weakly Polar |
| `S` | `-0.8` | `#3375BE` | Neutral / Weakly Polar |
| `W` | `-0.9` | `#3D67CD` | Neutral / Weakly Polar |
| `Y` | `-1.3` | `#455ADA` | Weakly Hydrophilic |
| `P` | `-1.6` | `#4A50E1` | Weakly Hydrophilic |
| `H` | `-3.2` | `#4F46E5` | Moderately Hydrophilic |
| `E` | `-3.5` | `#4F46E5` | Strongly Hydrophilic |
| `Q` | `-3.5` | `#4F46E5` | Strongly Hydrophilic |
| `D` | `-3.5` | `#4F46E5` | Strongly Hydrophilic |
| `N` | `-3.5` | `#4F46E5` | Strongly Hydrophilic |
| `K` | `-3.9` | `#4338CA` | Strongly Hydrophilic |
| `R` | `-4.5` | `#3730A3` | Strongly Hydrophilic |
| `-` | `0.0` | `#787774` | Gap |

---

## 6. Monochromatic Palette

Renders standard amino acids in `#787774` and gap/ambiguous characters in `#9A9895` so active-site or motif highlights stand out without residue background hue competition.

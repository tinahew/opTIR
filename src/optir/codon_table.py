"""Codon tables for E. coli expression optimization.

Based on Table 1 of Yin et al. (2014) BBRC 455: 198-204.
All codons are stored in RNA format (U instead of T).

The table follows E. coli codon usage preference:
- PREFERRED_CODONS: High-frequency codons used in the first enumeration pass.
- RARE_CODONS: Low-frequency codons excluded by default, used as fallback.
- ALL_CODONS: Union of preferred and rare codons for the second pass.
"""

from typing import List

# Preferred (high-frequency) codons for E. coli
# Source: Table 1 of Yin et al. (2014)
PREFERRED_CODONS: dict[str, list[str]] = {
    "F": ["UUU", "UUC"],
    "L": ["UUA", "UUG", "CUU", "CUG"],
    "I": ["AUU", "AUC"],
    "M": ["AUG"],
    "V": ["GUU", "GUC", "GUA", "GUG"],
    "S": ["UCU", "AGC", "AGU"],
    "P": ["CCU", "CCA", "CCG"],
    "T": ["ACU", "ACC", "ACA", "ACG"],
    "A": ["GCU", "GCC", "GCA", "GCG"],
    "Y": ["UAU", "UAC"],
    "H": ["CAU", "CAC"],
    "Q": ["CAA", "CAG"],
    "N": ["AAU", "AAC"],
    "K": ["AAA", "AAG"],
    "D": ["GAU", "GAC"],
    "E": ["GAA", "GAG"],
    "C": ["UGU", "UGC"],
    "W": ["UGG"],
    "R": ["CGU", "CGC"],
    "G": ["GGU", "GGC", "GGG"],
}

# Rare / non-preferred codons in E. coli
# These are excluded from the initial enumeration to avoid translation issues.
# Includes both truly rare codons (very low usage) and medium-frequency codons
# that were excluded from the paper's "appropriate codon" list.
#
# Source: Yin et al. (2014) Table 1 + E. coli codon usage tables
# - AGG/AGA/CGG: Arg rare codons (very low usage in E. coli)
# - CUA/CUC: Leu codons (CUA is rare, CUC is medium-frequency)
# - AUA: Ile rare codon
# - CCC: Pro rare codon
# - GGA: Gly rare codon
# - UCC/UCG: Ser medium-frequency codons (excluded from paper's preferred list)
RARE_CODONS: dict[str, list[str]] = {
    "F": [],
    "L": ["CUA", "CUC"],
    "I": ["AUA"],
    "M": [],
    "V": [],
    "S": ["UCC", "UCA", "UCG"],
    "P": ["CCC"],
    "T": [],
    "A": [],
    "Y": [],
    "H": [],
    "Q": [],
    "N": [],
    "K": [],
    "D": [],
    "E": [],
    "C": [],
    "W": [],
    "R": ["CGA", "AGG", "AGA", "CGG"],
    "G": ["GGA"],
}

# All codons = Preferred + Rare
ALL_CODONS: dict[str, list[str]] = {
    aa: PREFERRED_CODONS[aa] + RARE_CODONS.get(aa, [])
    for aa in PREFERRED_CODONS
}

# Standard genetic code mapping: codon (RNA) -> amino acid
CODON_TO_AA: dict[str, str] = {}
for aa, codons in ALL_CODONS.items():
    for codon in codons:
        CODON_TO_AA[codon] = aa


def get_codons(aa: str, allow_rare: bool = False) -> List[str]:
    """Get the list of codons for a given amino acid.

    Args:
        aa: Single-letter amino acid code.
        allow_rare: If True, include rare codons. Default is False
            (preferred codons only).

    Returns:
        List of RNA codons for the amino acid.

    Raises:
        ValueError: If the amino acid is not recognized.
    """
    aa = aa.upper()
    if aa not in PREFERRED_CODONS:
        raise ValueError(
            f"Unknown amino acid '{aa}'. "
            f"Valid codes: {sorted(PREFERRED_CODONS.keys())}"
        )
    if allow_rare:
        return ALL_CODONS[aa]
    return PREFERRED_CODONS[aa]


def count_codons(aa_seq: str, allow_rare: bool = False) -> int:
    """Count the total number of possible codon combinations for an AA sequence.

    The first amino acid (position 1, always M/AUG) is fixed and not counted.

    Args:
        aa_seq: Amino acid sequence.
        allow_rare: Whether to include rare codons.

    Returns:
        Total number of codon combinations for positions 2..N.
    """
    total = 1
    for aa in aa_seq[1:]:  # Skip position 1 (AUG is fixed)
        total *= len(get_codons(aa, allow_rare=allow_rare))
    return total

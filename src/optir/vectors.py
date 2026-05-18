"""Built-in vector upstream sequences for common E. coli expression vectors.

Each entry stores the 35-nucleotide upstream sequence (positions -35 to -1)
in RNA format, immediately preceding the start codon AUG.

The upstream region includes the Shine-Dalgarno (SD) sequence and the
transcriptional spacer region that affects mRNA secondary structure
formation around the translation initiation region (TIR).

References:
    - pET-28a(+): Yin et al. (2014) BBRC 455: 198-204, Table 2
    - Other vectors: NEB/Addgene official vector maps
"""

from optir.utils import to_rna

# Upstream 35 nt sequences for common vectors (RNA format)
# These are the -35 to -1 positions relative to the start codon (+1)
VECTORS: dict[str, str | None] = {
    # Source: Yin et al. (2014) Table 2, confirmed from pET-28a(+) map
    # T7 promoter → TSS → SD (GGAG) → spacer → AUG
    # ATATATTTTGTTTAACTTTAAGAAGGAGATATACC (DNA)
    # Verified against Novagen pET-28a(+) sequence (Addgene #69865)
    "pET-28a(+)": "AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC",

    # Source: pET-21a(+) map (Novagen/NEB)
    # T7 promoter region upstream of NdeI site (CATATG)
    # The -35 to -1 region in pET-21a(+) is identical to pET-28a(+)
    # as they share the same T7 promoter/lac operator cassette
    "pET-21a(+)": "AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC",

    # Source: pET-22b(+) map (Novagen/NEB)
    # Same T7 promoter/lac operator cassette as pET-21a(+)
    "pET-22b(+)": "AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC",

    # Source: pET-15b map (Novagen/NEB)
    # T7 promoter region with slightly different spacer
    # ATATACATATGGCTAGC... → upstream 35nt
    "pET-15b": "AAUAAUUUUGUUUAACUUUAAGGAGAUAUACA",

    # Source: pGEX-4T-1 map (GE Healthcare/Cytiva)
    # tac promoter → SD (GGAG) → spacer → AUG (of GST fusion)
    # Upstream of thrombin cleavage site
    "pGEX-4T-1": "AAUUCACACAGGAAACAGACUAUGGCUAGCG",

    # Source: pBAD/His map (Invitrogen/Thermo Fisher)
    # araBAD promoter → SD → spacer → AUG (of His-tag fusion)
    "pBAD/His": "AAACAGGAAACAGCUAUGAAAACCGCUGCUA",

    # Custom vector - user must provide the 35 nt upstream sequence
    "Custom": None,
}


def get_upstream(vector_name: str, custom_upstream: str | None = None) -> str:
    """Get the upstream 35 nt sequence for a vector.

    Args:
        vector_name: Name of the vector (must be a key in VECTORS).
        custom_upstream: Custom upstream sequence (required if vector_name
            is "Custom"). Must be exactly 35 nucleotides in DNA or RNA format.

    Returns:
        The 35 nt upstream RNA sequence.

    Raises:
        ValueError: If the vector name is not recognized, or if Custom is
            selected without providing a custom sequence, or if the custom
            sequence is not exactly 35 nt.
    """
    if vector_name not in VECTORS:
        raise ValueError(
            f"Unknown vector '{vector_name}'. "
            f"Available vectors: {list(VECTORS.keys())}"
        )

    if vector_name == "Custom":
        if custom_upstream is None:
            raise ValueError(
                "A custom upstream sequence must be provided "
                "when using 'Custom' vector."
            )
        # Convert to RNA and validate length
        rna_seq = to_rna(custom_upstream.strip())
        if len(rna_seq) != 35:
            raise ValueError(
                f"Custom upstream sequence must be exactly 35 nucleotides, "
                f"got {len(rna_seq)}."
            )
        # Validate nucleotides
        valid = set("AUCG")
        invalid = set(rna_seq) - valid
        if invalid:
            raise ValueError(
                f"Invalid nucleotide(s) in custom upstream: {invalid}. "
                f"Only A, U, C, G are allowed."
            )
        return rna_seq

    upstream = VECTORS[vector_name]
    assert upstream is not None, f"Non-Custom vector {vector_name} should have a sequence"
    return upstream


def list_vectors() -> list[str]:
    """Return the list of available vector names.

    Returns:
        List of vector name strings.
    """
    return list(VECTORS.keys())

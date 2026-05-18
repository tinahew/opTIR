"""Utility functions for OpTIR."""

import re
from typing import Union


def to_rna(sequence: str) -> str:
    """Convert a DNA sequence to RNA by replacing T with U.

    Args:
        sequence: A nucleotide sequence (DNA or RNA).

    Returns:
        The RNA version of the sequence.
    """
    return sequence.upper().replace("T", "U")


def to_dna(sequence: str) -> str:
    """Convert an RNA sequence to DNA by replacing U with T.

    Args:
        sequence: A nucleotide sequence (DNA or RNA).

    Returns:
        The DNA version of the sequence.
    """
    return sequence.upper().replace("U", "T")


def validate_aa_sequence(aa_seq: str) -> None:
    """Validate an amino acid sequence for OpTIR.

    The sequence must be exactly 12 amino acids long and start with M (Met).

    Args:
        aa_seq: The amino acid sequence to validate.

    Raises:
        InvalidSequenceError: If the sequence is invalid.
    """
    from optir import InvalidSequenceError

    aa_seq = aa_seq.strip().upper()

    if len(aa_seq) != 12:
        raise InvalidSequenceError(
            f"Amino acid sequence must be exactly 12 residues long, "
            f"got {len(aa_seq)}."
        )

    if aa_seq[0] != "M":
        raise InvalidSequenceError(
            f"Amino acid sequence must start with M (Met), "
            f"got '{aa_seq[0]}'."
        )

    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    invalid = set(aa_seq) - valid_aa
    if invalid:
        raise InvalidSequenceError(
            f"Invalid amino acid(s) in sequence: {invalid}. "
            f"Only standard 20 amino acids are allowed."
        )


def reverse_complement_dna(seq: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        seq: A DNA sequence.

    Returns:
        The reverse complement.
    """
    complement = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(complement.get(b, b) for b in reversed(seq.upper()))


def parse_fasta(fasta_text: str) -> str:
    """Parse a FASTA format string and return the amino acid sequence.

    Args:
        fasta_text: FASTA formatted text.

    Returns:
        The protein sequence from the FASTA entry.
    """
    lines = fasta_text.strip().split("\n")
    seq_lines = [line.strip() for line in lines if not line.startswith(">")]
    return "".join(seq_lines)


def format_time(seconds: Union[int, float]) -> str:
    """Format seconds into HH:MM:SS string.

    Args:
        seconds: Number of seconds.

    Returns:
        Formatted time string.
    """
    seconds = int(max(0, seconds))
    hours, remainder = divmod(seconds, 3600)
    minutes, secs = divmod(remainder, 60)
    return f"{hours:02d}:{minutes:02d}:{secs:02d}"

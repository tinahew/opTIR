"""RNA folding module for computing minimum free energy (ΔG).

Provides a unified interface that attempts ViennaRNA first (the gold standard
for RNA secondary structure prediction) and falls back to seqfold if ViennaRNA
is not available.

Results are cached with LRU to avoid redundant computations during the
OpTIR enumeration process.
"""

import functools
import logging
from typing import Optional

logger = logging.getLogger(__name__)

# Try to import ViennaRNA
_VIENNA_AVAILABLE: bool = False
_SEQFOLD_AVAILABLE: bool = False

try:
    import RNA as vienna_rna

    _VIENNA_AVAILABLE = True
except ImportError:
    vienna_rna = None  # type: ignore
    logger.info("ViennaRNA not available, will try seqfold as fallback.")

try:
    import seqfold as sf

    _SEQFOLD_AVAILABLE = True
except ImportError:
    sf = None  # type: ignore
    logger.info("seqfold not available either.")


def _fold_vienna(sequence_rna: str, temperature: float = 37.0) -> float:
    """Compute ΔG using ViennaRNA.

    Args:
        sequence_rna: RNA sequence.
        temperature: Temperature in Celsius.

    Returns:
        Minimum free energy in kcal/mol.
    """
    md = vienna_rna.md()  # type: ignore
    md.temperature = temperature
    fc = vienna_rna.fold_compound(sequence_rna, md)  # type: ignore
    (structure, mfe) = fc.mfe()
    return mfe


def _fold_seqfold(sequence_rna: str, temperature: float = 37.0) -> float:
    """Compute ΔG using seqfold.

    Args:
        sequence_rna: RNA sequence.
        temperature: Temperature in Celsius (seqfold uses 37 by default,
            custom temperature is approximated).

    Returns:
        Minimum free energy in kcal/mol.
    """
    # seqfold.fold returns the secondary structure string; dg returns the ΔG
    _, dg = sf.fold(sequence_rna)  # type: ignore
    return dg


@functools.lru_cache(maxsize=200_000)
def fold_dg(sequence_rna: str, temperature: float = 37.0) -> float:
    """Compute the minimum free energy (ΔG) of an RNA sequence.

    Uses ViennaRNA as the primary backend, with seqfold as fallback.
    Results are cached via LRU to speed up repeated calculations.

    Args:
        sequence_rna: RNA sequence (using U, not T).
        temperature: Temperature in Celsius. Default is 37.0 (E. coli
            optimal growth temperature).

    Returns:
        Minimum free energy (ΔG) in kcal/mol. More negative values
        indicate more stable secondary structures.

    Raises:
        RuntimeError: If neither ViennaRNA nor seqfold is available.
    """
    sequence_rna = sequence_rna.upper().replace("T", "U")

    if _VIENNA_AVAILABLE:
        try:
            return _fold_vienna(sequence_rna, temperature)
        except Exception as e:
            logger.warning(f"ViennaRNA failed: {e}, trying seqfold fallback.")

    if _SEQFOLD_AVAILABLE:
        try:
            return _fold_seqfold(sequence_rna, temperature)
        except Exception as e:
            logger.error(f"seqfold also failed: {e}")
            raise RuntimeError(
                "Both ViennaRNA and seqfold failed to compute ΔG. "
                f"seqfold error: {e}"
            ) from e

    raise RuntimeError(
        "No RNA folding backend available. Please install one of:\n"
        "  1. ViennaRNA (recommended): conda install -c conda-forge viennarna\n"
        "  2. seqfold (fallback): pip install seqfold"
    )


def fold_structure(sequence_rna: str, temperature: float = 37.0) -> tuple[str, float]:
    """Compute the secondary structure and ΔG of an RNA sequence.

    Only ViennaRNA supports structure output; seqfold does not return
    dot-bracket notation directly.

    Args:
        sequence_rna: RNA sequence.
        temperature: Temperature in Celsius.

    Returns:
        Tuple of (dot-bracket structure string, ΔG in kcal/mol).
        If ViennaRNA is not available, returns ("", ΔG).

    Raises:
        RuntimeError: If no folding backend is available.
    """
    sequence_rna = sequence_rna.upper().replace("T", "U")

    if _VIENNA_AVAILABLE:
        try:
            md = vienna_rna.md()  # type: ignore
            md.temperature = temperature
            fc = vienna_rna.fold_compound(sequence_rna, md)  # type: ignore
            (structure, mfe) = fc.mfe()
            return (structure, mfe)
        except Exception:
            pass

    # Fallback: just compute ΔG without structure
    dg = fold_dg(sequence_rna, temperature)
    return ("", dg)


def parse_pairs(dot_bracket: str) -> list[tuple[int, int]]:
    """Parse a dot-bracket RNA secondary structure into base-pair indices.

    Args:
        dot_bracket: Dot-bracket notation string (e.g., "((..))").

    Returns:
        List of 0-based (i, j) tuples where i < j and bases i and j are paired.
    """
    stack: list[int] = []
    pairs: list[tuple[int, int]] = []
    for i, char in enumerate(dot_bracket):
        if char == "(":
            stack.append(i)
        elif char == ")":
            if stack:
                j = stack.pop()
                pairs.append((j, i))
    return pairs


def clear_cache() -> None:
    """Clear the LRU cache for fold_dg.

    Useful when running multiple independent OpTIR calculations
    to free memory.
    """
    fold_dg.cache_clear()


def get_backend_name() -> str:
    """Return the name of the currently active folding backend.

    Returns:
        "ViennaRNA" if available, "seqfold" if available as fallback,
        or "none" if neither is available.
    """
    if _VIENNA_AVAILABLE:
        return "ViennaRNA"
    if _SEQFOLD_AVAILABLE:
        return "seqfold"
    return "none"

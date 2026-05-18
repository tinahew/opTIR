"""OpTIR-Py: Translation Initiation Region optimizer for E. coli expression.

Reimplementation of the OpTIR tool from:
    Yin et al. (2014) "An alternative method of enhancing the expression level
    of heterologous proteins in Escherichia coli."
    BBRC 455: 198-204.
"""

__version__ = "0.1.0"


class OpTIRError(Exception):
    """Base exception for OpTIR."""


class InvalidSequenceError(OpTIRError):
    """Raised when the input amino acid sequence is invalid."""


class CombinationOverflowError(OpTIRError):
    """Raised when the number of codon combinations exceeds the safety limit."""

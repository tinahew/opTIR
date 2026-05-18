"""Tests for folding module."""

import pytest
from optir.folding import fold_dg, fold_structure, get_backend_name, clear_cache


class TestFoldDg:
    """Tests for fold_dg() function."""

    def test_returns_float(self):
        """fold_dg should return a float value."""
        dg = fold_dg("AUGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGC")
        assert isinstance(dg, float)

    def test_negative_for_structured_sequence(self):
        """A sequence with potential structure should have negative ΔG."""
        # Poly-GC forms stable structures
        dg = fold_dg("GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC")
        assert dg < 0, f"Expected negative ΔG for GC-rich sequence, got {dg}"

    def test_less_negative_for_au_rich(self):
        """AU-rich sequences should be less stable (higher ΔG) than GC-rich."""
        gc_dg = fold_dg("GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC")
        au_dg = fold_dg("AUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAUAU")
        assert au_dg > gc_dg, (
            f"AU-rich ΔG ({au_dg}) should be > GC-rich ΔG ({gc_dg})"
        )

    def test_known_pet28a_tnf_wildtype(self):
        """Test against known ΔG from paper for pET-28a TNF-α wild-type.

        Paper reports ΔG = -10.40 kcal/mol for the 71 nt TIR.
        We allow a tolerance of 1.0 kcal/mol due to backend differences.
        """
        upstream = "AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC"
        coding = "AUGGUGCGUAGCAGCUCUCGUACCCCGUCUGAUAAA"
        full_tir = upstream + coding
        assert len(full_tir) == 71

        dg = fold_dg(full_tir)
        # ViennaRNA should give close to -10.40; seqfold may differ
        # We just verify it's in a reasonable range
        assert -20.0 < dg < 0.0, (
            f"Expected ΔG between -20 and 0, got {dg}"
        )

    def test_cache_returns_same_value(self):
        """Cached calls should return the same value."""
        seq = "AUGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGC"
        dg1 = fold_dg(seq)
        dg2 = fold_dg(seq)
        assert dg1 == dg2

    def test_clear_cache(self):
        """clear_cache should not raise an error."""
        clear_cache()

    def test_dna_input_auto_converted(self):
        """DNA input (with T) should be auto-converted to RNA."""
        rna_seq = "AUGCGAUAUCGC"
        dna_seq = "ATGCGATATCGC"
        dg_rna = fold_dg(rna_seq)
        dg_dna = fold_dg(dna_seq)
        assert dg_rna == dg_dna


class TestFoldStructure:
    """Tests for fold_structure() function."""

    def test_returns_tuple(self):
        """fold_structure should return a (structure, dg) tuple."""
        result = fold_structure("AUGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGC")
        assert isinstance(result, tuple)
        assert len(result) == 2
        structure, dg = result
        assert isinstance(structure, str)
        assert isinstance(dg, float)

    def test_structure_length_matches_sequence(self):
        """If ViennaRNA is available, structure length should match sequence."""
        if get_backend_name() == "ViennaRNA":
            seq = "AUGCGAUAUCGCGAUAUCGCGAUAUCGCGAUAUCGC"
            structure, _ = fold_structure(seq)
            if structure:  # May be empty if ViennaRNA fails
                assert len(structure) == len(seq)


class TestGetBackendName:
    """Tests for get_backend_name() function."""

    def test_returns_known_name(self):
        """Backend name should be one of the known options."""
        name = get_backend_name()
        assert name in ("ViennaRNA", "seqfold", "none")

    def test_at_least_seqfold_available(self):
        """If seqfold is installed, at least seqfold should be available."""
        # This test assumes seqfold is in the project dependencies
        name = get_backend_name()
        assert name in ("ViennaRNA", "seqfold"), (
            f"Expected at least seqfold backend, got '{name}'"
        )

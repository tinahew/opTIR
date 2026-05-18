"""Tests for codon_table module."""

import pytest
from optir.codon_table import (
    PREFERRED_CODONS,
    RARE_CODONS,
    ALL_CODONS,
    CODON_TO_AA,
    get_codons,
    count_codons,
)


class TestPreferredCodons:
    """Tests for PREFERRED_CODONS table."""

    def test_covers_all_20_amino_acids(self):
        """All 20 standard amino acids must be present."""
        expected = set("ACDEFGHIKLMNPQRSTVWY")
        assert set(PREFERRED_CODONS.keys()) == expected

    def test_no_empty_preferred_codons(self):
        """Every amino acid should have at least one preferred codon."""
        for aa, codons in PREFERRED_CODONS.items():
            assert len(codons) >= 1, f"{aa} has no preferred codons"

    def test_single_codon_amino_acids(self):
        """M (AUG) and W (UGG) should each have exactly one codon."""
        assert PREFERRED_CODONS["M"] == ["AUG"]
        assert PREFERRED_CODONS["W"] == ["UGG"]

    def test_all_codons_are_rna(self):
        """All codons should use U (not T)."""
        for aa, codons in PREFERRED_CODONS.items():
            for codon in codons:
                assert "T" not in codon, f"{aa} codon {codon} contains T"
                assert len(codon) == 3, f"{aa} codon {codon} is not 3-nt"

    def test_codons_are_valid_rna(self):
        """All codons should contain only A, U, C, G."""
        valid = set("AUCG")
        for aa, codons in PREFERRED_CODONS.items():
            for codon in codons:
                assert set(codon) <= valid, f"{aa} codon {codon} has invalid chars"


class TestRareCodons:
    """Tests for RARE_CODONS table."""

    def test_all_20_amino_acids_present(self):
        """All 20 amino acids must be keys in RARE_CODONS."""
        expected = set("ACDEFGHIKLMNPQRSTVWY")
        assert set(RARE_CODONS.keys()) == expected

    def test_no_overlap_with_preferred(self):
        """Preferred and rare codons must not overlap for any amino acid."""
        for aa in PREFERRED_CODONS:
            preferred_set = set(PREFERRED_CODONS[aa])
            rare_set = set(RARE_CODONS.get(aa, []))
            overlap = preferred_set & rare_set
            assert not overlap, (
                f"{aa}: preferred {preferred_set} and rare {rare_set} overlap at {overlap}"
            )

    def test_known_rare_codons(self):
        """Verify known E. coli rare codons are present."""
        assert "AGG" in RARE_CODONS["R"]
        assert "AGA" in RARE_CODONS["R"]
        assert "CGG" in RARE_CODONS["R"]
        assert "CUA" in RARE_CODONS["L"]
        assert "CUC" in RARE_CODONS["L"]
        assert "AUA" in RARE_CODONS["I"]
        assert "CCC" in RARE_CODONS["P"]
        assert "GGA" in RARE_CODONS["G"]
        assert "UCC" in RARE_CODONS["S"]
        assert "UCG" in RARE_CODONS["S"]
        assert "UCA" in RARE_CODONS["S"]
        assert "CGA" in RARE_CODONS["R"]


class TestAllCodons:
    """Tests for ALL_CODONS (union of preferred and rare)."""

    def test_union_correctness(self):
        """ALL_CODONS should be the union of preferred and rare."""
        for aa in PREFERRED_CODONS:
            expected = PREFERRED_CODONS[aa] + RARE_CODONS.get(aa, [])
            assert ALL_CODONS[aa] == expected

    def test_all_standard_codons_present(self):
        """All 61 sense codons should be covered across ALL_CODONS."""
        total = sum(len(codons) for codons in ALL_CODONS.values())
        # 61 sense codons (64 total - 3 stop codons UAA/UAG/UGA)
        assert total == 61, (
            f"Expected 61 sense codons, got {total}. "
            f"Missing codons may need to be added to RARE_CODONS."
        )


class TestCodonToAA:
    """Tests for CODON_TO_AA reverse mapping."""

    def test_all_codons_mapped(self):
        """Every codon in ALL_CODONS should have a reverse mapping."""
        for aa, codons in ALL_CODONS.items():
            for codon in codons:
                assert codon in CODON_TO_AA
                assert CODON_TO_AA[codon] == aa

    def test_start_codon(self):
        """AUG should map to M."""
        assert CODON_TO_AA["AUG"] == "M"


class TestGetCodons:
    """Tests for get_codons() function."""

    def test_preferred_only(self):
        """Without rare, should return only preferred codons."""
        codons = get_codons("R", allow_rare=False)
        assert codons == PREFERRED_CODONS["R"]
        assert "AGG" not in codons

    def test_with_rare(self):
        """With rare, should return preferred + rare codons."""
        codons = get_codons("R", allow_rare=True)
        assert set(codons) == set(ALL_CODONS["R"])
        assert "AGG" in codons

    def test_single_codon_aa(self):
        """M should always return only AUG."""
        assert get_codons("M", allow_rare=False) == ["AUG"]
        assert get_codons("M", allow_rare=True) == ["AUG"]

    def test_unknown_amino_acid(self):
        """Unknown amino acid should raise ValueError."""
        with pytest.raises(ValueError, match="Unknown amino acid"):
            get_codons("X")

    def test_case_insensitive(self):
        """Should accept lowercase input."""
        assert get_codons("r", allow_rare=False) == PREFERRED_CODONS["R"]


class TestCountCodons:
    """Tests for count_codons() function."""

    def test_methionine_only(self):
        """A sequence of all M should have 1 combination (AUG fixed)."""
        # First M is fixed, rest 11 M each have 1 codon
        assert count_codons("MMMMMMMMMMMM") == 1

    def test_simple_sequence(self):
        """Test combination count for a simple sequence."""
        # MFF: M fixed, F has 2 preferred codons × 2 positions = 4
        seq = "MFFFFFFFFFFF"  # M + 11 F's
        expected = 2 ** 11  # Each F has 2 preferred codons
        assert count_codons(seq, allow_rare=False) == expected

    def test_with_rare_increases_count(self):
        """Allowing rare codons should increase the count."""
        seq = "MRRRRRRRRRRR"  # M + 11 R's
        without_rare = count_codons(seq, allow_rare=False)
        with_rare = count_codons(seq, allow_rare=True)
        assert with_rare > without_rare

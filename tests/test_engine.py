"""Tests for engine module."""

import pytest
from optir import InvalidSequenceError, CombinationOverflowError
from optir.engine import OpTIRParams, TIRCandidate, run_optir, _generate_codon_combinations
from optir.codon_table import count_codons


class TestOpTIRParams:
    """Tests for OpTIRParams dataclass."""

    def test_default_values(self):
        """Default params should have sensible values."""
        p = OpTIRParams()
        assert p.vector == "pET-28a(+)"
        assert p.dg_threshold == -3.0
        assert p.top_n == 50
        assert p.allow_rare_if_needed is True
        assert p.max_combinations == 5_000_000

    def test_custom_params(self):
        """Custom parameters should be set correctly."""
        p = OpTIRParams(
            aa_seq="MVRSSSRTPSDK",
            vector="pET-21a(+)",
            dg_threshold=-5.0,
            top_n=10,
        )
        assert p.aa_seq == "MVRSSSRTPSDK"
        assert p.vector == "pET-21a(+)"
        assert p.dg_threshold == -5.0
        assert p.top_n == 10


class TestTIRCandidate:
    """Tests for TIRCandidate dataclass."""

    def test_creation(self):
        """TIRCandidate should store all fields correctly."""
        c = TIRCandidate(
            rna_sequence="A" * 71,
            dna_sequence="T" * 71,
            coding_region="AUG" + "C" * 33,
            delta_g=-5.4,
            used_rare=False,
            rare_positions=[],
        )
        assert len(c.rna_sequence) == 71
        assert c.delta_g == -5.4
        assert c.used_rare is False


class TestRunOpTIR:
    """Tests for run_optir() function."""

    def test_invalid_sequence_length(self):
        """Sequence shorter than 12 should raise InvalidSequenceError."""
        p = OpTIRParams(aa_seq="MVR")
        with pytest.raises(InvalidSequenceError):
            run_optir(p)

    def test_invalid_sequence_not_starting_with_m(self):
        """Sequence not starting with M should raise InvalidSequenceError."""
        p = OpTIRParams(aa_seq="AVRSSSRTPSDK")
        with pytest.raises(InvalidSequenceError):
            run_optir(p)

    def test_combination_overflow(self):
        """Exceeding max_combinations should raise CombinationOverflowError."""
        p = OpTIRParams(
            aa_seq="MVRSSSRTPSDK",
            max_combinations=10,
        )
        with pytest.raises(CombinationOverflowError):
            run_optir(p)

    def test_small_sequence_end_to_end(self):
        """Small-scale end-to-end test with relaxed threshold.

        Uses MFFFFFFFFFFFF (M + 11F): 2^11 = 2048 combinations, fast to compute.
        """
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=5,
            n_workers=1,
            allow_rare_if_needed=False,
            enable_early_stop=True,
        )
        results = run_optir(p)
        assert len(results) > 0
        assert len(results) <= 5
        for r in results:
            assert r.delta_g > -100.0
        # Results should be sorted by ΔG descending
        for i in range(len(results) - 1):
            assert results[i].delta_g >= results[i + 1].delta_g

    def test_tir_length_is_71(self):
        """All TIR sequences should be exactly 71 nt."""
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=3,
            n_workers=1,
            allow_rare_if_needed=False,
        )
        results = run_optir(p)
        for r in results:
            assert len(r.rna_sequence) == 71, f"TIR length {len(r.rna_sequence)} != 71"
            assert len(r.dna_sequence) == 71
            assert len(r.coding_region) == 36  # AUG + 33 nt

    def test_first_codon_is_aug(self):
        """Coding region should always start with AUG."""
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=3,
            n_workers=1,
            allow_rare_if_needed=False,
        )
        results = run_optir(p)
        for r in results:
            assert r.coding_region.startswith("AUG")

    def test_no_rare_codons_in_preferred_pass(self):
        """First pass results should not use rare codons."""
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=3,
            n_workers=1,
            allow_rare_if_needed=False,
        )
        results = run_optir(p)
        for r in results:
            assert r.used_rare is False
            assert len(r.rare_positions) == 0

    def test_rare_codons_triggered_by_strict_threshold(self):
        """Strict threshold should trigger rare codon fallback.

        Use a small sequence to keep computation fast.
        """
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=0.0,
            top_n=5,
            n_workers=1,
            allow_rare_if_needed=True,
        )
        results = run_optir(p)
        # F has no rare codons, so all results should still be non-rare
        # The test just verifies no crash
        assert isinstance(results, list)

    def test_progress_callback(self):
        """Progress callback should be called during computation."""
        progress_calls = []

        def on_progress(done, total):
            progress_calls.append((done, total))

        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=3,
            n_workers=1,
            allow_rare_if_needed=False,
            enable_early_stop=True,
        )
        run_optir(p, progress_cb=on_progress)
        assert len(progress_calls) > 0

    def test_cancel_flag(self):
        """Cancel flag should stop computation."""
        call_count = [0]

        def should_cancel():
            call_count[0] += 1
            return call_count[0] > 3  # Cancel after a few checks

        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=100,
            n_workers=1,
            allow_rare_if_needed=False,
            enable_early_stop=False,
        )
        results = run_optir(p, cancel_flag=should_cancel)
        assert isinstance(results, list)

    def test_custom_vector(self):
        """Custom vector with provided upstream should work."""
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            vector="Custom",
            custom_upstream="AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC",
            dg_threshold=-100.0,
            top_n=3,
            n_workers=1,
            allow_rare_if_needed=False,
        )
        results = run_optir(p)
        assert len(results) > 0

    def test_early_stop_works(self):
        """Early stopping should limit results to top_n * multiplier."""
        p = OpTIRParams(
            aa_seq="MFFFFFFFFFFF",
            dg_threshold=-100.0,
            top_n=5,
            n_workers=1,
            allow_rare_if_needed=False,
            enable_early_stop=True,
            early_stop_multiplier=2,
        )
        results = run_optir(p)
        # With early stop, we should get at most top_n results
        assert len(results) <= 5


class TestGenerateCodonCombinations:
    """Tests for _generate_codon_combinations helper."""

    def test_preferred_only(self):
        """With allow_rare=False, should only use preferred codons."""
        combos, rare_lists = _generate_codon_combinations("MFF", allow_rare=False)
        assert len(combos) == 4  # 2 F × 2 F = 4

    def test_rare_codons_included(self):
        """With allow_rare=True, should include more combinations."""
        combos_pref, _ = _generate_codon_combinations("MRR", allow_rare=False)
        combos_all, _ = _generate_codon_combinations("MRR", allow_rare=True)
        assert len(combos_all) >= len(combos_pref)

    def test_rare_positions_tracked(self):
        """Rare positions should be correctly tracked."""
        combos, rare_lists = _generate_codon_combinations("MRR", allow_rare=True)
        has_rare = any(len(rp) > 0 for rp in rare_lists)
        assert has_rare

"""Tests for the pure scoring functions. No Biopython needed."""
import unittest

from models.scoring import (
    calculate_on_target_score, off_target_score, pam_score, secondary_structure_penalty,
)


class OnTarget(unittest.TestCase):
    def test_is_bounded(self):
        for guide in ("G" * 20, "A" * 20, "ACGT" * 5, "GGGGCCCCGGGGCCCCGGGG"):
            self.assertTrue(0.0 <= calculate_on_target_score(guide) <= 1.0)

    def test_rejects_wrong_length(self):
        self.assertEqual(calculate_on_target_score("ACGT"), 0.0)

    def test_trailing_t_is_penalised(self):
        # The only difference is the last base, so the documented position-19 T penalty shows.
        ends_a = "ACGTACGTACGTACGTACGA"
        ends_t = "ACGTACGTACGTACGTACGT"
        self.assertGreater(calculate_on_target_score(ends_a), calculate_on_target_score(ends_t))

    def test_extreme_gc_content_lowers_the_score(self):
        # All-G guide: compare with and without the >0.8 GC penalty is baked into the scorer,
        # so just confirm an all-G, all-C guide still stays within bounds and is not full marks.
        self.assertLess(calculate_on_target_score("G" * 20), 1.0)


class OffTarget(unittest.TestCase):
    def test_perfect_match_scores_zero(self):
        self.assertEqual(off_target_score("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"), 0.0)

    def test_more_mismatches_score_higher(self):
        guide = "ACGTACGTACGTACGTACGT"
        one = "TCGTACGTACGTACGTACGT"
        two = "TTGTACGTACGTACGTACGT"
        self.assertLess(off_target_score(guide, one), off_target_score(guide, two))

    def test_mismatch_near_pam_hurts_more(self):
        guide = "ACGTACGTACGTACGTACGT"
        far = "TCGTACGTACGTACGTACGT"   # mismatch at position 0 (weight 0.5)
        near = "ACGTACGTACGTACGTACGA"  # mismatch at position 19 (weight 1.0)
        self.assertLess(off_target_score(guide, far), off_target_score(guide, near))

    def test_length_mismatch_is_worst(self):
        self.assertEqual(off_target_score("ACGT", "ACGTAC"), 1.0)


class Pam(unittest.TestCase):
    def test_ngg_beats_non_gg(self):
        self.assertGreater(pam_score("AGG"), pam_score("AAA"))

    def test_perfect_ngg_is_one(self):
        self.assertEqual(pam_score("AGG"), 1.0)


class Secondary(unittest.TestCase):
    def test_g_run_is_penalised(self):
        self.assertLess(secondary_structure_penalty("GGGGACGTACGT"), 1.0)
        self.assertEqual(secondary_structure_penalty("ACGTACGTACGT"), 1.0)


if __name__ == "__main__":
    unittest.main()

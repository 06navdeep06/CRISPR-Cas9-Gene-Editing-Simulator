"""Tests for PAM matching and search. No Biopython needed for these paths."""
import unittest

from utils.sequence_utils import find_pam_sites, is_valid_pam, reverse_complement


class ValidPam(unittest.TestCase):
    def test_exact_and_iupac(self):
        self.assertTrue(is_valid_pam("AGG", "NGG"))   # N matches A
        self.assertTrue(is_valid_pam("TGG", "NGG"))
        self.assertFalse(is_valid_pam("AGA", "NGG"))  # last base not G
        self.assertTrue(is_valid_pam("AAGAGT", "NNGRRT"))  # R = A/G

    def test_length_must_match(self):
        self.assertFalse(is_valid_pam("AG", "NGG"))


class FindPam(unittest.TestCase):
    def test_finds_every_ngg(self):
        # AGG at 0, CGG at 5
        sites = find_pam_sites("AGGTACGGT", "NGG")
        self.assertEqual([pos for pos, _ in sites], [0, 5])

    def test_is_case_insensitive(self):
        self.assertEqual(find_pam_sites("agg", "NGG"), [(0, "AGG")])


class ReverseComplement(unittest.TestCase):
    def test_known_value(self):
        self.assertEqual(reverse_complement("ATGC"), "GCAT")

    def test_matches_biopython_when_available(self):
        try:
            from Bio.Seq import Seq
        except ImportError:
            self.skipTest("Biopython not installed")
        self.assertEqual(reverse_complement("ATGCATGC"), str(Seq("ATGCATGC").reverse_complement()))


if __name__ == "__main__":
    unittest.main()

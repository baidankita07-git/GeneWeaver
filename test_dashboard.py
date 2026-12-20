import unittest

from ui.dashboard import (
    decode_dna,
    highlight_mismatches,
    GeneWeaverDashboard,
)


class TestDashboard(unittest.TestCase):

    def test_decode_dna(self):
        self.assertEqual(
            decode_dna([0, 1, 2, 3]),
            "ACGT"
        )

    def test_unknown_base(self):
        self.assertEqual(
            decode_dna([0, 4]),
            "AN"
        )

    def test_highlight_text(self):
        result = highlight_mismatches(
            [0, 1, 2, 3],
            [0, 1, 2, 3]
        )
        self.assertEqual(result.plain, "ACGT")

    def test_mismatch_highlighting(self):
        result = highlight_mismatches(
            [0, 1, 2, 3],
            [0, 0, 2, 3]
        )
        self.assertTrue(
            any("red" in str(span.style)
                for span in result.spans)
        )

    def test_dashboard_initialization(self):
        app = GeneWeaverDashboard(
            guide_rna=[0, 1, 2, 3]
        )
        self.assertEqual(
            app.guide_rna,
            [0, 1, 2, 3]
        )


if __name__ == "__main__":
    unittest.main()
    
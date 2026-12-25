"""the counting of bench/reading.py, on invented numbers"""
import os, sys, unittest
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'bench'))
import reading as R


class Counting(unittest.TestCase):
    def setUp(self): g = np.random.default_rng(1); self.ink = g.random(4000) < .3; self.v = np.clip(g.normal(100 + 30 * self.ink, 40), 0, 255).astype(np.uint8); self.one = np.zeros(4000, int)

    def test_auc_is_the_share_of_pairs_in_the_right_order(self):
        a, b = self.v[self.ink].astype(int), self.v[~self.ink].astype(int); d = a[:, None] - b[None]; self.assertAlmostEqual(float(R.curve(*[h[0] for h in R.histograms(self.v, self.ink, self.one)])), ((d > 0) + .5 * (d == 0)).mean(), places=9)

    def test_points_without_mesh_pull_the_auc_to_one_half(self):
        v = self.v.copy(); v[::2] = 0; auc = lambda v: float(R.curve(*[h[0] for h in R.histograms(v, self.ink, self.one)])); self.assertLess(auc(v), auc(self.v)); self.assertGreater(auc(v), .5); self.assertAlmostEqual(auc(v * 0), .5)

    def test_interval_of_a_mesh_against_itself_is_zero(self): self.assertEqual(R.interval(self.v, self.v, self.ink, np.arange(4000) // 100).tolist(), [0, 0])

    def test_cells_with_one_class_only_do_not_count(self):
        cell = np.arange(4000) // 1000; ink = np.where(cell == 0, False, self.ink); self.assertEqual(R.legible(ink * np.uint8(200), ink, cell), (3, 3)); self.assertEqual(R.legible(self.one.astype(np.uint8), ink, cell), (0, 3))


if __name__ == '__main__': unittest.main()

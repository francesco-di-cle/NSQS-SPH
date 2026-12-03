import importlib.util
from pathlib import Path
from types import SimpleNamespace
from tempfile import TemporaryDirectory
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "validate_xcfc_qsqs", ROOT / "analysis" / "validate_xcfc_qsqs.py")
V = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(V)


def fake_snapshot(x, tag, h=0.6):
    x = np.asarray(x, dtype=float)
    n = x.size
    return SimpleNamespace(
        path="synthetic-v4.bin", version=4, t=1.25, N=n,
        x=x, y=np.zeros(n), z=np.zeros(n), m=np.ones(n),
        h=np.full(n, h), star=np.asarray(tag, dtype=np.uint8))


class GeometryTests(unittest.TestCase):
    def test_cross_origin_edge_and_mixed_component(self):
        # Every adjacent spacing is below h_i+h_j=1.2.  In particular the
        # -0.5/+0.5 pair crosses immutable origin tags.
        s = fake_snapshot([-1.0, -0.5, 0.5, 1.0], [0, 0, 1, 1])
        q = V._snapshot_geometry(s, box_L=10.0)
        self.assertTrue(q["cross_origin_kernel_overlap"])
        self.assertEqual(q["cross_origin_kernel_edge_count"], 1)
        self.assertAlmostEqual(
            q["largest_mixed_origin_component_M0_fraction"], 1.0)
        self.assertEqual(q["snapshot_M0_outside_coordinate_box_fraction"], 0.0)

    def test_no_cross_origin_edge_is_zero_not_inferred(self):
        s = fake_snapshot([-4.0, -3.5, 3.5, 4.0], [0, 0, 1, 1])
        q = V._snapshot_geometry(s)
        self.assertFalse(q["cross_origin_kernel_overlap"])
        self.assertEqual(q["cross_origin_kernel_edge_count"], 0)
        self.assertEqual(q["largest_mixed_origin_component_M0_fraction"], 0.0)
        self.assertIsNone(q["cross_origin_min_r_over_hsum"])

    def test_variable_radius_pairs_equal_brute_force_with_h_outlier(self):
        rng = np.random.default_rng(481516)
        # 300 particles make the outlier's global-radius candidate count exceed
        # 96*N, so this exercises the bounded variable-radius branch itself.
        pos = rng.normal(size=(300, 3))
        h = rng.uniform(0.005, 0.02, size=300)
        h[7] = 10.0
        pairs, distance, support = V._support_pairs(pos, h)
        got = {tuple(sorted(map(int, pair))) for pair in pairs}
        want = set()
        for i in range(len(h)):
            for j in range(i + 1, len(h)):
                if np.linalg.norm(pos[i] - pos[j]) < h[i] + h[j]:
                    want.add((i, j))
        self.assertEqual(got, want)
        self.assertEqual(len(got), len(pairs))  # ownership emits no duplicates
        self.assertTrue(np.all(distance < support))

    def test_consecutive_frames_are_not_nonconsecutive_hits(self):
        self.assertEqual(V._first_consecutive([1, 1, 0, 1, 1, 1], 3), (3, 5))
        self.assertIsNone(V._first_consecutive([1, 0, 1, 0], 2))

    def test_current_mixed_diag_schema_preserves_named_numeric_columns(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "diag.csv"
            path.write_text(
                "step,t,sample_step,sample_age_steps,J,J0,u_th_tot,status\n"
                "0,0,0,0,3.0,3.0,0,OK\n"
                "1,0.1,1,0,2.9,3.0,0.02,OK\n", encoding="utf-8")
            tab = V._read_diag_numeric(Path(tmp))
            np.testing.assert_array_equal(tab.col("J"), [3.0, 2.9])
            np.testing.assert_array_equal(tab.col("u_th_tot"), [0.0, 0.02])


if __name__ == "__main__":
    unittest.main()

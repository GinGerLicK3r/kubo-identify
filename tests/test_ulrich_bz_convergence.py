"""The frozen local N64 component check only; no BZ sweep in unit tests."""
import unittest
from qgeom.benchmarks.ulrich_nlhe.bz_convergence_run import local_spot_checks


class UlrichLocalControl(unittest.TestCase):
    def test_two_component_full_projection_and_exchange(self):
        for row in local_spot_checks():
            with self.subTest(check=row['check'],point=row['point']):
                self.assertTrue(row['passed'],row)


if __name__=='__main__':unittest.main(verbosity=2)

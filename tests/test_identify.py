import unittest
import numpy as np
from kubo_identify import fit, FitOptions, InputError


class IdentificationTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(2026)
        self.x = rng.normal(size=(160, 6))
        self.names = tuple(f"f{j}" for j in range(6))

    def test_sparse_recovery_and_unit_scaling(self):
        coefficients = np.array([2, 0, -0.3, 0, 0, 0])
        y = self.x@coefficients
        scale = np.array([1e8, 1e-9, 1e-5, 7, 2, 9])
        result = fit(self.x*scale, y, self.names, options=FitOptions(threshold=1e-4))
        self.assertEqual(result.support, (0, 2))
        np.testing.assert_allclose(result.coefficients*scale, coefficients, atol=1e-13)

    def test_dense_linear_fit(self):
        coeff = np.arange(6)+1
        result = fit(self.x, self.x@coeff, self.names, options=FitOptions(method="linear"))
        np.testing.assert_allclose(result.coefficients, coeff, atol=1e-13)

    def test_real_coefficients_with_complex_data(self):
        x = self.x+1j*np.flip(self.x, axis=0)
        coeff = np.array([0, 2, 0, -0.7, 0, 0])
        result = fit(x, x@coeff, self.names)
        np.testing.assert_allclose(result.coefficients, coeff, atol=1e-13)
        self.assertEqual(result.support, (1, 3))

    def test_complex_coefficients(self):
        coeff = np.array([1+2j, 0, -.5j, 0, 0, 0])
        result = fit(self.x, self.x@coeff, self.names, options=FitOptions(real_coefficients=False))
        np.testing.assert_allclose(result.coefficients, coeff, atol=1e-13)

    def test_collinearity_and_null_direction_diagnostics(self):
        x = np.column_stack([self.x[:, 0], 2*self.x[:, 0], np.zeros(len(self.x))])
        result = fit(x, 3*self.x[:, 0], ("a", "duplicate", "zero"))
        self.assertEqual(result.diagnostics["full_design"]["rank"], 1)
        self.assertIsNone(result.diagnostics["full_design"]["condition"])
        self.assertTrue(result.diagnostics["warnings"])
        self.assertEqual(result.diagnostics["zero_columns"], [2])
        self.assertEqual(len(result.diagnostics["full_design"]["null_directions_scaled"]), 2)
        np.testing.assert_allclose(result.predict(x), 3*self.x[:, 0], atol=1e-13)

    def test_zero_response_and_invalid_input(self):
        result = fit(self.x, np.zeros(len(self.x)), self.names)
        self.assertEqual(result.expression, "0")
        with self.assertRaises(InputError):
            fit(self.x, np.full(len(self.x), np.nan), self.names)
        with self.assertRaises(InputError):
            fit(self.x, np.ones(len(self.x)), self.names, weights=np.zeros(len(self.x)))
        with self.assertRaises(InputError):
            result.predict(np.ones((2, 2)))


if __name__ == "__main__":
    unittest.main()

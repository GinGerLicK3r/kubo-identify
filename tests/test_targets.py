import unittest
import numpy as np
from kubo_identify import Direct, Derivative, Limit, Component, ConvergenceError, InputError


class TargetTests(unittest.TestCase):
    def test_derivative_and_taylor_factorial(self):
        function = lambda x: 3 + 2*x + 7*x*x + 4*x**3 + 5*x**4
        derivative = Derivative(order=2).evaluate(function)
        coefficient = Derivative(order=2, taylor_coefficient=True).evaluate(function)
        self.assertAlmostEqual(derivative.value.real, 14, places=8)
        self.assertAlmostEqual(coefficient.value.real, 7, places=8)
        fourth = Derivative(order=4, steps=(0.2, 0.1, 0.05), atol=1e-6).evaluate(function)
        self.assertAlmostEqual(fourth.value.real, 120, places=6)

    def test_refined_nonpolynomial_complex_derivative(self):
        result = Derivative(order=1, at=0.2).evaluate(lambda x: np.exp((1+2j)*x))
        expected = (1+2j)*np.exp((1+2j)*0.2)
        self.assertLess(abs(result.value-expected), 1e-10)
        self.assertTrue(result.diagnostics["converged"])

    def test_unconverged_derivative_is_rejected(self):
        with self.assertRaises(ConvergenceError):
            Derivative(steps=(0.9, 0.6, 0.3), radius=1, atol=1e-13, rtol=1e-13).evaluate(np.exp)

    def test_one_sided_limit(self):
        result = Limit().evaluate(lambda h: 2+3*h+4*h*h)
        self.assertAlmostEqual(result.value.real, 2, places=13)
        result = Limit(offsets=(-0.16, -0.08, -0.04, -0.02, -0.01)).evaluate(lambda h: 2+3*h+4*h*h)
        self.assertAlmostEqual(result.value.real, 2, places=13)

    def test_divergent_limit_is_not_reported_converged(self):
        with self.assertRaises(ConvergenceError):
            Limit().evaluate(lambda h: 1/h)
        result = Limit(strict=False).evaluate(lambda h: 1/h)
        self.assertFalse(result.diagnostics["converged"])

    def test_component_and_direct(self):
        result = Component(Direct(at=0.3), "imag").evaluate(lambda x: 2+1j*x)
        self.assertEqual(result.value, 0.3)

    def test_invalid_rules_and_nonfinite_response(self):
        for constructor in (lambda: Derivative(steps=(0.1, 0.2, 0.3)),
                            lambda: Derivative(order=9),
                            lambda: Limit(offsets=(0.1, -0.08, 0.04, 0.02, 0.01)),
                            lambda: Limit(powers=(1, 1)),
                            lambda: Limit(offsets=(-.16, -.08, -.04, -.02, -.01), powers=(0.5, 1))):
            with self.assertRaises(InputError):
                constructor()
        with self.assertRaises(InputError):
            Direct().evaluate(lambda x: np.inf)
        with self.assertRaises(InputError):
            Direct().evaluate(lambda x: np.array([1, 2]))


if __name__ == "__main__":
    unittest.main()

"""One-sided imaginary-frequency limit of an independently computed response.

This uses positive eta -> 0, chi(omega=i eta), and an even-power extrapolation.
The target is chi(0), rather than the omega^2 coefficient in the derivative demo.
"""
from dataclasses import replace
from kubo_identify import Reference, Limit, Library, spectral_geometry, metric, constant
from kubo_identify.demo import build_problem as derivative_problem, resolvent_susceptibility


def broadened_reference(context, eta):
    return resolvent_susceptibility(context, 1j*eta)


def build_problem():
    return replace(
        derivative_problem(), name="Recover a one-sided zero-frequency response limit",
        reference=Reference("Susceptibility on the positive imaginary-frequency axis", broadened_reference,
                            "energy for dimensionless k", "hbar=1; omega=i*eta; eta -> 0+"),
        target=Limit(offsets=(.08, .04, .02, .01, .005, .0025), powers=(2, 4),
                     atol=1e-7, rtol=1e-5),
        library=Library((spectral_geometry(0, 0, 0, 1), spectral_geometry(0, 1, 1, 1),
                         spectral_geometry(0, 0, 1, 1), metric(0, 0, 0), constant())),
    )

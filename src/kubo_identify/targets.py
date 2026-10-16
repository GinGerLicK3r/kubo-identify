"""Explicit target rules for a scalar reference f(control), with error diagnostics.

Rule ordering is literal: in integrated mode the quadrature precedes the target
rule. No limit/interchange, hbar factor, or factorial convention is inferred.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from math import factorial
import numpy as np
from .core import InputError, scalar


class ConvergenceError(InputError):
    pass


@dataclass(frozen=True)
class TargetResult:
    value: complex
    error_estimate: float
    diagnostics: dict = field(default_factory=dict)


def _converged(value, error, atol, rtol, strict):
    if not all(np.isfinite([atol, rtol])) or min(atol, rtol) < 0:
        raise InputError("Target tolerances must be finite and nonnegative")
    passed = error <= atol + rtol*abs(value)
    if strict and not passed:
        raise ConvergenceError(f"Target error estimate {error:.4g} exceeds tolerance "
                               f"{atol + rtol*abs(value):.4g}; refine the supplied rule")
    return passed


@dataclass(frozen=True)
class Direct:
    at: float = 0.0

    def evaluate(self, reference):
        if not np.isfinite(self.at):
            raise InputError("Direct evaluation point must be finite")
        return TargetResult(scalar(reference(self.at), "reference"), 0.0,
                            {"rule": "direct", "at": self.at, "converged": True,
                             "error_scope": "No numerical-reference error estimate available"})

    def describe(self):
        return {"rule": "direct", "at": self.at}


@dataclass(frozen=True)
class Derivative:
    order: int = 1
    at: float = 0.0
    steps: tuple[float, ...] = (0.04, 0.02, 0.01)
    radius: int = 3
    taylor_coefficient: bool = False
    atol: float = 1e-7
    rtol: float = 1e-5
    strict: bool = True

    def __post_init__(self):
        if not isinstance(self.order, int) or not isinstance(self.radius, int) or not 1 <= self.order <= 2*self.radius:
            raise InputError("Require 1 <= derivative order <= 2*radius")
        steps = tuple(self.steps)
        if len(steps) < 3 or not np.all(np.isfinite(steps)) or min(steps) <= 0 or any(
                a <= b for a, b in zip(steps, steps[1:])) or not np.isfinite(self.at):
            raise InputError("Provide at least three strictly decreasing positive derivative steps")
        object.__setattr__(self, "steps", steps)

    def evaluate(self, reference):
        nodes = np.arange(-self.radius, self.radius+1, dtype=float)
        rhs = np.zeros(len(nodes))
        rhs[self.order] = factorial(self.order)
        weights = np.linalg.solve(np.vander(nodes, increasing=True).T, rhs)
        cache = {}
        def evaluate(t):
            if t not in cache:
                cache[t] = scalar(reference(t), "reference")
            return cache[t]
        # Removing the constant avoids catastrophic cancellation in derivatives.
        base = evaluate(self.at)
        estimates = np.asarray([np.dot(weights, [evaluate(self.at+h*x)-base for x in nodes]) /
                                h**self.order for h in self.steps])
        truncation_power = 2*self.radius + (2 if self.order % 2 == 0 else 1) - self.order
        extrapolated = []
        for a, b, coarse, fine in zip(self.steps, self.steps[1:], estimates, estimates[1:]):
            extrapolated.append(fine + (fine-coarse)/((a/b)**truncation_power-1))
        value = extrapolated[-1]
        error = max(abs(value-estimates[-1]), abs(extrapolated[-1]-extrapolated[-2]))
        if self.taylor_coefficient:
            value /= factorial(self.order)
            error /= factorial(self.order)
        converged = _converged(value, error, self.atol, self.rtol, self.strict)
        return TargetResult(complex(value), float(error), {
            **self.describe(), "converged": bool(converged), "evaluations": len(cache),
            "estimates": estimates.tolist(), "extrapolated": extrapolated,
            "error_scope": "Stencil/refinement sensitivity, not a rigorous error bound"})

    def describe(self):
        return {"rule": "derivative", "order": self.order, "at": self.at,
                "steps": list(self.steps), "radius": self.radius,
                "taylor_coefficient": self.taylor_coefficient,
                "atol": self.atol, "rtol": self.rtol, "strict": self.strict}


@dataclass(frozen=True)
class Limit:
    """Extrapolate f(at + h) = L + sum_p a_p h^p using supplied signed offsets.

    Offsets must approach zero on one side. Powers explicitly encode the user's
    asymptotic assumption. Fits with and without the coarsest point are compared.
    """
    offsets: tuple[float, ...] = (0.16, 0.08, 0.04, 0.02, 0.01)
    powers: tuple[float, ...] = (1.0, 2.0)
    at: float = 0.0
    atol: float = 1e-7
    rtol: float = 1e-5
    strict: bool = True

    def __post_init__(self):
        h, powers = np.asarray(self.offsets, float), np.asarray(self.powers, float)
        if h.ndim != 1 or len(h) < len(powers)+3 or not np.all(np.isfinite(h)) or np.any(h == 0):
            raise InputError("Limit needs at least len(powers)+3 finite nonzero offsets")
        if not np.all(np.sign(h) == np.sign(h[0])) or np.any(np.diff(abs(h)) >= 0):
            raise InputError("Limit offsets must approach zero strictly from one side")
        if powers.ndim != 1 or not len(powers) or not np.all(np.isfinite(powers)) or np.any(powers <= 0) or len(set(powers)) != len(powers):
            raise InputError("Limit powers must be distinct positive finite numbers")
        if h[0] < 0 and any(p != int(p) for p in powers):
            raise InputError("Negative offsets require integer powers")
        if not np.isfinite(self.at):
            raise InputError("Limit point must be finite")
        object.__setattr__(self, "offsets", tuple(h))
        object.__setattr__(self, "powers", tuple(powers))

    def evaluate(self, reference):
        h = np.asarray(self.offsets)
        y = np.asarray([scalar(reference(self.at+x), "reference") for x in h])
        scaled = h/abs(h[0])
        design = np.column_stack([np.ones(len(h)), *[scaled**p for p in self.powers]])
        coarse, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
        fine, _, rank_fine, _ = np.linalg.lstsq(design[1:], y[1:], rcond=None)
        if min(rank, rank_fine) < design.shape[1] or np.linalg.cond(design[1:]) > 1e12:
            raise InputError("Limit extrapolation design is numerically singular")
        value = fine[0]
        error = max(abs(fine[0]-coarse[0]), np.max(abs(design[1:]@fine-y[1:])))
        converged = _converged(value, error, self.atol, self.rtol, self.strict)
        return TargetResult(complex(value), float(error), {
            **self.describe(), "converged": bool(converged), "samples": y.tolist(),
            "coarse_limit": complex(coarse[0]), "fine_limit": complex(value),
            "condition": float(np.linalg.cond(design[1:])),
            "error_scope": "Extrapolation sensitivity conditional on supplied powers"})

    def describe(self):
        return {"rule": "limit", "offsets": list(self.offsets), "powers": list(self.powers),
                "at": self.at, "atol": self.atol, "rtol": self.rtol, "strict": self.strict}


@dataclass(frozen=True)
class Component:
    """Take a real or imaginary component after a user-selected target rule."""
    target: object
    part: str = "real"

    def __post_init__(self):
        if self.part not in ("real", "imag"):
            raise InputError("Target component must be real or imag")

    def evaluate(self, reference):
        result = self.target.evaluate(reference)
        value = result.value.real if self.part == "real" else result.value.imag
        return TargetResult(value, result.error_estimate, {**result.diagnostics, "component": self.part})

    def describe(self):
        return {"rule": "component", "part": self.part, "target": self.target.describe()}

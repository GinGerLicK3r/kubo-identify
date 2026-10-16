"""Explicit candidate library. Nothing is enumerated or inferred automatically."""
from __future__ import annotations
from dataclasses import dataclass
from typing import Callable
import numpy as np
from .core import InputError, SpectralContext, scalar


@dataclass(frozen=True)
class Candidate:
    expression: str
    function: Callable[[SpectralContext], complex]
    units: str = "user-defined"

    def __post_init__(self):
        if not self.expression.strip() or not callable(self.function):
            raise InputError("Candidate needs a readable expression and callable")

    def __call__(self, context):
        return scalar(self.function(context), self.expression)

    def __mul__(self, other):
        other = as_candidate(other)
        return Candidate(f"({self.expression}) * ({other.expression})", lambda c: self(c)*other(c),
                         f"({self.units})*({other.units})")

    __rmul__ = __mul__

    def __add__(self, other):
        other = as_candidate(other)
        return Candidate(f"({self.expression}) + ({other.expression})", lambda c: self(c)+other(c))

    __radd__ = __add__

    def __pow__(self, power):
        if not isinstance(power, (int, float)) or not np.isfinite(power):
            raise InputError("Candidate powers must be finite real numbers")
        return Candidate(f"({self.expression})^{power}", lambda c: self(c)**power,
                         f"({self.units})^{power}")


def as_candidate(value):
    return value if isinstance(value, Candidate) else constant(value)


def constant(value=1):
    value = scalar(value, "constant")
    label = str(value.real) if value.imag == 0 else str(value)
    return Candidate(label, lambda c: value, "1")


def energy(n):
    def evaluate(c):
        c._band(n)
        return c.energies[n]
    return Candidate(f"E[{n}]", evaluate, "energy")


def gap(n, m):
    return Candidate(f"(E[{m}]-E[{n}])", lambda c: c.gap(n, m), "energy")


def parameter(name, *, units="user-defined"):
    return Candidate(name, lambda c: c.parameters[name], units)


def metric(n, i, j):
    return Candidate(f"g[{n};{i},{j}]", lambda c: c.qgt(n, i, j).real, "momentum^-2")


def berry_curvature(n, i, j):
    return Candidate(f"Omega[{n};{i},{j}]", lambda c: -2*c.qgt(n, i, j).imag, "momentum^-2")


def pair_geometry(n, m, i, j, *, part="real"):
    extract = _component(part)
    return Candidate(f"{part}(T[{n},{m};{i},{j}])",
                     lambda c: extract(c.pair_tensor(n, m, i, j)), "momentum^-2")


def subspace_geometry(bands, i, j, *, part="real"):
    bands = tuple(bands)
    extract = _component(part)
    return Candidate(f"{part}(Qsub[{','.join(map(str,bands))};{i},{j}])",
                     lambda c: extract(c.subspace_qgt(bands, i, j)), "momentum^-2")


def spectral_geometry(n, i, j, power=0, *, part="real"):
    """sum_(m != n) (E_m-E_n)^power * component(T_nm,ij)."""
    if not isinstance(power, int):
        raise InputError("Spectral power must be an integer")
    extract = _component(part)
    def evaluate(c):
        c._band(n)
        c._axis(i)
        c._axis(j)
        return sum(c.gap(n, m)**power * extract(c.pair_tensor(n, m, i, j))
                   for m in range(len(c.energies)) if m != n)
    return Candidate(f"sum(m!={n}, (E[m]-E[{n}])^{power} * {part}(T[{n},m;{i},{j}]))",
                     evaluate, f"energy^{power}*momentum^-2")


def _component(part):
    if part not in ("real", "imag", "complex"):
        raise InputError("part must be real, imag, or complex")
    return {"real": np.real, "imag": np.imag, "complex": lambda x: x}[part]


@dataclass(frozen=True)
class Library:
    candidates: tuple[Candidate, ...]

    def __post_init__(self):
        object.__setattr__(self, "candidates", tuple(self.candidates))
        if not self.candidates or any(not isinstance(c, Candidate) for c in self.candidates):
            raise InputError("Library needs at least one Candidate")
        names = [c.expression for c in self.candidates]
        if len(set(names)) != len(names):
            raise InputError("Candidate expressions must be unique")

    @property
    def expressions(self):
        return tuple(c.expression for c in self.candidates)

    def evaluate(self, context):
        return np.asarray([c(context) for c in self.candidates], dtype=complex)

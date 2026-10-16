"""Recover user-specified geometric candidate integrands from independent labels."""
from .core import Hamiltonian, MatrixContext, SpectralContext, Grid, Case, InputError, GapError, spectral_context
from .features import (Candidate, Library, constant, energy, gap, parameter, metric,
                       berry_curvature, pair_geometry, subspace_geometry, spectral_geometry)
from .targets import Direct, Derivative, Limit, Component, TargetResult, ConvergenceError
from .identify import FitOptions, FitResult, fit
from .pipeline import Reference, Problem, Dataset, Recovery, compute_dataset, recover
from .report import load_fit

__version__ = "0.1.0"
__all__ = ["Hamiltonian", "MatrixContext", "SpectralContext", "Grid", "Case", "InputError", "GapError",
           "spectral_context", "Candidate", "Library", "constant", "energy", "gap", "parameter",
           "metric", "berry_curvature", "pair_geometry", "subspace_geometry", "spectral_geometry",
           "Direct", "Derivative", "Limit", "Component", "TargetResult", "ConvergenceError", "FitOptions",
           "FitResult", "fit", "Reference", "Problem", "Dataset", "Recovery", "compute_dataset", "recover", "load_fit"]

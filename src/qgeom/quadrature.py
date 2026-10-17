"""Deprecated import path; authoritative implementation: qgeom.core.quadrature."""
import importlib as _importlib
import sys as _sys
_sys.modules[__name__] = _importlib.import_module("qgeom.core.quadrature")

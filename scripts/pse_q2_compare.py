"""Compatibility entry point; implementation: side_tracks/neural_symbolic_methods/scripts/pse_q2_compare.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/neural_symbolic_methods/scripts/pse_q2_compare.py', globals())
del _load_side_track

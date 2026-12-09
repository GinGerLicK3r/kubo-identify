"""Compatibility entry point; implementation: side_tracks/hybrid_comparison/scripts/prepare_hybrid_comparison.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/hybrid_comparison/scripts/prepare_hybrid_comparison.py', globals())
del _load_side_track

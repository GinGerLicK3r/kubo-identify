"""Compatibility entry point; implementation: side_tracks/geometric_simplification/scripts/geometric_simplify_graph_variants.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/geometric_simplification/scripts/geometric_simplify_graph_variants.py', globals())
del _load_side_track

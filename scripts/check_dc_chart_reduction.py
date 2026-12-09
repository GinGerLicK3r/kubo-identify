"""Compatibility entry point; implementation: side_tracks/dc_qpair/scripts/check_dc_chart_reduction.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/dc_qpair/scripts/check_dc_chart_reduction.py', globals())
del _load_side_track

"""Compatibility entry point; implementation: side_tracks/higher_harmonics/scripts/check_flat_optical.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/higher_harmonics/scripts/check_flat_optical.py', globals())
del _load_side_track

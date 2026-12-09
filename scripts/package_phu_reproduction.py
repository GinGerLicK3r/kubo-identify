"""Compatibility entry point; implementation: side_tracks/colleague_reproduction/scripts/package_phu_reproduction.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/colleague_reproduction/scripts/package_phu_reproduction.py', globals())
del _load_side_track

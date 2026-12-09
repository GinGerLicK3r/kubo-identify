"""Compatibility entry point; implementation: side_tracks/dc_response/scripts/prepare_mits_dc_continuous.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/dc_response/scripts/prepare_mits_dc_continuous.py', globals())
del _load_side_track

"""Compatibility entry point; implementation: side_tracks/dc_qpair/scripts/run_dc_kubo_qpair.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/dc_qpair/scripts/run_dc_kubo_qpair.py', globals())
del _load_side_track

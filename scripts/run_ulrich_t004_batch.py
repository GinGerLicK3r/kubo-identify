"""Compatibility entry point; implementation: side_tracks/nonlinear_hall/scripts/run_ulrich_t004_batch.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/nonlinear_hall/scripts/run_ulrich_t004_batch.py', globals())
del _load_side_track

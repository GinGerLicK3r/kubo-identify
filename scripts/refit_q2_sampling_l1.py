"""Compatibility entry point; implementation: side_tracks/adaptive_sampling/scripts/refit_q2_sampling_l1.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/adaptive_sampling/scripts/refit_q2_sampling_l1.py', globals())
del _load_side_track

"""Compatibility entry point; implementation: side_tracks/neural_symbolic_methods/scripts/pilot_physo_time_response.py."""
try:
    from ._side_track_compat import load_implementation as _load_side_track
except ImportError:
    from _side_track_compat import load_implementation as _load_side_track

_load_side_track('side_tracks/neural_symbolic_methods/scripts/pilot_physo_time_response.py', globals())
del _load_side_track

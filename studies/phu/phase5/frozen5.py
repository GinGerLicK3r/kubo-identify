"""Phase 5: which frozen trace formula the Phase 4b block code (q2_named/blocks.py) reads.

blocks.py reads its input through g_fit.frozen() (the Phase 4a order-q² formula) at call time. use('correction') replaces
that function, in this process only, by the Phase 5 correction (correction_trace_frozen.json, same schema); use('phase4b')
restores the Phase 4a formula (for Task H2, the Phase 4b result). No Phase 4a or 4b file is changed.
"""
from fractions import Fraction
from common5 import HERE, read
import g_fit as gf

FROZEN = HERE/'correction_trace_frozen.json'
_ORIGINAL = gf.frozen


def correction_terms():
    return [(gf.spec_column(t['spec']), Fraction(t['fraction'])) for t in read(FROZEN)['terms']]


def use(which):
    gf.frozen = correction_terms if which == 'correction' else _ORIGINAL
    return which

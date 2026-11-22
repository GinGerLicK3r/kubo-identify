"""Phase 5 Task H1: intrinsic, extrinsic or mixed, for every named term of the canonical correction.

python h1_intrinsic.py -> results/h1_intrinsic.json, results/log_h1_intrinsic.txt

The Phase 4b script q2_named/f5_intrinsic.py is used unchanged (in this process its HERE points to studies/phu/phase5, so it
reads results/translate_3D_n6.json of Phase 5 and writes here; the block code reads the Phase 5 correction via frozen5).
Definition (conventions Section 3, the user's): intrinsic = obtainable by an explicit covariant construction from g^{αβ},
Ω^{αβ} of all pairs (hence g^α, Ω^α) and their derivatives. Library per energy block in the spirit of the Phase 4a Task F
libraries L1, L2: count 2 g, Ω; count 3 ∂g, ∂Ω; count 4 ∂∂g, ∂∂Ω and products of two second-order intrinsic forms; with
unit-weight internal sums. **Reduction, as in Phase 4b F5:** the inverse-metric contractions of L2 are left out at count 4.
Per term: relative residual r against the library (r <= 1e-10 intrinsic; r = 1 orthogonal; otherwise mixed); per block:
whether the split into intrinsic and other terms is canonical (the spans meet only in 0). Rows: 3D n = 5 (PHU_F3, F4, D6).
"""
from common5 import HERE, RESULTS
import frozen5
frozen5.use('correction')
import f5_intrinsic as f5  # noqa: E402

if __name__ == '__main__':
    f5.HERE = HERE
    f5.main()
    (RESULTS/'f5_intrinsic.json').rename(RESULTS/'h1_intrinsic.json')
    (RESULTS/'log_f5_intrinsic.txt').rename(RESULTS/'log_h1_intrinsic.txt')

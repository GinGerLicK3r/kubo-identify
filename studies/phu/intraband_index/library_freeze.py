"""Freeze the Phase 2b index-form libraries (canonical basis) before any fit.

python library_freeze.py   (from this folder; writes library_frozen.json; refuses to overwrite)

Kept columns per order = all columns minus the pivots of the 3D relations in results/library_rank.json:
- general relations (no Re[Q]/Im[Q]): user's decision D2 (2026-10-22): drop Lambda_tilde, then Lambda,
  then products, then single forms;
- relations that need Re[Q_{a,bcde}]/Im[Q_{a,bcde}]: user's decision of 2026-10-22, option A: drop
  Re[Q]/Im[Q] wherever a relation allows; for the remaining Im[Q] pairs keep the placement with a dummy
  index first (Im[Q_{h,klmj}], Im[Q_{k,lmij}]). This is the pivot choice recorded in the rank test.
Relations that hold in 2D only are not used to drop columns (the fit uses 2D and 3D data together).
"""
from common import HERE, read, write, sha256

DECISION = ('D2 (general relations): drop Lambda_tilde, then Lambda, then products, then single forms. '
            'Option A (Re[Q]/Im[Q] relations): drop Re[Q]/Im[Q] wherever a relation allows; remaining Im[Q] pairs keep the '
            'dummy-first placement Im[Q_{h,klmj}], Im[Q_{k,lmij}]. User decisions of 2026-10-22.')


def main():
    out = HERE/'library_frozen.json'
    if out.exists():
        raise SystemExit('library_frozen.json exists (frozen once)')
    rank = read(HERE/'results'/'library_rank.json')
    libraries = {}
    for key, r in rank.items():
        q5_kept = [c for c in r['kept_after_3d'] if 'Q5' in c]
        assert all('Re' not in c.split(' | ')[1] for c in q5_kept)
        assert all(c.split(' | ')[1].split('ImQ5_')[1][0] not in 'ij' for c in q5_kept)   # dummy index first
        libraries[key] = dict(n=r['n'], parity=r['parity'], generated=r['columns'], columns=r['kept_after_3d'],
                              kept=len(r['kept_after_3d']), dropped=[rel['dropped_code'] for rel in r['general_relations']+r['q5_relations']])
        print(key, r['columns'], '->', len(r['kept_after_3d']))
    write(out, dict(decision=DECISION, rank_test_sha256=sha256(HERE/'results'/'library_rank.json'), libraries=libraries,
                    note='Frozen before any fit; no label was used to build or reduce these libraries.'))


if __name__ == '__main__':
    main()

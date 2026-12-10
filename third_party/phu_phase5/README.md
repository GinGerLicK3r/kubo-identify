# Phu Nguyen's Phase-5 dependency

The multiband q2 experiments use Phu Nguyen's named geometric catalog and
independent conserved-minus-midpoint response implementation from
[`3efde62a59568d58a85e7b9e951794baebe551d2`](https://github.com/GinGerLicK3r/kubo-identify/commit/3efde62a59568d58a85e7b9e951794baebe551d2).
This folder publishes the required dependency instead of relying on an ignored
local `tmp/` directory. Original authorship and file headers are retained.

`snapshot/` contains exact source bytes and the frozen catalog/reference JSON
files. The source was an existing extracted directory; during packaging, every
copied file was independently compared byte-for-byte with its pinned Git object.
[MANIFEST.json](MANIFEST.json) records those paths, SHA-256 hashes, attribution,
and the explicit import adaptations.

`runtime/` is a small isolated Python package. Its 12 modules contain the same
non-import code as the snapshot. Imports are redirected within this package;
`census_tools` imports `build` and `grid` directly from their original defining
module, instead of the historical `common` re-export. This avoids importing
unrelated studies. The canonical `qgeom.geometry` package is neither replaced nor
patched. Two canonical helpers, `qgeom.core.bands` and `qgeom.core.model`, are
reused after byte equality with the source snapshot was verified.

The runtime requires Python 3.10+, NumPy, and this repository's `qgeom` package.
The enclosing q2 learning scripts additionally require SciPy; neural experiments
require PyTorch. Keep the repository root importable when using this dependency.
This is a repository-scoped dependency, not a separately installed distribution.

From the repository root, check all packaged bytes and the static import closure:

```sh
python third_party/phu_phase5/verify_snapshot.py
```

This check does not import scientific code, calculate labels, fit models, or run training.
The package preparation script is a maintenance utility for rebuilding from the
same extracted tree when the pinned Git objects are available. It refuses any
source file that differs from the pinned commit.

The catalog `f_library_frozen.json` is a supplied candidate library. The reference
`f_fit.json` and `translate_3D_n5.json` retain the original evaluation roles;
packaging does not turn them into training targets or establish new scientific
validation. Historical executed-source snapshots and failures remain intact.

No `LICENSE` or `COPYING` file was found in the supplied extracted tree. No new
third-party license is asserted by this packaging; existing authorship and rights
remain with their original holders.

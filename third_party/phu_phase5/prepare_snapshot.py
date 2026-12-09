"""Package the attributed Phase-5 dependency; performs file operations only.

Usage: python prepare_snapshot.py PATH_TO_EXTRACTED_PHASE5_TREE
The source files must match the pinned commit's blobs in this repository.
"""
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
COMMIT = "3efde62a59568d58a85e7b9e951794baebe551d2"
MODULES = {
    "studies/phu/q2_named/named_columns.py": "named_columns.py",
    "studies/phu/fourth_order/census_tools.py": "census_tools.py",
    "studies/phu/phase5/correction.py": "correction.py",
    "studies/phu/interband/labels.py": "labels.py",
    "studies/phu/common/multiband_model.py": "multiband_model.py",
    "studies/phu/common/fourier_model.py": "fourier_model.py",
    **{f"src/qgeom/geometry/{name}.py": f"geometry/{name}.py" for name in (
        "structures", "hermitian_forms", "projector_jets", "multiband_jets",
        "multistate_invariants", "dipole_loops")},
}
ASSETS = [
    "studies/phu/phase5/f_library_frozen.json",
    "studies/phu/phase5/results/f_fit.json",
    "studies/phu/phase5/results/translate_3D_n5.json",
    # This re-export proves that adapting census_tools to multiband_model
    # retains the identical build/grid functions without importing unrelated studies.
    "studies/phu/fourth_order/common.py",
]
REPLACEMENTS = {
    "named_columns.py": [
        ("import census_tools as ct", "from . import census_tools as ct"),
        ("from qgeom.geometry import multistate_invariants as mi, dipole_loops as dl",
         "from .geometry import multistate_invariants as mi, dipole_loops as dl"),
    ],
    "census_tools.py": [
        ("from common import build, grid", "from .multiband_model import build, grid"),
        ("from qgeom.geometry.multiband_jets import model_band_jets", "from .geometry.multiband_jets import model_band_jets"),
        ("from qgeom.geometry.projector_jets import multi_indices", "from .geometry.projector_jets import multi_indices"),
        ("from qgeom.geometry import multistate_invariants as mi", "from .geometry import multistate_invariants as mi"),
    ],
    "correction.py": [
        ("import labels as lb", "from . import labels as lb"),
        ("from labels import ", "from .labels import "),
    ],
    "labels.py": [("from qgeom.geometry.multiband_jets import model_band_jets", "from .geometry.multiband_jets import model_band_jets")],
    "multiband_model.py": [("from fourier_model import FourierModel, grid", "from .fourier_model import FourierModel, grid")],
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def without_imports(text):
    class StripImports(ast.NodeTransformer):
        def visit_Import(self, node):
            return None
        def visit_ImportFrom(self, node):
            return None
    return ast.dump(StripImports().visit(ast.parse(text)), include_attributes=False)


def main(source):
    source = Path(source).resolve()
    records = []
    for relative in list(MODULES) + ASSETS:
        data = (source / relative).read_bytes()
        blob = subprocess.check_output(["git", "show", f"{COMMIT}:{relative}"], cwd=HERE)
        if data != blob:
            raise ValueError(f"Extracted source differs from pinned Git blob: {relative}")
        destination = HERE / "snapshot" / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(data)
        entry = {"path": "snapshot/" + relative, "sha256": digest(data),
                 "bytes": len(data), "upstream_path": relative,
                 "matches_pinned_git_blob": True}
        if relative in MODULES:
            adapted = data.decode("utf-8")
            changes = REPLACEMENTS.get(MODULES[relative], [])
            for old, new in changes:
                if adapted.count(old) != 1:
                    raise ValueError(f"Expected one import occurrence: {relative}: {old}")
                adapted = adapted.replace(old, new)
            if without_imports(data.decode("utf-8")) != without_imports(adapted):
                raise ValueError(f"Non-import AST changed: {relative}")
            runtime = HERE / "runtime" / MODULES[relative]
            runtime.parent.mkdir(parents=True, exist_ok=True)
            runtime.write_bytes(adapted.encode("utf-8"))
            entry.update(runtime_path=runtime.relative_to(HERE).as_posix(),
                         runtime_sha256=digest(runtime.read_bytes()),
                         import_adaptations=[{"before": a, "after": b} for a, b in changes],
                         non_import_ast_equal=True)
        records.append(entry)
    shared = []
    for relative in ("src/qgeom/core/bands.py", "src/qgeom/core/model.py"):
        data = (HERE.parents[1] / relative).read_bytes()
        original = (source / relative).read_bytes()
        if data != original:
            raise ValueError(f"Canonical shared helper differs: {relative}")
        shared.append({"path": relative, "sha256": digest(data), "matches_snapshot": True})
    for relative in ("runtime/__init__.py", "runtime/geometry/__init__.py"):
        (HERE / relative).write_text('"""Isolated import namespace for the attributed Phase-5 snapshot."""\n', encoding="utf-8")
    manifest = {
        "upstream_repository": "https://github.com/GinGerLicK3r/kubo-identify",
        "upstream_commit": COMMIT,
        "attribution": "Phu Nguyen's Phase-5 study and supporting geometry code; original file headers retained.",
        "source_kind": "Existing extracted local directory, independently verified against pinned Git object blobs",
        "license": "No LICENSE or COPYING file found in the supplied extracted tree; no new license is inferred.",
        "policy": "Exact source bytes under snapshot; runtime changes imports only; canonical qgeom is not shadowed.",
        "files": records, "shared_canonical_helpers": shared,
    }
    (HERE / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Packaged {len(records)} exact source/assets and {len(MODULES)} isolated runtime modules.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])

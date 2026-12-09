"""Read-only SHA-256, syntax, import-closure and import-only adaptation checks.

No dependency modules are imported and no scientific calculation is performed.
"""
import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest = json.loads((HERE / "MANIFEST.json").read_text(encoding="utf-8"))
    checked = 0
    for entry in manifest["files"]:
        source = HERE / entry["path"]
        assert digest(source) == entry["sha256"], source
        if "runtime_path" not in entry:
            continue
        runtime = HERE / entry["runtime_path"]
        assert digest(runtime) == entry["runtime_sha256"], runtime
        expected = source.read_text(encoding="utf-8")
        for change in entry["import_adaptations"]:
            assert expected.count(change["before"]) == 1, source
            expected = expected.replace(change["before"], change["after"])
        assert runtime.read_text(encoding="utf-8") == expected, runtime
        tree = ast.parse(expected, filename=str(runtime))
        package = "third_party.phu_phase5." + ".".join(runtime.relative_to(HERE).parts[:-1])
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                if node.level:
                    name = importlib.util.resolve_name("." * node.level + (node.module or ""), package)
                    candidates = [name]
                    if not node.module:
                        candidates += [name + "." + alias.name for alias in node.names]
                else:
                    candidates = [node.module]
                for name in candidates:
                    if name.startswith("third_party.phu_phase5"):
                        path = ROOT.joinpath(*name.split("."))
                        assert path.is_dir() or path.with_suffix(".py").is_file(), name
                    elif name.startswith("qgeom"):
                        path = ROOT / "src" / Path(*name.split("."))
                        assert path.is_dir() or path.with_suffix(".py").is_file(), name
                    else:
                        assert name.split(".")[0] in sys.stdlib_module_names | {"numpy"}, name
            elif isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] in sys.stdlib_module_names | {"numpy"}, alias.name
        checked += 1
    for entry in manifest["shared_canonical_helpers"]:
        assert digest(ROOT / entry["path"]) == entry["sha256"], entry["path"]
    print(f"PASS: {len(manifest['files'])} exact snapshot files; {checked} import-only runtime modules; closed static dependencies; canonical helpers unchanged.")


if __name__ == "__main__":
    main()

"""Verify the submission package using files, hashes, and Python syntax only.

No scientific modules are imported, and no labels, training, or fits are run.
Run from any directory; use --root for a clean exported checkout and --output
to save the complete JSON result.
"""
from __future__ import annotations

import argparse
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit


class Audit:
    def __init__(self, root: Path):
        self.root = root.resolve()
        self.checks = []
        self.errors = []

    def path(self, relative: str) -> Path:
        path = (self.root / relative).resolve()
        if not path.is_relative_to(self.root):
            raise ValueError(f"Path escapes repository: {relative}")
        return path

    def run(self, name, operation):
        try:
            details = operation()
        except Exception as error:
            self.checks.append({"name": name, "passed": False, "error": str(error)})
            self.errors.append(f"{name}: {error}")
        else:
            self.checks.append({"name": name, "passed": True, "details": details})

    def read_json(self, relative):
        return json.loads(self.path(relative).read_text(encoding="utf-8-sig"))

    def check_file(self, relative, expected_hash, expected_bytes=None):
        path = self.path(relative)
        data = path.read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        if actual != expected_hash:
            raise ValueError(f"SHA-256 mismatch: {relative}")
        if expected_bytes is not None and len(data) != expected_bytes:
            raise ValueError(f"Size mismatch: {relative}")
        return len(data)


def check_third_party(audit):
    command = [sys.executable, "-B", str(audit.path("third_party/phu_phase5/verify_snapshot.py"))]
    result = subprocess.run(command, cwd=audit.root, capture_output=True, text=True, timeout=30)
    if result.returncode:
        raise ValueError(result.stderr.strip() or result.stdout.strip())
    return {"method": "Standalone standard-library static verifier", "result": result.stdout.strip()}


def check_side_tracks(audit):
    manifest = audit.read_json("side_tracks/manifest.json")
    implementations = set()
    wrappers = set()
    for entry in manifest["scripts"]:
        audit.check_file(entry["implementation"], entry["sha256"], entry.get("bytes"))
        if entry["implementation"] in implementations or entry["legacy_entry_point"] in wrappers:
            raise ValueError(f"Duplicate script mapping: {entry['implementation']}")
        implementations.add(entry["implementation"])
        wrappers.add(entry["legacy_entry_point"])
        source = audit.path(entry["legacy_entry_point"]).read_text(encoding="utf-8-sig")
        tree = ast.parse(source)
        calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
                 and isinstance(node.func, ast.Name) and node.func.id == "_load_side_track"]
        if len(calls) != 1 or not calls[0].args or not isinstance(calls[0].args[0], ast.Constant):
            raise ValueError(f"Missing unique compatibility-loader call: {entry['legacy_entry_point']}")
        if calls[0].args[0].value != entry["implementation"]:
            raise ValueError(f"Wrong compatibility target: {entry['legacy_entry_point']}")
    total = 0
    for entry in manifest["evidence"]:
        total += audit.check_file(entry["path"], entry["sha256"], entry.get("bytes"))
    return {"implementation_hashes": len(implementations), "wrapper_mappings": len(wrappers),
            "evidence_hashes": len(manifest["evidence"]), "evidence_bytes": total}


def check_manifest(audit, relative):
    manifest = audit.read_json(relative)
    entries = manifest.get("files")
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"Expected a nonempty files array: {relative}")
    total = 0
    seen = set()
    for entry in entries:
        path = entry.get("archive_path", entry.get("path"))
        if not path or path in seen:
            raise ValueError(f"Missing or duplicate asset path in {relative}: {path}")
        seen.add(path)
        total += audit.check_file(path, entry["sha256"], entry.get("size_bytes", entry.get("bytes")))
    return {"manifest": relative, "files": len(seen), "bytes": total}


def check_python_syntax(audit):
    roots = ["scripts", "src", "third_party/phu_phase5/runtime", "side_tracks"]
    checked = []
    for relative in roots:
        for path in sorted(audit.path(relative).rglob("*.py")):
            if "__pycache__" in path.parts or (relative == "side_tracks" and path.parent.name != "scripts"):
                continue
            ast.parse(path.read_text(encoding="utf-8-sig"), filename=path.relative_to(audit.root).as_posix())
            checked.append(path.relative_to(audit.root).as_posix())
    return {"parsed_files": len(checked), "roots": roots, "execution": "None"}


def markdown_sources(audit):
    sources = {audit.path("README.md"), audit.path("third_party/phu_phase5/README.md")}
    sources.update(audit.path("side_tracks").rglob("README.md"))
    for path in audit.path("deliverables").rglob("*.md"):
        relative = path.relative_to(audit.path("deliverables"))
        if not any(part in {"evidence", "snapshot", "original"} for part in relative.parts):
            sources.add(path)
    for name in ("docs/DELIVERABLES.md", "docs/REPRODUCIBILITY.md", "docs/REPOSITORY_ORGANIZATION.md", "docs/FRAMEWORK_GUIDE.md"):
        path = audit.path(name)
        if path.exists():
            sources.add(path)
    return sorted(sources)


def check_markdown_links(audit):
    # Links inside code blocks are examples rather than document navigation.
    pattern = re.compile(r"!?\[[^\]\n]*\]\((<[^>]+>|[^\s)]+)(?:\s+[\"'][^\n]*?[\"'])?\)")
    checked = 0
    broken = []
    sources = markdown_sources(audit)
    for source in sources:
        text = source.read_text(encoding="utf-8-sig")
        text = re.sub(r"```.*?```", "", text, flags=re.S)
        for match in pattern.finditer(text):
            target = match.group(1).strip("<>")
            parsed = urlsplit(target)
            if parsed.scheme or parsed.netloc or not parsed.path:
                continue
            # GitHub relative local links; leading / is repository-root relative.
            target_path = unquote(parsed.path)
            destination = ((audit.root if target_path.startswith("/") else source.parent)
                           / target_path.lstrip("/")).resolve()
            checked += 1
            if not destination.is_relative_to(audit.root) or not destination.exists():
                broken.append(f"{source.relative_to(audit.root).as_posix()} -> {target}")
    if broken:
        raise ValueError("Broken local links: " + "; ".join(broken))
    return {"markdown_files": len(sources), "local_link_paths_checked": checked,
            "scope": "Current README and new deliverable navigation; archived evidence Markdown excluded; URL destinations and section anchors not fetched"}


def check_active_dependencies(audit):
    side_manifest = audit.read_json("side_tracks/manifest.json")
    wrappers = {entry["legacy_entry_point"] for entry in side_manifest["scripts"]}
    documentation = audit.path("deliverables/local_dependencies.json")
    exceptions = audit.read_json("deliverables/local_dependencies.json").get("dependencies", []) if documentation.exists() else []
    unresolved = []
    documented = []
    count = 0
    for path in sorted(audit.path("scripts").glob("*.py")):
        relative = path.relative_to(audit.root).as_posix()
        if relative in wrappers or relative == "scripts/verify_deliverables.py":
            continue
        count += 1
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        strings = {node.value for node in ast.walk(tree) if isinstance(node, ast.Constant)
                   and isinstance(node.value, str) and "\n" not in node.value}
        for literal in sorted(strings):
            normalized = literal.replace("\\", "/")
            if not (normalized == "tmp" or re.search(r"(^|/)tmp/", normalized)):
                continue
            entry = next((item for item in exceptions if item.get("script") == relative
                          and item.get("literal") == literal), None)
            if not entry or not entry.get("documentation") or not audit.path(entry["documentation"]).is_file():
                unresolved.append(f"{relative}: {literal}")
            else:
                documented.append({"script": relative, "literal": literal, "documentation": entry["documentation"]})
    if unresolved:
        raise ValueError("Undocumented local tmp dependencies: " + "; ".join(unresolved))
    return {"active_scripts_checked": count, "documented_local_dependencies": documented,
            "historical_wrappers_excluded": len(wrappers)}


def check_environment_snapshot(audit):
    snapshot = audit.read_json("deliverables/environment.json")
    requirements = audit.path("requirements-deliverables.txt").read_text(encoding="utf-8")
    lines = {line.strip() for line in requirements.splitlines() if line.strip() and not line.startswith("#")}
    expected = {name + "==" + item["version"] for name, item in snapshot["packages"].items()}
    if lines != expected:
        raise ValueError("Requirements do not match recorded direct-dependency versions")
    return {"python": snapshot["python"], "packages": snapshot["packages"],
            "scope": snapshot["scope"], "current_environment_required_to_match": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, help="Write complete JSON audit result")
    args = parser.parse_args()
    audit = Audit(args.root)
    audit.run("third_party_snapshot", lambda: check_third_party(audit))
    audit.run("side_tracks", lambda: check_side_tracks(audit))
    for name in ("q1_two_band", "multiband_q2", "report", "slides"):
        filename = "manifest.json" if name in {"report", "slides"} else "MANIFEST_SHA256.json"
        relative = f"deliverables/{name}/{filename}"
        audit.run(name + "_manifest", lambda relative=relative: check_manifest(audit, relative))
    audit.run("python_syntax", lambda: check_python_syntax(audit))
    audit.run("markdown_links", lambda: check_markdown_links(audit))
    audit.run("active_script_dependencies", lambda: check_active_dependencies(audit))
    audit.run("environment_snapshot", lambda: check_environment_snapshot(audit))
    result = {"schema_version": 1, "generated_utc": datetime.now(timezone.utc).isoformat(),
              "status": "PASS" if not audit.errors else "FAIL", "scientific_execution_performed": False,
              "checks": audit.checks, "errors": audit.errors}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"{result['status']}: {sum(check['passed'] for check in audit.checks)}/{len(audit.checks)} static integrity checks")
    for error in audit.errors:
        print(error)
    return 0 if not audit.errors else 1


if __name__ == "__main__":
    raise SystemExit(main())

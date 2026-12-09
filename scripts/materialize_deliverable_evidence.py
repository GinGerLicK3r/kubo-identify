"""Verify packaged evidence and restore absent historical paths, without science.

This command never overwrites an existing file. It uses only the Python standard
library and never imports experiment modules or updates workflow accounting.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil


ROOT = Path(__file__).resolve().parents[1]
MANIFESTS = (
    "deliverables/q1_two_band/MANIFEST_SHA256.json",
    "deliverables/multiband_q2/MANIFEST_SHA256.json",
)


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def safe_path(root: Path, relative: str, prefixes: tuple[str, ...]) -> Path:
    if not isinstance(relative, str) or "\\" in relative or ":" in relative:
        raise ValueError(f"Invalid repository-relative path: {relative!r}")
    parts = PurePosixPath(relative)
    if parts.is_absolute() or ".." in parts.parts or not parts.parts:
        raise ValueError(f"Unsafe repository-relative path: {relative!r}")
    if not any(relative.startswith(prefix + "/") for prefix in prefixes):
        raise ValueError(f"Path outside permitted evidence locations: {relative}")
    path = root.joinpath(*parts.parts)
    if not path.resolve().is_relative_to(root.resolve()):
        raise ValueError(f"Path resolves outside repository: {relative}")
    # Reject symlinks/junctions in the evidence path even when they resolve inside.
    cursor = root
    for part in parts.parts:
        cursor = cursor / part
        if cursor.is_symlink() or getattr(cursor, "is_junction", lambda: False)():
            raise ValueError(f"Evidence path traverses a link: {relative}")
    return path


def inspect(root: Path, check_existing: bool = True):
    """Return verified source/destination pairs; finish preflight before copying."""
    entries = []
    destinations = set()
    total_bytes = 0
    for manifest_name in MANIFESTS:
        manifest = json.loads((root / manifest_name).read_text(encoding="utf-8"))
        if manifest.get("schema_version") != 1:
            raise ValueError(f"Unsupported manifest version: {manifest_name}")
        for entry in manifest["files"]:
            source = safe_path(root, entry["archive_path"], ("deliverables",))
            destination = safe_path(root, entry["original_path"],
                                    ("workflow/work", "workflow/outbox"))
            if entry["original_path"] in destinations:
                raise ValueError(f"Duplicate destination: {entry['original_path']}")
            destinations.add(entry["original_path"])
            if not source.is_file() or source.stat().st_size != entry["size_bytes"]:
                raise ValueError(f"Missing or wrong-sized archive: {entry['archive_path']}")
            if digest(source) != entry["sha256"]:
                raise ValueError(f"Archive hash mismatch: {entry['archive_path']}")
            if check_existing and destination.exists():
                if not destination.is_file() or digest(destination) != entry["sha256"]:
                    raise ValueError(f"Existing evidence differs; refusing overwrite: {entry['original_path']}")
            entries.append((source, destination, entry))
            total_bytes += entry["size_bytes"]
    return entries, total_bytes


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT,
                        help="Repository root containing the packaged evidence")
    parser.add_argument("--verify-only", action="store_true",
                        help="Check archive hashes without creating historical paths")
    parser.add_argument("--check-existing", action="store_true",
                        help="With --verify-only, also compare any existing historical copies")
    args = parser.parse_args()
    root = args.root.resolve()
    entries, total_bytes = inspect(root, check_existing=not args.verify_only or args.check_existing)
    copied = 0
    if not args.verify_only:
        for source, destination, entry in entries:
            if destination.exists():
                if not destination.is_file() or digest(destination) != entry["sha256"]:
                    raise ValueError(f"Evidence changed after preflight: {entry['original_path']}")
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            # Exclusive creation protects against a concurrent writer after preflight.
            with source.open("rb") as reader, destination.open("xb") as writer:
                shutil.copyfileobj(reader, writer, length=1024 * 1024)
            if digest(destination) != entry["sha256"]:
                raise ValueError(f"Copied evidence hash mismatch: {entry['original_path']}")
            copied += 1
    print(json.dumps({"verified_files": len(entries), "verified_bytes": total_bytes,
                      "materialized_files": copied, "science_executed": False}, indent=2))


if __name__ == "__main__":
    main()

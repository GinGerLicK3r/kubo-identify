"""Pinned Phase-5 files; implementation imports live in the isolated runtime package."""
from pathlib import Path

SNAPSHOT = Path(__file__).resolve().parent / "snapshot"
STUDY = SNAPSHOT / "studies" / "phu"

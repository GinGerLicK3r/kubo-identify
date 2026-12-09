"""Load a categorized historical script without changing its legacy path context.

The canonical bytes live under ``side_tracks``.  Historical entry points remain
in ``scripts`` because recorded commands, sibling imports and root discovery use
that directory.  Loading is not a scientific authorization; original guards run
unchanged when a historical command is invoked.
"""

from pathlib import Path


def load_implementation(relative_path, namespace):
    legacy_path = Path(namespace["__file__"]).resolve()
    root = legacy_path.parent.parent
    implementation = (root / relative_path).resolve()
    side_tracks = (root / "side_tracks").resolve()
    if not implementation.is_relative_to(side_tracks):
        raise ValueError("Historical implementation must be inside side_tracks")
    # Preserve __file__, __name__, __package__ and the module globals.  In
    # particular, private functions remain available to sibling script imports.
    exec(compile(implementation.read_bytes(), str(implementation), "exec"), namespace)

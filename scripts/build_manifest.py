#!/usr/bin/env python3
"""Generate deterministic SHA-256 manifest.json of all tracked repo files."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXCLUDE = {
    "manifest.json",
    "scripts/crosscheck_bin",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def list_files() -> list[str]:
    try:
        out = subprocess.check_output(
            ["git", "ls-files"], cwd=ROOT, text=True, stderr=subprocess.DEVNULL
        )
        files = [line.strip() for line in out.splitlines() if line.strip()]
        if files:
            return sorted(f for f in files if f not in EXCLUDE and (ROOT / f).is_file())
    except (subprocess.SubprocessError, FileNotFoundError):
        pass
    found: list[str] = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(
            d for d in dirnames if d not in {".git", "__pycache__", "work"}
        )
        for fn in sorted(filenames):
            if fn.endswith((".pyc", ".pyo", ".o")):
                continue
            rel = (Path(dirpath) / fn).relative_to(ROOT).as_posix()
            if rel in EXCLUDE:
                continue
            found.append(rel)
    return sorted(found)


def main() -> None:
    entries: dict[str, dict[str, object]] = {}
    for rel in list_files():
        p = ROOT / rel
        entries[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    manifest = {
        "schema": "pc-145-sha256-manifest-v1",
        "file_count": len(entries),
        "files": entries,
    }
    out = ROOT / "manifest.json"
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out.name} with {len(entries)} entries.")


if __name__ == "__main__":
    main()

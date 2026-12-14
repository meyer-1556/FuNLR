#!/usr/bin/env python3
"""Recompute checksums after intentionally editing the canonical public fixture.

No data is copied or downloaded. Existing manifest entries define the asset set.
Run from any directory: python /path/to/FuNLR/scripts/update_public_demo_manifest.py
"""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1] / "src/funlr/data/public_sequences"
path = root / "assets.json"
manifest = json.loads(path.read_text())
manifest["source"] = "src/funlr/data/public_sequences"
for name in manifest["sha256"]:
    with (root / name).open("rb") as stream:
        manifest["sha256"][name] = hashlib.file_digest(stream, "sha256").hexdigest()
path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

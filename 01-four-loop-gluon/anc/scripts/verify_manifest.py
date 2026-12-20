#!/usr/bin/env python3
"""Check every file listed in MANIFEST.sha256 (file integrity only)."""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
entries = (ROOT/'MANIFEST.sha256').read_text().splitlines()
bad = []
for entry in entries:
    expected, name = entry.split('  ', 1)
    target = ROOT/name
    assert target.resolve().is_relative_to(ROOT.resolve()), name
    if not target.exists() or hashlib.sha256(target.read_bytes()).hexdigest() != expected:
        bad.append(name)
if bad:
    raise SystemExit('Changed or missing: '+', '.join(bad))
print('Verified', len(entries), 'files.')

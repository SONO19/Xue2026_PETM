#!/usr/bin/env python3
"""Restore repository data files split into transport-safe chunks."""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
manifest = json.loads((ROOT / 'large_file_manifest.json').read_text(encoding='utf-8'))

for entry in manifest['files']:
    output = ROOT / entry['path']
    output.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    size = 0
    with output.open('wb') as target:
        for part in entry['parts']:
            data = (ROOT / part).read_bytes()
            target.write(data)
            digest.update(data)
            size += len(data)
    if size != entry['size'] or digest.hexdigest() != entry['sha256']:
        output.unlink(missing_ok=True)
        raise RuntimeError(f'Checksum verification failed for {entry["path"]}')
    print(f'Restored and verified: {entry["path"]} ({size / 1024 / 1024:.2f} MiB)')

print(f'All {len(manifest["files"])} large data files were restored successfully.')

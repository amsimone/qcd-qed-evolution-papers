#!/usr/bin/env python3
"""Retrieve the hash-pinned published input files listed in primary-inputs.json.

The files come from their versioned arXiv source archives (and the FORM
packages release); they are not redistributed with this package.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]


def fetch(cache=None):
    for group in json.loads((ROOT/'primary-inputs.json').read_text()):
        downloaded = None
        for name, expected in group['files'].items():
            target = ROOT/name
            if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() == expected:
                continue
            if cache is not None:
                data = (Path(cache)/name).read_bytes()
            else:
                if downloaded is None:
                    request = urllib.request.Request(group['url'], headers={'User-Agent': 'cf4-gq-ancillary/1.0'})
                    with urllib.request.urlopen(request, timeout=120) as response:
                        downloaded = response.read()
                if group.get('plain_file'):
                    data = downloaded
                else:
                    relative = name.split(group['destination_prefix']+'/', 1)[1]
                    with tarfile.open(fileobj=io.BytesIO(downloaded)) as archive:
                        matches = [m for m in archive.getmembers() if m.isfile() and
                                   (m.name == relative or m.name.endswith('/'+relative))]
                        if len(matches) != 1:
                            raise ValueError('Ambiguous archive input '+name)
                        data = archive.extractfile(matches[0]).read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError('Input hash mismatch '+name)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        print('Verified inputs from', group['url'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--cache', type=Path, help='Directory that already holds the same files at the same '
                                                   'relative paths; avoids downloads.')
    fetch(parser.parse_args().cache)

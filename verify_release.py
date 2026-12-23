#!/usr/bin/env python3
"""Verify the paper snapshots and optionally rebuild the LaTeX sources."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
GLUON = ROOT/'01-four-loop-gluon'/'anc'
AUDITS = [GLUON/name/'audit.py' for name in (
    'spin-three', 'photon-nf2-spin-two', 'photon-cf2nf-spin-two', 'photon-closed-loop-spin-two',
    'photon-cfcanf-spin-two', 'photon-spin-four')]
AUDITS.append(ROOT/'02-mixed-three-loop-matrix'/'anc'/'direct-checks'/'audit.py')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(paper, provenance):
    pdf = paper/'paper.pdf'
    assert pdf.read_bytes().startswith(b'%PDF-') and digest(pdf) == provenance['pdf_sha256']
    assert (paper/'paper.tex').is_file()
    anc = paper/'anc'
    manifest = anc/'MANIFEST.sha256'
    for entry in manifest.read_text().splitlines():
        expected, name = entry.split('  ', 1)
        path = anc/name
        assert path.resolve().is_relative_to(anc.resolve()), name
        assert digest(path) == expected, path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', action='store_true', help='rebuild papers with latexmk in a temporary directory')
    parser.add_argument('--tables', action='store_true', help='verify numerical and analytic tables')
    parser.add_argument('--audits', action='store_true',
                        help='replay the direct operator calculations (about three minutes)')
    parser.add_argument('--inputs', action='store_true',
                        help='run the checks of published inputs; fetch the inputs first')
    args = parser.parse_args()
    sources = json.loads((ROOT/'provenance.json').read_text())
    for name, provenance in sources.items():
        paper = ROOT/name
        verify(paper, provenance)
        if args.build:
            with tempfile.TemporaryDirectory(prefix='evolution-paper-') as directory:
                sandbox = Path(directory)/name
                shutil.copytree(paper, sandbox, ignore=shutil.ignore_patterns(
                    'paper.pdf', 'paper.aux', 'paper.fdb_latexmk', 'paper.fls', 'paper.log',
                    'paper.out', 'paper.synctex.gz', '__pycache__'))
                subprocess.run(['latexmk', '-silent', '-pdf', '-halt-on-error', 'paper.tex'],
                               cwd=sandbox, check=True, stdout=subprocess.DEVNULL)
                assert (sandbox/'paper.pdf').read_bytes().startswith(b'%PDF-')
                log = (sandbox/'paper.log').read_text(errors='replace')
                for issue in ('undefined references', 'undefined citations', 'Overfull'):
                    assert issue not in log, (name, issue)
        print(f'{name} verified' + (' and rebuilt' if args.build else ''))

    if args.tables:
        subprocess.run([sys.executable, '-B', ROOT/'check_tables.py'], check=True)

    if args.audits:
        for script in AUDITS:
            subprocess.run([sys.executable, '-B', script.name], cwd=script.parent, check=True,
                           stdout=subprocess.DEVNULL)
            print(f'{script.parent.relative_to(ROOT)} audit passed')

    if args.inputs:
        if not (GLUON/'external').is_dir():
            sys.exit('Run python3 01-four-loop-gluon/anc/scripts/fetch_inputs.py first.')
        subprocess.run([sys.executable, '-B', GLUON/'scripts'/'input_checks.py'], cwd=GLUON, check=True)


if __name__ == '__main__':
    main()

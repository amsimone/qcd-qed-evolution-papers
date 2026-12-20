# QCD–QED evolution papers

Manuscripts and ancillary results by Simone Amoroso, Technology Innovation Institute, Abu Dhabi, United Arab Emirates.

| Paper | PDF | Source and ancillary material |
| --- | --- | --- |
| 1. Four-loop gluon splitting functions in the Abelian limit and photon evolution through \(\alpha\alpha_s^3\) | [PDF](01-four-loop-gluon/paper.pdf) | [LaTeX](01-four-loop-gluon/paper.tex) · [Ancillary guide](01-four-loop-gluon/anc/README.md) |
| 2. Space-like QCD–QED evolution at order \(\alpha_s^2\alpha\) | [PDF](02-mixed-three-loop-matrix/paper.pdf) | [LaTeX](02-mixed-three-loop-matrix/paper.tex) · [Numerical evaluator](02-mixed-three-loop-matrix/anc/evaluator/README.md) |
| 3. Polarized photon evolution from three-loop deep-inelastic scattering | [PDF](03-polarized-photon-evolution/paper.pdf) | [LaTeX](03-polarized-photon-evolution/paper.tex) · [Ancillary guide](03-polarized-photon-evolution/anc/README.md) |

Each paper directory contains its compiled PDF, editable LaTeX source and figure files,
and an `anc/` directory with analytic expressions, numerical data and code. The
[provenance record](provenance.json) identifies the source snapshots used for this collection.

## Build and check

Build a manuscript independently by running `latexmk -pdf -halt-on-error paper.tex`
in its directory. To check the entire collection from the repository root, run:

    python3 verify_release.py
    python3 verify_release.py --build

The second command compiles each paper in a temporary directory.
The quick numerical checks below need the Python dependencies documented
in the corresponding ancillary guides:

    python3 01-four-loop-gluon/anc/scripts/recompute_b2_momentum.py --check
    python3 02-mixed-three-loop-matrix/anc/evaluator/check.py
    python3 03-polarized-photon-evolution/anc/evaluate_moments.py --check

The papers describe the factorization schemes, normalization and sign conventions.
In the polarized paper the four-loop M-scheme quark result at general spin
contains an explicit pure-singlet conversion input. The complete first
moments in both schemes are included. The polarized gluon-diagonal
projection is accompanied by its checks and the qualification on the
independent four-loop test.

The manuscript bibliography and ancillary guides credit published inputs.

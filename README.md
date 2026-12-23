# QCD–QED evolution papers

Manuscripts and ancillary results by Simone Amoroso, Technology Innovation Institute and InnoviumAI, Abu Dhabi, United Arab Emirates.

| Paper | PDF | Source and ancillary material |
| --- | --- | --- |
| 1. Four-loop gluon splitting functions in the Abelian limit and photon evolution through \(\alpha\alpha_s^3\) | [PDF](01-four-loop-gluon/paper.pdf) | [LaTeX](01-four-loop-gluon/paper.tex) · [Ancillary guide](01-four-loop-gluon/anc/README.md) |
| 2. Space-like QCD–QED evolution at order \(\alpha_s^2\alpha\) | [PDF](02-mixed-three-loop-matrix/paper.pdf) | [LaTeX](02-mixed-three-loop-matrix/paper.tex) · [Numerical evaluator](02-mixed-three-loop-matrix/anc/evaluator/README.md) |
| 3. Polarized photon splitting functions through order \(\alpha\alpha_s^3\) | [PDF](03-polarized-photon-evolution/paper.pdf) | [LaTeX](03-polarized-photon-evolution/paper.tex) · [Ancillary guide](03-polarized-photon-evolution/anc/README.md) |

Paper 2 assembles the full unpolarized matrix at \((2,1)\). At \((3,1)\),
Papers 1 and 3 give the unpolarized and polarized outgoing photon rows,
respectively, with the scheme and representation coverage given in each paper.

Each paper directory contains its compiled PDF, editable LaTeX source and figure files,
and an `anc/` directory with analytic expressions, numerical data and code. The
[provenance record](provenance.json) identifies the source snapshots used for this collection.

## Build and check

Build a manuscript independently by running `latexmk -pdf -halt-on-error paper.tex`
in its directory. To check the entire collection from the repository root, run:

    python3 verify_release.py
    python3 verify_release.py --build

The second command compiles each paper in a clean temporary directory. Add `--tables` to run the table checks below.
Two further options repeat the checks that the papers cite:

    python3 verify_release.py --audits
    python3 01-four-loop-gluon/anc/scripts/fetch_inputs.py
    python3 verify_release.py --inputs

`--audits` replays the direct four-loop calculations of Paper 1 from their FORM logs and compares the
[direct three-loop results](02-mixed-three-loop-matrix/anc/direct-checks/README.md) of Paper 2 with its kernels.
The Paper 1 audits need only SymPy. The Paper 2 comparison also needs NumPy, SciPy and mpmath. Together they take about three minutes. `--inputs` runs the
[checks of published inputs](01-four-loop-gluon/anc/README.md#checks-of-published-inputs): sign and normalization
choices that all three papers rely on. The command before it downloads the published files, which are not
redistributed here.
The quick numerical checks below need the Python dependencies documented
in the corresponding ancillary guides:

    python3 -B 01-four-loop-gluon/anc/spin-three/audit.py
    python3 01-four-loop-gluon/anc/scripts/recompute_b2_momentum.py --check
    python3 02-mixed-three-loop-matrix/anc/evaluator/check.py
    python3 02-mixed-three-loop-matrix/anc/evaluator/spin2_benchmark.py
    python3 03-polarized-photon-evolution/anc/evaluate_moments.py --check

The papers describe the factorization schemes, normalization and sign conventions.
In the polarized paper the four-loop M-scheme quark result at general spin
contains an explicit pure-singlet conversion input. The complete first
moments in both schemes are included. A [direct spin-three calculation](01-four-loop-gluon/anc/spin-three/README.md)
confirms the \(C_F^4\) quark-to-gluon moment in Paper 1 and the corresponding
\(C_F^3\) quark coefficient in Paper 3. The Larin comparison precedes the shared
finite rotation. A direct gluon-diagonal test remains open. Paper 3 also supplies a connected quark combination in which the unknown finite pure-singlet term cancels against the polarized DIS coefficient.

The manuscript bibliography and ancillary guides credit published inputs.

## Reproducing the tables and figures

From the repository root, run the commands below in order to rebuild the new data products and compare the tables with the input records. For a quick check using the committed data, run just the last command.

    python3 -B polarized_predictions.py
    python3 -B matching_benchmarks.py
    python3 -B 02-mixed-three-loop-matrix/anc/evaluator/xspace_benchmark.py
    MPLBACKEND=Agg python3 -B plot_benchmarks.py
    python3 -B check_tables.py

The calculation uses NumPy 1.26.4, SciPy 1.13.1, SymPy 1.14.0 and mpmath 1.3.0. Plotting also needs Matplotlib. Regenerating data can change low-order digits across platforms. The SHA-256 manifests describe the distributed files.

The table test compares exact coefficients and numerical cells at the precision printed in LaTeX, including the BB10 source, both finite matching convolutions and the spin-three gluon decomposition. It checks the archived inverse-transform residuals and the threshold expansion of the polarized Abelian projection. The spin-three check also reconstructs the direct operator result from the archived FORM logs and compares both schemes with the all-spin DIS expressions.

Paper 2 includes a five-flavour model evolution and a fitted MSHT20 QED slope benchmark. The evaluator guide documents both reproduction commands. The finite matching examples in Papers 1 and 3 use different fixed inputs. They are separate benchmarks and should not be added to one another.

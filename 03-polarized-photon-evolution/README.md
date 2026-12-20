# Polarized photon evolution from three-loop deep-inelastic scattering

[Paper PDF](paper.pdf) · [LaTeX source](paper.tex) · [Ancillary guide](anc/README.md)

The package includes the full three-loop polarized photon row, the
four-loop Mellin results, the four-loop gluon \(x\)-space kernel,
and the fixed-scale benchmark. [Spin-one data](anc/31/spin-one.json)
give the complete first moments in both Larin and M. The [polarized
gluon-diagonal projection](anc/gluon-diagonal-projection/PROJECTION.md)
includes its own formulas, checks and scope.

Evaluate the supplied moments in the splitting-function sign convention:

    python3 anc/evaluate_moments.py --order 3 --scheme M --N 3
    python3 anc/evaluate_moments.py --order 3 --scheme M --N 1

The output at general spin gives the additional finite conversion
term for the M-scheme pure-singlet quark coefficient explicitly.

Build with `latexmk -pdf -halt-on-error paper.tex`.

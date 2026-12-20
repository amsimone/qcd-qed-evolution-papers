# Four-loop gluon splitting functions and photon evolution

[Paper PDF](paper.pdf) · [LaTeX source](paper.tex) · [Ancillary guide](anc/README.md)

The package includes the Abelian quark-to-gluon and gluon-diagonal
coefficients, the unpolarized photon row, the finite LUX conversion,
and the replacement fits and fixed-input benchmarks.

The [supplementary checks](anc/validation/) record the gluon-diagonal
comparisons and the large-spin reciprocity test. Their report prose
retains the original analysis-workspace paths. The corresponding
[gluon moment data](anc/gamma-gg3-cf3nf-N.json) and [\(x\)-space kernel](anc/Pgg3-cf3nf-x.frm)
are available here.

To reproduce the fixed-scale photon momentum table with SymPy and mpmath:

    python3 anc/scripts/recompute_b2_momentum.py --check

Build with `latexmk -pdf -halt-on-error paper.tex`.

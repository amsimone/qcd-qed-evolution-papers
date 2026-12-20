# Space-like QCD–QED evolution at order \(\alpha_s^2\alpha\)

[Paper PDF](paper.pdf) · [LaTeX source](paper.tex) · [Ancillary guide](anc/README.md)

The package includes the flavour-resolved mixed matrix, the incoming-photon
comparison, and the [standalone numerical evaluator](anc/evaluator/README.md)
with its runtime inputs. Run `python3 anc/evaluator/check.py` to reproduce
the moment and convolution checks. Run `python3 anc/evaluator/spin2_benchmark.py`
to reproduce the fixed-flavour momentum evolution from 10 to 100 GeV.

Build with `latexmk -pdf -halt-on-error paper.tex`.

The [x-space benchmark](anc/evaluator/xspace_benchmark.py) evolves the same initial momentum fractions using explicit input shapes and checks the integrated result. [Figure](evolution.pdf) · [Data](anc/evaluator/results/xspace_benchmark.json)

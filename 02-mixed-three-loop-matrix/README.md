# Space-like QCD–QED evolution at order \(\alpha_s^2\alpha\)

[Paper PDF](paper.pdf) · [LaTeX source](paper.tex) · [Ancillary guide](anc/README.md)

The package includes the flavour-resolved mixed matrix, the incoming-photon
comparison, and the [standalone numerical evaluator](anc/evaluator/README.md)
with its runtime inputs. Run `python3 anc/evaluator/check.py` to reproduce
the moment and convolution checks.

Build with `latexmk -pdf -halt-on-error paper.tex`.

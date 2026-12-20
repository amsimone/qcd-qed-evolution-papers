# Space-like QCD–QED evolution at order αₛ²α

The coefficient multiplies (αₛ/2π)²(α/2π). All kernel moments are Mellin[P] with γ = −Mellin[P]. The first index denotes the observed parton.

* The two incoming photon CFCA files give Vq for a quark plus antiquark and Vg for a gluon. The gg complement file includes both endpoint distributions.
* Pgamma21-N.frm and Pgamma21-x.frm contain the outgoing photon row. Charge, flavour and colour factors are listed in their headers.
* sea.json gives the closed-line and external-line coefficients of the charge-even pure-singlet block. In compressed HPL words an index of magnitude m denotes m−1 zeros followed by its sign. Empty words equal unity.
* comparison.csv gives the five-flavour values in Section 6. The columns are x, Kq, Kq fit, Kg, Kg fit, Kq minus fit and Kg minus fit. The CSV omits the x multiplier used on the two gluon columns in the paper.
* The validation JSON contains the unrounded numerical checks of the five-flavour matrix. The flavour order in the even sector is u,d,s,c,b,g,photon.
* Running python3 coefficients.py from this directory with SymPy installed regenerates the analytic appendix as coefficients.tex. The exact expressions are checked before output.
* The [numerical evaluator](evaluator/README.md) computes the full matrix with the documented structural inputs. It includes the verified runtime data, a usage example, and a check of four Mellin moments, valence, momentum and three convolution cases.

These data supplement the relations in the paper. A general PDF evolution solver and the individual integral reductions are outside this release.

## Coupled evolution

`evaluator/spin2_benchmark.py` solves the momentum equations. `evaluator/xspace_benchmark.py` evolves the corresponding five-flavour densities and supplies the data for the evolution figure. See the [evaluator guide](evaluator/README.md).

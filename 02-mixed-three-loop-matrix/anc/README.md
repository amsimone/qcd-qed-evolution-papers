# Space-like QCD–QED evolution at order αₛ²α

The coefficient multiplies (αₛ/2π)²(α/2π). All kernel moments are Mellin[P] with γ = −Mellin[P]. The first index denotes the observed parton.

* The two incoming photon CFCA files give Vq for a quark plus antiquark and Vg for a gluon. The gg complement file includes both endpoint distributions.
* Pgamma21-N.frm and Pgamma21-x.frm contain the outgoing photon row. Charge, flavour and colour factors are listed in their headers.
* sea.json gives the closed-line and external-line coefficients of the charge-even pure-singlet block. In compressed HPL words an index of magnitude m denotes m−1 zeros followed by its sign. Empty words equal unity.
* comparison.csv gives the five-flavour values in Section 6. The columns are x, Kq, Kq fit, Kg, Kg fit, Kq minus fit and Kg minus fit. The CSV omits the x multiplier used on the two gluon columns in the paper.
* The validation JSON contains the unrounded numerical checks of the five-flavour matrix. The flavour order in the even sector is u,d,s,c,b,g,photon.
* Running python3 coefficients.py from this directory with SymPy installed regenerates the analytic appendix as coefficients.tex. The exact expressions are checked before output.
* The [numerical evaluator](evaluator/README.md) computes the full matrix with the documented structural inputs. It includes the verified runtime data, a usage example, and a check of four Mellin moments, valence, momentum and three convolution cases.
* [direct-checks](direct-checks/README.md) holds the result files of the direct fixed-spin operator calculations quoted in the paper. Run `python3 -B direct-checks/audit.py` to compare their 27 moments with the kernels of the evaluator. It needs the same Python packages as the evaluator.

These data supplement the relations in the paper. A general PDF evolution solver is outside this release. So are the integral reductions themselves: the direct calculations are represented by their result files, without FORM inputs or logs.

The paper also states that the photon source reproduces the finite conversion of Eq. (7.14) of arXiv:1708.01256 and the kernel of Eq. (30) of arXiv:1512.00612 at N = 2, 4 and 6. Both statements are checked by `scripts/input_checks.py` in the [ancillary files of the companion paper](../../01-four-loop-gluon/anc/README.md) on the four-loop gluon splitting functions, which hold the published inputs they need.

## Coupled evolution

`evaluator/spin2_benchmark.py` solves the momentum equations. `evaluator/xspace_benchmark.py` evolves the corresponding five-flavour densities and supplies the data for the evolution figure. See the [evaluator guide](evaluator/README.md).

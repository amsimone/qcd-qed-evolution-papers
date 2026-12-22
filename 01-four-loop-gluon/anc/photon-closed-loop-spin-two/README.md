# Direct four-loop spin-two test of a photon-from-quark term with the photon on a closed loop

This calculation gives the \(C_F T_F^2 n_f \sum_i e_i^2\) term of \(P_{\gamma q_j}^{(3,1)}\) at \(N=2\) from operator matrix elements. This is one of the three colour terms of source B. The result is

    -11503/6561 + 32 zeta(3)/27

with both couplings divided by 2π. It equals the entry of the spin-two table of the paper, which comes from the structure-function route. No three- or four-loop splitting function, coefficient function or momentum sum enters the extraction; two lower-order counterterms are inputs, as described below. The same sector at \(N=4\) is in `../photon-spin-four`.

## Quick check

Run from this directory with Python 3.9 or later and SymPy. No loop program is required.

    python3 -B audit.py

The script reads the FORM output in **reductions.zip**, checks the recorded hashes of the FORM inputs and repeats the subtraction. Before the final comparison it verifies three published QCD anomalous dimensions obtained from the same graphs, the cancellation of all higher poles, and the absence of \(\zeta_2\) in the four-loop simple pole.

## Calculation

Three families of graphs are needed, each without and with a one-loop fermion polarization on one gluon.

- **P**: the photon field-strength bilinear on a closed quark loop that is joined to the external quark line by two gluons. 3 graphs at three loops, 6 at four.
- **S**: the quark operator on the closed loop, as vertex and sail insertions. 4 and 8 graphs. This is the pure-singlet quark matrix element.
- **A**: the gauge bilinear on the single exchange of the external quark line. 1 and 2 graphs. This is the gluon operator between quark states.

Longitudinal gluon terms cancel by the Ward identity of the closed loop or by transversality of the bilinear, so Feynman gauge is used. Scalar integrals use \(Q^2=1\), \(d=4-2\epsilon\) and FORCER.

With \(c=4/(3\epsilon)\), the one-loop photon-from-quark counterterm \(z_1\), the one-loop quark-from-gluon counterterm \(Z_{qg}\) and the two-loop photon-from-gluon counterterm \(Z_{\gamma g}\),

    Zint4 = -pole[P4 + 2 c P3 + z1 (S3 + 2 c S2) + Zgg (A2 + 2 c A1)]

and the moment is \(-4\,Z_{\rm int4}[\epsilon^{-1}]/16\). The last two counterterms involve gluon states. **audit.py** takes them from the literature; the generator used values computed in the companion project. Replacing the photon bilinear by the quark operator in the same formula gives the three-loop pure-singlet \(C_F T_F^2 n_f^2\) anomalous dimension, which is one of the controls.

The value from the structure-function route was known before this calculation was set up. The generator never reads it, and nothing was adjusted to it.

## Contents of reductions.zip

- **runs/** holds the FORM inputs and reduction logs of all 24 integrals and one record per integral with the input hashes.
- **generator/** holds the Python code that wrote those inputs. Set the environment variables FORM and FORCER to rerun it; the published FORCER library is required. The driver also reads archived lower-order results and a table of published moments that are not included here.

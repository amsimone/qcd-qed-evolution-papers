# Direct four-loop spin-two test of one photon-from-quark colour term

This calculation gives the \(C_F T_F^2 n_f^2\,e_j^2\) term of \(P_{\gamma q_j}^{(3,1)}\) at \(N=2\) from operator matrix elements. The result is

    -2035/2187 + 128 zeta(3)/81

with both couplings divided by 2π. It equals the entry for source A in the spin-two table of the paper, which comes from the structure-function route. No splitting function, coefficient function or momentum sum enters the extraction.

The test covers one of the six colour terms of A. The same term at \(N=4\) is in `../photon-spin-four`. It says nothing about the other terms of the row.

## Quick check

Run from this directory with Python 3.9 or later and SymPy. No loop program is required.

    python3 -B audit.py

The script reads the FORM output in **reductions.zip**, checks the recorded hashes of the FORM inputs and repeats the subtraction. It passes two gates before the final comparison: the published three-loop non-singlet \(C_F T_F^2 n_f^2\) anomalous dimension at \(N=2\), and the three higher poles of the four-loop counterterm.

## Calculation

The spin-two photon field-strength bilinear sits on one exchange of an off-shell external quark line. The gluon exchange carries two one-loop fermion polarizations in sequence. Four four-loop graphs contribute. The same dressed gluon in the quark operator gives one vertex, two sails and one field graph at three loops. The lower orders with zero and one polarization are recomputed to the depth their multipliers need. Scalar integrals use \(Q^2=1\), \(d=4-2\epsilon\) and FORCER.

With \(c=4/(3\epsilon)\), \(Z_{\gamma q,1}=-8/(3\epsilon)\), bare photon-operator matrix elements \(\Omega_k\), quark-operator vertices \(G_1,G_b,G_{bb}\) and field graphs \(f_b,f_{bb}\),

    Zqbb = pole[fbb + 2 c fb]
    Zqq3 = -pole[Gbb + 2 c Gb + c^2 G1 + Zqbb]
    Z4   = -pole[Omega4 + 2 c Omega3 + c^2 Omega2 + Zqbb Omega1
                 + Zgq1 (Gbb + 2 c Gb + c^2 G1 + Zqbb)]

The moment is \(-4\,Z_4[\epsilon^{-1}]/16\). The higher poles obey \(Z_4[\epsilon^{-k}]=\tfrac23\,(Z_3-Z_{qq3})[\epsilon^{-(k-1)}]\) for \(k=2,3,4\).

The value from the structure-function route was known before this calculation was set up. It was compared only after the gates had passed, and nothing was adjusted to it.

## Contents of reductions.zip

- **runs/** holds the FORM inputs and logs of all 25 integrals and one record per integral with the input hashes.
- **generator/** holds the Python code that wrote those inputs. Set the environment variables FORM and FORCER to rerun it; the published FORCER library is required. The driver also contains a regression against an earlier three-loop run and a comparison with a table of published moments, neither of which is included here. The checks in **audit.py** replace them with the published numbers.

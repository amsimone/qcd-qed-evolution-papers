# Direct four-loop spin-two test of the C_F² T_F n_f photon-from-quark term

This calculation gives the \(C_F^2 T_F n_f\,e_j^2\) term of \(P_{\gamma q_j}^{(3,1)}\) at \(N=2\) from operator matrix elements. The result is

    -18025/2916 - 560 zeta(3)/81 + 64 zeta(4)/9

with both couplings divided by 2π. It equals the entry for source A in the spin-two table of the paper, which comes from the structure-function route. No splitting function, coefficient function or momentum sum enters the extraction.

The test covers one colour term. The same term at \(N=4\) is in `../photon-spin-four`, and the \(C_F C_A T_F n_f\) term at \(N=2\) is in `../photon-cfcanf-spin-two`. The other terms with \(C_A\) need gauge self-interactions and are not tested.

## Quick check

Run from this directory with Python 3.9 or later and SymPy. No loop program is required.

    python3 -B audit.py

The script reads the FORM output in **reductions.zip**, checks the recorded hashes of the FORM inputs and repeats the renormalization. Before the final comparison it verifies the published three-loop non-singlet \(C_F^2 T_F n_f\) anomalous dimension at \(N=2\), the cancellation of all higher poles in the anomalous dimensions, and the absence of \(\zeta_2\) in the four-loop simple pole.

## Calculation

The spin-two photon field-strength bilinear sits on one exchange of an off-shell external quark line. There are 72 four-loop graphs. In 60 of them two gluons attach to the external line and one carries a one-loop fermion polarization; the other is in Landau gauge. In 12 a single gluon carries one of the three two-loop polarization graphs with an internal gluon. A closed loop with three gluons contributes only to \(C_A\) terms. The photon-to-gluon counterterm and the quark operator on a closed loop carry \(\sum_i e_i^2\) and belong to source B.

The quark operator needs 44 three-loop graphs with the same content. All lower orders are recomputed to the depth their multipliers need: families O1, O2, O3cc, O3b for the photon operator and Q1, Q2, Qb for the quark operator. Scalar integrals use \(Q^2=1\), \(d=4-2\epsilon\) and FORCER.

Write \(C\) for \(C_F\) and \(n\) for \(T_F n_f\). The bare coupling is \(a_B=a\,[1+\tfrac{4}{3\epsilon}n a+\tfrac{2}{\epsilon}nC a^2]\). With bare photon matrix element \(\Omega\), quark vertex \(G\) and field function \(F\), the three conditions

    Z2 (1 - F)                finite
    Zqq Z2 (1 + G)            finite
    Z2 [Omega + Zgq (1 + G)]  finite

are solved order by order for pure-pole counterterms. The moment is \(-4\,Z_{\gamma q}[a^3C^2n,\epsilon^{-1}]/16\).

The value from the structure-function route was known before this calculation was set up. It was compared only after the gates had passed, and nothing was adjusted to it.

## Contents of reductions.zip

- **runs/** holds the FORM inputs and reduction logs of all 179 integrals and one record per integral with the input hashes.
- **generator/** holds the Python code that wrote those inputs. Set the environment variables FORM and FORCER to rerun it; the published FORCER library is required. The driver also compares with archived lower-order results and a table of published moments that are not included here. The checks in **audit.py** replace them with the published numbers.

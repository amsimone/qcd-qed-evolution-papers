# Direct four-loop spin-two test of a photon-from-quark term with a gauge self-interaction

This calculation gives the \(C_F C_A T_F n_f\) term of \(P_{\gamma q_j}^{(3,1)}\) at \(N=2\) from operator matrix elements. This is one of the six colour terms of source A, and the only term with \(C_A\) that has a direct test. The result is

    8375/8748 + 1024 zeta(3)/81 - 80 zeta(4)/9

with both couplings divided by 2π. It equals the entry of the spin-two table of the paper, which comes from the structure-function route. No splitting function, coefficient function or momentum sum enters the extraction.

## Quick check

Run from this directory with Python 3.9 or later and SymPy. No loop program is required. It takes a few minutes.

    python3 -B audit.py

The script reads the FORM output in **reductions.zip**, checks the recorded hashes of the FORM inputs, applies the colour weights of **weights.json** and repeats the renormalization. Before the final comparison it verifies the controls listed below.

## Calculation

The photon bilinear and the quark operator are evaluated between off-shell quark states in Landau gauge. Five classes of four-loop photon graphs carry \(C_F C_A T_F n_f\); the quark operator has the same classes at three loops.

| Class | Photon graphs | Quark graphs | Colour weight |
|---|---|---|---|
| Two gluons on the line, one with a fermion loop | 60, of which 26 contribute | 32, of which 16 | -1/2 if the gluons cross on the line |
| Three-gluon vertex, fermion loop on one leg | 24 | 18 | 1/2 |
| Fermion triangle joined to the line by three gluons | 16 | 12 | -1/4 and +1/4 for the two orientations |
| One gluon with a fermion loop and a gauge or ghost loop | 4 | 4 | ratio of one-loop polarizations, twice |
| One gluon with the \(C_A T_F\) two-loop polarization | 12 | 12 | ratio of two-loop polarizations |

The two orientations of each triangle give opposite integrals, so the symmetric colour part drops out and the antisymmetric part adds. The last two classes use the transversality of the polarization. The one-loop gauge-plus-ghost polarization equals the fermion one times an exact function of \(\epsilon\). The \(C_A T_F\) two-loop polarization equals the \(C_F T_F\) one times a series that starts at \(1/(2\epsilon)\); it is obtained from seven two-loop propagator graphs in the same archive, each in a transverse and a longitudinal projection. The one-loop function is typed into **audit.py**; its value at \(\epsilon=0\) is \(-13/8\), the ratio of the Landau-gauge coefficients \(13C_A/6\) and \(-4T_Fn_f/3\). A graph with a four-gluon vertex is scaleless here.

The renormalization is that of `../photon-cf2nf-spin-two`, with the \(C_A\) and \(C_A T_F n_f\) terms of the coupling counterterm added. The moment is \(-4\,Z[\epsilon^{-1}]/16\).

## Controls

- Without the fermion loop, each three-gluon-vertex graph reproduces the corresponding three-loop integral of the companion paper up to the sign of the loop. This was checked graph by graph with the generator, for the loop removed from the first or the third leg. This check is not part of the package.
- Both two-loop polarizations are transverse. The double pole of the \(C_A T_F\) one is the value fixed by one-loop quantities.
- The same graphs with the quark operator give the published three-loop non-singlet anomalous dimension at \(N=2\) in \(C_F C_A T_F n_f\), \(-6256/243-128\zeta_3/3\) in the normalization of the script.
- The lower orders reproduce the two-loop QCD moment and the three-loop photon moments in \(C_F C_A\) and \(C_F T_F n_f\).
- All higher poles cancel in the anomalous dimensions, with the beta function derived from the coupling counterterm.
- \(\zeta_2\) cancels in the simple pole; \(\zeta_4\) remains.

One weight was corrected during the setup. The first version counted each graph with a fermion triangle and a three-gluon vertex in the two-loop polarization twice, and the polarization was then not transverse. The correction was made on that evidence, before the four-loop run of this colour term and before any comparison.

The value from the structure-function route was known before this calculation was set up. The generator never reads it, a separate script compares after the controls, and nothing was adjusted to it. The comparison passed on the first run.

## Contents of reductions.zip

- **runs/** holds the FORM inputs and reduction logs of 271 operator integrals and 18 polarization integrals, and one record per integral with the input hashes.
- **weights.json** gives the family, the kind and the colour weight of every integral.
- **generator/** holds the Python code that wrote those inputs. Set the environment variables FORM and FORCER to rerun it; the published FORCER library is required. The driver also reads archived lower-order results and a table of published moments that are not included here. The checks in **audit.py** replace them with the published numbers.

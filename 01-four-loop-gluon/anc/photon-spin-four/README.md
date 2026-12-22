# Direct four-loop spin-four tests of three photon-from-quark colour terms

The general-\(N\) expressions in `../Pgamma31-N.frm` hold for even \(N\ge4\). This directory tests three of their colour terms at \(N=4\) by direct operator calculations:

| Source | Colour | Direct result at N=4 |
|---|---|---|
| A | C_F² T_F n_f | -74878361461/34992000000 - 53473 ζ3/16200 + 241 ζ4/60 |
| A | C_F T_F² n_f² | -473024657/874800000 + 1727 ζ3/2025 |
| B | C_F T_F² n_f | -53173/324000 + 44 ζ3/2025 |

Both couplings are divided by 2π. Each value equals the corresponding general-\(N\) expression evaluated at \(N=4\). No three- or four-loop splitting function, coefficient function or momentum sum enters the extraction. The sector of B uses two lower-order counterterms with gluon states as inputs.

## Quick check

Run from this directory with Python 3.9 or later and SymPy. No loop program is required.

    python3 -B audit.py

The script reads the FORM output in **reductions.zip**, checks the recorded hashes of the FORM inputs and repeats the renormalization. For each sector it verifies published QCD anomalous dimensions at \(N=4\) obtained from the same graphs, the cancellation of all higher poles and the absence of \(\zeta_2\) in the simple pole. It then evaluates `PACF2TFNFN`, `PACFTF2NF2N` and `PBCFTF2NFN` at \(N=4\) and compares.

## Calculation

The graphs are those of `../photon-nf2-spin-two`, `../photon-cf2nf-spin-two` and `../photon-closed-loop-spin-two`, with the derivative factors of the spin-four operators: \((\Delta\cdot k)^2\) for the photon bilinear, \((\Delta\cdot p)^3\) for the quark vertex, the degree-two complete homogeneous polynomial for a sail, and the two-gluon contact of the quark operator. With a polarization on one of its gluons the contact adds 12 three-loop graphs; the undressed contact adds 6 two-loop graphs. A contact with both legs on the same gluon, or on a closed loop, is scaleless. The two sectors of A use 205 integrals and the sector of B uses 24. The renormalization is the one described in the three spin-two directories.

The general-\(N\) expressions existed before these calculations. The generators never read them; a separate script compares after all checks have passed. All three comparisons passed on the first run and nothing was adjusted.

## Contents of reductions.zip

- **runs-A/** and **runs-B/** hold the FORM inputs and reduction logs and one record per integral with the input hashes.
- **generator/** holds the Python code that wrote those inputs. Set the environment variables FORM and FORCER to rerun it; the published FORCER library is required. The drivers also read archived lower-order results and tables of published moments that are not included here. The checks in **audit.py** replace them with the published numbers.

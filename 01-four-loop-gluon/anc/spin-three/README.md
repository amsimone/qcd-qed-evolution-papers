# Direct spin-three test of the polarized quark-to-gluon anomalous dimension

This calculation uses an off-shell quark state and a local gluon operator. The colour component is \(C_F^4\), the expansion parameter is \(\alpha_s/(4\pi)\) and the anomalous dimension is minus the Mellin moment of the splitting function. The Larin result can be extracted using no photon structure functions. Converting to M uses the same non-singlet finite renormalization as the DIS calculation. Neither the gluon diagonal nor the unknown pure-singlet rotation enters.

## Quick checks

Run these commands from this directory with Python 3.9 or later and SymPy 1.14.0. Use the supplied data with assertions enabled. No internet connection or external loop program is required.

    python3 -B replay.py
    python3 -B audit.py
    python3 -B table.py

The first command reconstructs all reflection classes by enumerating line openings and closings, sums the weighted residues and repeats the subtraction. The second command starts from the lower-order and four-loop FORM output in **reductions.zip**, checks the recorded input and output hashes, tests the normalization of each grouped integral and then repeats the subtraction. The third regenerates the exact rows of the appendix table. In the full papers repository **check_release.py** also compares these rows with the manuscript and evaluates the all-spin harmonic sums from Papers 1 and 3 in both schemes.

- **bare-inputs.json** contains the bare lower-order vertices, the pole conditions derived before the four-loop summation, the finite factor and all grouped Laurent coefficients. The weights are already included. Do not multiply by the reflection factors again.
- **comparison.json** contains the two direct results and the two DIS evaluations, including exact residuals and hashes of the all-spin inputs. The first subtraction and the pole checks in **replay.py** do not read this file.
- **reductions.zip** includes the actual FORM inputs and outputs, the trace and projection code, the enumeration and reduction driver, the lower-order records and the control results. Files named sample.json and subtraction.json preserve the state before the full calculation. The four individual reductions have original indices 0, 36, 96 and 292. The 47 groups Gxxx contain the remaining 157 representatives. The two additional directories checkL3 and checkL4 are controls and never enter the sum.

## From the diagrams to the pole coefficients

The two gauge legs at the marked line give \(2(\Delta\cdot k)^2\varepsilon_{\Delta k\mu\nu}\) in our phase convention, with the gauge propagator squared. The off-shell Larin projector includes both traces in [Blümlein et al., Eq. (31)](https://arxiv.org/pdf/2202.03216#page=5). Scalar integrals use \(Q^2=1\) and \(d=4-2\epsilon\). For grouped inputs the rank-five trace subtraction gives integer polynomials with common denominator \(-4(d+1)(d-1)(d-2)(d-3)\), including the external normalization. It is nonsingular at \(\epsilon=0\). The grouped logs contain the numerator pole coefficients. The individual reductions include the denominator from the outset.

The quark field factor is taken from [Gehrmann, von Manteuffel and Yang, App. D](https://arxiv.org/abs/2302.00022). Lower orders reproduce the helicity results of [Moch, Vermaseren and Vogt](https://arxiv.org/abs/1409.5131) after the [non-singlet finite rotation](https://arxiv.org/abs/2208.14325). Only the input for this rotation is shared with the four-loop DIS extraction.

## Rebuilding the integral inputs

    python3 -B rebuild.py

This optional check requires a C++17 compiler with overflow trapping (set CXX to its path if needed). It works in a temporary directory, builds the native trace engine, reconstructs the numerators, checks 39 traces against original FORM logs, and compares the generated inputs byte for byte. It can take several minutes. It performs no integral reductions.

To repeat an individual integral reduction, unpack **reductions.zip** in an empty directory. Use FORM 4.3.1 and [FORCER](https://arxiv.org/abs/1704.06650) revision 68a30bfb2aec3672a2f674ca8666bfc970105e24. Copy **runs/spin3-pilot-v1/form.set** and the chosen input to a separate working directory containing forcer.h and the forcer subdirectory. For example, take **runs/spin3-production-v1/G000/reduce.frm** and run

    form reduce.frm > fresh.log

Compare the printed Laurent polynomial F with the archived reduce.log. Dates and timings vary. Use separate work directories for concurrent jobs. The archived production driver records the original workspace layout and executable hashes. The portable checks above do not require that layout.

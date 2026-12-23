# Polarized photon kernels

The photon splitting functions multiply \((\alpha_s/2\pi)^m(\alpha/2\pi)\) for order \((m,1)\).
The Mellin files give moments of the splitting functions with weakly nested
signed harmonic sums on the odd branch for \(N\ge3\). The quark source multiplies
\(\Delta q_j+\Delta\bar q_j\) for each active flavour.

## Photon diagonal

[pgammagamma.json](pgammagamma.json) gives the quark contribution to the photon diagonal for orders \((0,1)\) through \((3,1)\), including both charge structures at four loops. Each coefficient is the full Mellin moment for any \(N\). Multiply by \(\delta(1-x)\) in momentum-fraction space. The file uses `sum_e2` for \(E_2\), `sum_e_sq` for \(E_1^2\) and `dabc2` for \(16D_{33}\). The `SU3` entries include exact and numerical values for three to six active flavours. Both Mellin files at order \((3,1)\) already include this coefficient as `DPgamgam31N`. It is identical in Larin and M.

## Order (2,1)

- **21/DPgamma21-N.frm** and **21/DPgamma21-x.frm** give the full row in M.
  Multiply the photon diagonal in the \(x\)-space file by \(\delta(1-x)\).
- **21/first-moments.json** has the integrals after removing charge and colour
  factors. The other JSON files give the exact Mellin coefficients and the
  check results and endpoint expansions for the inverse transforms.

## Order (3,1)

- **31/DPgamma31-larin-N.frm** gives the full Larin row. **31/DPgamma31-M-N.frm**
  gives the full M-scheme gluon source and the known quark terms, together
  with the multiplier of \(z_{\rm ps}^{(3)}(N)\).
- **31/DPgamq31-larin-x.frm** gives the ten quark sectors in Larin.
  **31/quark-x-checks.json** records their forward transforms, integrals
  at spin one, endpoint expansions and distribution checks. Use the
  quark result with densities in the same scheme.
- **31/DPgamq31-M-known-x.frm** adds the known finite shifts. Include it
  directly after **31/DPgamq31-larin-x.frm** in the same FORM job.
  `DPgamq31MAx` and `DPgamq31MDqx` are complete. The full quark coefficient
  equals `DPgamq31MKnownx` plus the Mellin convolution of
  `DPgamq31Zps3Kernelx` with \(z_{\rm ps}^{(3)}(x)\). This kernel already
  includes \(-E_2/(8n_f)\). Use the full finite singlet minus non-singlet
  factor in the \(\alpha_s/(4\pi)\) convention. Omitting the convolution
  gives an incomplete M result. For a difference of incoming quark
  flavours the entire \(B\) term cancels.
  **31/quark-M-shift-checks.json** records the shift integrals and forward
  transforms. The checks at spin one include the axial correction.
  Run `python3 -B check_conversion.py` in this directory with SymPy to
  check the lower-order identity, spin-one conversion and isovector moments.
  From `31/`, run `form check-flavours.frm` with the HPL headers on the search
  path. All three differences should vanish.
- **31/bb10-isovector.json** gives the proton minus neutron source through
  \((3,1)\) in M under charge symmetry with three active flavours, with the
  same fixed BB10 input as the proton example. The four columns include the
  powers of \(\alpha_s/(2\pi)\), with \(\alpha/(2\pi)\) removed.
  The external photon density is excluded. The original calculation uses
  `scripts/polarized_m_quark_x.py` and `scripts/polarized_isovector.py`.
- **31/DPgamg31-x.frm** gives the six charge- and colour-stripped M-scheme
  gluon coefficients and the assembled `DPgamg31x` kernel. The sector JSON
  files give the matching Mellin input, the \(x\)-space expression, and the
  endpoint and distribution checks.
- **31/gluon-moments.json** has exact moments at \(N=3,5,7,9,11,13\), with charge
  and colour removed. **31/gluon-first-moments.json** records the six
  vanishing first moments. **31/spin-one.json** gives the exact spin-one
  continuation of all sixteen off-diagonal sectors in both Larin and M.
  Use these values at \(N=1\), where individual terms in the general
  Mellin expressions can have apparent poles. The local axial-current
  pure-singlet conversion is in **31/axial-first-moment.json**. In the project
  workspace, `python3 -B scripts/lux_polarized_photon31_spin_one.py`
  recomputes the first moments and their analytic checks.
- **31/bb10-gluon-benchmark.json** gives the fixed-scale three-flavour
  convolution with the published [BB10 analytic gluon input](https://arxiv.org/abs/1005.3113).
  It also records the numerical moment residuals and the grid-refinement check.
  Run `python3 -B scripts/lux_polarized_gluon_benchmark.py` from the original calculation
  workspace to recompute these values with NumPy, SciPy, SymPy and mpmath.
- **31/bb10-photon-source.json** adds the corresponding central quark
  distributions. It records the quark and gluon pieces and their sum through
  order \((2,1)\), as well as the separate four-loop gluon contribution.
  Run `python3 -B scripts/lux_polarized_quark_benchmark.py` after the gluon
  benchmark to reproduce the full fixed-scale source comparison.
- Load `harmpol.h` for all FORM files and `summer.h` for the Mellin files.
  Declare `CF den;` and `S CF,CA,TF,NF,NC,NA,Q1,Q2,E1,SQ2,D33;` before
  including an export. `den(u)` denotes \(1/u\). `Q1` and `Q2` are
  \(e_j\) and \(e_j^2\). `E1` and `SQ2` are \(E_1\) and \(E_2\).
  Use \(D_{33}=(N_c^2-1)(N_c^2-4)/(16N_c)\) and \(N_A=N_c^2-1\).
  Use separate jobs for the two Mellin schemes, which share expression names.

Use [evaluate_moments.py](evaluate_moments.py) to evaluate the shipped exact Mellin data.

The [gluon-diagonal projection](gluon-diagonal-projection/PROJECTION.md) has a separate QCD normalization.

## Finite matching and QCD predictions

**matching/DB2-M-N.frm** and **matching/DB2-M-x.frm** multiply
\((\alpha/2\pi)(\alpha_s/4\pi)^2\). They give the M-scheme
correction to the density for a physical integral ending at
\(\mu^2/(1-z)\). Use odd \(N\ge3\) in the Mellin file.
**matching/polarized-B2.json** includes both schemes, sample moments
and the cancellation of the boundary variation. **matching/matching-x-checks.json**
records the six inversion tests. **matching/matching.csv** contains
unscaled shifts in \(x\Delta\gamma\) including the couplings and
the maximum absolute change under quadrature refinement.

**odd-predictions.json** gives both polarized QCD projections at
\(N=3,5,7,23,25,27\) with \(\Delta\gamma=-\mathcal M[\Delta P]\)
and powers of \(\alpha_s/(4\pi)\). The diagonal includes the virtual term.
At spin three the [direct quark-state calculation](../../01-four-loop-gluon/anc/spin-three/README.md)
checks the quark-to-gluon entry and the Larin coefficient `A:CF^3`.
The gluon diagonal requires a separate external-gluon calculation.
The sign of the order \(\alpha\alpha_s\) gluon-to-photon kernel is fixed in the paper by
comparison with the published two-loop polarized QCD kernel. The `polarized` block of
[input_checks.py](../../01-four-loop-gluon/anc/scripts/input_checks.py) repeats that
comparison for all odd \(N\); it needs the published inputs described there.
Run `polarized_predictions.py` and `matching_benchmarks.py` at the collection
root to regenerate the prediction table and the matching convolutions.

The original calculation workspace uses `scripts/lux_polarized_quark31_export.py`,
`scripts/lux_polarized_matching.py` and `scripts/lux_polarized_matching_x.py`
for the symbolic calculation. The collection distributes their analytic outputs
and test records. Repeating the DIS extraction requires the original workspace.

## Connected quark coefficient

[Appendix B data](connected-ratio/README.md) give the connected combination
of the photon kernels and the polarized DIS coefficients in which the
finite pure-singlet term cancels. The release includes Mellin and x-space
expressions and exact odd moments.

## Items to complete if the scope is extended

- **M-scheme pure-singlet quark kernel at general spin.** Derive
  \(z_{\rm ps}^{(3)}(N)\) for the same finite quark transformation and
  apply the stored multiplier. The spin-one value must reproduce the
  local axial-current conversion and the complete quark first moment.
- **Direct four-loop gluon check.** Compute a spin-three matrix element for the
  photon operator with an incoming gluon. Compare the separate colour and
  charge coefficients with **31/gluon-moments.json**.

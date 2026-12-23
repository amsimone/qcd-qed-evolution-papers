# Four-loop gluon splitting functions in the Abelian limit and photon evolution through ααₛ³

## Photon row and gluon diagonal

Pgamma21 and Pgamma31 contain the quark and gluon sources in FORM syntax. Couplings are ordered as QCD and then QED, both divided by 2π. See file headers for charge factors. Use n2-result.json for the spin-two limit of Pgamma31. Section 2 specifies the restored plus sign in the ε coefficient of the longitudinal two-loop gluon DIS input; `scripts/input_checks.py` repeats the argument (see [Checks of published inputs](#checks-of-published-inputs)).

[pgammagamma.json](pgammagamma.json) gives the quark contribution to the photon diagonal for orders \((0,1)\) through \((3,1)\), including both charge structures at four loops. Each coefficient is the full Mellin moment for any \(N\). Multiply by \(\delta(1-x)\) in momentum-fraction space. The file uses `sum_e2` for \(E_2\), `sum_e_sq` for \(E_1^2\) and `dabc2` for \(16D_{33}\). The `SU3` entries include exact and numerical values for three to six active flavours.

For the C_F³ n_f gluon diagonal use gamma-gg3-cf3nf-N.json or Pgg3-cf3nf-x.frm, with αₛ/(4π) and T_F=1/2 absorbed. The regular x-space function requires adding the specified delta term. values.json lists point values. Run python3 gg_moments.py with SymPy to reproduce gg_moments.json through spin 28. These are evaluations of the analytic result.

## Finite conversion

The two FORM files give the additive MS-bar conversion for the physical upper boundary μ²/(1−z). The prefactor is (α/2π)(αₛ/4π)². Divide the tabulated coefficients by four when using (α/2π)(αₛ/2π)². This is a PDF matching term. Using it as an evolution kernel or adding it to a PDF which already contains this term would give an incorrect result.

Use BtwoqN and BtwogN for even N ≥ 4 or Btwoqx and Btwogx for 0 < x < 1. The quark coefficient multiplies q_j + q̄_j. Q2 denotes e_j², SQ2 denotes Σ e_i², TF is explicit, and NF counts internal flavours. The spin_two field of B2-alln-result.json contains the limits at N=2. Signed sums use the weak inclusive convention. FORM users should load harmpol.h, declare CF den and symbols CF, CA, TF, NF, Q2 and SQ2 before including the files.

**B2-momentum-benchmark.json** compares \(B_0\), \(B_1\) and \(B_2\) at the photon momentum moment with the fixed singlet and gluon reference shapes and the indicated charge assignment.

## Quark-to-gluon projections

The remaining instructions apply to the unpolarized and polarized C_F⁴ terms. The integrity manifest covers the entire ancillary directory.

## Conventions

- MSbar, `a_s = alpha_s/(4*pi)`, and `gamma_gq(N, a_s) = sum_r a_s^(r+1) gamma_gq^(r)(N)`.
- `gamma^(r)(N) = -int_0^1 dx x^(N-1) P^(r)(x)`.
- `G(N) = [C_F^4] gamma_gq^(3)(N)` and `p(x) = [C_F^4] P_gq^(3)(x)`. The colour factor `C_F^4` and the
  coupling `a_s^4` are **not** included in any file.
- In N space, harmonic sums `S(R(...),N)` are defined for even integer N. The general-N expression holds for
  even N >= 4 and is continued analytically from the even branch. N = 2 is given separately (see the paper).
- In x space, `H(R(...),x)` are the standard harmonic polylogarithms (Remiddi–Vermaseren) with letters
  0, 1, -1. In `Pgq3-CF4.h`, `[1-x]` and `[1+x]` denote ordinary denominators. `z2..z6` are
  Riemann zeta values.
- Polarized: `DG(N) = [C_F^4] Delta gamma_gq^(3)(N)` and `Dp(x) = [C_F^4] Delta P_gq^(3)(x)` in the
  standard M scheme (1409.5131), with the same sign and normalization conventions. Harmonic sums are
  continued from the odd branch; `Dggq3-CF4.h` holds for odd N >= 3. The first moment is the integral of
  `Dp(x)` (see the paper).

The directory names below follow the authors' working tree; the scripts rely on these relative paths.

## Results

| File | Content |
|---|---|
| `reports/lux-full-v1/ggq3-CF4.h` | G(N) for general even N, plus the N=2 value (FORM syntax) |
| `reports/lux-full-v1/full-result.json` | exact coefficients by sector (rational, z3, z4, z5), control moments N=4..22, predictions for N=24, 26, 28 |
| `reports/lux-full-v1/{rational,Z2,Z3,Z4,Z5}.json` | the same coefficients, one file per sector |
| `reports/lux-xspace-v1/Pgq3-CF4.h` | p(x) in harmonic polylogarithms of weight up to six |
| `reports/lux-refined-v1/Pgq3-CF4-collected.h` | the same, with rational coefficients collected |
| `reports/lux-refined-v1/Pgq3-CF4-Lyndon.h` | the same, reduced by shuffles to Lyndon-word primitives |
| `reports/lux-xspace-v1/endpoints-and-checks.json` | small-x and threshold expansions through x^0 and (1-x)^0 |
| `reports/lux-refined-v1/endpoints-order1.json` | the same through x^1 and (1-x)^1 |
| `reports/lux-xspace-v1/roundtrip.json` | exact forward Mellin transform of p(x) compared with G(N) for all N |
| `reports/lux-refined-v1/shuffle-check.json` | exact check of the Lyndon reduction |
| `reports/lux-full-check-v2/second-route-and-sources.json` | second organization of the photon identity (Sec. 6 of the paper) |
| `reports/lux-note-v2/additional-checks.json` | the checks of Sec. 8 and the numbers of Sec. 12 of the paper; `significance_nf4` is an x-space comparison not used in the paper |
| `build/lux-numeric-b-v1/` | numerical evaluator data: 100 digits, Taylor order 130 (Table 3) |
| `build/lux-numeric-a-v1/` | coarser run: 70 digits, order 90 |

Polarized result (Sec. 11 of the paper):

| File | Content |
|---|---|
| `reports/lux-polarized-v1/Dggq3-CF4.h` | DG(N) for general odd N >= 3 (FORM syntax) |
| `reports/lux-polarized-v1/full-result.json` | exact M-scheme coefficients by sector (rational, z3, z4, z5), predicted odd moments N=3..11 |
| `reports/lux-polarized-v1/lower-loop-controls.json` | the same construction at one to three loops against 1409.5131 |
| `reports/lux-polarized-v1/scheme-audit.json` | Larin-to-M conversion Z_qq checked against 1409.5131 App. A and 2208.14325 App. A |
| `reports/lux-polarized-v1/known-first-moment.json` | first moments from the five-loop axial anomalous dimension (2201.01797) |
| `reports/lux-polarized-v1/second-route-identity.json` | second organization of the photon identity |
| `reports/lux-polarized-v1/DPgq3-CF4.h` | Dp(x) in harmonic polylogarithms of weight up to six |
| `reports/lux-polarized-v1/DPgq3-CF4-collected.h`, `DPgq3-CF4-Lyndon.h` | collected and Lyndon-basis forms |
| `reports/lux-polarized-v1/xspace-and-endpoints.json` | exact all-N forward-transform check; endpoint expansions through x^1 and (1-x)^1 |
| `reports/lux-polarized-v1/shuffle-check.json` | exact check of the Lyndon reduction |
| `build/lux-polarized-numeric-b-v1/`, `build/lux-polarized-numeric-a-v1/` | numerical evaluator data (two runs) |
| `reports/lux-note-v3/polarized-checks.json` | the checks of Sec. 11: first-moment target and sensitivity, re-evaluation of `Dggq3-CF4.h` at odd N=3..21, infrared-evolution projection, regeneration |

Re-fit of the published P_gq^(3)(x) approximations (Sec. 12 of the paper):

| File | Content |
|---|---|
| `reports/lux-note-v3/refit/refit.json` | reproduction of the published A/B coefficients (2512.10783, nf=3,4,5) and its residuals; the common shift Delta(x), its projection coefficients, linearity checks, metrics against the band, N=22 hold-out |

The numerical evaluator works directly from the defining differential equations of the harmonic
polylogarithms. It uses no Mellin-space input.

`scripts/moment_algebra.py`, `qed_symmetry.py` and `harmonic_reciprocity.py` are imported only for
harmonic-sum algebra. The construction fits nothing.

## Requirements

- Python 3.9 or later, with `sympy==1.14.0` and `mpmath==1.3.0` (`pip install -r requirements.txt`).
  The optional figure of the re-fit also needs numpy and matplotlib.
- For the DIS construction the inverse Mellin transform also needs FORM (version 4.3.1 was used) and the `harmpol` and `summer`
  libraries of https://github.com/form-dev/form-packages/tree/v1.0.0 . Set the environment variable `FORM`
  to the FORM executable, or put `form` on `PATH`.

Every command below was verified from a fresh copy of this directory with Python 3.9.6,
sympy 1.14.0, mpmath 1.3.0 and FORM 4.3.1. With these versions, regenerated files are byte-identical
to the shipped ones; other versions may format regenerated files differently.

Run every command from this directory.

## Evaluate p(x)

    python3 scripts/evaluate_cf4.py 0.01 0.1 0.5 0.9
    python3 scripts/evaluate_polarized_cf4.py 0.01 0.1 0.5 0.9      # Dp(x)

Pass x values as decimal strings; this keeps arguments very close to 1 exact.

## Integrity and published inputs

    python3 scripts/verify_manifest.py     # sha256 of every shipped file (MANIFEST.sha256)
    python3 scripts/fetch_inputs.py        # published inputs, hash-checked

The published inputs are not redistributed here. `fetch_inputs.py` downloads them from their versioned
arXiv source archives (for the polarized case also 1409.5131v1, 2201.01797v2 and the g1 files of 2208.14325v1;
the results were first computed with the copy of `dPij012MN.h` on A. Vogt's web page, which differs from the
arXiv copy only in a comment line), the FORM packages release and A. Vogt's web page, as listed in
`primary-inputs.json`, and checks each file's sha256. The web-page file (`external/official-vogt-hepres.h`)
is unversioned and is used in only one cross-check test. They are stored under `external/`.

## Reproduce

All commands below need the published inputs.

**Tests and the checks of the paper** (a few minutes):

    python3 -m unittest discover -s tests -v
    python3 scripts/cf4_note_v2_checks.py --out build/additional-checks.json
    python3 scripts/cf4_note_v3_polarized_checks.py --force && python3 scripts/verify_manifest.py

The second command reproduces `reports/lux-note-v2/additional-checks.json`; only the timing fields differ.
The third rewrites `reports/lux-note-v3/polarized-checks.json` in place. It also rebuilds the polarized
general-N result in a temporary folder from the published one- to three-loop inputs and asserts that it is
identical to the shipped `Dggq3-CF4.h` and `lower-loop-controls.json`, and identical in content (up to key
order) to `full-result.json`.

**Re-fit** (seconds):

    python3 scripts/cf4_gq_refit.py --no-figure --force && python3 scripts/verify_manifest.py

This rewrites `reports/lux-note-v3/refit/refit.json` in place. Without `--no-figure` it also writes a figure
(needs numpy and matplotlib) and records it in the JSON file, which then differs from the shipped one.

**General-N construction** (under a minute). This uses only the published one-, two- and three-loop inputs:

    python3 -c "import sys; sys.path.insert(0, 'scripts'); from pathlib import Path; \
                from lux_full_result import build; build(Path('build/new-full'))"
    python3 scripts/export_ggq3.py build/new-full
    for f in full-result.json rational.json Z2.json Z3.json Z4.json Z5.json ggq3-CF4.h; do
        cmp build/new-full/$f reports/lux-full-v1/$f && echo "$f identical"; done

`build` checks the result exactly against all published moments N=4..22. `export_ggq3.py` adds the N=2
value, derived from the printed N=2 coefficient functions and checked against the published moment.

**Second route** (seconds). This rewrites `reports/lux-full-check-v2/second-route-and-sources.json`
in place; `verify_manifest.py` then confirms that the regenerated file is identical:

    python3 scripts/lux_full_check_v2.py && python3 scripts/verify_manifest.py

**Numerical evaluator.** This rebuilds the panel data from `Pgq3-CF4.h` (about 4 minutes) and computes the
moments of Table 3. Compare `moments` in the new `evaluation.json` with `build/lux-numeric-b-v1/evaluation.json`:

    python3 scripts/lux_numeric.py build/new-numeric --dps 100 --order 130 --ratio 0.1 --lower 1e-12 --upper-gap 1e-18

**Inverse Mellin transform (needs FORM; about 5 minutes).** The x-space files are regenerated in place, and
`verify_manifest.py` then confirms that they are identical. The folder name `build/lux-xspace-v1` is
fixed by the export scripts.

    FORM=${FORM:-form}
    D=build/lux-xspace-v1
    python3 scripts/lux_xspace.py prepare --folder $D
    cp external/form-packages-1.0.0/harmpol/harmpol.h $D/
    gunzip -c external/form-packages-1.0.0/summer/summer.h.gz > $D/summer.h
    (cd $D && "$FORM" kernels.frm > kernels.log)
    python3 scripts/lux_xspace.py assemble --folder $D
    python3 scripts/lux_xspace.py roundtrip --folder $D
    (cd $D && "$FORM" roundtrip.frm > roundtrip.log)
    python3 scripts/lux_roundtrip_check.py      # exact all-N forward transform; writes roundtrip.json
    python3 scripts/lux_xspace.py reduce --folder $D
    (cd $D && "$FORM" reduce.frm > reduce.log)
    python3 scripts/lux_xspace_export.py        # writes Pgq3-CF4.h and endpoints-and-checks.json
    python3 scripts/lux_refine.py compact       # collected and Lyndon forms
    python3 scripts/lux_refine.py endpoints
    cp $D/harmpol.h $D/summer.h build/lux-refined-v1/
    (cd build/lux-refined-v1 && "$FORM" endpoints.frm > endpoints.log)
    python3 scripts/lux_refine.py finish-endpoints
    python3 scripts/verify_manifest.py

`lux_xspace_export.py` also asserts the vanishing ln^6(1-x) coefficient and the published ln^5(1-x) and
ln^4(1-x) coefficients (arXiv:0912.0369v1, Eq. (5.16)).

**Polarized checks and inverse transform (needs FORM; about 10 minutes).** These rewrite the polarized files
in place; `verify_manifest.py` then confirms that they are identical. The folder name
`build/lux-polarized-xspace-v1` is fixed by the scripts.

    FORM=${FORM:-form}
    python3 scripts/lux_polarized.py controls     # one to three loops vs 1409.5131
    python3 scripts/lux_polarized_audit.py        # scheme conversion
    python3 scripts/lux_polarized_identity.py     # second organization
    python3 scripts/lux_polarized_first_moment.py # first moments from 2201.01797
    D=build/lux-polarized-xspace-v1
    python3 scripts/lux_polarized_xspace.py prepare
    cp external/form-packages-1.0.0/harmpol/harmpol.h $D/
    gunzip -c external/form-packages-1.0.0/summer/summer.h.gz > $D/summer.h
    (cd $D && "$FORM" kernels.frm > kernels.log)
    python3 scripts/lux_polarized_xspace.py assemble
    (cd $D && "$FORM" roundtrip.frm > roundtrip.log && "$FORM" reduce.frm > reduce.log)
    python3 scripts/lux_polarized_xspace.py check  # exact all-N forward transform; writes DPgq3-CF4.h
    python3 scripts/lux_polarized_compact.py       # collected and Lyndon forms
    python3 scripts/verify_manifest.py

The polarized numerical evaluator is rebuilt with

    python3 scripts/lux_polarized_numeric.py build/new-pol-numeric --dps 85 --order 110 --ratio .12 --lower 1e-12 --upper-gap 1e-14

Compare `moments` with `build/lux-polarized-numeric-b-v1/evaluation.json`.

## Checks of published inputs

These commands need the published inputs, SymPy and mpmath.

    python3 -B scripts/input_checks.py
    python3 scripts/photon_row.py --ns 2,4,6,8 --out build/photon-row-results.json
    python3 scripts/photon_row_controls.py --ns 2,4,6 --out build/photon-row-controls.json

The first takes about half a minute, prints one line per check and writes no file. It covers five statements of this paper and its two companions:

- In Eq. (148) of arXiv:2208.14325v1 an operator is missing before the P₅₃S₁ term of the two-loop longitudinal gluon coefficient. A plus sign leaves no pole at N=2. A minus sign, or reading the gap as a product, leaves one.
- The finite conversion of Eq. (7.14) of arXiv:1708.01256v2 follows from its Eqs. (7.1), (7.8) and (7.10), and B₁ equals twice that expression at N=2, 4, 6 with the same DIS inputs.
- The gluon-to-photon kernel at order ααₛ equals Eq. (30) of arXiv:1512.00612 at N=2, 4, 6.
- The polarized gluon-to-photon kernel at order ααₛ agrees for all odd N with the C_F T_F n_f part of the two-loop polarized gluon kernel of arXiv:1409.5131, after adding the virtual term and converting the coupling. At N=3 the two sides are −25/432 and −457/108.
- The sign in the trace form of the reciprocity relation, and the two- and three-loop calibration stored in `validation/pgg-cf3nf-reciprocity-v1`.

The forward-Compton calculation that confirms the plus sign at N=2 and 4 is not part of this package.

The second command recomputes the photon row through order (2,1) at even N from the DIS inputs by two routes and compares order (1,1) with arXiv:1512.00612. Its output is identical to the file `photon-row-results.json` in the evaluator of the companion paper on the mixed three-loop matrix. The third compares the two highest-C_F terms at order (2,1) with the published three-loop QCD moments. The general-N and order-(3,1) code is not part of this package.

## Predictions and numerical tables

`gg_moments.json` includes the predictions at even spins 24, 26 and 28. The quark-to-gluon predictions are in the analytic results under `reports/`. `quark-quadrature.json` gives numerical integration controls. `refit-shifts.csv` gives changes in the gluon slope for the refit figure. `matching.csv` gives unscaled contributions to the finite shift in the photon momentum density including couplings. The last column is the maximum absolute change on quadrature refinement. See `plot_benchmarks.py` and `matching_benchmarks.py` at the collection root.

## Spin-three operator calculation

Direct four-loop operator calculations test four colour terms of the quark source of
Pgamma31. Three are tested at N=2 and N=4: C_F T_F² n_f² and C_F² T_F n_f of source A and
C_F T_F² n_f of source B. The fourth, C_F C_A T_F n_f of source A, is tested at N=2 in
[photon-cfcanf-spin-two](photon-cfcanf-spin-two/README.md). The spin-two calculations are in [photon-nf2-spin-two](photon-nf2-spin-two/README.md),
[photon-cf2nf-spin-two](photon-cf2nf-spin-two/README.md) and
[photon-closed-loop-spin-two](photon-closed-loop-spin-two/README.md). The spin-four
calculations are in [photon-spin-four](photon-spin-four/README.md); they are compared with
Pgamma31-N.frm evaluated at N=4. Run `python3 -B <directory>/audit.py` here to repeat each
renormalization from the FORM logs.

[The direct calculation](spin-three/README.md) provides the independent four-loop
check in Appendix B. Run `python3 -B spin-three/audit.py` here to reproduce the
subtraction from FORM logs. The archive includes the graph generator, the
projected FORCER inputs and the exact lower-order matrix elements. A fresh
integral reduction needs FORM and FORCER. Replaying the logs needs only SymPy.

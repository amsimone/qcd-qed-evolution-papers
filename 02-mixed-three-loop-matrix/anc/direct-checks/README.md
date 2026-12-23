# Direct fixed-spin operator calculations

The paper compares its kernels with direct three-loop operator calculations at fixed spin. This directory holds the result file of each of those calculations and a script that compares them with the kernels in [the evaluator](../evaluator/README.md).

## Quick check

Run from this directory with Python 3.9 or later and the packages of the evaluator: NumPy, SciPy, SymPy and mpmath, as listed in `../evaluator/requirements.txt`. No loop program is required. It takes about a minute.

    python3 -B audit.py

For every entry of the table below the script

1. reads the moment that the direct calculation produced,
2. checks that the higher-pole and Ward residuals stored with it are zero,
3. recomputes the value of the paper's construction from the evaluator, and
4. requires the two to be equal as exact expressions.

Four of the values are printed in the paper. The script holds them as typed constants and compares those as well.

The script does not repeat the integral reductions. It does not use the fields `candidate_residual` and `LUX_residual`, in which the records store the comparison made at the time.

For the internal-charge term the script compares the eleven spins listed below. The statement for every positive integer N rests on the all-N identity of that calculation, which the record stores as `all_N_xspace_Mellin_residual`. The script requires this field to be zero and does not rederive it.

## What is compared

Both couplings are divided by 2π and the numbers are Mellin moments of the splitting function, so that γ = −Mellin[P]. The names follow the paper.

| Function | Colour and charge | N | Direct result | Record |
|---|---|---|---|---|
| External-charge term of V⁺, F⁺/8 − b | C_F T_F n_f e_i² | 2 | −524/243 | external_photon_direct_check |
| Odd sea, 6 F_s | C_F T_F e_i e_j | 3 | −205/48 | odd_sea_direct_check |
| Closed-charge sea, C | C_F T_F e_i² | 2 | 1394/243 − 16ζ₃/3 | even_sea_direct_check |
| | | 4 | 15944443/24300000 − 121ζ₃/150 | spin4_even_sea_direct_check |
| Photon from quark, h_F | C_F² e_j² | 2 | −70/243 + 16ζ₃/3 | marked_photon_direct_check |
| | | 4 | −110687611/48600000 + 236ζ₃/75 | spin4_highest_cf_photon_direct_check |
| Photon from quark, h_A | C_F C_A e_j² | 2 | 7469/1944 − 8ζ₃ | nonabelian_photon_direct_check |
| | | 4 | 233804477/77760000 − 2671ζ₃/600 | spin4_nonabelian_photon_direct_check |
| Photon from quark, h_n | C_F T_F n_f e_j² | 2 | −439/486 | photon_matter_direct_check |
| | | 4 | −5490191/9720000 | spin4_external_photon_matter_direct_check |
| Photon from quark, h_b | C_F T_F Σe_i² | 2 | −179/243 | photon_matter_direct_check |
| | | 4 | −803201/48600000 | spin4_photon_matter_direct_check |
| Photon from gluon, H_F | C_F T_F Σe_i² | 2 | −1199/486 + 8ζ₃/3 | photon_from_gluon_cf_direct_check |
| | | 4 | −5594651/12150000 + 33ζ₃/50 | spin4_photon_gluon_block_check |
| Photon from gluon, H_A | C_A T_F Σe_i² | 2 | 1267/1944 − 4ζ₃/3 | nonabelian_photon_gluon_direct_check |
| | | 4 | 110570927/194400000 − 33ζ₃/100 | spin4_photon_gluon_block_check |
| Internal-charge term, b | C_F T_F Σe_j² | 1 to 6, 8, 10, 12, 20, 50 | eleven values | alln_operator_check |

The values of the construction come from three places in the evaluator.

- **Photon row.** `lux_moment_input.photon_row_moment` reads the moments of the structure-function construction from `evaluator/external/lux-photon-row-v1`. The script `scripts/photon_row.py` in the ancillary files of the companion paper on the four-loop gluon splitting functions regenerates that file from the published DIS inputs.
- **Diagonal quark terms.** `numeric_kernels.exact_sector_moments` applies the colour assignment and the polarization shift of the paper to the published three-loop QCD non-singlet moments in `evaluator/external/mvv2004`.
- **Sea terms.** `quark_mixing_numeric.sea_moments` gives C from the two-loop operator insertion and the odd term from the published QCD coefficient of n_f d_abc d^abc/N_c.

## The records

Each file in **records/** is the output of one calculation as it was written in the authors' workspace. Absolute directory prefixes were replaced by relative ones and nothing else was changed. **upstream-records.json** gives the SHA-256 of every original file and the number of prefixes replaced.

A record describes one or two colour sectors at one spin; the internal-charge record covers eleven spins. It contains the bare matrix elements, the counterterms, the pole checks and, under `input_sha256`, the digests of the generator code, FORM inputs and reduction logs that produced it. Relative paths there refer to the calculation workspace.

Three points help when reading them.

- Flags such as `full_matrix_complete: false` describe the state of the whole project when that calculation ran. They say nothing about the sector itself.
- Fields named `candidate_residual` or `LUX_residual` record the comparison made at the time. The audit ignores them and repeats the comparison.
- The `scope` and `independence` fields describe what a calculation covers and which inputs it uses. The internal-charge calculation, for example, takes the two-loop polarization as input.

## Not included

- The FORM inputs, reduction logs and graph generators. The run directories of these calculations hold more than 100 MB. A fresh reduction needs FORM and FORCER.
- The fixed-spin gluon calculations for the incoming-photon functions V_q and V_g at N = 2 and 4.

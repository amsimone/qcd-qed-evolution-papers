# Numerical mixed QCD–QED splitting matrix

Run the release check from this directory with Python, NumPy, SciPy, SymPy
and mpmath installed. The requirements file lists the dependency versions.

    python3 check.py

The check first repeats the exact reduction of the internal-charge term
and compares its analogue for the quark mass operator with the published
coefficient of \(C_F T_F \sum_q e_q^2\) in Eq. (D.1) of arXiv:1912.13386v4.
The arXiv HTML tags that equation (53), the label used in the source file.
It then replays four even moments, the first valence moment, and the
three convolution controls. The archive includes the inputs to the
numerical evaluator. No network request, FORM run or integral reduction is
needed to use it.

Run `python3 spin2_benchmark.py` to reproduce the coupled momentum
benchmark in the paper. It uses the unrounded numerical \(N=2\) matrix
from the validation record and adds only the mixed coefficient to a
leading-order QCD and QED baseline, with fixed five-flavour content.

To evaluate the coefficient of
\((\alpha_s/(2\pi))^2(\alpha/(2\pi))\) for \(N_c=3\):

    PYTHONPATH=src python3 - <<'PY'
    from lux_xspace_input import LuxPhotonXEvaluator
    from matrix_numeric_tools import LinearMatrixDistribution
    from mixed_matrix_photon_exact_v1 import PhotonExactMixedPartonKernelEvaluator

    charges = ('2/3', '-1/3', '-1/3', '2/3', '-1/3')
    source = LuxPhotonXEvaluator().photon_row()
    kernels = PhotonExactMixedPartonKernelEvaluator(charges, source)
    distribution = LinearMatrixDistribution(kernels.full_expressions, kernels.registry)
    print(distribution.regular(0.2))
    print(distribution.plus)
    print(distribution.delta)
    PY

The row is the observed parton. The full matrix orders species as the
quarks in the input order, then the antiquarks, then the gluon and photon.
The charge-even matrix uses the quark-plus-antiquark combinations followed
by the gluon and photon. The distribution object exposes the regular
function and both endpoint coefficients separately. Its moment uses the
sign of the splitting function. To form a convolution, pass one PDF
callable per input column to its convolve method.

## Provenance and scope

The numerical modules come from the companion mixed QCD–QED calculation.
The published QCD input coefficients are attributed to Moch, Vermaseren
and Vogt in the manuscript. The photon inputs are the exact exports used
in the manuscript. The release retains the verified runtime subset of
the upstream certificates. The file upstream-certificates.json records the
original certificate digests and the size of the omitted upstream
provenance lists. The ancillary manifest covers all shipped files.
The original validation record is retained in results/. Its upstream
provenance list refers to the calculation workspace.

The evaluator supplies the mixed three-loop coefficient matrix.
The external-charge and gluon complement terms retain the source
qualifications in the manuscript.

## Evolution on an x grid

Run `python3 -B xspace_benchmark.py` here to regenerate `results/xspace_benchmark.json`. The two grids have 400 and 800 intervals in log(1/x). Each record contains the integrated charges, momentum shifts and sampled changes in x times the parton densities in the order u+, d+, s+, c+, b+, gluon, photon. The code integrates the baseline and the change with the mixed term included. It checks momentum, valence and agreement of the photon shift with `spin2_benchmark.py`. The input is analytic and the evolution uses a fixed number of active flavours.

## Local slope with a fitted PDF

The fitted benchmark uses the central member and metadata of the
[MSHT20 QED NNLO grid](https://lhapdfsets.web.cern.ch/current/MSHT20qed_nnlo/)
from CERN. Download the files MSHT20qed_nnlo_0000.dat and
MSHT20qed_nnlo.info into the same directory, then run

    python3 -B fitted_benchmark.py /path/to/MSHT20qed_nnlo

The script reads the native scale knot at 10 GeV and interpolates the
tabulated xf values in log(x). It checks the effect of changing the
interpolator, the regular integral endpoint cut and the quadrature
resolution. The output records the grid version, original file hashes,
couplings, absolute slope changes and numerical differences. The CSV
and JSON are shipped so the figure can be reproduced without downloading
the PDF grid. Run plot_benchmarks.py from the collection root to draw it.

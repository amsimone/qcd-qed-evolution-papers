# Connected quark combination at order alpha alpha_s^3

Appendix B of the manuscript defines the ratio with the electromagnetic factor removed, an expansion in alpha_s/(4 pi) and the disconnected charge structures excluded. The denominator uses the Born-normalized polarized DIS coefficients at equal renormalization, factorization and hard scales. The gluon and photon variables are held fixed.

- **connected-ratio.json** contains the three exact Mellin-space colour coefficients, checks for the cancellation between schemes and evaluation targets expressed in rational and zeta terms.
- **connected-ratio-N.frm** and **connected-ratio-x.frm** give the corresponding FORM expressions for general odd spin and in momentum fraction. Include the FORM packages harmpol.h and summer.h and declare den for reciprocal arguments, with colour symbols CF, CA, TF and NF. The combined expressions are named RPSN and RPSx.
- **spin-one.json** gives the separately continued first moments after pole cancellation, checked against the direct integrals.
- **x-checks.json** records the inverse-transform checks and endpoint coefficients.

The symbolic calculation in the original workspace used scripts/polarized_ps_conversion_probe.py, scripts/lux_polarized_ps_ratio_x.py and scripts/lux_polarized_ps_first.py. The ratio cancels the unknown finite pure-singlet factor. The separate quark source in the M scheme still requires that factor.

# Polarized Abelian projection of the gluon diagonal

Use \(a_s=\alpha_s/(4\pi)\) for the QCD splitting functions and \((\alpha_s/2\pi)^m(\alpha/2\pi)\) for the coefficient \(\Delta P_{\gamma g}^{(m,1)}\). Anomalous dimensions are minus Mellin moments of splitting functions. The analytic continuation is from odd \(N\). Adopt the M convention of Moch, Vermaseren and Vogt, with finite axial conversion in the quark block only. The four-loop convention here extends that choice with unit finite gluon and photon blocks.

## Two gauge fields

For odd spin \(N\ge3\), consider \(\widetilde F_i^{+\rho}(i\partial^+)^{N-2}F_{j,\rho}^{+}\). Modulo total derivatives at zero momentum transfer, it is symmetric in \(i,j\). Interchanging the fields gives one minus sign from the antisymmetric transverse contraction in the dual and another from integration by parts of the odd number \(N-2\) of derivatives. The same symmetry follows with a common dimensionally regulated antisymmetric tensor. This restricts the gauge operators to the three symmetric field bilinears.

Let \(A_1=c A-s A'\) and \(A_2=s A+c A'\), with \(c=g_1/\sqrt{g_1^2+g_2^2}\), \(s=g_2/\sqrt{g_1^2+g_2^2}\). The fermions couple only to \(A\). Work with fixed field labels in this basis, keeping \(A'\) free, and rotate the operators and their renormalization together. In the gauge block, the interacting diagonal evolves with \(R+V\), the mixed bilinear with \(V/2\), and the free diagonal with zero. Here \(V\) is the field renormalization of the two interacting legs, proportional to \(\delta(1-x)\), and \(R\) is the rest. There is no irreducible vertex correction to the mixed bilinear because one field is free.

The \(1\leftarrow2\) entry receives \(c^2s^2(R+V)-2c^2s^2(V/2)=c^2s^2R\). The \(1\leftarrow1\) entry is \(c^4R+c^2V\). At first order in \(g_1^2\), the former supplies one copy of \(R\) and the latter one copy of \(V\) at the matching total coupling order. The mixed bilinear links the diagonal gauge channels by two single-trace mixings. This contribution is quadratic in the number of fermion traces and is excluded by the projection. In QCD times QED the mixed photon–gluon bilinear is a colour octet.

In the single-trace Abelian projection of the QCD diagonal, \(C_A\) and adjoint quartic terms vanish. Through four loops an Abelian quartic from two independent fermion traces carries another power of \(n_f\). The helicity projector does not change these colour contractions. The Ward identity fixes the field term \([C_F^m T_F n_f]\beta_m\,\delta(1-x)\) with the same sign and normalization as for the unpolarized kernel. This yields

\[
[C_F^m T_F n_f]\Delta P_{gg}^{(m)}=
2^{m+1}[C_F^{m-1}T_F\textstyle\sum_i e_i^2]\Delta P_{\gamma g}^{(m,1)}
+[C_F^m T_F n_f]\beta_m\,\delta(1-x).
\]

The first term is absent at \(m=0\). The virtual coefficients in this convention are \(-4/3,-4,2,46\). With \(T_F=1/2\) absorbed, the four-loop relation is \(8[C_F^2T_F\sum_i e_i^2]\Delta P_{\gamma g}^{(3,1)}+23\,\delta(1-x)\). The virtual term follows from the field renormalization. It is independent of any first-moment constraint.

## Finite axial scheme

For \(S=\operatorname{diag}(S_q,1,1)\) in quark, gluon and photon space, \(P_M=(S P_L+\dot S)S^{-1}\). The gauge-to-gauge block is exactly unchanged. The upper-right quark-from-gluon entry transforms by multiplication with \(S_q\), so it must be converted back when assembling the Larin bare DIS coefficient. This check is essential even if the final gluon diagonal itself requires no finite conversion. Allowing a finite off-diagonal gauge–quark transformation would change the statement. In particular a term at order \(a_s^3\) multiplying \(\Delta P_{qg}^{(0)}\) could shift the four-loop gluon diagonal.

## Sources

- [Manohar, Nason, Salam and Zanderighi, polarized photon operator and dimensional kernel](https://arxiv.org/abs/1708.01256), especially Eqs. (6.11b) and (6.113b) of v2.
- [Moch, Vermaseren and Vogt, polarized splitting matrix and M conversion](https://arxiv.org/abs/1409.5131), especially the ancillary dPij012MN.h and Appendix A.
- [Blümlein, Marquard, Schneider and Schönwald, \(g_1\) Wilson coefficients](https://arxiv.org/abs/2208.14325) and its Nspace.m and dimensional coefficients.
- [de Florian and Palma Conte, mixed polarized two-loop kernels](https://doi.org/10.1140/epjc/s10052-026-15343-6), Eqs. (22) and (24), with both couplings expanded using \(4\pi\).
- [van Ritbergen, Vermaseren and Larin, four-loop beta function](https://arxiv.org/abs/hep-ph/9701390).

## Computation and controls

In the one-trace projection the coefficient of \(\sum_i e_i^2\) in the gluon column needs only \(C_{g_1,g}\) and the non-singlet \(C_{g_1,q}\). Evolution back from a \(g\) row through a new \(q\)-from-\(g\) entry would add a second trace. Consequently the relevant moment-space multiplication is upper triangular after factoring the two charge structures. The beta terms of the QCD coupling counterterm either introduce \(C_A\) or an extra trace in these contributions.

The residue calculation uses the full dimensional kernel \(2-z+2\epsilon(1-z)/(1-\epsilon)\) after extracting the \(g_1\) Born factor. An \(L\)-loop coefficient comes with \((1-z)^{L\epsilon}/[(L+1)\epsilon]\). The bare coefficient is the finite DIS row times its collinear counterterm matrix \(Z\) with \(\epsilon a_s\,dZ/da_s=-PZ\) in the projected problem. The right-hand factor for the photon residue is \(Z^{-1}\). The order of the matrices matters starting at the four-loop residue.

As a separate organization, differentiate the physical integral and the finite matching coefficient. In \((\alpha/2\pi)a_s^m\) conventions the gluon entry is the degree-\(m\) boundary term plus \(\sum_{j=0}^{m-1}B_{q,j}\,\Delta P_{qg}^{(m-1-j)}\). The boundary term uses the published \(\log(Q^2/\mu^2)\) dependence of the finite DIS coefficient at \(Q^2=\mu^2/(1-z)\). The two organizations share the DIS input. Comparison to the published QCD gluon kernel is a separate lower-order test.

At mixed two-loop order, with both couplings divided by \(2\pi\), the gluon-to-photon result after stripping \(T_F\sum_i e_i^2\) is
\[
-10(1-x)-2(5-x)\ln x-2(1+x)\ln^2 x.
\]
Its Mellin transform agrees with the \(C_F T_F n_f\) part of the two-loop QCD gluon diagonal after restoring the virtual term and the coupling conversion. It has the same sign as the reverse channel in Eq. (21) of de Florian and Palma Conte after removing the respective colour and charge prefactors. The printed Eq. (24) of the same reference has the opposite sign. Both formulas have a vanishing first moment, so a first-moment comparison alone cannot detect the discrepancy.

## Four-loop result

The Mellin transform of \([C_F^3 n_f]\Delta P_{gg}^{(3)}\), with \(T_F=1/2\) absorbed, gives at spin three
\[
-\frac{5029151}{373248}+\frac{23203}{324}\zeta_3
+\frac{125}{18}\zeta_4-\frac{260}{3}\zeta_5=-9.74061799334\ldots.
\]
This is the splitting-function sign. Use the opposite sign for the anomalous dimension. At the first moment the regular contribution integrates to zero by direct integration of its HPL expression. The total moment is \(23\) from the virtual term, consistent with the first-moment beta-function relation. The regular expression has no \(x^{-1}\) term and starts with \(2\ln^6(x)/27\) at small \(x\) in this normalization. At threshold it vanishes up to power-suppressed logarithms.

| Test | Result |
| --- | --- |
| Pure-QCD diagonal in the same colour projection at one, two and three loops | Exact equality for general odd \(N\ge3\) |
| Higher poles and \(g_1\) factorization logarithms | Exact symbolic agreement |
| Four-dimensional scale derivative and dimensional residue | Exact symbolic agreement |
| Odd-branch inverse transform of the regular part | Exact forward-transform residual zero. No plus distribution |
| \(N=1\) first moment | Exact HPL integral. No first-moment condition used in construction |
| Numerical moments of the regular part at \(N=1,3,5,9,13\) | Largest absolute difference \(2.1\times 10^{-11}\) with \(T_F\) explicit |
| Omitting the evanescent term in the dimensional helicity kernel | Changes the three- and four-loop results |

The result is a candidate pending an independent four-loop calculation, and publication priority has not been established. The assumption to review is the identification of the dimensionally regulated photon and gluon helicity operators with unit finite gauge blocks in the projected M scheme. The exact comparisons through three loops test that identification.

## Files and reproduction

The FORM and JSON files in this directory retain \(T_F\) explicitly. Divide the QCD coefficients by two for the \([C_F^3 n_f]\) convention. The Mellin FORM file already includes the virtual term. The x-space file gives the virtual coefficient separately. The polarized mixed photon-gluon coefficient with \(C_F^2 T_F\sum_i e_i^2\) stripped is the regular QCD coefficient divided by sixteen. Its virtual term vanishes.

From the repository root, using the locally archived DIS and polarized QCD sources and the existing FORM installation, run

    python3 -B scripts/lux_polarized_gluon_projection.py
    python3 -B scripts/lux_polarized_gluon_xspace.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B scripts/lux_polarized_gluon_quadrature.py

The last check uses the sibling mixed QCD–QED project's HPL implementation. The successful Mellin and x-space builds used about 26 and 56 seconds of Python CPU time respectively, plus short serial FORM runs.

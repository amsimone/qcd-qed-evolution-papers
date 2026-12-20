# The C_F³ n_f part of the four-loop P_gg, from the photon row

Date: 2026-12-16. On the user's "do it": the checks and record that remained for [C_F³ n_f] P_gg^(3) before it can
go into paper A (see `../literature-check-2026-12-16` for the literature part).

**Status: done.** Every check passes. The identity that gives this result was found by exact matching at the 11
moments N = 2–22 (`../lux-qedlike-map-v1`). It now also holds:
- for all N in its ζ3, ζ4 and ζ5 parts, including the ζ3 δ_{N,2} term at N = 2;
- at N → ∞ (the δ(1−x) coefficient);
- in the three leading small-x double logarithms.

These are compared against published results that did not enter our calculation.

## Result

Conventions: P = Σ a_s^(n+1) P^(n), with a_s = α_s/4π; γ(N) = −∫₀¹ x^(N−1) P(x) dx; n_f as in MVV/FHMPV (T_F = ½
absorbed). G is the sector G:C_F²T_F of the O(αα_s³) photon row (`../lux-photon-row-31-alln-v1`, P convention,
(α_s/2π)³(α/2π)).

    γ_gg^(3)|_{n_f C_F³}(N) = −8 G(N) − 23
    P_gg^(3)|_{n_f C_F³}(x) = 8 G(x) + 23 δ(1−x)

The regular part 8 G(x) has no plus distribution and no 1/(1−x) term. It vanishes at x → 1. A numerical inference, not a
derived result: the evaluator's scaling ratio of 48.5 fits (1−x) ln⁴(1−x).

Files:
- **`gamma-gg3-cf3nf-N.json`:** all-N rows for even N ≥ 4, in signed harmonic sums. Split into rational, ζ3, ζ4 and
  ζ5 parts, with the −23 included in the rational part. N = 2 is given separately:
  −8 G(2) − 23 = −16489/729 − 736/81 ζ3 − 256/9 ζ4 + 320/3 ζ5 (field `N2`).
- **`Pgg3-cf3nf-x.frm`:** `Pgg3CF3NFx` = 8 × the exported sector (body byte-identical to `PGCF2TFx` in
  `Pgamma31-x.frm`), and `Bgg3CF3NF` = 23.
- **`values.json`:** values at 12 x.
- **`zeta-check.json`:** the full output of checks 1–6 and their negative control (copy of
  `build/pgg-cf3nf-v1/zeta-check.json`).
- **`checks.json`:** the full output of checks 6–9 and 11.
- **`formcheck.log`:** the FORM output of check 10 (copy of `build/pgg-cf3nf-v1/formcheck/check.log`).

## Checks (all pass)

| # | check | reference | how independent | result |
|---|---|---|---|---|
| 1 | ζ3 part, identity in N, coefficient by coefficient of {1, S₁, S₂, S₋₂, S₁,₁} | 2604.25833v2 supplement (all-N γ_gg,ζ3) | their C_F³ n_f term is an LLL reconstruction from the same FHMPV moments plus reciprocity. So this compares two all-N constructions, not two calculations. | equal for all even N ≥ 4 |
| 2 | ζ4 part, identity in N | same supplement, re-listing Davies–Vogt (no-π² theorem, 1711.05267) | derived from lower orders. Transcribed from the re-listing, not the original paper. | equal |
| 3 | ζ5 part, identity in N | same supplement, re-listing Moch:2018wjh and Falcioni:2024qpd | published all-N; transcribed from the re-listing | equal |
| 4 | N = 2, including the published −(2/3)δ_{N,2} ζ3 term | same | ours at N = 2 comes from the separate continuation in `../lux-photon-row-31-n2-v1` | ζ3: −736/81 both; ζ4, ζ5 equal |
| 5 | poles at N = 2 of our all-N rational part | 2604.25833 (TeX l. 639) predicts the term (128/27) θ(N−4) D₋₂ S₋₂(N−2) | not separate from check 4: 2604.25833 derived the prediction from the same ζ3 δ_{N,2} term, and our residue carries the same number (S₋₂ residue −16/27 × ζ3 part −3/2 of S₋₂′(2) = 8/9, the gap 92/81 − 20/81) | −8 × our residues: S₋₂ 128/27, S_∅ 32/9 = the predicted term's residues; no other sum has a pole |
| 6 | full γ at N = 2…22 (rational and ζ parts) | FHMPV ancillaries 2410.08089, 2512.10783 | where the identity came from; a regression check | exact, 11/11 |
| 7 | δ(1−x) coefficient B₄^g, n_f C_F³ part | 2605.03889v2 anc `Pxto1cffs.h` (from the four-loop gluon virtual anomalous dimension) | independent; reaches the rational part at N → ∞ | 23 = 23 |
| 8 | A₄^g (cusp), C₄^g (ln(1−x)), D₄^g ((1−x)⁰): no n_f C_F³ part | same file | independent | ours: no plus distribution; leading x → 1 expansion exactly 0 |
| 9 | small x, x⁰ ln⁶x, ln⁵x, ln⁴x (N-space poles N⁻⁷, N⁻⁶, N⁻⁵) | 2202.10362v1 anc `xto0-DIS-ancillary.h`, `Pgg3R` | independent double-log resummation; reaches the rational part and the ζ2 term | −160; 64/3; −520 + 1184/3 ζ2: all equal |
| 10 | FORM parses the x-space file; `Pgg3CF3NFx − 8 PGCF2TFx` | FORM 4.3.1 with harmpol | file integrity | diff = 0; B = 23 |
| 11 | negative controls | | | every one is caught |

Notes on the checks:
- **Check 3:** 2604.25833 cites Moch:2018wjh and Falcioni:2024qpd for ζ5. Neither original paper was opened here.
- **Check 9:** 2609.37563 reports a discrepancy with the same resummation in the ζ2 ln⁴x term of P_ps/n_f. It lies in
  the C_A C_F², C_A² C_F and (d_F^abcd)² terms. The C_F³ term (that is, n_f C_F³ of P_ps) agrees: 524/9 both in the
  prediction and in the 2609.37563 result (`external/arxiv-2609.37563v1/main.tex`, l. 296–333). So the known failure
  does not touch the colour structure compared here. Our ζ2 agreement is still the least tested part of check 9.
- **Check 11, the negative controls:**
  - a changed ζ3 coefficient (897/4 → 899/4) fails the ζ3 identity and all 11 FHMPV moments;
  - flipping the sign of the factor fails both the large-x and the small-x checks;
  - a perturbed B₄^g or perturbed `Pgg3R` fails.
- **Our 1/x terms:** there are no log-enhanced 1/x terms (1/x lnᵏx, k ≥ 1). The 1/x constant is 1760/3 − 176 ζ2 −
  64/3 ζ3 − 4192/15 ζ2² + 1024/9 ζ2ζ3 + 640/3 ζ5. This fits the colour structure of LL and NLL BFKL, which has no
  C_F³ n_f term, but it was not compared with a printed formula.
- **Rest of the small-x expansion:** our x⁰ ln³x … ln⁰x coefficients are recorded in `checks.json` but not compared,
  since no published prediction was located.

## What this establishes, and what it does not

- **The transcendental parts are settled for all N.** ζ3, ζ4 and ζ5 equal the published all-N functions. For ζ3,
  the published function is a reconstruction from moments; ours comes from a calculation (the photon row) instead.
- **The rational part is the new piece.** It is fixed exactly by:
  - the 11 moments;
  - its N → ∞ limit (B₄^g);
  - the three leading small-x double logarithms;
  
  Its validity at every N still rests on the abelian projection behind the photon-row identity. That argument has to
  be written out in paper A.
- **Supporting evidence** for that argument: the same relation one order lower, between the (2,1) row and the
  three-loop P_gg, holds symbolically in N and in x (`../lux-photon-row-xspace-v1`).
- **Further all-N tests are possible but not done:**
  - the large-N expansion of γ_qq + γ_gg against reciprocity (2604.25833's method). It needs the C_F³ n_f parts of
    the four-loop P_ns and P_ps, both published, and the lower-order non-reciprocal remainder;
  - the (1−x) lnᵏ(1−x) predictions of physical evolution kernels (0912.0369).
- **The inputs:** the G sector does not depend on the repaired cFLg21 coefficient.

## Values (`values.json`)

Coefficient of a_s⁴ n_f C_F³; δ(1−x) not included. The SU(3) column multiplies by C_F³ = 64/27 and gives the
contribution per flavour, to which 23·64/27 = 1472/27 δ(1−x) is added.

| x | 8 G(x) | SU(3), per n_f |
|---|---|---|
| 10⁻⁵ | −4.358·10⁶ | −1.033·10⁷ |
| 10⁻³ | −6.825·10⁴ | −1.618·10⁵ |
| 0.01 | −7881.0 | −1.868·10⁴ |
| 0.1 | −599.15 | −1420.2 |
| 0.3 | −188.96 | −447.90 |
| 0.5 | −149.60 | −354.60 |
| 0.7 | −138.49 | −328.27 |
| 0.9 | −77.626 | −184.00 |
| 0.99 | 27.565 | 65.340 |

Any x: `8 * photon_row31_numeric.Evaluator('G:CF^2*TF')(x)`. See `../lux-photon-row-31-numeric-v1` for its accuracy;
it returns exactly 0 above 1 − 10⁻¹².

## Reproduce

    cd 4loop-dglap/scripts
    python3 -I pgg31_cf3nf_zeta_check.py            # checks 1–6 (ζ parts and poles); ~6 s
    python3 -I pgg31_cf3nf_zeta_check.py --write    # build/pgg-cf3nf-v1/zeta-check.json (refuses to overwrite)
    python3 -I pgg31_cf3nf_record.py                # checks 6–9, 11; ~5 s
    python3 -I pgg31_cf3nf_record.py --install      # writes the four files here (refuses to overwrite)
    # check 10: build/pgg-cf3nf-v1/formcheck/check.frm, run with FORM 4.3.1 in that folder

Run `-I` with the user site appended for sympy; both scripts do this themselves.

New sources, downloaded 2026-12-16 into `external/` and read as data only:
- 2605.03889v2: the TeX and `anc/`;
- 2202.10362v1: the TeX and `anc/`.

## Hashes (sha256)

- scripts/pgg31_cf3nf_zeta_check.py: e42f53318a3d4f273eb6de96ec3c899227b23eb763797a80f2446683d1c8ad1d
- scripts/pgg31_cf3nf_record.py: 6798fe146db8988caac8de8e8bc76d0b42fa0194a215c2da252444ef087035f3
- zeta-check.json (and its build/ original): 3054d30a3221252f8af7e06d6f30de94941cda86b83db080448032cb8e0c9d2d
- formcheck.log: d264d39c7e46d9039208badd0ddefc42a07139041a55f28e9eb42b962c47d543
- gamma-gg3-cf3nf-N.json: 38809d5cd5005f99b9db5db36c2f497bbc273b7b6f5c77cbb2a4dabf746d65a2
- Pgg3-cf3nf-x.frm: d7acc4253dc75a74b09181183b6f63d112b539fd39f840696ecb40cbf0dedf16
- checks.json: 98ddc3eeb2b3b35d8565e35908353751c698a960010c359223244ab7aadd29bd
- values.json: 3d7fccc0ad25903238a910eb4ed5365bdec27aafc570c5ffe8c57b1e2365910b
- build/pgg-cf3nf-v1/formcheck/check.frm: d82cb9ec226f382e4331b5ff141a6cf28de4a29dff4178b041ae33a8af2de99d;
  check.log: d264d39c7e46d9039208badd0ddefc42a07139041a55f28e9eb42b962c47d543
- external/arxiv-2605.03889v2/anc/Pxto1cffs.h: 29d02e358280261b7f093e33aa71acd14fab07a9eb2e3f44f5d4fa843e218ac5
- external/arxiv-2202.10362v1/anc/xto0-DIS-ancillary.h: f8a6185f4e49723af11393d51a2c56cb4bcb3003dddd671a0848c2cf20601efd
- inputs, unchanged:
  - alln-result.json 6e03e44c…;
  - Pgamma31-x.frm f40c026f…;
  - n2-result.json 27b2a559…;
  - 2604.25833v2.tex 949989365e046201e9e3a9d30037d4961a5296d6ef82a8444165da6d92718941.

## Update (2026-12-16, later): reciprocity test done

The first test under "Further all-N tests are possible but not done" has been run: see `../pgg-cf3nf-reciprocity-v1`.
[C_F³ n_f] tr γ̂^(3) = γ_ns^(3)+ + γ_ps^(3) + γ_gg^(3), with our γ_gg, is reciprocity respecting through 1/x¹⁹
(x = N + ½), in its rational and ζ parts separately. The method used the matrix (eigenvalue-sum) form and was
calibrated at two and three loops. The test covers only the non-reciprocal part of the rational γ_gg. That part now
passes 45 large-N conditions through 1/x¹⁹ (60 through 1/x²⁵), independent of the moments. These are conditions on the
expansion, not an identity in N, and reciprocity-respecting errors (e.g. ∝ η) would not be seen. The (1−x) lnᵏ(1−x) test is still not done.

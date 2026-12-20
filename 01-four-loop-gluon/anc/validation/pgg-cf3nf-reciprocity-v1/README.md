# Reciprocity test of [C_F³ n_f] tr γ̂^(3), with our γ_gg

Date: 2026-12-16. On the user's "run the test first", before the paper A write-up. This is the test listed as "possible
but not done" in `../pgg-cf3nf-v1` (section "What this establishes").

**Result: passes.** The C_F³ n_f part of the four-loop trace was tested; this is the first place our γ_gg enters:

    tr γ̂^(3) = γ_ns^(3)+ (2310.12240) + γ_ps^(3) (2609.37563) + γ_gg^(3) (ours, ../pgg-cf3nf-v1)

Its reciprocity-respecting part has no odd powers of 1/x, x = N + ½, through 1/x¹⁹ at every power of ln x. This holds:
- separately in the rational, ζ3, ζ4, ζ5 and ζ2² parts;
- to 10⁻⁷⁷, against even coefficients up to 10¹².

The method was first calibrated at two and three loops, where it passes. The controls behave as they should.

## Method

**Self-tuning relation.** Dokshitzer–Marchesini–Salam and Basso–Korchemsky; the form used is 2605.10284, eq. (rr1). For
the singlet it holds for each eigenvalue of γ̂ (2604.25833, TeX l. 269). Summed over the eigenvalues it becomes a trace,
with no square roots:

    tr 𝒫(N) = tr γ̂(N) + Σ_{i≥1} s^i/(i+1)! ∂_N^i tr[(γ̂ + t·b·𝟙)^(i+1)],      b = Σ_n b_n a_s^(n+1)

𝒫 is reciprocity respecting (RR): it is invariant under N → −1−N. In the large-N expansion this means only even powers
of 1/x at each power of ln x. At four loops the a_s⁴ term is

    NP^(3) = s ∂[tr(M₀M₂) + ½ tr M₁²] + ½ ∂² tr(M₀²M₁) + (s/24) ∂³ tr M₀⁴,      M_n = γ̂^(n) + t b_n 𝟙

With s = t = 1 and a 1×1 "matrix", this reproduces eq. (nrr) of 2605.10284 term by term.

**Signs.** They were not taken from the paper: its eqs. (rr1) and (nrr) disagree on the sign of b. They were fixed by
calibration and then frozen:
- the two-loop non-singlet test was run with all four sign pairs (s, t);
- exactly one passes: s = −1, t = +1.

In our conventions (γ = −∫x^(N−1)P, a_s = α_s/4π, MVV n_f, b₀ = 11/3 C_A − 2/3 n_f) this gives
NP^(1) = −(γ^(0) + b₀) γ̇^(0).

**Large-N expansions** (`scripts/reciprocity_asym.py`):
- Nested harmonic sums are expanded recursively on the even-N branch. Non-alternating steps use Euler–Maclaurin;
  alternating steps use the Boole summation, i.e. the 1/(1+e^(−D)) operator.
- The coefficients are exact rationals. Each sum's constant at infinity is found numerically: the exact partial sum at
  N₀ = 2000 minus the expansion truncated at N^−44, at 90 digits.
- **Engine check:** against exact sums at N = 40, 41, 120, 121, 400 (both parities), the agreement is ≤ 10⁻³⁹. The
  constants of S₁, S₋₁, S₂, S₋₂ and S₁,₁ come out as γ_E, −ln 2, ζ2, −ζ2/2 and (γ_E² + ζ2)/2.
- N-derivatives act term by term. Products are truncated at 1/N²⁰. The change to x = N + ½ is exact.

**ζ labels.** The explicit ζ values of the inputs are carried as labels. Each (colour, ζ-monomial) component is tested
separately, and the sum of the components is tested as well.

The ζ^0 component of the four-loop test is where the rational part of our γ_gg enters. It is the part that previously
rested on the abelian-projection argument.

**Projection.** C_A = 0 throughout the four-loop test. Only C_F and n_f can build C_F³ n_f, so every C_A term drops out.
Lower orders and b_n are kept with all their C_F, n_f terms, and C_F³ n_f is extracted at the end.

## Inputs

| piece | source | check here |
|---|---|---|
| γ_ns^(3)+, C_F³ n_f, all N | 2310.12240v2 anc `NSnfcf3.m` (`nsPnfcf3N`), new in `external/` | large N: A = −31.0554305…, B = 80.7794820… equal A₄q, B₄q n_f C_F³ of 2605.03889 `Pxto1cffs.h` (to < 10⁻³⁰); no ln²N or higher |
| γ_ps^(3), C_F³ n_f, all N | 2609.37563v1 anc `Gqq3PS.m` | equals FHMV (2302.07593 anc) `gps3N` at N = 2, 4, …, 20 exactly (10/10) |
| γ_gg^(3), C_F³ n_f | `../pgg-cf3nf-v1/gamma-gg3-cf3nf-N.json` | large N: no ln N term; constant −23 (= −B₄^g) |
| γ̂^(0,1,2), γ_ns^(0,1,2)+ | MVV `hepres.h`, `hepres2.h` (as parsed by `photon_row_inputs.form`) | the calibrations below |
| b₀, b₁, b₂ | standard; T_F = ½ | SU(3) values reproduce 11 − 2n_f/3, 102 − 38n_f/3, 2857/2 − 5033n_f/18 + 325n_f²/54 (checked) |

## Calibration (full colour where available)

| test | result | max \|odd\| | max \|even\| |
|---|---|---|---|
| non-singlet, 2 loops: four sign choices | only s = −1, t = +1 passes | | |
| non-singlet, 3 loops, all colour structures | pass | 7·10⁻⁸⁰ | 10¹² |
| singlet trace, matrix form, 2 loops, all colour structures | pass | 7·10⁻⁸² | 7·10⁹ |
| singlet trace, matrix form, 3 loops, all colour structures | pass | 7·10⁻⁸⁰ | 10¹² |
| singlet trace, naive form (scalar formula applied to tr γ̂), 2 loops | fails: 30 odd coefficients ≠ 0 (C_F C_A, C_F n_f) | 6·10⁵ | |
| same, 3 loops | fails: 97 odd coefficients ≠ 0 | 10¹⁰ | |
| non-singlet, 4 loops, C_F³ n_f (2310.12240; expected RR from 2605.10284) | pass | 2·10⁻⁷⁷ | 4·10¹² |

The four-loop non-singlet line checks the engine at weight 6 with the same sums as the main test.

The naive-form lines show that the matrix form is necessary. Applying eq. (nrr) to the trace as a single function is
wrong already at two loops.

## Main test: [C_F³ n_f] tr 𝒫^(3)

| component | max \|odd\| | max \|even\| | odd (k, j) slots tested |
|---|---|---|---|
| rational (ζ^0) | 2.0·10⁻⁷⁷ | 3.6·10¹² | 47 (k = 1…19, ln^j, j ≤ 4) |
| ζ3 | 9.4·10⁻⁸¹ | 4.5·10¹⁰ | 29 |
| ζ4 | 6.0·10⁻⁸³ | 5.7·10⁵ | 18 |
| ζ2² (only from `Gqq3PS.m`, which writes ζ2² rather than ζ4) | 2.1·10⁻⁸² | 6.7·10⁹ | 18 |
| ζ5 | 8.3·10⁻⁸² | 6.6·10⁶ | 10 |
| sum of all components | 2.0·10⁻⁷⁷ | 3.6·10¹² | |

Two reruns were done inline; they are not in `result.json`:
- **N₀ = 1600, sum expansions to N^−48:** same result (max odd 9.5·10⁻⁷⁸).
- **Test order raised to 1/x²⁵:** passes.
  - Rational part: 62 odd slots, max odd 2.4·10⁻⁷², max even 7·10¹⁷.
  - 60 of the 62 slots depend on the rational γ_gg (rational-flip control).

The engine check (≤ 10⁻³⁹) was also run inline.

## Controls (`result.json`, "controls")

| change | result | odd coefficients ≠ 0 (rational / ζ3) |
|---|---|---|
| γ_gg + 1/N | fails | 10 / 0 |
| γ_gg + S₃(N)/N | fails | 10 / 0 |
| γ_gg + 1/(N(N+1)) (RR) | passes, as it must: a blind direction | |
| γ_gg + 1 (RR) | passes, as it must: a blind direction | |
| rational part of γ_gg with its sign flipped, ζ parts kept | fails | 45 / 0 |
| γ_gg with its sign flipped | fails | 45 / 18 |
| γ_gg removed | fails | 45 / 18 |
| γ_ps removed | fails | 45 / 18 |
| naive form instead of the matrix form | fails | 28 / 18 |

## What this establishes, and what it does not

- **The non-RR part of our rational γ_gg is tested independently of the moments, in a large-N expansion.** The
  rational-flip control shows that 45 odd coefficients through 1/x¹⁹ depend on it (60 through 1/x²⁵), and all of them
  vanish. These are linear conditions on the large-N expansion, not an identity in N.
  - The prediction they meet comes from the published four-loop γ_ns^(3)+ and γ_ps^(3) and the three-loop MVV
    results.
  - The four-loop γ_ns and γ_ps did not enter our calculation.
  - The MVV γ̂^(0,1,2) did: the photon row used them as inputs, so they are shared inputs. Here they are validated
    by the two- and three-loop calibrations.
  - The FHMPV moments are not used.
  - At 1/x, γ_gg contributes nothing odd (the controls first fail at 1/x³). This agrees with check 8 of
    `../pgg-cf3nf-v1` (no C₄^g, D₄^g term).
- **The test is blind to RR additions.** Examples are η = 1/(N(N+1)), a constant, or any combination of binomial
  harmonic sums. An error of that form would pass. Other checks of `../pgg-cf3nf-v1` constrain those directions: the 11
  moments, B₄^g = 23, the small-x logarithms.
- **The test assumes that the self-tuning relation holds for the singlet eigenvalues at four loops.** Here it is
  verified at two and three loops in full colour. 2604.25833 assumes it at four loops. A pass is evidence for the
  relation and for our γ_gg together. It would take compensating errors in both to fake it.
- **ζ4 and ζ5:** these components pass even with γ_gg removed, so they do not test our γ_gg. The ζ4 and ζ5 parts of
  γ_gg are RR by themselves in this sense.
- **ζ3:** passes. Our ζ3 part equals the 2604.25833 one (check 1 of `../pgg-cf3nf-v1`), which was built assuming
  reciprocity, so this mainly confirms consistency.
  - It also shows that their construction agrees with the matrix form for the ζ3 part. The naive form fails that
    component (18 odd coefficients).
  - Their text describes the step as applying eq. (14) of 2605.10284 to the trace "by linearity".
- **For paper A:** the abelian-projection argument still has to be written out. This test adds independent support
  for the rational part alongside it: its non-reciprocal part, through 1/x¹⁹ (1/x²⁵ in the rerun).

## Reproduce

    cd 4loop-dglap/scripts
    python3 -I pgg31_cf3nf_reciprocity.py            # all stages, ~45 s
    python3 -I pgg31_cf3nf_reciprocity.py --write    # build/pgg-cf3nf-reciprocity-v1/result.json (refuses to overwrite)

`result.json` here is a copy of the build file. The script appends the user site for sympy itself. Downloaded sources
are read only as data.

New sources, downloaded 2026-12-16 into `external/`:
- **2310.12240v2:** `main.tex` and `anc/` (Gehrmann, von Manteuffel, Sotnikov, Yang: N_f C_F³ non-singlet, four loops).
- **2605.10284v2:** `z3fullcolorV2.tex` and `anc/` (Kniehl–Velizhanin: the self-tuning relation, eqs. rr, rr1, nrr).

## Hashes (sha256)

- scripts/pgg31_cf3nf_reciprocity.py: 518ff12d00ff3e62ac35e909ca48e044cdfc6bbd2739d23146f6d6df8fcd9c4f
- scripts/reciprocity_asym.py: 90dde8e57c74ae8c307c0d1c50d54391b9d9a256c206872b3ebb031194120106
- result.json (and its build/ original): afa73fa09794cf648d3dc22e9d87596a634aac1313f2308037911731e7841cc1
- external/arxiv-2310.12240v2/anc/NSnfcf3.m: 9ba2f3bdb63360b487d623282cb6e14b2dcb8c7e84095bbd4c31179df9e4e803
- external/arxiv-2310.12240v2/main.tex: 6846cbb60f597d301d63530aca1cc84e3d3c3cbfa8138aaf94432213212e2ebb
- external/arxiv-2605.10284v2/z3fullcolorV2.tex: 65e4797bd930778e2efd520392723e566d162a64fa16f39e428222b7c6aa9dfa
- inputs, unchanged:
  - Gqq3PS.m 6230e09e…;
  - hepres.h 1b648afa…;
  - hepres2.h 01cc2ae3…;
  - FHMVqq-anc.h eda7c8e2…;
  - Pxto1cffs.h 29d02e35…;
  - gamma-gg3-cf3nf-N.json 38809d5c…

  Full hashes are in `result.json` (`inputs_sha256`).

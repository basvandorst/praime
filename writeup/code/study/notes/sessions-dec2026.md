# Sessions of December 2026 whose code was not kept

Four research sessions of 10–14 December 2026 ran outside this repo, with scripts in a session scratchpad (tmpfs, gone). What survives is the session notes and the published pages. This file records their results in English, with the status each note gave them. Nothing here has a validation script in the repo: treat every number as **computed (unverified here)** unless marked otherwise. Items marked "candidate" were checked against the repo and not found there.

## 1. Validation of 55 repo claims (13 December 2026)

Pure-Python recomputation (sieves to 10⁹, no numpy/sympy/PARI) of claims from LOGIC.md, STUDY.md, RIEMANN.md, MERSENNE.md and FACTS.md. All 55 consistent with the repo. Confirmed among others: the mod-4 race regions 26861 / 616841 / 12306137 / 951784481 (the fourth now reached, earlier only to 2·10⁷); fact 1605 (class 1 last mod 8 and 12, ties through 461); the Hardy-Littlewood constants (C₂ to 8 digits, triples 2.85826, quadruples 4.1512, Artin 0.37396, Landau-Ramanujan); Mertens 1–3; Brun; Gilbreath; Wieferich 1093, 3511; Carmichael count 105 below 10⁷; maximal gaps to 10⁹ exactly OEIS (282 after 436273009, merit 14.18); Dickman ρ(2); π/li/R at 10⁹ (li − π = +1794, R − π = +14.3); GUE repulsion of ζ zeros; sub-Poisson counts along squares (χ²/block ≈ 0.5); short-interval variance Var/E ≈ 0.5; the ψ reconstruction of RIEMANN §20 from 40 zeros.

Three results the note called new (candidates for FINDINGS.txt; the first two are now superseded by the blind tests in EXPERIMENTS.md):
1. Last-digit bias decay: (¼ − diag)·ln x ≈ 1.33 → 1.40 over 10⁷ → 5·10⁸ (1/ln x against ln ln x/ln x not separable below 10⁸).
2. Goldbach comet is sub-Poisson after removing the singular series S(n): Var(r(n))/E ≈ 0.25–0.27, stable over n = 10⁶ … 3·10⁶. Answers the open point of MERSENNE §28. Ternary Goldbach r₃ is super-Poisson (~144×): the convolution Σ_p r₂(n − p) amplifies; "more prime coupling → more rigid" is false.
3. Prime-rich cubic n³ − n − 103: 390 of 1000 values prime (39 %), Bateman-Horn constant C = 6.04 (richness 6.62× ≈ Euler's quadratic); inert at {2, 3, 5, 7, 11, 13, 19, 23, 29, 31}. Degree-richness law: density ≈ C_d/(d ln n), C_d/d strictly falling (3.33 / 2.01 / 1.78 / 1.46 for d = 2 … 5), so the cubic beats the quartic through 1/d, not through C; ceiling C_d ≈ e^γ ln B, degree-independent. Quintic with C = 7.32: n⁵ − 49n⁴ − 4n³ − 48n² + 70n + 67.

Other items of the same session:
- Primorial primes p# + 1 for p ∈ {2, 3, 5, 7, 11, 31} = A005234. Fixed-base Miller-Rabin with bases {2 … 43} gave false positives for 67# + 1 and 173# + 1; 40 random bases do not. Lesson for FACTS.md discipline: fixed-base MR proves nothing for large n.
- Conditioned gap law: two equal consecutive gaps with g ∤ 6 are impossible (mod 3); g = 6, 12 allowed but suppressed. Consecutive gaps repel (Pearson −0.029); equal gaps are 100 % divisible by 6; all from the triple singular series.
- Twins across residue classes: sub-Poisson ≈ 0.72× Poisson, stable in N, uniform over q = 5 … 19.
- Erdős-Kac at 10⁹: mean = ln ln n + B₁ exactly, variance 1.13 ≪ ln ln n = 2.78: not yet normal.
- k-tuple family through the quintuple (0, 2, 6, 8, 12): C = 10.1319 (literature 10.1317); sextuple (0, 4, 6, 10, 12, 16) C₆ = 17.2986; counts to 5·10⁸ match HL (k ≤ 5 within 0.7 %).
- Dirichlet L mod 15 from scratch (Hurwitz ζ, Euler-Maclaurin): all 67 zeros of the 7 non-principal characters to T = 25. RIEMANN §19 Law 2 (zero count) holds for composite q but **summed per conductor** (cond 3 × 1 + cond 5 × 3 + cond 15 × 3: predicted 66.5, measured 67; "all conductor 15" gives 86, wrong). Law 1 (c·T decision) only qualitatively at q = 15 (≈1σ).
- Riemann-Siegel evaluator: 35671 zeros to T = 30000 (expected 35672), unfolded spacing 1.0001; pair correlation on GUE 1 − (sin πr/πr)² (R₂(0.05) = 0.007 vs 0.008); Σ²(L) = 0.32 … 0.45 ≪ Poisson. Lesson: Euler-Maclaurin missed ~20 % of zeros above T ≈ 500 (needs #terms ~ t); build the right tool instead of pushing a broken one.

### Lenses the session added ("physics of the primes")
- Pair potential V(r) = −ln g₂(r), g₂ measured on primes < 5·10⁷ equals the HL singular series S(r) to 3 decimals: odd r → +∞ (parity hard core), even r → attractive well, deepest at r = 30 (V = −1.26), then 3 | r (−0.97), 5 | r (−0.57), 2ᵏ (−0.28). The Boltzmann factor is the singular series.
- Kirkwood superposition fails: tuple density below the pair product (0.62 for (0, 2, 6), 0.31 for (0, 6, 12), 0.21 for a quadruple) and equal to the exact S₃/∏S₂ (0.621, 0.310): the primes are a many-body system, not a pair gas.
- ψ(x) − x is monofractal, Hurst H ≈ 0.44 (ζ(q)/q = 0.437–0.440 for q = 1 … 4, x ≤ 4·10⁶): anti-persistent, no intermittency.
- Structure factor S(k) = (1/N)|Σ_p e^{ikp}|² of the primes < 2·10⁶: Bragg peaks at k = 2πa/q with **S(2πa/q) = N (c_q(a)/φ(q))²** (Ramanujan sum c_q; for prime q: N/(q − 1)²), exact over 179 frequencies with q ≤ 24 (max deviation 0.00022/N); peaks vanish exactly when μ(q) = 0 (46 non-squarefree q). A Cramér random set gives S ≈ 1 flat. Semiprimes diffract too, with the mod-6 peak 8× weaker; the order is ensemble-wide and gives nothing for one n = pq. Page: https://claude.ai/artifact/RHSytuKRUF96RQVgpfQCru ("De fysica van priemen").

## 2. Non-Riemann control of the prime distribution (14 December 2026)

Question: how far can the local (sieve) and archimedean (1/ln x) layers of LOGIC.md be pushed without zeros. Pages: https://claude.ai/artifact/MULuvDuiLjA3XjzYmiX989 ("Priemen zonder Riemann"), capstone https://claude.ai/artifact/QH5FcsntVfGGwhr3JffJir ("Drie lagen, één muur"), https://claude.ai/artifact/PYhyA4YHbHG2GaJtHZvC59 ("De afgeleide van een getal").

Three measured pillars:
1. Wheel predictor: gain = M/φ(M) exactly (3.0 at mod 6 → 5.21 at mod 30030); keeps 19 % of the integers, catches 99 % of the primes; grows only as e^γ ln y and saturates (Mertens). Ceiling: 67 % of the best selection stays composite (semiprimes with two large factors are invisible to any wheel: the same wall as factoring).
2. k-tuple hierarchy: S(H) = ∏(1 − w(p)/p)/(1 − 1/p)^j governs pairs, triples, quadruples to ±1–4 % at 10⁷; S = 0 ⇔ no primes (exact diagnostic); S₃/∏S₂ = 0.62 / 0.31 (genuine joint structure).
3. Large-scale order (Torquato-Zhang-Martelli 2018, computed here): number variance sub-Poisson, Var/mean 0.81 → 0.23, exponent α ≈ 0.83 < 1 (rigid); the structure factor is a Ramanujan-Bragg comb, "effectively limit-periodic": a quasicrystal, not classically hyperuniform (S(q) ↛ 0 for small q).

Three layers, one wall:
- Layer 1, predict (solved, arithmetic, no zeros): wheel 5.2×, singular series, diffraction S = N μ(b)²/φ(b)² (derived: sieve survivors are a crystal mod a squarefree primorial, Möbius extinction at non-squarefree b), bits per prime. Ceiling 33 %: it localises, it does not decide per number.
- Layer 2, decide (solved, polynomial time): one Fermat test base 2 catches 99.979 % of the composite survivors (purity 0.33 → 0.9996). Proves "composite" without a factor.
- Layer 3, factor (the wall): rho / continued fraction n^{1/4} universal (√p ≈ 10⁷⁷ for RSA-1024), GNFS 10²⁶, structural breaks (ROCA, ACD, smooth p − 1) only for broken keys.
- Why layer 2 → 3 is a wall (Jacobi experiment): (x/N) is polynomial without factoring and its autocorrelation C(s) peaks at multiples of p and q, but C(s) = C(1) for every s coprime to N (x = sy), so it is generically information-free; finding a peak = gcd(s, N) = p = factoring; peak density 1/p gives O(N^{1.5}). Classically Ω(N) to read the hidden period; Shor's QFT is the only cheap crossing.
- Layer 2.5, squarefree testing: sub-factoring test? Square-wheel catches small p² (99.7 % at y = 100) but large p² are invisible (same ceiling); modular probes (Fermat quotient, a^{n−1} mod n², gcds) 0/400 separation. Complexity strictly between primality (easy) and factoring (hard), co-RP, not proved equivalent to factoring: the one open door on the map. Sharpest form (Lagarias arithmetic derivative): n' = n Σ e_i/p_i is an integer, n squarefree ⇔ gcd(n, n') = 1, and otherwise gcd(n, n') exposes a square factor (12 → 4, 50 → 5, 101²·103 → 101). The test ports 1:1 from polynomials (Yun, polynomial time) to ℤ; only the derivative itself does not (free for polynomials, factoring-hard for integers).
- Shor bridge (shor_bridge.py, lost): period finding factored 15 … 1517; order r scales Θ(n) (median ≈ 0.1 n), so classical O(n), quantum O(log² n). Hard-core measurement: strip primes, prime powers, small factors, smooth numbers: the hard core shrinks monotonically with range B (0.66 → 0.35 for B = 10³ → 10⁵); extrapolated, only balanced semiprimes remain.
- Exact integer LLL built (incremental rational Gram-Schmidt): the ACD cliff is intrinsic (sharp noise threshold ρ* = 6 bits at p = 24 / x = 96, 18 at p = 32 / x = 128); the rough SDA estimate was too optimistic.

The arithmetic derivative links factoring and Goldbach (own observation of the session; the derivative itself is Lagarias / Ufnarovski-Åhlander):
- multiplicative: gcd(n, n') = 1 ⇔ squarefree;
- additive: (pq)' = p + q, so semiprime preimages of 2b under ' are the Goldbach pairs of 2b (exact for all even n in [4, 100]; 100 → 6); Goldbach ⇔ every even n ≥ 4 lies in the image of ' restricted to semiprimes; (2p)' = p + 2, so twin primes = {p : (2p)' prime} (82 pairs exact);
- fixed points n' = n are exactly p^p (4, 27, 3125, 823543; none other < 6·10⁴); orbit dynamics n ↦ n': 62 % escape to ∞, 38 % → 0 (Ufnarovski-Åhlander picture, unproved);
- the reason: ld(n) = n'/n = Σ e/p is a homomorphism (ℕ, ×) → (ℚ, +), which is why one operator touches the multiplicative wall and additive questions.

Information control (STUDY.md §15, closed sums, no zeros): entropy of the next gap H = log₂(e ln p) − K/ln 2, K = 0.76275; 0.26965 bit between consecutive gaps (+0.151 from the gap before); memory → p mod 30030 after ≈34 gaps at 10⁹, growing as ln ln k.

## 3. Factoring routes outside the sieve (13–14 December 2026)

Pages: https://claude.ai/artifact/4VVdyxRP3CmQiHrJgvmJCi ("Factoriseren buiten de paden", 6 routes), https://claude.ai/artifact/7wJCgk4HZpY8cvd8Thd5qg ("RSA-1024: muur en zwaktes"). All measured at small size in pure Python and extrapolated; the systematic study is writeup/code/study/factor/STUDY.md.

| route | measured | extrapolation to RSA-1024 | verdict |
|---|---|---|---|
| ECM curve forest | success stacks as 1 − (1 − q)^k | 10²⁸ | factor-size weapon, caps at 50–80-bit factors |
| pooled rho (van Oorschot-Wiener, distinguished points) | total work √(πp/2) independent of m; best-of with different c only √m | 10⁷⁷ | detection cost stays O(p) |
| Coppersmith known high bits | works; frontier ≈ 55 % of bits known (finite-dimension loss), not 50 % | guess-the-top-bits ladder 10⁵× worse than rho | halving dream fails |
| spin-glass annealing, energy |n − pq| | works to 16-bit factors; steps 1761 → 29.56M for b = 8 … 16, ≈1.75× per spin | 10²⁶⁷ | glassy landscape, no gradient |
| Schnorr lattice relations | mechanism works (101·103 from 25 relations); yield per LLL call 0.40 → 0.23 → 0.067 → 0.00 at 14/20/27/34 bits | never beats GNFS | — |
| ROCA (CVE-2017-15361) | p = k·M + 65537^a mod M; search space 2⁵⁸ → 5.7·10⁷ recovered in test | the only real 1024-bit break in the wild | structural keys only, detectable from N |
| §19 localisation on N = Pollard rho | steps ≈ 0.78 √p over 14–30-bit factors; autocorrelation of a^x mod N: C(√r) = 0 | 10⁷⁷ | no √√p shortcut |
| CFRAC core (A² ≡ (−1)^k Q_k) | steps / n^{0.25} ≈ 1 over 18–34-bit factors | 10⁷⁷ | n^{1/4} universal for structure-free methods |
| ACD lattice (SDA) | hidden near-common p from low-entropy RNG recovered under a sharp noise threshold (p = 24 b, x = 60 b, 8 samples: ρ ≤ 18 bits) | — | second real weakness class |

Weak-key attacks on 1024-bit moduli, all instant: Fermat (p, q close) 0 steps; batch-GCD (shared prime) 0.002 s; Wiener (d of 200 bits) 0 s. Triage tree from N alone: small factors → Fermat → p ± 1 → rho/ECM → batch-GCD → e/d weaknesses (Wiener, Coppersmith) → leaked bits → otherwise GNFS. Shor demonstrated classically (period → gcd → factor), ≈2051 logical qubits needed. Verdict: structure-free → n^{1/4} (rho, CFRAC; different mathematics, same exponent) or worse; entropy leaks → broken but not general; no general alternative to GNFS/Shor.

## 4. Prime polynomial project (27–29 October 2026)

Lived in /tmp/prime (tmpfs); its documents are now in writeup/code/study/polys/october2026/ (see INDEX.md there). Results in the repo: writeup/1230.md (30 primes, 5n⁴ − 330n³ + 9395n² − 130510n + 709337, all ≡ 17 mod 40; and the signed 31-run −1280n² + 35520n − 185789), 1135, 1209, 1217, 1190, 793. Cost model: the 57/58 "n of n" records (Dress-Landreau, arXiv:1402.7312) need ≈10⁶–10⁷ core-hours by the best method found; the full integer-valued lattice gains ×16 (d = 5) … ×10⁸ (d = 8) over integer coefficients.

## 5. Pages published from these sessions (claude.ai artifacts, Dutch unless noted)

| date | title | url | content |
|---|---|---|---|
| 5 Dec | Schuivend Venster | https://claude.ai/artifact/NUK766wf1WGiV3cxwQUUcS | sliding-window prime counts |
| 5 Dec | Semipriemen tot 250.000 | https://claude.ai/artifact/CGyJtEFmMCerbDnR2bvriV | semiprime table |
| 5 Dec | Priemgetallen als verschil van twee kwadraten (Sheets) | https://claude.ai/artifact/TgsyJzBWUaddKGy2JodQCC | a² − b² table |
| 6 Dec | Getalregel Tester | https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W | 46 formula cards for pq → (p+q)/2 (SEMIPRIME.md) |
| 6–7 Dec | Kwadraatregel, Semipriemwaaier, Semipriem raster, Semipriem zoomraster, Gebogen assen, Semipriem patroon | see SEMIPRIME.md §8 | the (a, b) field |
| 8–9 Dec | Rastergalerij I / II / III | RDN61GiSiLqV7wnby2TKYP, LbECi46oH3rCkkcQec93uE, NKYgdqrHyYC1WgoSeRtX43 | 14 + 60 + 60 layouts |
| 9 Dec | Hoogtepunten (public) | https://claude.ai/artifact/W4j15pmURmZtwc2eKGF8o9 | highlights page |
| 10 Dec | Tien experimenten | https://claude.ai/artifact/Tk38VuCQVZSKfF259qccy6 | round 1 of EXPERIMENTS.md |
| 10 Dec | Priemgatengalerij | https://claude.ai/artifact/P1bSb4zUzp3FJ6jcfQrzA3 | 20 prime-gap visuals; source writeup/code/visuals/priemgaten |
| 11 Dec | Priemen in 3D | https://claude.ai/artifact/Wi7tpvtP7L8NZJfKqDqZQq | 90 three.js shapes; source writeup/code/visuals/priemen3d (first 10) |
| 11 Dec | Kwadratenverschil, Ontbindingslijnen, Priemgaten in 3D, 3233 = 53 × 61 | XmKG8UCDoFAhWcpuYj7HsF, WwpYPKycMjKuqgGSfxHDd6, 4SSAch7ZJdWGZRdVMsA2ZM, 5Qg3xtXf5LWj6zfK6Y1gmF | spin-offs of the 3D engine (sources lost) |
| 11–12 Dec | Deelpriemen, Priemmijden, Afkapbare priemen | MFCQNobvi4hiMPifynNN6K, 8jk9ebieErDapAxEyZUu6n, MW12Tc49E6ApXwdhXXCsAn | substring explorer, avoid-the-prime game, truncatable-prime trees |
| 13 Dec | De fysica van priemen | https://claude.ai/artifact/RHSytuKRUF96RQVgpfQCru | live structure factor, Bragg = Ramanujan |
| 13 Dec | RSA-1024: muur en zwaktes | https://claude.ai/artifact/7wJCgk4HZpY8cvd8Thd5qg | cost wall, triage, weak-key demos |
| 14 Dec | Factoriseren buiten de paden | https://claude.ai/artifact/4VVdyxRP3CmQiHrJgvmJCi | 6 routes measured |
| 14 Dec | Priemen zonder Riemann; Drie lagen, één muur; De afgeleide van een getal | MULuvDuiLjA3XjzYmiX989, QH5FcsntVfGGwhr3JffJir, PYhyA4YHbHG2GaJtHZvC59 | §2 above |
| 18 Dec | Priemgetallen: wat we ontdekten (public); Priemgetallen in beeld | Bf1MEZ1KHa2Pebr8xWgBkp, RJjshLL6BRyuEqBKPwuXoL | plain-language summary of the night runs (EXPERIMENTS.md) |

Pages whose artifact slug is given without a host are at https://claude.ai/artifact/<slug>.

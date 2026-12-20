# Semiprime puzzle studies (December 2026): source archive

Verbatim copies (Dutch) of three folders that lived outside the repo. Raw result dumps above 200 KB, binaries and virtualenvs were not copied; everything written (logs, plans, findings, reports, code, page sources) is here. No English distillation yet: the two automated attempts to write one were stopped by the model safeguards, so the originals are the reference.

## getalregel/ — 5–6 December 2026

Puzzle: 15→4, 21→5, 39→8, 55→8, 57→11 (rule: n = p·q, f = (p+q)/2). Overnight and morning search for formulas that give f without naming the prime factors, with a hold-out set (33, 35, 51, 65, 77, 85, 91, 95, 115, 119) and a "no fake formulas" rule (few constants, must generalise).

| file | content |
|---|---|
| FINDINGS.md (80 KB) | chronological log, newest overview first: proved impossibilities (no monotone/linear/quadratic/cubic floor formula; no short closed formula at all, by complexity), ≈8.2 million enumerated expressions with 0 generalising hits, the exact formulas F1–F5 and G1–G10 (σ/φ/Fermat in other clothes), theorems C1–C5 (f mod 2, 4, 8, 3 from n mod 16, 3), the "first repeated square" rule and its theory, the √n floor for collision rules, the t-collision, cycle collision (= Pollard rho), the scalability ladder with timings |
| RAPPORT_herhaling.md | the first repetition of k² mod n: definitions, dataset n ≤ 30 000, ten insights I1–I10 with proofs (universal formula, most balanced splitting, h = −φ(n)/2, d | n, all collisions predictable, prefix carries no information, missing residues at the first collision) |
| RAPPORT_ideeen.md | twelve functionals A–L shown to be functions of the splitting (u, v); twenty ideas tested; idea 17 (t_k = r_k² + r_k) |
| RAPPORT_creatief.md | twenty angles (information, dynamics, signal, geometry, inverse problems, algorithms) classified NP/AO/EC/BE |
| agent_algebra.md | 43 verified characterisations H1–H11 |
| agent_bases.md | digit sums over all bases: identities K1–K6 with proofs (K1 Σ_b s_b(n) − Σ_b s_b(n−1) = n + 1 − S; K2 alternating; K3 weight b gives p² + q²; K4 split at √n gives p and q apart) and the structure theorem (everything in the family is Σ_{b|n} g(b)) |
| agent_events.md | 129 statistics × 16 stop events, 587/587 |
| review_ronde2.md | independent review of round 2 (one numerical bug found and fixed) |
| code/ (57), results/ (55) | enumerators cenum*.c, linfit.c, verify_*.py, the per-idea scripts and their outputs |
| artifact/getalregel-tester.html | source of https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W (46 formula cards, live) |

## kwadraatregel/ — 6–9 December 2026

Puzzle: 225→4, 441→5, 1521→8, 4225→9, 8281→10 (rule: n = (pq)², f = (p+q)/2), kept separate from getalregel on request. 32 rounds of ten ideas each (PLAN_RONDE14–32.md are the pre-run plans; BEVINDINGEN.md, 296 KB, holds every result, with a "Rode draad" paragraph closing each round and later rounds correcting earlier ones).

Main threads in BEVINDINGEN.md:
- rounds 1–13: the rule, formulas A/B/C, n = (f² − b²)² unique, seven reformulations (hyperbola, odd sums, primitive Pythagorean triple, AM/GM/HM, matrix, lattice count, first-Fermat + gcd), additivity (225·8281 = 441·4225 ↔ 4 + 10 = 5 + 9) and the triangle formula, the arithmetic derivative f = (√n)'/2, rows 6–7 (13225 → 14, 43681 → 15), the gap 1225 → 6;
- rounds 14–17: symmetry theorem, dynamics T(m) ending in 5 ↔ 6, puzzle zeta Z(s), d = 0 conjecture (1670 exceptions to 10⁹, last 1 353 559), maker pool {3, 5, 7, 13}, hint economy, duality f² + b² (Cornacchia, polynomial) vs f² − b²;
- rounds 18–29 (night 6–7 Dec, three fronts): front 1, a straight line without m in the axes — closed: (b², a²) global optimum, (ln p, ln q) local, the line carries 0 bit beyond m; front 2, implementation of a quadratic sieve in Python/C (see siqs/ below); front 3, the field (a, b) with a² − b² = m = product of two 1D prime sieves, wheel-Cramér reproduces its 26 features, semiprime twins, record gaps between semiprimes, the second-order constants of S(x) (D₁∞ = E₁ − ½ ln 2 = −1.679156), an open cross-covariance;
- rounds 30–32: three layout galleries (14 + 60 + 60 layouts), the 1/p family (period = ord_p(10), Artin share, Midy, the add-with-carry rule that fails in base 10 at [3, 11, 37, 41, 73, 101, 137, 239, 271, 281, 641, 859] below 1000 and never in base 2).

Page sources: kwadraatregel_artifact.html (UMAeTrMTFp4XgpWnFVXpjo), semipriemwaaier (MhtZSminY9EkrjkbUhEuSX), semipriemraster (8X5vrKPauN57o9BRpDn4BZ), semipriemzoomraster (BSUraLx7BMp358xbd6Tdat, v25), gebogenassen (BUohN8DBhg6riiHpvzj6zq), semipriempatroon (ErrLYQ3oQLrGw6crDywmrk), semipriemgalerij 1/2/3 (RDN61GiSiLqV7wnby2TKYP, LbECi46oH3rCkkcQec93uE, NKYgdqrHyYC1WgoSeRtX43). URLs: https://claude.ai/artifact/<slug>. code/ (367 files) holds r14_* … r32_* scripts, results/ (497 files) their outputs and the gallery PNGs (beelden/).

## siqs/ — 19–20 December 2026

A self-written SIQS (quadratic sieve) in C + GMP + OpenMP for this 2-core machine, run on the RSA-100 challenge number (factored publicly in 1991).

| file | content |
|---|---|
| ultimate_siqs.c | v1 |
| siqs_v2.c | v2, bucket sieve |
| siqs_v3.c | v3, two large primes with cycle graph, bucket sieve; CLI overrides B, M, slack, lp_max, lp2_max |
| rsa100_v3.log | the v3 run of 19 Dec 2026: B = 2 500 000, |FB| = 91 767, M = 1 048 576 (64 tiles), s = 8, lp_max = 2.5·10⁸, lp2_max = 4·10¹⁵; sieve done after 8596 s with 91 815 relations (38 317 full + 53 498 from cycles, 4 643 456 polynomials); singleton pruning to 87 149 × 85 841; transposed GF(2) Gauss (892 MB), rank 85 833; factors found at 8922.6 s |
| gnfs3.py | algebra in Z[α]/(f(α)), monic cubic: a GNFS sketch |
| connes_h3*.py, .log | 70-digit Gauss-Legendre quadrature experiments on a positivity/Riesz-type kernel (labels "H3", "secular", "SMW kernel"); exploratory, no notes |
| coppersmith_genus.py, .log | part 1: primorial-Coppersmith test (p mod 79# known → p recovered in 4.5 s); part 2: genus-character signal hunt on 120 semiprimes (z = 0.15 and 1.84 σ: no signal) |
| genus_audit.py, .log | 600 semiprimes, class (5/p) = (5/q) = ±1: all statistics within 2.3 σ, no signal |
| leak_sweep14.py, .log | 14 candidate invariants on 1200 semiprimes (Lucas, continued fraction, class-group walk, Fermat, L(50)): all |z| ≤ 1.1, AUC ≈ 0.5: no signal |
| ramanujan_mod57.py, ramanujan_laag3.py, stelling4_rr.py | Ramanujan-type congruences of σ-series mod 5 and 7, Rogers-Ramanujan theta series check to q⁵⁰⁰; exploratory |
| regev_mps_probe.py | Schmidt rank (MPS bond dimension) of Regev's lattice state for small N; exploratory |

Earlier (7 Dec 2026) the Python/C pipeline of kwadraatregel/code/siqs.py finished the same number in 48 636 s (sieve 46 797 s, Gauss 1833 s, 30 024 relations); see kwadraatregel/results/siqs_rsa100.txt and BEVINDINGEN.md round 28. The repo's systematic factoring study is writeup/code/study/factor/STUDY.md.

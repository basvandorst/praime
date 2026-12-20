# INDEX: October 2026 project (copy of ~/prime-2026-10-28)

Night of 27–29 Oct 2026: prime-generating polynomial records ("n of n", Dress–Landreau 57/58), then scouting of primepuzzles.net. Checked against the repo on 20 Dec 2026 by grep of `writeup/*.md`, README.md, IDEAS.txt, FACTS.md, FINDINGS.txt, STUDY.md. "W" = `writeup/NNN.md` exists.

## Documents

| File | Contents | In the repo now |
|---|---|---|
| README.md | Project goal, file list, engine usage, four headline findings. | Findings 1–4 not in repo (see below). |
| PLAN.md | Model, the arithmetic-gain finding and its corrections, calibration, sup-norm bodies (lines 100–106 repeat at 108–118). | Not in repo. Leading-coefficient classes (1/4, 1/72) also derived in STUDY.md 1596. |
| REPORT.md | Night narrative: model, k-of-N, 1230/1135/1209/1217/1190/855, record-polynomial analysis, 60-primes goal, scout summaries 740–1286, P&C scout, passes 2–4, audit of 29 Oct. | Results → W 1230, 1135, 1209, 1217, 1190, 1204, 1136, 1139, 1145, 1099, 1097, 1080, 1064, 1073, 1267, 1269, 1028, 1001, 1035, 997, 980, 808, 830, 905, 908, 890, conj-70/71/76/80/112; 969 partly in IDEAS 146. Rest listed below. |
| STATUS.md | Auto status (28 Oct 07:15) of every engine run: c_d*, k*, lottery_d5, p1230*, rec_d3. | Run logs only. |
| RESULTS_TABLE.md | Submitted table: 39 beaten rows, 25 first answers. | All rows in README "Results October 2026" with W files. |
| RESULT_puzzle1230.md | 31-run (absolute value) and all-positive 30-run for 1230. | 30-run → W 1230. 31-run not in repo. |
| SUBMISSION.md | Post-audit draft to C. Rivera, all puzzles (367 lines). | Mostly W; leftovers below. |
| SUBMISSION.before_audit.md | Pre-audit draft; adds 855, 969, 933, 854, 872 (later withdrawn or narrowed). | Not in repo (see audit notes). |
| EXPLAINED.md | Plain-English mechanism per beaten record, grouped by trick. | Every item has a W file; the grouping is like IDEAS.txt. |
| TIPS.md | 10 puzzle tips + 10 LLM-work tips. | Nearly all in CLAUDE.md. Missing: cp1252 decoding (line 26). |
| CAMPAIGN_59.md | Plan to beat 58: costs, recommended psearch2 run, what will not work. | Not in repo. |
| ideas/other_formulas.md | Survey of other record targets (k-of-N, bivariate, Rowland 587, Fortunate, AP, Gaussian, F_q[t]). | Not in repo, except Fridman/Rowland theorem facts (FACTS 1210, 10606). |
| analysis/ | Number analysis of 11 record polynomials. | Shared structure partly in STUDY.md 1594; details below. |
| scout/ | 22 notes (hunt_* 1–559, range_* 560–1286, problems_conjectures.md) + ~270 scripts. | Beats/answers → W files; leftovers below. |
| runs/ | params/log/best/hits per engine run (small). | Data only. |

There is no psearch/ folder: the engine is psearch.c / psearch2.c at top level.

## Code

- psearch.c: engine v1, Q in Z[x], P = Q/m, Fincke–Pohst + CRT + 64-bit residue masks (superseded).
- psearch2.c: engine v2/v3, binomial basis, cosets mod 2,3,5,7, exact Cholesky, CRT on b_0, modes run/count, --scale/--shift class mode, --positive, --check.
- analysis/analyse.py: factorisation, Galois group, discriminant, residues, chance tests vs size-matched baseline for the record polynomials.
- analysis/analyse3.py: digit/reversal/twin/primitive-root statistics of record values against an unbiased baseline.
- analysis/bh.py: zero-free bound z, Bateman–Horn constant, residue rows, run-end primes per record.
- model.py / model_full.py / model_calib.py: hit-rate model (lattice count × admissibility × size factor), full-lattice version, calibration predictions.
- gain.py: exact gain of the integer-valued lattice over Z[x] (Kempner basis); zf.c: zero-free vector count in F_p subspaces.
- sizemc.c: Monte Carlo size factor E[∏ q(|P(x)|)]; qtable.py: sieved q(v); chol.py: exact Gram Cholesky.
- bin2poly.py: b-vector → Q(x)/m and check; verify1230.py: 1230 checker; p855.py: x^n + (L−1) covering search.
- *.sh: night queues, 1230 sweeps, status, disk guard. scout/hNNNN*, vNNNN*: hunt/verify scripts for puzzle NNNN; vC_NNN: conjecture NNN.

## Not yet in the repo

### Polynomial records: model, cost, engine (nothing in repo)
- Gain of the full integer-valued lattice over Z[x], expected hits per volume: d=4: 4, 5: 16, 6: ~3000, 7: ~2e5, 8: ~1e8 (PLAN.md 70–73; gain_n59.txt). Explains the denominators 4 and 72 of the 57/58 records; DL already used it up to d=6 (PLAN.md 82–85).
- Cost law: hits per candidate that passed the free mod-2,3,5,7 cosets = ∏_{11≤p≤61} D_d(p) × size(B) ≈ 2.4e-6 × size(B), independent of degree (PLAN.md 85–87).
- Calibration at N=30, RMS 1e4: hits/fully-admissible 0.071, 0.050, 0.048, 0.049 for d=3..6 (calib_results.txt) vs MC size 0.108, 0.094, 0.086 (sizemc.txt 1–3): model optimistic, within 2× (PLAN.md 96–99).
- Size factor at N=59, d=5: 3.7e-13 at RMS 1e6, 1.5e-15 at 3e6 (sizemc.txt 4–5). Top 1e-4 of the body holds 17% of expected hits (sizemc.txt 17; REPORT.md 22).
- Sup-norm bodies are 1e3–1e5× richer per candidate than RMS bodies: d=5 S=3e5: 4.8e6 candidates, E≈0.04; d=6 S=1e6: 3.9e10, E≈0.05; d=7 S=1e6: 5e9, E≈0.005 (CAMPAIGN_59.md 9–12).
- Engine cost ~5 ms per fully sieved candidate (≈1.5e5 CRT rejections at ~40 ns), ~0.5 ms after two optimisations; E≈1 for 59-of-59 needs ~1e12 candidates ≈ 16 core-years (CAMPAIGN_59.md 13–16; README.md 36–38). Recommended run d=7, Bsup=1e6 (CAMPAIGN_59.md 18–22).
- Will not work: class-number/cyclic-Galois families (too thin by ≥1e10); pure sup bodies without exact per-level intervals (CAMPAIGN_59.md 24–28).
- Leading binomial coefficient forced: b_5 ≡ 0 mod 30, b_6 ≡ 0 mod 10, so quintics on 200 points need RMS ≳ 1e8 (REPORT.md 52–56).
- k-of-N: literature cites 628/1000 (Boston–Greenwood 9x²+3x−16229) but Trevorrow's x²+1151x−1023163 gives 698 on x=−1..998 (REPORT.md 33–34; ideas/other_formulas.md 8). Exhaustive: max 90/100 for |values| ≤ 5e5, max 698/1000 for ≤ 2e6 under the stated sieve (REPORT.md 45–49, 71). Fully sieved quintics on 1000 points score 296–339 (mean 317, σ≈15) vs the published 429: an extreme-value by-product, not a soft target (REPORT.md 68–70).
- Euler's form x²+xy+41y²: its 126 smallest distinct primitive values 41 … 1669 are all prime (exactly the 125 primes p < 1681 with (−163/p)=1, plus 163); rows y=1..6 give 40, 20, 24, 16, 21, 5 (REPORT.md 170–177). Any interleaving of rows is prime only for t=0..39 (REPORT.md 178–179).
- Borghi (Zenodo 2026) quartic n⁴−106n³+3959n²−60950n+341227 is symmetric about 26.5: 54 values, 26 distinct primes (REPORT.md 101–103). Gobbo 8n²−488n+7243: 61 consecutive, 31 distinct (ideas/other_formulas.md 41).

### Record polynomials, number analysis (analysis/; REPORT.md 112–144)
- In all 11 records: b_0 odd, b_j (j≥1) even; Galois group S_d for every record of degree ≥3 (lines 115–118).
- Ruby 36x²−810x+2753 = ((12x−135)²−7213)/4, norms from Q(√7213), narrow class number 1 (lines 119–121). FACTS 10603 has only the non-residue fact.
- DL57 hits 7 of 16 nonzero residues mod 17; DL58 has 4 of 6 roots inside the window, largest value 39,300,979 (lines 122–124).
- Chance tests (reversals, palindromes, digit sums, twins, Sophie Germain, primitive root 2 or 10) within noise, |z| ≤ 3.4 over ~100 tests (lines 125–128).
- Zero-free bound z: Euler 37, Ruby 53, KT 43, DL49A 47, DL49B 53, DL57 73, DL58 61; Bateman–Horn C = 6.65 … 9.19 ≈ e^γ ln z × (1.03 … 1.37), predicts counts on 2000 surrounding values within a few % (lines 134–136).
- Runs end at the first root-bearing prime one step outside the window, 9 of 11 records (e.g. Euler 41 | P(−1), P(40); DL58 103 | P(16)) (lines 137–139).
- Residue rows: DL49A ≡ 1 mod 3; Ruby ≡ 8 mod 9, alternating 17/35 mod 36; KT is a pure cube map mod 31 and 37 (depressed linear coefficient 2726419 = 31·37·2377) (lines 140–143).

### Puzzle notes (no writeup and not in IDEAS, unless stated)
- 1230 (W, items missing): 31-run in |P|: −1280x²+35520x−185789, x=0..30, values ≡ 11 mod 40 (RESULT_puzzle1230.md 5–13). Odd-period 26-run 5560x²−181080x+1591351, values ≡ 31 mod 40 (SUBMISSION.md 291–295). Dictionary: even period ⇔ P ≡ 7,11,17,19,21,23,29,33 mod 40; odd period forced by 3,27,31,39; non-alternating digits by 11,13,17,19 mod 20 (REPORT.md 95–97). The 30-run quartic has 11 consecutive full-reptend primes, x=0..10 (REPORT.md 99–100).
- 1135 (W, missing): DL quartic has a 27-stretch x=6..32 (48/49 overall); quintic 51/57; sextic 55/58, longest stretch 24 (REPORT.md 106–110).
- 1209 (W, missing): DL quartic x=−16..11 gives 28 consecutive unlucky primes; stretches in other records: Ruby 26, DL58 18, KT 17 (REPORT.md 151–153). All quadratics |Q| ≤ 7e4 exhausted at N=36 (REPORT.md 337). Symmetric quartic: 58 n / 29 distinct (REPORT.md 340).
- 1217 (W, missing): DL quintic /4 at h: n=2..40932, 46 distinct; h²+h+41: n=2..23282, 39 distinct (scout/range_1161_1225.md 78–79).
- 855: x^360 + 21626561658972269 (L = ∏{p : p−1 | 360}, 13 primes) is composite for 1 ≤ x < 998·L, SPRP at x = 998·L (6961 digits), K ≈ 2.16e19 (REPORT.md 181–188). Audit: the page has larger PRP cases (x^1260, ≈2.30e31); beats only the proved 4.63e15 case (REPORT.md 343).
- 854: 28x²+9x+11, f(0)=11, composite x=1..101, sum 48 (REPORT.md 262–264). Audit: answers a broader question; 123 is minimal for the posed one (REPORT.md 346).
- 872 Q1: Pell construction 82x²+1 = 83y², x, y 76-digit primes (scout/range_0860_0919.md 85–90). Audit: page has 1002 digits (REPORT.md 344).
- 933: p³ ≡ p mod 10^L ⇔ 8 classes {±1, ±u} + {0, 5·10^(L−1)}; prime lengths per family to 1200 digits (scout/range_0920_0979.md 90–94). Audit: the 160-digit term is on the page (REPORT.md 345); the classification is not in the repo.
- 969: family (a,b)=(2,5), p=(7^k−2)/5, q=(7^k−5)/2: k=21 gives m = 31197348228454236739150927323898801, not in the page text (k=17 is) (scout/range_0920_0979.md 76–79). IDEAS 146 has only the r^k family.
- 931: S = 258 proved minimal (all 223 + 466 eight-pair sets with 4S ≤ 1028 fail) (scout/range_0920_0979.md 85–88; SUBMISSION.md 69–71).
- 1255: proof that {17, 107} is complete unless 10^(2^k)+1 is prime for some k ≥ 24 (scout/range_1226_1286.md 68–80; SUBMISSION.md 44–50).
- 1201: proof that 26 values / 51 successive n is optimal (mod 13 kills every class except c* = 15) (SUBMISSION.md 103–107; REPORT.md 282–286).
- 1091: for A ≤ 300 and starts < 2e6 the longest stairs: A=1: 39, A=6: 28, A=3: 21 (REPORT.md 287–288); 3n²+3n+23 is the class-number-2 analogue of Euler's 41 (scout/range_1040_1099.md 96–97).
- 967 Q1 (IDEAS 263 has "no solution 14..35"): n=13 has exactly five solutions, listed in SUBMISSION.md 109–112.
- 763: IDEAS 345 calls the asymmetry open. Explanation: with r=(p+q)/2, h=(q−p)/2, r=(h+1)m, m prime, (B) holds automatically by Fermat; 6269 of 6524 non-twin B hits below 2e6 are this family, A has no such family (scout/range_0740_0799.md 83–86).
- 790: both listed n=16 values are minimal (n ≡ 1 mod 3 forced; n=4, 7 give no prime; exhaustive below) (scout/range_0740_0799.md 78–81).
- 712: max n = 33 proved; Kamenetsky's variants 46/50 optimal (SUBMISSION.md 163–167). 725: 2^75·3^40·5^96 is the global minimum (SUBMISSION.md 173–176).
- 806: next terms are twelve 12-digit doublings (102564102564, …), then 1012658227848 (scout/range_0800_0859.md 88–89).
- 816: exact upper bounds for primes in (nk, n(k+1)) for n ≤ 128, non-monotone (scout/range_0800_0859.md 81–86).
- 879 Q2: mod-3 column: kmax = 2n+1 or ∞ when n ≡ 1 mod 3 (scout/range_0860_0919.md 95–96). 898: bottleneck assignment, polynomial; reproduces 59 and 199 (lines 92–93).
- 985: why p[5]=q[4] always (mod 3, 5, 7 forcing) (scout/range_0980_1039.md 103–104). 988: A308357 has a(8)=24, a(9)=25; 38 representations verified (lines 97–98).
- 972: primeval terms 99, 100 composite (scout/range_0920_0979.md 100–101). 964: A308357 a(10) > 26 (line 103). 805: finiteness not provable with explicit tools (scout/range_0800_0859.md 96).
- 1040: rule proved for N ≡ 2 mod 6; exact count ⌊(X−2)/6⌋ − π_{5 mod 6}(X−3), asymptotic X/6 − π(X)/2 (scout/range_1040_1099.md 82–84).
- 1072 k=4: reduced to 9^b−2, 9^b+2, 9^b+4 all prime; none for b ≤ 1500 (SUBMISSION.md 322–325, 337–340).
- 1096: strict reading has no solution for n ≤ 4.47e14 (SUBMISSION.md 326–328). 437: no covering system can work (329–330). 672: only 9, 729, 531441 below 7e9 / 4.2e13 / 1e16 (335–336).
- 1137: Fortunate numbers prime for n=1..499; Rebert's 135858383+n# verified 13 ≤ n ≤ 66 (scout/range_1100_1160.md 79–84).
- 1169: Rotondo n²−76n+1607 = (n−38)²+163 is optimal in its family (78 outputs/40 distinct); Rebert's f4 has a typo (−2538 → −2358) (scout/range_1161_1225.md 90–91).
- 1239 Q2: needs 10^n+1 non-squarefree; none to n = 2000 (scout/range_1226_1286.md 100–102).
- 333: 85 proved maximal by branch-and-bound; 4×4 gives 46 (SUBMISSION.md 342–344). 225: 657 is the max for A ≤ 4.6e7 (313–314).
- 72: no 25-digit 9/10 palprime, so the smallest 9/10 has ≥ 31 digits; new 19-digit 8/10 palprime 7808765306035678087 (SUBMISSION.md 345–348). IDEAS 183 has only the AP idea.
- 413: equivalent to a rational Büchi sequence; six new smallest length-5 classes 6806800 … 51677425800 (SUBMISSION.md 358–361).
- 353: grids for n=12, 13; n=9 impossible (14 "both" cells need ≥ 18 neighbours, 16 available) (SUBMISSION.md 244, 301–304).
- 307 (W, missing): Yates form 9·R86453·Q^28419·10^6317743999, 17.4G digits; Heuer palprime case 80.4M digits (scout/hunt_0260_0319.md 5, 11).
- 268: PrimeGrid AP27 beats the listed AP24; 304: (3·10^97658)² inside 10^390636+999·10^195317+1 (scout/hunt_0260_0319.md 6, 8). 334/335: M136279841 (scout/hunt_0320_0379.md 10). 433 Q2: CRT trio with all primes ≤ 199 (scout/hunt_0380_0439.md 8).
- 60: page errors (3240034841 second kind; 378903601 → 378903061); extra k=10 terms 2094734209, 30221836399 (scout/hunt_0001_0066.md). 17: Grantham's 4032-digit delicate prime (same file).
- 757: smaller covering might shrink the 102-digit c, not validated (scout/range_0740_0799.md 97–98). 680: covering route, not built (scout/range_0680_0739.md 10).

### Conjectures and problems
- Conjecture 81 / puzzle 934 (Lava): proof (tail k ≡ 1 mod ord_{10^d}(p), head by Weyl equidistribution) and the 21 missing minimal exponents, 233:138801 … 541:438501; 397^46301 checked exactly (SUBMISSION.md 83–90; REPORT.md 267–272; scout/range_0920_0979.md 96–98). README lists conj 81 as unsolved.
- Conjecture 2: the difference form is Chen's 1973 theorem for every even h (scout/problems_conjectures.md C2 row). FACTS 2021 has only the sum form.
- Problem 61: the Problem 20 page already lists K = 14, 15, 16 (Letsko) (scout/problems_conjectures.md 68).

### Negative bounds from the hunts (no repo counterpart)
- 128c: none for primes < 4e6; 133: no P^a−Q^b=K for the listed K (base < 3e7), no 4-AP of prime powers ≤ 1e12; 86: K=3..6 to 2e7 (scout/hunt_0067_0133.md 23, 34, 38).
- 240 Q3: p#±1 not a product of ≥2 consecutive primes for p ≤ 401 (scout/hunt_0200_0259.md 12). 303: n=33,36,41,42 no factor < 6e9; 305 R=12 stalled (scout/hunt_0260_0319.md 16–17).
- 393 Q1: none with primes < 2e5 (scout/hunt_0380_0439.md 15). 447: 3 zeros short (scout/hunt_0440_0499.md 18, 25); 453, 488 (≤ 25 primes), 479 (k=156, 157) (lines 21, 23–24).
- 517 Q2: no composite below 1e7; 500, 521 no hits (scout/hunt_0500_0559.md 13, 18–19).

### Method lessons
- Read pages decoded as Windows-1252 to the last line; this audit withdrew six claims (TIPS.md 26; REPORT.md 342–348).
- "Find the remainder" is in IDEAS.txt line 6 and FINDINGS.txt line 9, but not the full mod-40/mod-20 dictionary above.

# Referee report on KNOTS_23DEC.md section 9ee (24 Dec 2026)

Scripts and logs in this folder: `ref_fq.py/.log` (independent enumeration: Euler criterion per irreducible factor, no reciprocity, no reuse of repo code), `ref_closed.py/.log` (closed forms with own tau via Ramanujan's recursion and own a18 from Delta*E6; sympy series), `ref_usp.py/.log` (Weyl-grid check of the Lemma; ignore the Monte-Carlo lines, my sampler is not Haar), `ref_sizes.py/.log` (sizes of the modular terms; epsilon_d at n = 7 from pi77_exact.log).

## Findings, most severe first

1. **Wrong powers of q on every modular term (Theorems 3 and 5, loop 104, readout paragraph, RESULT_n7_exact.md).** The denominators have degree 8 (n = 5) and 12 (n = 7), so
   - Theorem 3: the tau term of f(5;q) is tau(q)/q^7 (1 + 1/q + ...), not tau(q)/q^6. Absolute size 2 q^{-3/2}, relative to 2/q: q^{-1/2}. (Series check: coefficient of tau is q^{-7} + q^{-8} + O(q^{-9}).)
   - Theorem 5: tau(q)/q^8 and 2 a18(q)/q^11, not q^9 and q^12. Absolute size q^{-5/2} for both, relative q^{-3/2}. RESULT_n7_exact.md says "both O(q^{-7/2})": should be O(q^{-5/2}).
   - Readout paragraph: "modular terms enter at relative order q^{-5/2} and never touch c_1, c_2, c_3": they enter at absolute order q^{-3/2} (n = 5) and q^{-5/2} (n = 7), i.e. between the c_1 and c_2 terms at n = 5 and between c_2 and c_3 at n = 7. They do not change the integer coefficients (they are not powers of q), but the sentence as written is false.
   - Loop 104: "tau(3)/3^6 = 0.35 against 1.04": the correct number is tau(3)/3^7 = 0.115; the exact modular part of f(5;3) is 0.161 against a smooth part of 1.158 (14 %, not "as large as"). The conclusion of the addendum (trend reading withdrawn) stands on Theorem 4, not on this number.
   - The registered prediction of Theorem 4 ("relative size O(q^{-1/2})") is consistent with the correct powers at n = 5.

2. **Loop-102 profile table: every d = 1 entry is wrong by the factor q/(q-1).** My enumeration gives, in kernel units, Pi(n,1) = Pi(n,2)/(q-1) · ... i.e. identical kernel units at d = 1 and d = 2: n = 3, q = 3: -3.857 (table: -5.79); n = 5, q = 3: -5.170 (table: -7.76); n = 3, q = 5: -3.205 (table: -4.01); n = 5, q = 5: -5.02 (table: -6.27). The table used #g_1 = q-1 instead of q (all q monic linear polynomials are squarefree). The n = 7 row starts at d = 3 and is unaffected. Consequence for the text: the floor of the orthogonality regime is exactly -q^n/(I_n - 1) -> -n at d <= 2 (for odd prime n, since S_g(n) = 0 there), not "about -n log q" (Setting paragraph) nor "toward -n log q" (loop 102). In the dictionary this is -log_q |f|, the analogue of -ln p in Z.

3. **Theorem 4, derivation text.** "A(n-1) dominates by a factor q over A(n-2) and over the top of W(n-3)" is not right as stated: A(d) contains q^i Pi(n, d-2i) down to q^{d/2} Pi(n,0) with Pi(n,0) = I_n^2 - I_n of size q^{2n}, so the A's are dominated by the square terms, which cancel between (q-1)W(n-3), A(n-2) and A(n-1). The clean derivation is the sum rule (Theorem 2'): f = 1 - q/(q-1) - sum_{d=1}^{n-1} q^d eps_d/(I_n-1) with the convention #g_1 = q, which is the readout formula. Suggest rewriting the derivation that way (the result 2/q is unaffected). Also "c_g(n) = O(q)" holds for prime n; for composite odd n (9, 15, ...) the prime-power term is O(q^{n/3}), still lower order than q^{n/2}, so Theorem 4 stays true but the sentence needs the qualifier.

4. **c_3 explanation (readout paragraph).** At n = 3 the extra 1 in c_3 = 5 (versus universal 4) comes from the normalisation I_3 - 1 = (q^3 - q - 3)/3, i.e. q^2/(I_3-1) = 3/q + 3/q^3 + ..., not from "the q^{-2} correction of the genus-(n-3)/2 family" (genus 0, no family). At n = 7 the claim eps_6 = -3/7 - 2/(7 q^2) + ... cannot be checked on the raw eps_6: q^2 (eps_6 + 3/7) = +0.04, +0.35, -0.12, +0.21, -0.95, +0.63 at q = 3..17 (modular terms of relative size q^{-1/2} dominate). It rests on the closed form of Pi(7,6); label it so.

5. **Theorem 2 check statement.** "Checked exactly on all 10 cases (q = 3, 5, 7; n = 3..7)" reads as 15 cases. The ten are the ones listed under Theorem 2' (q = 3: n = 3..7; q = 5: n = 3..5; q = 7: n = 3, 4).

6. **Theorem 3 hypothesis.** All three formulas also hold at q = 3: Pi(5,3) formula gives -576 = enumeration, Pi(5,4) = -1728, Pi(5,5) = 480. "For prime q >= 5" can be "q >= 3" (the Birch-moment input is only needed for q >= 5 as a derivation, the identity holds at 3).

## Confirmed (independent code)

- Sum rule (Theorem 2') per pair: 0 violations on 56 + 1560 + 12432 + 193160 + 2256 = 209464 ordered pairs (q = 3, 5, 7, 11 at n = 3; q = 3 at n = 5). Sum_{d <= n} Pi(n,d) = 0 in all five cases.
- Theorem 1: Pi(n, n+1) = q Pi(n, n) at (3,3,q=3), (3,3,q=5), (5,5,q=3); also Pi(5,4) = q Pi(5,3) and Pi(3,2) = q Pi(3,1)/... (d = 1, 2 equal in kernel units).
- S_g(n) = 0 for deg g <= 2 at n = 3 (q = 3, 5, 7, 11), n = 5 (q = 3), and also n = 9 (q = 3, composite n).
- Corollary n = 3: Pi(3,3) = I_3(q^2 + 1 - I_3) exact at q = 3, 5, 7, 11 (16, -560, -6944, -139920); kernel units 3/7, -35/78, -217/333 as stated; f(3;q) = (q+1)(2q^2-2q+3)/((q-1)(q^3-q-3)) = 2/q + 2/q^2 + 5/q^3 + 14/q^4 + ...
- Theorem 3: 14 primes q <= 47 from fq_n5_numpy.log, all three formulas and the f(5;q) rational form, 0 mismatches; smooth series 2/q + 2/q^2 + 4/q^3 + 4/q^4 + 6/q^5.
- Theorem 5: Pi(7,7) formula and f(7;q) rational form at q = 3, 5, 7, 11, 13, 17 with my own tau and a18 (a18(2) = -528, a18(3) = -4284 checked); smooth series 2/q + 2/q^2 + 6/q^3 + 4/q^4 + 4/q^5. Table values f(7;3) = 1.182, f(7;5) = 0.5006 recomputed from the integers.
- Lemma: Weyl integration on a grid, G = 1, 2, 3: E[(tr U^n)^2] = 2G exactly for every n >= 2G (and 1, 3, 2 / 1, 3, 3, 4, 4 below the threshold), so the lemma and the "n = 2G is the added step" are right. Rains 2003 (arXiv math/0008079), Corollary 1.6: independence of the eigenvalue pairs of U^p on Sp(2n) for p >= 2n+1; at p = 2n the decomposition leaves an O+(3) block, so independence fails there while the second moment is still 2G. The attribution in the note is correct.
- Katz-Sarnak leading values eps_d^0 = -(n-d+1)/n (d odd), -(n-d+2)/n (d even) and the universal series c_j^0 = j+1 (j odd), j (j even) re-derived from the readout formula; eps_4 at n = 5 has smooth part -3/5 + O(q^{-4}) (series), consistent.
- Loop 100: Pi(9,9) = -39984 gives -357/28379 (recomputed from I_9 = 2184, #g = 13122).

## Not checked

Fits of loop 107 (1.75/q + 6.8/q^2 ...), the hyperelliptic Pi(7,5), Pi(7,6) closed forms (used as given in pi77_exact.log), the Z-side addenda (M = 84644 map), the n = 11 C run.

## Note for the parent

A patch script applying findings 1, 2, 4, 5 (text replacements with uniqueness asserts) plus a closing referee addendum is in `apply_fixes.py` in this folder; it was run once and reverted so that the parent applies it (no repo edits by the referee). Finding 3 (Theorem 4 derivation via the sum rule, c_g(n) qualifier) and finding 6 (q >= 3 in Theorem 3) are left to the parent's wording.

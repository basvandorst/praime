# Referee of THEOREM_N_26DEC.md (the assembly of Theorem R)

Fork h186, loops 1139–1142, 26 Dec 2026. Read whole; sources checked: h171, h177, h179, h180, h181, h168, h170, LOCATOR_THEOREMS_25DEC.md (Theorem D, Corollary G), GAP sections 204–205, 213–219, 221. Own script: `ref_kranges.py` (+ `.json`), passage sums by $k$-range at $Y = 10^{10}$.

## 1. Identity chain and the three error pieces

**Signs: hold.** $L_x = (1 - a_x) + \psi(Y/x) - \psi(Y/x - a_x)$ (h171; the manuscript's two-case check in Section 1 is right). Hence $\sum L - \sum\rho = S + \sum\psi(Y/x) - C_{\rm tilt}$ with $C_{\rm tilt} = \sum_x\psi(Y/x - a_x) = C_{\rm res} + C_{\rm nar}$, and Theorem R's $-C_{\rm nar} + E$, $E = S + \sum\psi(Y/x) - C_{\rm res}$, is consistent with (1.1) and Section 6.1.

**Marginal part: holds as stated.** Section 2 says explicitly that the plain $\sum_x\psi(Y/x)$ over a dyadic block is the object of Huxley's theorem and that h168's weighted slice form is not needed. Label "proved modulo Huxley (general-class form)" matches h170 (confidence $0.9$; $23/73$ certain). Fine.

**Resolved part: the bound is derived, not proved, and the manuscript says so — but the statement of Theorem R in Section 0 is self-contradictory.** Line 18 puts "$+\ \#\{\text{passages}\}\cdot O(1)$" into $|E|$ and line 20 adds "$+ O(Y^{1/3})\cdot(\text{the }O(1)\text{ per passage})$": with that term Theorem R says nothing ($E$ is allowed to be of the order of $\mu$). Remark 4.3 and Section 6.1 resolve it correctly: $C_{\rm nar}$ is the *exact* narrow sum, so no per-passage remainder enters $E$ from the narrow side, and the resolved side's remainder is $\ll k_1^3S = o(Y^{1/3})$. Section 0 must be brought in line (fix F1).

Constant: Proposition 3.3 uses $|F| \le 0.59$, giving $0.36$; with $\max|F| = 0.416$ (h179, and line 81 of the manuscript) the constant is $0.26$, which is what section 221 put into the log. Both are valid bounds; the manuscript and the log should agree (fix F5). Arithmetic of the exponent: $Y^{5/12}X^{-1/4} = Y^{5/12 - 1/12 - \eta/4} = Y^{1/3 - \eta/4}$: holds. The remainder $\sum_{k \le k_1}\varphi(k)\,k\,S \ll k_1^3S = 0.085\gamma^{-1/2}\cdot0.75Y/X^2 = 0.06\,Y^{1/2}X^{-1/2} = 0.06\,Y^{1/3 - \eta/2}$: below the main term: holds.

**Local-law error on a whole passage: overstated.** Proposition 3.2 says the error $O(\gamma t^3/x + k\gamma t^2/x)$ "is $o(1)$ on the whole passage for $x \ge Y^{1/3}$". At the outer end $t = T_k = 0.44\gamma^{-2/3}/k$ the cubic term is $0.085\,\gamma^{-1}/(k^3x) = 0.085\,x^2/(Yk^3)$, which at the top of the band and $k = 1$ is $0.085$: bounded, not $o(1)$ (h179 item 2 says exactly this: "cubic term reaches $0.085x^2/Y$ at the outer ends"). It is $o(1)$ only for $x = o(\sqrt Y)$. The closed form is not affected in order (the Fresnel tails carry little weight), but the sentence is wrong as written (fix F2).

**Theorem S: as labelled** (proved modulo Lemma E, unrefereed; h182 is refereeing it). One wording error survives from h181: line 157 says "worst $Y^{-2/9}$ at $\eta = 1/9$"; the saving $Y^{-\min(2\eta, 1/3 - \eta)}$ is best ($2/9$) at $\eta = 1/9$ and worst ($1/6$) at the top. Section 221 fixed the log, not the manuscript (fix F3).

**Exponent.** $\delta(\eta) = \min(0.0184, \eta/4, 2\eta, 1/3 - \eta)$: holds, but $2\eta \ge \eta/4$ always and $1/3 - \eta \ge 1/6 > 0.0184$ on the band, so $\delta(\eta) = \min(0.0184, \eta/4)$: Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below. Harmless; worth one clause (fix F6).

## 2. Theorem N's statement and the corollary's logic

Theorem N is stated for the exact $C_{\rm nar}$ (Definition 4.1), with the Fourier form as description (Remark 4.3 honest about $\eta > 1/12$): holds. The corollary needs $C_{\rm nar} = o(Y^{1/3})$ *uniformly* over the $O(\ln Y)$ blocks of the band with $\eta \ge \eta_0$, Theorem K for $\eta < 1/27$ covering the bottom; the text says "on every block" and should say "uniformly in the block" (fix F4, one word).

**The $k \le K_0^{3/4}$ claim of Section 4.4 is wrong, and so is Section 6.3's "$k \in [Y^{1/8}, Y^{1/6}]$".** Line 149: "The part $k \le K_0^{3/4} = Y^{1/8}$ of the narrow sum is negligible trivially: $\sum\varphi(k)\cdot O(\log) \ll Y^{1/4}\log Y$." A narrow passage with $k$ just above $k_1$ has $|I| \approx 0.88\gamma^{-2/3}/k \gg k$ points; along the rotation $j/k$ every full period of $k$ points contributes $\approx\psi(kc)$ with $c$ nearly constant on the passage ($kq \le K_0^{3/4}\cdot3.5\gamma^{1/3} \to 0$), so the passage sum is $\approx(|I|/k)\,\psi(kc_0)$, of size up to $|I|/k \approx 0.88\,Y^{1/3}/k^2$ at the top of the band, not $O(\log)$. Summed over $k_1 < k \le K_0^{3/4}$ with $\varphi(k)$ passages per sweep: $\asymp0.5\,Y^{1/3}\ln(K_0^{3/4}/k_1)$, of the order of $\mu_{\rm block}$ times a logarithm. (This is the same slip the main session made in section 217 and section 221 corrected; the manuscript copied the uncorrected form.) **Own measurement** (`ref_kranges.py`, $Y = 10^{10}$, first $60\,000$ points of the blocks $X = Y^{0.5}$ and $Y^{0.48}$, exact passage sums from the definitions; $k_1 = 3.7, 2.9$; $K_0^{3/4} = 26.6, 18.8$):

| range | passages | $\sum\lvert B\rvert$ | net | rms | max $\lvert B\rvert$ |
|---|---|---|---|---|---|
| resolved $k \le k_1$, $X = 10^5$ | see json | $\approx 150$ | $\approx -74$ | | |
| mid $k_1 < k \le K_0^{3/4}$, $X = 10^5$ | $\approx 180$ | $156$ | $-21.7$ | $1.84$ | $7.8$ |
| top $k > K_0^{3/4}$, $X = 10^5$ | $525$ | $301$ | $-2.5$ | $0.80$ | $4.6$ |
| resolved, $X = 63\,096$ | $4$ | $171$ | $-82.5$ | $65$ | $125$ |
| mid, $X = 63\,096$ | $184$ | $205$ | $-51.3$ | $1.67$ | $7.7$ |
| top, $X = 63\,096$ | $732$ | $437$ | $-3.9$ | $0.85$ | $4.6$ |

The mid range carries a third of the narrow $\sum|B|$ and a *larger* net sum than the top range at both blocks. Theorem N is a statement about all $k \in (k_1, K_0]$ (fix F4a, F4b, F4c).

## 3. The corollary chain to the every-prime cost law: overstated

Corollary G (LOCATOR_THEOREMS_25DEC.md, Section 6) is "for almost all primes" with *three* separate almost-all steps: (a) Theorem P at scale $p/s^2$ with a union bound over the rows $s \le \ln Y$; (b) for rows $s > \ln Y$, a row-tail bound $\ll HY^{1/3}(\ln Y)^{-2/3}$ on average with *Markov over the primes* (exceptional $o(H/\ln Y)$), plus "gaps $g_p \le (\ln Y)^2$ for all but $o(H/\ln Y)$ primes keep every run inside one block"; (c) the step form through Theorem B3 (h84/h88). Theorem N (with Theorem K) replaces (a) by an every-$Y$ statement: every hull $V(\lfloor(p + a)/s^2\rfloor)$ with $s \le \ln Y$ has the exact constant for every prime. It does not by itself remove (b) or (c): the manuscript's "with the locator theory ... this is the every-prime cost law of the locator with its exact constant" claims more than the chain gives. Whether (b) becomes deterministic given exactness at every $Y$ (the row tail is then a deterministic sum of exact hull counts, and the gap condition is only about which block a run lies in) is plausible but is not written anywhere; (c) is a separate statement. Fix F7 rewrites the corollary's second sentence. Theorem D is the exponent-level every-prime bound and is not an input of the exact-constant statement; citing it as "with Theorem D" is loose but not wrong.

## 4. Section 4.4 and the Voronoi analogy

Apart from the $k \le K_0^{3/4}$ paragraph (above), the negative arguments hold: $g^{(d)}k^d \asymp m\sqrt Y$ (holds: $g = m\sqrt Y\,\phi(N/k)$ with $\phi$ fixed), second-derivative test $\approx Y^{1/4}$ (holds: $k\sqrt{g''} = Y^{1/6}\cdot Y^{1/12}$), B-process dual length $|g''|k \approx mY^{1/3}/4$ (holds), exponent pairs trivial when $g' >$ length (holds). The Taylor-route sentence (equidistribution of $\beta(k) = C/k^2$ provable by the second-derivative test in $k$) is right and correctly marked as not helping. The Voronoi analogy is stated as analogy, not as theorem: no overstatement. "Kloosterman-type methods do not apply" is a recall-level claim; labelled as such by context (Section 7). One more remark is due: the mid-$k$ passages reduce, per passage, to $\approx(|I|/k)\psi(kc_0)$, so there the random-regime phases are $kc_0 = \{2\sqrt{Yk(nk + j)}\}$ with weights $\asymp Y^{1/3}/k^2$: the same object with smoother weights (add to 4.4 if wanted; not required).

## 5. Status table and open items against the log

- Row "Resolved part $\le 0.36\,Y^{5/12}X^{-1/4}$": valid with $|F| \le 0.59$; the log (221) says $0.26$ with $\max|F| = 0.416$. Align (F5).
- Theorem S saving: table row 6.1 right ($Y^{-\min(2\eta, 1/3 - \eta)}$); Section 5 text wrong (F3).
- Narrow count wording ($0.30$ asymptotic, $0.31$–$0.45$ measured): consistent with 221.
- Open item 1 (referee Theorem S): in progress (h182). Open item 4 and 6.3: must say $k \in (k_1, K_0]$ (F4).
- Status row "Narrow sum exact Fourier form ... $E_q = O(|I|\gamma^{1/6}) + O(1)$": consistent with Remark 4.3.
- The row "Coherent part ... not an input of Theorem R" is right and useful.

## 6. Style

Balanced `$` on every line (script); no control bytes; `\lvert` in tables; no emphasis touching `$`; all ten `../gap` links resolve (checked by the main session, re-checked here). One non-ASCII letter ("Alcántara", a name) is fine. GitHub LaTeX: `\tag{1.1}` inside `$$...$$` renders on GitHub; `\underbrace` renders. No issue found.

## 7. Verdict and fixes

Theorem R's assembly is right in Section 6.1 and wrong as printed in Section 0 (the per-passage $O(1)$ in $E$); the three error pieces carry the right labels; one proposition overstates an error term; the "$k \le K_0^{3/4}$ negligible" claim is false and shifts the range of Theorem N to all $k > k_1$; the corollary overstates what Theorem N gives for the locator. Labels after this referee: Theorem R *proved modulo Huxley and Lemma E, with $C_{\rm nar}$ the exact narrow sum and $C_{\rm res}$ bounded via the derived closed form* (so "derived" for the $C_{\rm res}$ piece, as the table says); Theorem N open on $k \in (k_1, K_0]$.

All old texts below occur exactly once in `THEOREM_N_26DEC.md` (checked with `grep -c`).

**F1** (Section 0, Theorem R statement).
Old:
```
$$|E| \;\ll\; Y^{131/416 + \varepsilon} \;+\; 0.36\,Y^{5/12}X^{-1/4} \;+\; 1.0\Bigl(\tfrac34\tfrac Y{X^2} + 6\Bigr) + 1.6\,K_0 + 3\,T_0 \;+\; \#\{\text{passages}\}\cdot O(1),$$
that is, on $X = Y^{1/3 + \eta}$,
$$|E| \ll Y^{1/3 - \min(0.0184,\ \eta/4,\ 2\eta,\ 1/3 - \eta) + \varepsilon} + O(Y^{1/3})\cdot(\text{the } O(1)\text{ per passage, see Remark 4.3}).$$
```
New:
```
$$|E| \;\ll\; Y^{131/416 + \varepsilon} \;+\; 0.26\,Y^{5/12}X^{-1/4} \;+\; 1.0\Bigl(\tfrac34\tfrac Y{X^2} + 6\Bigr) + 1.6\,K_0 + 3\,T_0 \;+\; 0.06\,Y^{1/2}X^{-1/2},$$
the last term being the Riemann-sum remainder of the resolved passages ($k_1^3S$, Remark 4.3); $C_{\rm nar}$ is the exact sum of the exact narrow passage sums, so no per-passage remainder enters $E$ from the narrow side. On $X = Y^{1/3 + \eta}$,
$$|E| \ll Y^{1/3 - \min(0.0184,\ \eta/4) + \varepsilon}$$
(the terms $2\eta$ and $1/3 - \eta$ of Theorem S never bind on the band).
```

**F2** (Proposition 3.2).
Old:
```
up to an error $O(\gamma t^3/x + k\gamma t^2/x)$, which is $o(1)$ on the whole passage for $x \ge Y^{1/3}$ (on the Fresnel zone $|t| \le 3\gamma_\ast^{-1/2}$ it is $O(\sqrt{x/Y}) + O(k/x)$).
```
New:
```
up to an error $O(\gamma t^3/x + k\gamma t^2/x)$, which on the Fresnel zone $|t| \le 3\gamma_\ast^{-1/2}$ is $O(\sqrt{x/Y}) + O(k/x)$ and at the outer end of a passage ($|t| = T_k$) reaches $0.085\,x^2/(Yk^3)$ (h179): $o(1)$ for $x = o(\sqrt Y)$, bounded by $0.085$ at the top of the band.
```

**F3** (Section 5).
Old:
```
with saving $Y^{-\min(2\eta, 1/3 - \eta)}$ (worst $Y^{-2/9}$ at $\eta = 1/9$).
```
New:
```
with saving $Y^{-\min(2\eta, 1/3 - \eta)}$ (best $Y^{-2/9}$ at $\eta = 1/9$, worst $Y^{-1/6}$ at the top of the band).
```

**F4a** (Section 4.4, last paragraph before the analogy).
Old:
```
The part $k \le K_0^{3/4} = Y^{1/8}$ of the narrow sum is negligible trivially: $\sum_{k \le Y^{1/8}}\varphi(k)\cdot O(\log) \ll Y^{1/4}\log Y$. So Theorem N is a statement about $k \in [Y^{1/8}, Y^{1/6}]$ alone, where the phases are in the random regime for every $k$.
```
New:
```
No part of the narrow range is negligible trivially. A passage with $k$ just above $k_1$ has $|I| \approx 0.88\gamma^{-2/3}/k \gg k$ points; each full period of the rotation $j/k$ contributes $\approx\psi(kc_0)$ (the correction $kq \le 3.5k\gamma^{1/3}$ is small for $k \le K_0^{3/4}$), so the passage sum is $\approx(|I|/k)\psi(kc_0)$, up to $0.88\,Y^{1/3}/k^2$ at the top of the band, and the range $k_1 < k \le K_0^{3/4}$ contributes $\asymp0.5\,Y^{1/3}\ln(K_0^{3/4}/k_1)$ to the trivial bound. Measured at $Y = 10^{10}$ (h186): the ranges $k_1 < k \le K_0^{3/4}$ and $k > K_0^{3/4}$ carry $\sum|B| = 156$ and $301$ ($X = 10^5$), $205$ and $437$ ($X = Y^{0.48}$), with net sums $-21.7$, $-2.5$ and $-51.3$, $-3.9$. So Theorem N is a statement about all $k \in (k_1, K_0]$; for $k \le K_0^{3/4}$ the phases are $kc_0 = \{2\sqrt{Yk(nk + j)}\}$ with the smooth weights $\asymp Y^{1/3}/k^2$, in the random regime as well ($g^{(d)}k^d \asymp k\sqrt Y$).
```

**F4b** (Section 6.3).
Old:
```
weighted by additive characters modulo $k \in [Y^{1/8}, Y^{1/6}]$.
```
New:
```
weighted by additive characters modulo $k \in (k_1, K_0] = (0.44\gamma^{-1/6}, 1.14\gamma^{-1/3}]$, i.e. $k$ between $Y^{1/12}$ and $Y^{1/6}$ at the top of the band.
```

**F4c** (Corollary, uniformity).
Old:
```
Theorem N on every block of the band implies
```
New:
```
Theorem N uniformly over the blocks of the band (with Theorem K below $\eta = 1/27$) implies
```

**F5** (Proposition 3.3 and the two tables; three edits).
Old:
```
**Proposition 3.3 (the resolved part is small).** With $|F| \le 0.59$,
```
New:
```
**Proposition 3.3 (the resolved part is small).** With $|F| \le 0.416$ (h179; the bound $0.59$ used in h177 gives the constant $0.36$ below in place of $0.26$),
```
Old:
```
$$\Bigl|\sum_{k \le k_1}\sum_{n, j}B_{k,n,j}\Bigr| \le \tfrac34\cdot0.59\cdot\frac6{\pi^2}\cdot2k_1^{1/2}\cdot\frac Y{X^2}\,\gamma^{-1/2} + O(\#) = 0.36\,Y^{5/12}X^{-1/4} + O(\#) = 0.36\,Y^{1/3 - \eta/4} + O(\#)$$
```
New:
```
$$\Bigl|\sum_{k \le k_1}\sum_{n, j}B_{k,n,j}\Bigr| \le \tfrac34\cdot0.416\cdot\frac6{\pi^2}\cdot2k_1^{1/2}\cdot\frac Y{X^2}\,\gamma^{-1/2} + O(\#) = 0.26\,Y^{5/12}X^{-1/4} + O(\#) = 0.26\,Y^{1/3 - \eta/4} + O(\#)$$
```
Old:
```
| resolved passages $C_{\rm res}$ | $0.36\,Y^{5/12}X^{-1/4}$ | $Y^{-\eta/4}$ | derived; refereed h179 |
```
New:
```
| resolved passages $C_{\rm res}$ | $0.26\,Y^{5/12}X^{-1/4}$ (plus $0.06\,Y^{1/2}X^{-1/2}$ remainder) | $Y^{-\eta/4}$ | derived; refereed h179 |
```
and in the status table:
Old:
```
| Resolved part $\le 0.36\,Y^{5/12}X^{-1/4}$ | derived; arithmetic refereed h179 |
```
New:
```
| Resolved part $\le 0.26\,Y^{5/12}X^{-1/4}$ ($0.36$ with the cruder $\lvert F\rvert \le 0.59$) | derived; arithmetic refereed h179 |
```

**F6** (Section 6.1, after the table).
Old:
```
So Theorem R holds with $|E| \ll Y^{1/3 - \delta(\eta) + \varepsilon}$, $\delta(\eta) = \min(0.0184, \eta/4, 2\eta, 1/3 - \eta)$,
```
New:
```
So Theorem R holds with $|E| \ll Y^{1/3 - \delta(\eta) + \varepsilon}$, $\delta(\eta) = \min(0.0184, \eta/4, 2\eta, 1/3 - \eta) = \min(0.0184, \eta/4)$ (Huxley's saving binds for $\eta \ge 0.074$, the resolved bound below),
```

**F7** (Corollary, second sentence).
Old:
```
hence at every prime; with the locator theory of `LOCATOR_THEOREMS_25DEC.md` (Theorem D and Corollary G) this is the every-prime cost law of the locator with its exact constant, the statement called 48 in `PLAN_GAP_25DEC.md`.
```
New:
```
hence at every prime. In the locator theory of `LOCATOR_THEOREMS_25DEC.md` this removes the first of the three almost-all steps of Corollary G (Theorem P at scale $p/s^2$ with a union bound over the rows $s \le \ln Y$): every hull of those rows then has the exact constant for every prime. The other two steps, the row tail $s > \ln Y$ bounded on average with Markov over the primes together with the gap condition $g_p \le (\ln Y)^2$, and the step form through Theorem B3, are separate statements; whether they become deterministic once every hull count is exact has not been written. So Theorem N gives the exact vertex-law constant at every prime, the statement called 48 in `PLAN_GAP_25DEC.md`, and the every-prime cost law of the locator with its constant modulo those two steps.
```

Not in scope, noted: the manuscript's Section 7 attributes to Balog–Deshouillers "the integer hull of the disc on average over the radius"; the log's section 38 gate says the same, fine. h182's verdict on Lemma E will change the Theorem S row; the manuscript already carries the trivial fallback ($\asymp K_0^2$) in Section 5.

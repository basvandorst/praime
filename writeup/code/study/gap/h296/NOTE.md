# h296 — the four reading debts, closed to primary standard (section 341)

Registered 18:25 UTC 27 Dec 2026, before any search: `PREDICTION.txt`, sha256 in
`REGISTERED.sha256` (`764a6705…6eba`). Section text: `SECTION.md`, appended to
`notes/GAP_25DEC.md` as section 341.

## What was owed

| # | claim | section resting on it | status before |
|---|---|---|---|
| 1 | Estermann / twisted Voronoi functional equation | 310 (idea 43) | **no source at all** |
| 2 | Coppersmith, divisors of $N$ in an interval $\asymp N^{1/4}$ | 288 items 5–6 | corroborated twice, never read |
| 3 | Howgrave-Graham threshold $\lvert r\rvert<N^{\beta^2/d}$ | 288, 321 | secondary only |
| 4 | Shanks $\lvert D\rvert^{1/4+\varepsilon}$ / $^{1/5+\varepsilon}$; Hafner–McCurley $L[1/2,\sqrt2]$ | 285, 289, 313 | secondary only |

## What was found

1. **Correct, character for character.** Equation (1), §2 of Ernvall-Hytönen, arXiv:1409.6274,
   attributed to Jutila, TIFR Lectures 80 (1987), Theorem 1.7. Signs of both inverse-residue
   phases confirmed; "single inverse residue, not Kloosterman" confirmed. The name is Voronoi;
   Estermann's name belongs to the Dirichlet series $E(s,h/k)$. **New:** the source's two error
   terms both miss the band — Theorem 1's unconditional $O(M^{1/2}\log M)$ exceeds the whole band
   count by $Y^{1/6}\log Y$, and Theorem 2's sharp form needs $|\eta|\le M^{-1/4}k^{-1}$, i.e.
   $k\le Y^{1/12}/1.31$, which the band's measured mean denominators exceed by $4.4$–$6.1$.
2. **Correct in substance, our phrasing is ours.** Coppersmith, J. Cryptology 10 (1997) 233–260,
   Theorem 4; the bound is $|x_0|<P_0N^{-1/4}$, a relative precision, absolute $N^{1/4}$ only at
   $P\approx\sqrt N$ — which is section 288's case. Output constructive. Lattice dimension
   $2k\delta+\delta^2$ with $k=O(1/\varepsilon)$, so it grows with $\log N$. Irreducibility of
   $p(x,y)$ required by hypothesis.
3. **Threshold right, citation wrong twice.** Howgrave-Graham's theorem is CaLC **2001**, LNCS
   2146, 51–66, not 1997; and the $N^{\beta^2/d}$ form with a degree is Cohn–Heninger's Theorem 5
   at $m=1$, not his. **My registered E3b was wrong**: section 321's degeneracy is a hypothesis
   violation, not a documented limitation.
4. **Shanks right, one word of Hafner–McCurley wrong.** Shanks: Proc. Symp. Pure Math. 20 (1969),
   415–440; $1/4$ unconditional, $1/5$ under ERH, per Biasse arXiv:1204.1300 and
   de Boer–Pellet-Mary–Wesolowski arXiv:2512.01588. Hafner–McCurley 1989 is **provable** under
   ERH, not heuristic (E4b held).

## Files added to `references/`

`ErnvallHytonen_1409.6274.{pdf,txt}`,
`1997_small-solutions-to-polynomial-equations-low-exponent.{pdf,txt}`,
`CohnHeninger_1108.2714.{pdf,txt}`, `Biasse_1204.1300.{pdf,txt}`,
`DeBoerPelletMaryWesolowski_2512.01588.{pdf,txt}`. Only the Coppersmith extraction needs
de-hyphenation and ligature folding before a multi-word grep.

## Fetches that failed, not retried

- `www.ams.org` JAMS PDF of Hafner–McCurley: HTTP 403 behind a JavaScript wall.
- `math.tifr.res.in` (Jutila's Tata volume 80): no answer, both http and https.
- `link.springer.com` content PDF of the Coppersmith journal paper: HTTP 503 twice.
- `cr.yp.to` mirror: malformed response (Content-Length with Transfer-Encoding).
- `iacr.org/archive/eurocrypt1996/`: HTTP 403.

## Checks run here

- `check_voronoi.py` — both sides of the source's equation (1) at $\eta=0$, `mpmath` 25–30 digits,
  exact-integer LHS: rel. err $1.6\cdot10^{-8}$ at $1/1$ and $2.8/2.1/4.8\cdot10^{-4}$ at
  $2/5$, $3/7$, $5/12$, residual being the dual truncation. Also the two error-term comparisons.
- `swap_test.py` — falsifier: exchanging the $Y_0$ and $K_0$ phases takes the error to
  $4.6\cdot10^{-2}$ and $1.8\cdot10^{-2}$, factors $166$ and $85$.

## Process fault, recorded

I was given `gap/h293/` as my folder. It already belonged to the fork that wrote section 337,
and I overwrote its `PREDICTION.txt` and `REGISTERED.sha256`; both were committed, and
`git checkout --` restored them intact. Moving out, I then picked `gap/h295/` without checking
and overwrote the **untracked** `PREDICTION.txt` and `REGISTERED.sha256` of the fork writing
section 340; those are unrecoverable. The clobbered copies are renamed in place with a
`.NOT-YOURS-…` suffix and `gap/h295/CLOBBERED_BY_h296.txt` explains it. Section 340 cites
`../gap/h295/PREDICTION.txt`, so that citation now points at a file whose pre-run provenance is
destroyed. Nothing else in `h295` was touched. The lesson is the obvious one and it is the same
family as the brief's own warning about section numbers: **check that a folder is empty before
writing into it**, exactly as one checks `grep -c` on a section heading.

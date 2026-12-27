# h259 — idea 36 (the duality trap and a third representation), 27 Dec 2026, 12:51–13:2x UTC

Directive: prove the duality trap; price Estermann / Voronoi / Motohashi as third sides; state the
algebraic structure a polylog third side must carry. Section 303 is the write-up.

## What I found

1. **The trap as idea 36 states it is false, and true after one restriction.** The arbitrary-
   coefficient class of section 302 contains $c_\rho = 0$, so "every zero-based expression is a
   prime sum in disguise" cannot hold there. For Paley–Wiener coefficients $\hat g(\gamma)$ it is
   Weil's explicit formula, exactly, and the two sides' lengths are tied by uncertainty:
   log-support $\sigma$ on the prime side forces height $T \gg 1/\sigma$, i.e. $Th \gg x$. At
   $h \asymp 1$ that is $T \gg x$ against section 5's measured $T \approx 1.5x$ — the same law.
   So part (a) of idea 36 adds nothing to Theorem S (section 302), which proves the same bound
   unconditionally and without the Paley–Wiener restriction. I report that rather than dressing it
   up as a new theorem.

2. **Theorem D, the ledger** (the real output). Order-$d$ duality (dual length = range of
   $f^{(d-1)}$) has contraction $c_d = |f^{(d)}| = d!Y/x^{d+1}$ and fixed point $x = (d!Y)^{1/(d+1)}$.
   The order-1 fixed point is $\sqrt Y$ (the band edge) and the order-2 one is $(2Y)^{1/3}$
   (section 270's pinning). Verified symbolically that the degree-$d$ ladder balance, $\ell_d = 1$,
   and the order-$(d+1)$ fixed point are the same point $Y^{1/(d+2)}$ for $d \le 5$, differing only
   by $(d+1)!^{1/(d+2)} \in [1.26, 2.56]$.

3. **Neutral vs degenerate.** Order 1 is exactly neutral at the band edge ($c_1 = 1$, 0 failures of
   1998) — section 287. Order 2 is *degenerate*: the per-cell Poisson dual length is $2\sqrt\gamma$
   (ratios 0.988/0.996/0.999, held-out 0.9993), below 1 at all 800 cells, so the dual carries less
   than one term. Two known failures, one picture.

4. **All three named candidates pass section 287's frequency/range criterion** and fail for other
   reasons: Estermann contracts the inner residue variable, which section 254 already evaluated in
   closed form; Voronoi's dual must run to $N \asymp x/h^2$ (derived here from the phase
   $4\pi\sqrt{nx}$, not recalled), the same uncertainty wall; Motohashi is an integrated identity
   and not pointwise. So the criterion is necessary, not sufficient — a refinement of section 287.

5. **Five required properties** P1–P5 for a polylog third side, each anchored to a proved section;
   the theta transformation satisfies all five, which is why idea 36 is right to point at it.

## Method

Pre-registered `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any run, with C5 held out;
`VERDICT_BEFORE_HELDOUT.txt` hashed before the $10^{13}$ run. All arithmetic exact — sympy symbolic
for Theorem D, python `Fraction` for the cell measurements (`cells.py` computes the first-order
model error with no floating point in the decision). Runs under `ulimit -v 1500000` and `timeout`.

## Failures and what they cost

- **C4's size law failed.** I registered the per-cell dual length as $2Y^{-1/3}$; measured ratios to
  it grow (6.75, 10.04, 14.69). The law is $2\sqrt\gamma \asymp 2Y^{-1/4}$, found after the data.
  The verdict uses only "below 1", which held at all 800 cells, so nothing downstream moves — but
  the registered law was wrong and is reported as wrong.
- **C7 was a registered prediction that the trap would need restricting**, and it did.

## Owed

- Estermann's and Motohashi's statements are recall at low confidence; only structural features are
  used, and the Voronoi cap is derived rather than recalled precisely because I did not trust the
  recalled truncation.
- The coincidence of section 293's $Y^{1/4}$ floor with the order-3 fixed point is unexplained;
  ND3 balances $M$ against $2\sqrt Y/M$, a different mechanism. The degree-2 ladder link
  (section 300) is the real one.
- Theorem D is proved for $f = Y/x$; the general statement for other phases is not attempted.

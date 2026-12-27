# h289 — does the parity primitive escape the class-number equivalence?

Registered in `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any run; verdict fixed in
`VERDICT_BEFORE_HELDOUT.txt` before H1–H3 were touched.

## Question as given, and the correction it needed

The brief asked whether **(H1) restricted to parity** escapes section 289's class-number
equivalence, since section 136's locator needs $\pi(x)$ mod 2 via $D(Y)$ mod 4 rather than the
exact piece value. Registered as **P0**: I expected section 289 to *already deny* its own premise,
and it does — its headline calls the barrier one that "cannot bind point 49", its item 2 measures
the hypothesis unsatisfiable inside a piece, and its item 3 says "class numbers are not what kills
the rung". So the question had to be re-aimed, which is what the rest of this note does.

## Files

| file | what it does |
|---|---|
| `core.py`, `core.json` | P1 architecture, P3 $h$ odd, P4 the parity law |
| `piece.py`, `piece.json` | P6 $q_{\rm zero}>\ell$, P7 route (b), P8 as registered |
| `wrap.py`, `wrap.json` | P8 repaired, wrap-class total over the band |
| `wrap2.py`, `wrap2.json` | the regime where the wrap formula is exact, brute cross-check |
| `heldout.py`, `heldout.json` | H1, H2, H3 |

## Results

**The separation (P3, P4, H1).** $h(-q)$ is odd for all 154 primes $q\equiv3\bmod4$ below 2000,
by my own reduced-form count — independent of any library and of the floor-sum algebra, and it
reproduces section 289's $h(-1091)=17$ and section 285's $h(-1999)=27$. Hence, reading
Proposition 7 mod 2 and using $\chi(a)h\equiv\pm h\equiv1$:

$$\sum_{t<q}\Big\lfloor \frac{at^2}{q}\Big\rfloor \;\equiv\; 1 + \frac{a(q-1)(2q-1)}{6} + \frac{q-1}{2} \pmod 2 .$$

**0 failures in 760** tests (64 primes, up to 12 values of $a$), and **0 failures in 448** held out
at $10^4<q<1.1\cdot10^4$ with both $\chi=\pm1$ present. Proposition 7 itself held exactly in the
same 760. So the full-period parity is **polylog** where the full-period *value* is class-number
equivalent: a genuine separation at the one instance carrying the arithmetic content.

The main session's caveat — that $h$ mod 2 in general needs the discriminant's *factorisation* —
does not bite here: Theorem CN's hypothesis already stipulates $q$ **prime**, so $t=1$ is given,
not computed. The caveat does bite on any attempt to use genus theory at a general piece.

**The trap was false (P5).** The brief warned that a parity primitive "must still locate each
floor's parity". It need not: the law above delivers the parity of the **sum** while determining
no individual $\lfloor at^2/q\rfloor$ mod 2 at all.

**Why the escape is worthless (P6, P7, H2, H3).** A ladder piece is never a full period:
$q_{\rm zero}>\ell$ at **100 %** of 30 pieces at each of $10^8,10^{10},10^{12}$ and at **30/30**
held out at $Y=199064397448$ (min ratio 28.7). And at piece level the parity is a fair coin: bit
mean $0.4975,0.5050,0.5175$ and held out $0.5075$, all inside $\pm2\sigma$, with max $|z|$ of
$1.9,2.0,1.3,1.5$ against a shuffled null whose own max $|z|$ has median 1.5 and p95 2.5–2.9.

**Where the inactivity argument reaches (new, unregistered).** Section 335's forced segment is the
wrap class $w=0$ of $w(t)=\lfloor (t^2+c)/x_0\rfloor$; since $w$ is monotone in $t$, **every** wrap
class is an interval, so 335's closed form extends to all of them. The count is exact,
$\#w = \lfloor((\ell-1)^2+c)/x_0\rfloor-\lfloor c/x_0\rfloor+1$, with **0 failures / 2725** in the
regime $\ell\le(x_0+1)/2$ and 252/275 failures outside it; the band is **100 %** inside that regime
at five scales ($\max \ell/x_0 = 0.045\to0.002$), and band totals by formula equal brute force
exactly (199, 911, 4154). Price, derived then measured: $\ell^2/x_0$ classes per piece and $x/\ell$
pieces per block give block cost $\sim\ell=(x^4/Y)^{1/3}$, top-dominated at $x=\sqrt Y$, hence
**exactly $Y^{1/3}$** — measured consecutive exponents $0.3303, 0.3295, 0.3329, 0.3323$ over
$10^8\ldots10^{16}$, total $0.42\,Y^{1/3}$. The positive result generalises to the whole piece and
lands **on** the barrier, not under it; in substance it is the row count of section 287's transpose.

## Clause that failed

**P8 failed as registered, and the fault was my algebra.** I measured $\mathrm{frac}(\text{dual}\ge\ell)=0.000$
at four scales — but I had formed section 287's dual length from the **leading coefficient alone**,
$Y(\ell-1)^2/x_0^3$, dropping the constant term $Y/x_0$ that dominates
$P_2(t)=Y/x_0-Yt/x_0^2+Yt^2/x_0^3$. With the true maximum of the polynomial the figure is **1.000**
at all four scales and section 287 is confirmed. This is the same error family the main session
flagged in its own briefs: a quantity asserted from its shape instead of derived. My first
wrap-formula test also ran 31/400 failures before I noticed it was sampling outside the regime.

## Verdict

The parity primitive **does** escape the class-number barrier, provably (P3/P4) — and the escape is
worthless for the ladder, for three independent reasons: section 289 had already removed that
barrier from point 49's path; the escape lives only at a full period, which a piece never is by a
power; and nothing survives at piece level. Against section 332's "not circular but empty", this
does **not** free the degree-2 rung — what holds it is Propositions 2–4, which parity never touches.

**A hatch closed, one separation recorded. Score 47, unmoved.**

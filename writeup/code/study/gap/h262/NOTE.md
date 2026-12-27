# Idea 39 (Quantum): amplitude estimation cannot count a prime window exactly, and where it does help, the rule forbids it

Fork h262, 27 Dec 2026. Registered 15:43 UTC (`PREDICTION.txt`,
sha256 `a3a86ac8…`), verdict hashed at 16:00 UTC before the held-out scale
(`VERDICT_BEFORE_HELDOUT.txt`, sha256 `dac5a9db…`).

Clause tested, verbatim from `../../notes/IDEAS_50_26DEC.md`:

> Amplitude estimation counts the primes in a window with $O(\sqrt h)$ calls to a
> primality oracle acting on a superposition of the $h$ candidates: fewer calls
> than candidates, and the count is exact with certainty after $O(\sqrt h)$ rounds?

**Verdict: disproved, quantitatively.** Both halves fail. "$O(\sqrt h)$ calls" is
the cost of *existence*, not of the *count*: counting is governed by
$\sqrt{t(N-t)}$, which at prime density $1/L$ is $(\sqrt{L-1}/L)\,N$, linear in
$h$. And "with certainty" is not on offer anywhere in the quantum counting
literature outside a promise case we do not have. Measured, the luck-free floor
for an exact window count is **more oracle calls than there are candidates** at
every scale below $p \approx 10^{16.7}$.

## 1. The cost of exactness, derived

Amplitude estimation with $M$ evaluations, BHMT Theorem 13 (Counting), $k=1$:

    |t' - t|  <=  2 pi sqrt(t(N-t)) / M  +  pi^2 N / M^2 .

Exactness of the rounding estimator means $|t'-t| < 1/2$, so
$M \ge 4\pi\sqrt{t(N-t)}$ up to the second term. With $t = N/L$, $L = \ln p$:

    M  >=  (4 pi sqrt(L-1) / L) * N .

So the call count is **linear in $h$**, with a coefficient that is less than $1$
only for very large $p$. Solving $4\pi\sqrt{L-1}/L = 1$ and $= 1/2$ exactly
(`roots.py`, sympy, no floats):

| condition | quadratic | large root $L$ | $\log_{10} p$ |
|---|---|---|---|
| quantum calls $=$ classical candidates | $L^2 - 16\pi^2 L + 16\pi^2 = 0$ | $8\pi^2+\sqrt{64\pi^4-16\pi^2} = 156.907256$ | $68.1440$ |
| quantum calls $=$ half | $L^2/4 - 16\pi^2 L + 16\pi^2 = 0$ | $32\pi^2+\sqrt{1024\pi^4-64\pi^2} = 630.653093$ | $273.8892$ |

With BHMT's own constant, **exact quantum counting of a prime window costs more
oracle calls than the classical scan costs primality tests for every
$p < 10^{68.14}$**, and reaches a factor $2$ only above $10^{273.9}$.

The information-theoretic ceiling on the saving, constant stripped out, is
$L/\sqrt{L-1} \sim \sqrt{\ln p}$: $4.413$ at $10^8$, $5.354$ at $10^{12}$,
$7.502$ at $10^{24}$, $47.996$ at $10^{1000}$. The saving is never a power.
The matching lower bound $\Omega(\sqrt{(t+1)(N-t+1)})$ is in BHMT (they credit
Beals–Buhrman–Cleve–Mosca–de Wolf, Theorem 4.10; Nayak–Wu is cited there for the
optimality of *approximate* counting, not exact). I did not verify the
attribution in the original: it rests on the end of the BHMT text, which I read
only in summary.

## 2. The luck-free resolution floor, and what the main batch measured

The registered quantity — the least $M$ with $\Pr[\tilde t = t] \ge 8/\pi^2$ —
turned out to measure luck, not resolving power, and three registered clauses
failed because of it. The estimator is $\tilde t(y) = N\sin^2(\pi y/M)$, whose
grid spacing in $t$-units is

    d t~ / d y  =  (pi N / M) sin(2 pi y / M)  =  2 pi sqrt(t(N-t)) / M

at the relevant $y$. Below $M_{\rm res} = 2\pi\sqrt{t(N-t)}$ the spacing exceeds
$1$: no outcome separates $t$ from $t\pm1$, and an exact answer happens only when
a grid point falls inside $t$'s rounding bin of width $1$ — by accident, for a
positive fraction of $M$. Measured fraction of sub-floor $M$ at which the
exactness test passes: **$0.374$–$0.388$ across all twelve windows**. That is
exactly the gambling the rule forbids: you cannot know you are in the good case
without knowing $t$.

`ae.py` simulates amplitude estimation exactly (the outcome law is the Dirichlet
kernel at the two eigenphases $\theta/\pi$, $1-\theta/\pi$, weight $1/2$ each;
prime counts $t$ by exact primality, no float ever rounded to an integer
decision).

| window | $h$ | $t$ | $M_{\rm res}/N$ | $M_{\rm stable}$ | $c = M_{\rm stable}/\sqrt{t(N-t)}$ | ok below floor | ok above |
|---|---|---|---|---|---|---|---|
| 1e8/w0 | 1024 | 54 | **1.405** | 351 | 1.534 | 0.380 | 0.878 |
| 1e8/w1 | 2048 | 109 | **1.411** | 754 | 1.640 | 0.375 | 0.874 |
| 1e8/w2 | 4096 | 219 | **1.414** | 1439 | 1.562 | 0.375 | 0.875 |
| 1e12/w0 | 1024 | 37 | **1.173** | 245 | 1.282 | 0.375 | 0.876 |
| 1e12/w1 | 2048 | 76 | **1.188** | 501 | 1.294 | 0.375 | 0.875 |
| 1e12/w2 | 4096 | 124 | **1.077** | 753 | 1.073 | 0.388 | 0.883 |
| rand/w0 | 2048 | 80 | **1.218** | 488 | 1.230 | 0.374 | 0.876 |
| rand/w1 | 2048 | 59 | **1.051** | 422 | 1.232 | 0.368 | 0.873 |
| rand/w2 | 2048 | 74 | **1.173** | 475 | 1.243 | 0.375 | 0.875 |

The random-$Y$ control (three windows at a random $p$ near $10^{12}$, not of the
form $10^k$) behaves exactly as the $10^k$ windows: no artefact.

Two readings of the floor, both exact (`roots.py`):

| condition | quadratic | $L$ | $\log_{10}p$ |
|---|---|---|---|
| $M_{\rm res} = N$ | $L^2 - 4\pi^2L + 4\pi^2 = 0$ | $38.451717$ | $16.6994$ |
| $M_{\rm res} = N/2$ | $L^2/4 - 4\pi^2L + 4\pi^2 = 0$ | $156.907256$ | $68.1440$ |

So even the floor — the most generous luck-free accounting, with every constant
beyond resolution thrown away — exceeds the classical candidate count until
$p = 10^{16.70}$, and gives a factor $2$ only past $10^{68.14}$.

## 3. Held-out scale ($p \approx 10^{15}$, $h = 2048$)

Run after the verdict was written and hashed.

| window | $t$ | $M_{\rm res}/N$ | $M_{\rm stable}$ | $c$ | $M_{\rm stable}/N$ |
|---|---|---|---|---|---|
| 1e15/w0 | 47 | 0.941 | 329 | 1.073 | 0.161 |
| 1e15/w1 | 56 | 1.025 | 452 | 1.353 | 0.221 |
| 1e15/w2 | 68 | 1.126 | 410 | 1.117 | 0.200 |

- P7 as registered **holds**: $c \in [1.073, 1.353]$, inside the band
  $[1.04, 1.74]$ (25 % of the main-batch mean $1.39$); and $M_{\rm stable}/N$
  (mean $0.194$) is smaller than at $10^{12}$ with the same $h$ ($0.245$).
- The clause I **added** in the verdict file — $M_{\rm res}/N = 1.0618$ at
  $L = 34.539$, "still above 1" — **partially fails**: the mean is $1.031$, but
  w0 gives $0.941$, below $1$. The reason is correct and derived, not an escape:
  the floor depends on the *window's* density, and w0 is prime-poor ($t = 47$
  against the mean $59.3$). $10^{15}$ sits just under the crossing at
  $10^{16.70}$, so fluctuations straddle it. This is the first scale at which any
  window dips below the classical count, and it does so by 6 %.

## 4. With certainty: the rule's own requirement kills it outright

The plan forbids gambling on the output. Three ways to want certainty, three
answers:

1. **Zero-error decision.** "Is there a prime in $(p, p+h]$" is $\mathrm{OR}$ on
   $h$ bits. Its *exact* quantum query complexity is $h$ — the exact-query
   literature uses $Q_E(\mathrm{OR}_n) = n$ as a standard building block
   (Montanaro–Jozsa–Mitchison; Ambainis et al. on EXACT/THRESHOLD, where setting
   bits to $0$ reduces to AND on $\ell$ bits "which has exact quantum query
   complexity $\ell$"). I confirmed the statement is standard in that literature
   but not the original attribution. **No quantum speedup at all.**
2. **BHMT exact counting** (Theorem 17, `Exact_Count`): expected
   $\Theta(\sqrt{(t+1)(N-t+1)})$ evaluations, but **bounded error** — it outputs
   $t$ with probability $\ge 2/3$. It is not Las Vegas, so idea 44's "randomness
   inside, determinism outside" does not rescue it. Worse for our purposes, it
   chooses $M$ adaptively from a first estimate of $t$: exactness is a property
   of the run, not of the algorithm.
3. **Certainty in a fixed query count** exists only in the promise case
   $t \in \{0, t_0\}$ (BHMT Theorem 16, $\Theta(\sqrt{N/t_0})$ evaluations). A
   prime window is not such a promise — the whole question is which $t$ it has.

## 5. Composition is not the problem

A dyadic ladder of decisions over $h = G, G/2, G/4, \dots$ costs
$\sum_{j\ge0}2^{-j/2}\sqrt G = \sqrt G/(1-2^{-1/2}) = (2+\sqrt2)\sqrt G$, and
$2+\sqrt2 = 3.4142136$ exactly (sympy, P5 holds). Composition is geometric and
dominated by the largest window. The idea does not fail here; it fails at the
single query count.

## 6. The one place quantum *does* win, and why it is doubly excluded

If bounded error were allowed and superposition queries were not counted as
candidate testing, Grover bisection over the unconditional gap bound
$G = p^{0.525}$ (Baker–Harman–Pintz) would cost
$(2+\sqrt2)\,p^{0.2625}\,\mathrm{polylog}$ — **below the project's own
$x^{1/3}$ hull wall**. That is the honest statement, and it is the same lesson
as section 305 in a second model: *the $x^{1/3}$ wall is not a cost wall in the
quantum query model; it is a wall only because the rule forbids the search that
quantum accelerates.* The quantum speedup applies precisely to candidate
testing, which (a) is already polylog per candidate classically (section 51:
AKS at $(\ln x)^{7+o(1)}$) and (b) is forbidden by rule. Quantum makes the fast,
forbidden route faster, and leaves the slow, permitted route (counting)
untouched up to $\sqrt{\ln p}$.

## 7. Literature (P6)

- **No quantum algorithm computes $\pi(x)$ exactly.** The strongest published
  quantum claim is Latorre–Sierra, *Quantum Computation of Prime Number
  Functions* (arXiv 1302.6245, full text read): a Grover/Miller–Rabin primality
  oracle plus quantum counting gives $\pi(x)$ "with a bounded error"
  $|\tilde M - M| < (2\pi/c)\sqrt M + \pi^2/c^2$ using $c\sqrt x$ oracle calls,
  with oracle gate cost $n^6$. Approximate, and a power of $x$. They compare
  against Lagarias–Miller–Odlyzko ($x^{2/3}$ bit operations) and claim an
  "exponential gain", meaning a gain in the exponent of $x$; they state the
  error is of the size of $|\pi(x)-\mathrm{Li}(x)|$ under RH and that "the proof
  of the RH cannot be achieved using this method".
  **Their formula is the same as ours**: pushing their error below $1/2$ forces
  $c \approx 4\pi\sqrt t$, i.e. $4\pi\sqrt{tx} \approx 4\pi x/\sqrt{\ln x}$
  oracle calls — at $x = 10^{12}$ that is $2.39\times10^{12}$ against
  Meissel–Lehmer's $\approx 1.3\times10^5$. So **exact quantum counting of
  $\pi(x)$ is about $10^7$ times worse than the classical combinatorial method**,
  and the quantum advantage exists only for the approximate value, which the
  project cannot use.
- The *Prime state and its quantum relatives* (Quantum 4, 371, arXiv 2005.02422)
  cites that work; I read its abstract and reference list only, not its body, so
  anything beyond "it does not claim an exact polylog $\pi(x)$" rests on the
  abstract.
- **Divisor summatory function $D(Y)$: nothing found.** A targeted search
  returned only classical work ($O(N^{1/3})$ methods and the $N^{9/28+o(1)}$
  preprint, arXiv 2609.29949 — which is the Li paper section 291 owes a copy of;
  the URL `https://arxiv.org/pdf/2609.29949` resolved in search results, so the
  provenance hole is fetchable) and quantum work on lattice *enumeration* and
  sieving, unrelated. I claim no theorem from this absence: it is a negative
  search result, not a proof that none exists.
- **Shor-type period finding does not see the primes**: hidden-subgroup period
  finding needs a function periodic under a group action; the primes are not a
  coset of any subgroup of $\mathbb Z$, and no reduction of prime counting to a
  period is known. Stated as a statement about known algorithms, not a theorem.

## 8. Clauses that failed

Reported in full in `VERDICT_BEFORE_HELDOUT.txt` §5, against this fork's own
verdict. In summary:

- **P1**: the quadratics and roots are confirmed exactly, but three of the four
  two-decimal values I registered by hand were wrong in the last place
  ($630.66$ vs $630.65$, $68.15$ vs $68.14$, $273.90$ vs $273.89$).
- **P2(a)**, **P2(b)**: failed for the *registered* definition of $M_{\min}$
  ($c = 0.026$–$0.269$, spread $10.47$); hold for the stable definition
  ($c = 1.073$–$1.640$, spread $1.53$). Cause identified: the registered
  definition measures luck (§2), not resolving power.
- **P2(c)**: holds at $h = 1024$ ($+17\,\%$) and $h = 2048$ ($+23\,\%$), fails at
  $h = 4096$ ($+56\,\%$), where the $10^{12}$ window has $t = 124$ against $148$.
- **P3**: failed in all three readings — at $p\sim10^{12}$, $h = 4096$ the band
  was $(0.2, 1.0)$ and the measured values are $0.004$ (raw), $0.184$ (stable)
  and $1.077$ (floor).
- **Added held-out clause**: partially failed (§3), window w0 at $0.941 < 1$.
- **Unexplained, post hoc, not registered**: the pass fractions sit at
  $0.375 = 3/8$ below the floor and $0.875 = 7/8$ above it, to three decimals, in
  all twelve windows. No derivation offered.

## Files

`PREDICTION.txt`, `REGISTERED.sha256`, `VERDICT_BEFORE_HELDOUT.txt`,
`roots.py` (exact algebra), `ae.py` (exact AE simulation),
`ae_main.json`, `ae_heldout.json`, `SECTION.md`.

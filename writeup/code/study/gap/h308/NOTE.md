# h308 — independent replication of §347's refutation of Hypothesis K

Registered 19:43:05 UTC before any run (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`);
verdict on the open scales hashed 19:48:52 UTC before the held-out Y was drawn
(`VERDICT_BEFORE_HELDOUT.txt`). Seed 20261227, mine, stated in the prediction.

Independent implementation: `harm.py` rebuilds passlib's per-x definitions (exact integer
remainders for alpha and beta, the k-loop minimiser, the same narrow test on the passage's
mean x) but returns per-x data and computes the harmonics by direct complex exponentials
with the phase reduced mod 1 — not h302's trig route and not its complex recurrence.

**Machinery check (4 of 4 exact).** At Y = 10^10, Xf = 1: npass 961, narrow 956, narrow net
-17.41970046697554 to every digit, narrow sum|B| 636.5297847669748 — the last being the
figure §347 itself identified as its own mislabel (786.8358777512076 is the all-passage sum).

**Float budget.** u is O(1) with relative error ~1e-16; the phase is formed as (m u) mod 1
with m <= 2000, so the phase error is <= 2e-13 turns and the worst-case coherent error over
3e5 terms is ~6e-8 absolute. |T_1| is 2.8-11.8 and the floor 303-983, so the budget is 7
orders below the smallest quantity claimed. Verified: the control rms reproduces 1.0 to
1% and the control median reproduces the Rayleigh 0.83255 to 0.1%.

Files: `harm.py` (library), `main.py`/`main.json` (eight Y at two scales, open),
`ident.py`/`ident.json` (P1, P5, P6), `valid2.py` (the L_m-vs-T_m check that invalidated
P6's design), `phase.py` (the 2 sqrt(Y L) test), `excess.py`/`excess.json` (the variance
excess), `heldout.py`/`heldout.json` (held-out Y = 100783096444, c/X = 1.07).

# h270 — idea 50: the self-similarity of the obstruction, as a theorem

Registered 16:17:41 UTC 27 Dec (`PREDICTION.txt`, sha256 in `REGISTERED.sha256`);
verdict hashed at 16:20:26 UTC (`VERDICT_BEFORE_HELDOUT.txt`) before the held-out
random $Y$ near $10^{13}$ was touched. Section text: `SECTION.md` (section 314).

## What was asked

Idea 50 asks for the fixed-point statement — "the exact parity of a window of length
$h$ needs the exact shell of a window of length $H=\sqrt Y/M\ge h$" — to be proved as a
theorem. Section 293 had already shown the statement is **false as written**, because the
shell is tapered, so the task was the corrected statement with the taper inside it.

## What it is

**Theorem SS**, in four parts (statement, proofs and all measurements in `SECTION.md`):

1. **Tapered identity** (proved, unconditional): $x\in\mathrm{ND}(Y,M)$ iff $x\mid N$ for
   some $N$ with $|N-Y|<x/M$ — half-length $x/M$ at $x$, not $\sqrt Y/M$ uniformly.
2. **Densities** (derived, measured): $\mathrm{ND}$ has density $2/M$ **flat in $x$**,
   the uniform shell has $2H/x$; overcount exactly $1+\ln(M/2)$.
3. **Duality** (proved): $M\cdot H=\sqrt Y$, fixed point $H=1$ at $M=\sqrt Y$ where
   $\mathrm{ND}$ is the divisor list.
4. **Branches and crossover**: either $M\ge\sqrt Y/h$ (cost $\ge\sqrt Y/h$) or the shell of
   a longer window; balance $2\sqrt2 Y^{1/4}$ at window length $H^{\ast}=Y^{1/4}/\sqrt2$.

The "problem of the same kind" step is a **necessity inside the approximate-and-round
model**, not a reduction: the converse direction (shell oracle $\Rightarrow$ window parity)
is not established. Section 293 was bitten by exactly this distinction on idea 26's claim (a).

**Forbids** every recursion with non-decreasing window length — asymptotically.
**Permits** one escape: an exact primitive with no rounding tolerance, i.e. the degree-$d$
ladder, priced at a class number at $d=2$ (section 285).

## Numbers that carry it

| quantity | $10^8$ | $10^{10}$ | held out $1.887\cdot10^{13}$ |
|---|---|---|---|
| P1 identity failures | 0 of 277 268 | 0 of 2 602 696 | **0 of 13 032 582** |
| P3 overcount / $(1+\ln(M/2))$, random $Y$ | 1.03, 1.00, 1.11, 0.87 | 1.03, 1.02, 1.06, 1.15 | 0.9975, 0.9964, 0.9764 |
| P5 $H^{\ast}/(Y^{1/4}/\sqrt2)$ | 1.0183 | 1.0021 | 0.9875 |
| P5 $M^{\ast}/(\sqrt2 Y^{1/4})$ | 0.9891 | 0.9980 | 1.0127 |
| P7 mean gap / $(M/2)$ | 0.94–1.01 | 1.00–1.05 | 0.9945, 0.9943 |

## Failures, mine included

- **P6 failed outright** and changed the theorem: at $h=\ln^2Y$ the branch-2 cost
  $\sqrt Y/h$ exceeds $Y^{1/3}$ only from $Y\approx10^{20}$ (ratios 0.0635, 0.0875, 0.1310,
  0.1638, 0.3420, 1.0159 at $10^{8},10^{10},10^{12},10^{13},10^{16},10^{20}$). The bite is
  asymptotic. Same crossover as section 298's own failed P6.
- **P2 failed as registered, held in substance**: I set a per-bin band without regard to the
  expected count per bin (~2.4 at $10^8$, $M=1000$), so Poisson noise broke it; the trend
  half held everywhere and the held-out run gives bins 1.00–1.04. Third clause in today's
  batch to fail this way (with h262's and h267's) — a pattern, not an accident.
- **P7's dispersion is not stable**: 0.75–0.88 at $M=100$ in the main batch, 1.486 at
  $M=32$ held out. Located post-hoc (`disp.py`) at the **top octave** where $Y/x^2=1$
  (1.764, 1.453, 1.083, 0.750 for $\gamma=1,4,16,64$), consistent with correlated
  consecutive $x$; **not reproduced** at $M=100$ or $10^{10}$. Located, not established.

## Controls

Three clauses are corrupted by $Y=10^k$ and only the random-$Y$ control shows it: the P3
overcount collapses to 0.29 at $Y=10^8$, $M=1000$, and the P7 gap-1 ratio reads 1.91–5.16
at $10^k$ against 1.03–1.15 at random $Y$, because every divisor of $Y$ is in
$\mathrm{ND}(Y,M)$ for all $M$. P1 was checked with **three independent implementations**
(the $r$-formula, the two-nearest-multiples product test, and an explicit scan over every
$N$ in the window), which is why its 15.9 M zero-failure count means something.

## Owed

(a) The densities in part 2 are equidistribution heuristics with measured constants, not
theorems with error terms; parts 1 and 3 are proved unconditionally. (b) The model-relative
branch inherits section 293's open assumption that exceptions are charged one at a time —
the bulk-repair hatch is still open. (c) The top-octave clustering has a mechanism and no
proof.

## Files

`shell.py` (P1–P4), `bal.py` (P5–P6), `gaps.py` (P7), `heldout.py`, `disp.py` (post-hoc);
`shell.json`, `bal.json`, `gaps.json`, `heldout.json`, `disp.json`.
Run as `(ulimit -v 1500000; timeout 590 nice /home/bas/praime/.venv/bin/python -I x.py)`.
Note: `-I` drops the script directory from `sys.path`, so `heldout.py` and `disp.py`
re-insert it explicitly.

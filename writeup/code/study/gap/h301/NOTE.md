# h301 — section 346. Is median V's growth a log or a power?

**Task.** Section 344's one owed item: median $V(\beta,n)$ over the band's
$\beta$-density was measured at $\approx n^{0.27}$–$n^{0.30}$ over $n=20$–$500$,
while Ostrowski's theory predicts polylog. Resolve the gap.

**Answer: a log.** Measured over six decades the local slope falls monotonically
$0.3033 \to 0.1128$ and converges onto the $(\ln n)^2$ prediction; median $V$ is
scale-free in $Y$ to $0.4$–$3.8\,\%$ across $Y = 10^{13}$ to $8.6\cdot10^{15}$.
Section 344 measured the right numbers; a power was read off a curve that was
already bending inside its own one-decade window.

## Files

| file | what |
|---|---|
| `PREDICTION.txt` | seven clauses, hashed 19:09:03 UTC before any run |
| `VERDICT_BEFORE_HELDOUT.txt` | verdict + pre-stated ranges, hashed 19:18:30 before the held-out run |
| `REGISTERED.sha256` | both hashes |
| `vlib.py` | $V(\beta,n)$ exact (Fraction) and blocked float64; exact continued fractions of $\beta=Y/x^2$ |
| `check.py` → `check.json` | P4 (first piece $=n^2$ exactly) and P6 (float vs exact, $2.3\cdot10^{-11}$) |
| `median.py` → `median.json` | main $Y=10^{13}$ and control $Y=83910630550134$, six decade steps |
| `popn.py` → `popn.json` | P1, P5, and the first piece reported separately |
| `gk.py` → `gk.json` | Gauss–Kuzmin, Lévy and Galambos checked on the band's own density |
| `heldout.py` → `heldout.json` | held-out $Y=8557568411593061$ |

## Method notes

- $\beta = Y/x^2$ is rational, so $\{d\beta\} = (dY \bmod x^2)/x^2$: everything is
  integer-exact and no float $\beta$ appears. `V_float` blocks the residue
  computation so that $j\cdot b$ never leaves int64.
- $x$ drawn uniformly at random on $(X,2X]$, seed 20261227301, **not tiled from
  $X+1$** — section 344's disclosed design fault.
- The first piece $x=X$ is computed and reported but never pooled into a median.

## What I would hand the next fork

Nothing in this branch. The rotation model is closed: an exact two-point law
(Prop R), an exact and optimal block constant (Prop BC), an exact variance, and
now the median's growth law with its classical inputs verified on the band's own
density. The one honest gap left is bibliographic, not mathematical — see the
section's "Owed by me".

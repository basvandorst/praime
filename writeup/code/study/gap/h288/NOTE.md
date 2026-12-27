# h288 — referee of the reduction chain as a composition (section 332)

Registered: `PREDICTION.txt`, hashed in `REGISTERED.sha256` before any check was run.
Seed 332911. Held-out scale Y = 311 820 749 833 (random, not a power of ten, absent from
every earlier batch in this project). All membership tests in exact integers.

## The chain refereed

| link | section | status after this pass |
|---|---|---|
| Theorem BR (i), the identity $R(S)=\Delta/2+E$ | 316 | **proved, reproduced** — 0 failures of 100 (piece, M) pairs, own code |
| BR's corollary, collapse to one integer | 316 / 326 / 330 | **not proved, and false at the table's own operating point** on 4–8 % of pieces |
| Proposition BR2 | 327 | **proved, reproduced** |
| Proposition F1 | 331 | **identity, reproduced** — $\lvert F\setminus S\rvert = 0$, 75 pieces, three scales |
| Proposition R1 | 325 | verified earlier, 6 of 6 |
| Lemma CC, Lemma IO | 329 | proved; their amendments to 293/288 still unapplied |

## Files

- `chain.py` — BR's identity and the two thresholds on pieces of the **error-1** length
  $\ell_1=(x_0^4/Y)^{1/3}$, which is the length section 316 itself uses. Output `chain_main.json`.
- `cuts.py` — first version of the cut comparison. **It contains my own error, kept as the
  record**: it measures $F$ and $S$ on pieces of the self-consistent length $\ell_M$ while
  taking $M=4\sqrt{\ell_1}$, i.e. a tolerance tied to the *other* cut. That mismatch produces
  $\lvert F\setminus S\rvert \ne 0$ and appears to contradict section 327's "0 of 95". It does not.
- `cuts2.py` — the corrected run, with $M$ tied to the cut. Output `cuts2.json`.

## The identity that makes the chain's cut consistent

At the self-consistent cut $\ell = \ell_1^{(d+1)/(d+1+C)}$ with $d=2$, $C=1/2$, i.e.
$\ell=\ell_1^{6/7}$, the maximal Taylor error is

    eps_max = (l/l1)^3 = l1^(-3/7) = 1/sqrt(l) = 1/M   for M = l^(1/2),

verified to five decimals at three scales (0.07197, 0.03728, 0.02280). So the "error-$1/M$ cut"
and the "$C=1/2$ cut" of section 327 item 3 are the **same cut**, and the table's operating
point is $M=\sqrt\ell$ exactly. This was registered as a hazard (O1) and is the one place the
chain is tighter than expected.

## The crack

At that operating point $M=\sqrt\ell$ the bound $\lvert E\rvert\le\lvert S\rvert/M$ gives only
$\lvert E\rvert\le 2$, and measured $\lvert E\rvert\ge 1/2$ on **8.0 %** of pieces at $10^8$ and
**4.0 %** at $10^{10}$ (max 0.7895, 0.7988; held out 0.0 % of 25, max 0.4588). A repair must be
exact at every piece, so BR's collapse is valid only a constant factor above the balance point,
not at it. No exponent moves: at $M=4\sqrt\ell$ the cost is $4.5\sqrt\ell$ against the optimum
$2\sqrt2\,\sqrt\ell=2.83\sqrt\ell$, a factor 1.59.

## Process notes, against me

- I hashed every band before any run, but did **not** separately hash a verdict before the
  held-out run; the held-out scale was computed in the same invocation as the main scales.
- `cuts.py`'s wrong-$M$ run is kept rather than deleted. For about ten minutes it read as a
  refutation of section 327, and it was mine, not 327's.

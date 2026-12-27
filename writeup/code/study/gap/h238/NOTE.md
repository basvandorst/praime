# h238 — ideas 11 and 12, 27 Dec 2026, 09:44–10:40 UTC

Task: prove or disprove idea 11 (split by $d(Y)$) and idea 12 (choose the query points) of
`notes/IDEAS_50_26DEC.md`. Verdict: both disproved. Sections 280 and 281 of `GAP_25DEC.md`.

## What was run

| file | what |
|---|---|
| `mine.py` | per $Y$: $V_{\rm true}$ (chord-filtered monotone chain), $V_{\rm model}$ ($\Phi$ of Lemma E1), $n_{\rm mis}$, signed $E$, band-divisor counts per member of $\{Y-1,Y,Y+1\}$ by factorisation, $d$ of each, wheel flag |
| `verify.py` | the chord filter against h199's full chain, and the float model against exact rationals |
| `an.py` | the registered clauses from the json |
| `atdiv.py` | unregistered follow-up: is the spoiled column the divisor column? |
| `r8/r10/r12.json`, `w8/w10/w12.json` | random and wheel samples at $10^8,10^{10},10^{12}$ |

Registration: `PREDICTION.txt` + `REGISTERED.sha256` at 09:50:32 UTC, before any measuring run.
`VERDICT_BEFORE_HELDOUT.txt` written and hashed into the same file before the $10^{12}$ runs.

## Correctness of the hull

A strict lower-hull vertex must lie strictly below every chord $(x-k,x+k)$; that necessary test is
vectorised for $k\le K_1+2$ and the exact monotone chain then runs on the survivors only
($2.7$–$4.4\,\%$ of columns), which is exact because the filter keeps every true vertex. Checked
against the full chain on $Y=10^8+7$, $123456789$, $10^9+13$, $2\cdot10^9+1$: **identical vertex
sets** ($209$, $244$, $466$, $592$), identical again with a six-fold wider pad, and the float model
agrees with the exact-rational model on every near-tie.

## Findings

1. **Only $Y$'s divisors matter.** Slope of $n_{\rm mis}$ on $n_D(Y)$ is $0.5189/0.5006/0.5080$
   (random) and $0.5250/0.5196/0.4679$ (wheel) at $10^8/10^{10}/10^{12}$; the slopes on
   $n_D(Y\pm1)$ are flat at $-0.02$ to $-0.05$. Lemma E1's three-term bound has two idle terms
   and its per-divisor allowance ($\approx2K_1 = 52,111,240$ columns) is loose by $\approx10^2$.
2. **One-sided.** $E = V_{\rm true}-V_{\rm model} = n_{\rm mis}$ in $3993/3999$ rows: the model
   misses vertices and almost never invents them.
3. **Not at the divisor.** Of $1111+311$ pairs with $x\mid Y$ in the block, the true hull has a
   vertex at $x$ in $0$ and $\Phi_x=1$ in $0$: $\alpha_x=0$ makes a divisor column a non-vertex
   both ways. The half-column is spoiled at distance $1\le k\le K_1$. This refutes the guess that
   motivated `atdiv.py` (that the universal $\tfrac12$ was the divisor column being a vertex half
   the time) and confirms the shape of E1's condition.
4. **No hump.** Conditional sd flat to $2.0/7.1/2.2\,\%$ across $n_D$ bins; global $d$ inside
   $n_D=0$ moves the mean by $1.33/0.61/0.67\,\sigma$; $\beta(S\mid n_D)$ under $1.5\sigma$ at all
   three scales while $\beta(E\mid n_D)$ is $28\sigma$. Divisor-dependent part $0.34$–$0.37$
   columns against a fluctuation of $5.84/13.21/29.24$.
5. **Shrinks like $Y^{-1/6}$.** Shift at $n_D(Y)=10$ over ${\rm sd}(S)$: $0.838,0.389,0.181$,
   ratios $2.154,2.149$ against $10^{1/3}\!\!=\!2.154$.
6. **The wheel forces $6\mid Y$** (pigeonhole; measured $1994/1994$ and $800/800$), raises
   $P(5\mid Y)$ to $0.3430\approx1/3$, cuts the neighbour divisors by the promised
   $\prod_{p<z}(1-1/p)$ ($0.175$ measured against $0.1805$ derived at $10^8$) and multiplies
   $n_D(Y)$ by $3.15$–$3.48$. Net: $n_{\rm mis}$ up $\times3.12/3.52/3.19$.
7. **Cost is fine, product is worse.** $23.21$ draws per accept against the derived $22.92$;
   $O(1)$ tries of $O(\log Y)$ divisions, growing like $(\log\log Y)^2$. And $53$–$59\,\%$ of
   wheel points still carry a band divisor, with no certificate short of $\Theta(\sqrt Y)$
   trial divisions.

## Failed clauses

- **C2 sign** ($\beta<0$): failed at all three scales, $\beta$ positive — finding 2 is the reason.
- **C2 magnitude**: failed in the $10^8$ and $10^{10}$ wheel samples ($0.5198$, $0.5145$).
- **C7**: failed decisively and in the wrong direction ($1.14$–$1.43$ against a predicted
  $0.30$–$0.75$). This is section 281's headline and I did not predict it.
- **C9**: failed on my own mis-derived bound ($\le12$ against the correct $22.92$); the law itself
  is confirmed to $1.3\,\%$.
- **Held-out shrinkage**: failed marginally ($0.0930$ against $0.0910$) because it was registered
  on a composition-dependent regressor; invariant version holds to $0.5\,\%$.
- Held: C1, C3 (marginally, $0.2265$ against $0.25$), C4, C5, C6, C8 at every scale.
- Unexplained: draws per accept at $10^{10}$, $29.26$ against the derived $25.6$ ($4\sigma$);
  $10^8$ and $10^{12}$ match within $1.3\sigma$.

## Owed

The $\tfrac12$ in "half a column per band divisor of $Y$" is measured at three scales and not
derived. A derivation would need the probability that, for $1\le k\le K_1$ with $(x-k)\mid Y$, the
deciding chord test flips — the same local object as Lemma E1's proof, one step further.

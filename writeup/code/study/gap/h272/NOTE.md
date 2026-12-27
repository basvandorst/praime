# h272 — the bulk-repair hatch (sections 286 Prop 3 / 293 "Owed")

Registered 16:28:11 UTC 27 Dec 2026 (`PREDICTION.txt`, `REGISTERED.sha256`); verdict
hashed before the held-out run (`VERDICT_BEFORE_HELDOUT.txt`). Section written as
`SECTION.md` = section 316 of `notes/GAP_25DEC.md`.

## The question

Every floor in the project's 49/50 case — the per-piece $\sqrt\ell$ (286 item 4), ND3's
$2\sqrt2 Y^{1/4}$ (293 item 4), the near-divisor $\Theta(\sqrt\ell)$ (288 item 3) — is
proved in the model of section 286, Proposition 3, which charges **one unit per
unresolved point**. Section 293 states the gap explicitly. Can the unresolved points be
repaired collectively, at cost below their number?

## What was done

1. Stated the hatch as a model: a set $S$ of unresolved points repaired at cost
   $c(S)\le|S|$, and asked what functional of $S$ is actually required. It is
   $R(S)=\sum_{t\in S}\psi(P(t))$, one number, needed only to precision $1/2$ — so the
   **output-size argument gives nothing here**, which is exactly why the hatch was open.
2. Proved Theorem BR(i): $R(S)=\Delta/2+E$ with $\Delta=|S_+|-|S_-|$ and $|E|\le|S|/M$,
   so above the balance point the repair *is* the integer $\Delta$. Verified in exact
   rationals, 0 failures of 352 main + 24 held out.
3. Proved Proposition BR(ii) and checked it 12/12: the family of hatches is bounded at
   both ends — $M=1$ gives the whole sawtooth sum, $M=D$ gives the integer points — so a
   uniform-in-$M$ bulk primitive contains (H1).
4. Killed mechanism (i) by a Fourier test against a random-subset control, and
   mechanism (iii) by counting maximal runs.
5. Identified mechanism (ii)'s object precisely, and distinguished it from Theorem SS.

## Files

| file | what it does |
|---|---|
| `bulk.py` | pieces, exact $S_\pm$, the Theorem BR(i) identity in `Fraction`, Fourier/$\chi^2$/runs/$\Delta$ statistics; `main` and `heldout` batches |
| `collapse.py` | the $M=1$ and $M=D$ ends of the family (Proposition BR(ii)), 12/12 |
| `hofour.py` | the held-out Fourier clause, full $k$-range (my size guard had skipped it) |
| `signtest.py` | P6: the $\Delta$ sign bias at $10^k$ against size-matched random $Y$ |
| `bulk_1e8.json`, `bulk_1e10.json`, `bulk_randY.json`, `bulk_heldout.json`, `collapse.json`, `hofour.json`, `signtest.json` | raw records |

Reproduce: `(ulimit -v 1500000; timeout 580 nice python3 -I bulk.py main)` then
`bulk.py heldout`, `collapse.py`, `hofour.py`, `signtest.py`. Needs numpy, scipy, sympy
(`/home/bas/praime/.venv/bin/python`). No scratch files outside this folder; runtime a
few minutes in total.

## Verdict

**Closed as an independent escape, relocated, not shut.** Above the balance point bulk
repair equals computing $\Delta$ exactly, and $\Delta$ is a quadratic congruence in a
short interval — the section 285/289 object, equivalent to a class number at $d=2$ — so
the hatch reduces to (H1)/(H2) of section 298 rather than adding a new route. The two
mechanisms that would have been new are dead on measurement: $S$ is Fourier-structureless
(ratio to a random subset $0.99$–$1.03$, held out $0.9990$) and its elements are isolated
(runs$/|S|$ median $1.0000$). **No lower bound $c(S)\ge|S|$ is proved**, and none is
claimed; the barrier case is exactly as strong as it was, with the hole located.

## Failed clauses

- **P5 (sign)**: frac$(\Delta>0)=0.3740$ at $10^8$ against a registered $[0.4,0.6]$;
  $0.4116$ at $-3.28\sigma$ on a dedicated 345-pair run.
- **P6 refuted, and with it my own explanation**: a size-matched random $Y$ with *more*
  divisors ($96$ vs $81$) biases the opposite way, $+1.82\sigma$. $\Delta$ has a
  $Y$-dependent sign bias of order one that $d(Y)$ does not explain. Too small to give
  the per-piece value ($|\Delta|\approx10$), so the verdict stands, but the clause failed.
- Process: the held-out Fourier clause was skipped by my own $\ell\le30\,000$ guard and
  rerun separately; the held-out $Y$ coincides with section 314's, a seed convention, so
  it is not independent of that section's run.

## Open, for whoever takes this next

- $\Delta$ is the two-sided discrepancy of a quasi-rotation with step $\{Y/x_0^2\}$. Its
  $Y$-dependent sign bias is unexplained and is the one measurable structure found here.
- A lower bound for computing $\Delta$ would close the hatch properly; nothing in this
  note forbids a non-enumerative method.

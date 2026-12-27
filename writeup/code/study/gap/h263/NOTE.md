# h263 — idea 40: the complexity class of $\pi(x)$

Fork note. Registered before any run or search: `PREDICTION.txt`, `REGISTERED.sha256`.
Verdict written before the held-out run: `VERDICT_BEFORE_HELDOUT.txt`.
Scripts: `p1p3.py` (P1, P3, P4's interval identity), `heldout.py` (H1 plus one unregistered extra).
Data: `p1p3.json`, `heldout.json`. All counts are exact integers; no floats anywhere.

The clause under test, verbatim from idea 40:

> Kills it: the input has only $\log x$ bits of freedom, too little to encode a hard
> instance; this is probably provably the wrong frame, and proving that is itself the
> result (nature of the obstruction).

**Verdict in one line.** The idea's proposal is *logically sound* — a completeness result
would give exactly the conditional lower bound the project wants — but its stated killer is
**false and empty**, and the frame nonetheless fails, for a provable reason the idea does not
name: a parsimonious reduction into $\pi$ would itself be a prime locator of the project's
own target strength (the self-defeat theorem). No points; 49 and 50 unmoved; one paragraph
for the barrier paper, with a theorem in it.

## What was run

| check | scope | result |
|---|---|---|
| P1 accepting-path count $=\pi(x)$ | $44$ instances, $x < 2^{12}$ | $0$ mismatches |
| P3 formula with exactly $k$ solutions | $154$ trials, $\ell \le 16$ | $0$ failures |
| P4 interval identity $\pi(x)=k \iff p_k \le x < p_{k+1}$ | $5$ points at each $k \le 400$ ($2000$) | $0$ failures |
| H1 (held out) P3 at $\ell = 18, 20$ | $10$ trials, $5$ random $k$ each | $0$ failures |
| extra (unregistered) yes-instances of $L_\pi$ | $n \le 14$ | ratio to $2^n$ doubles per $n$: not sparse |

The last row is the Berman–Mahaney check: the number of yes-instances of
$L_\pi=\{(x,k):\pi(x)\ge k\}$ with both components below $2^n$ is
$3, 15, 55, 192, 651, 2248, 7743, 27116, 95939, 343656, 1240053, 4512735, 16544959$ for
$n = 2..14$, i.e. of order $4^n/n$ — superpolynomial in $n$. So $L_\pi$ is **not sparse**
and not tally, and the Berman–Mahaney route the idea gestures at ("unary-ish") does not
apply at all.

## The five load-bearing statements

1. **$\pi \in \#\mathrm P$ exactly** (*proved*), not merely $\mathrm{FP}^{\#\mathrm P}$: the
   NDTM guesses $y < 2^n$, accepts iff $2 \le y \le x$ and $y$ is prime (AKS, poly time);
   accepting paths $=\pi(x)$. The witness is one $n$-bit integer; only their *number* is
   exponential, which is what $\#\mathrm P$ counts. Hence $L_\pi \in \mathrm{PP}$ and window
   parity $\in \oplus\mathrm P$.
2. **The killer clause is empty** (*proved*): under binary encoding every language over
   $\{0,1\}$ *is* a set of integers, so "the input is a number, not a circuit" constrains
   nothing. Factoring is a one-number input and is believed hard. The missing ingredient is
   not bits.
3. **The frame is sound** (*standard*): $\mathrm{FP} = \#\mathrm P$ iff $\mathrm P = \mathrm{PP}$,
   and $\mathrm{PH} \subseteq \mathrm P^{\#\mathrm P}$ (Toda), so $\#\mathrm P$-hardness of
   $\pi$ under poly-time Turing reductions plus $\pi \in \mathrm{FP}$ would give
   $\mathrm{PH} = \mathrm P$. A completeness result *would* deliver the desired conditional
   lower bound. "Probably provably the wrong frame" is false as stated.
4. **Self-defeat theorem** (*proved*, the real obstruction): a poly-time parsimonious
   many-one reduction $g$ with $\pi(g(\varphi)) = \#\varphi$ yields a poly$(\log k)$-time map
   $k \mapsto x_k$ with $\pi(x_k) = k$, hence $p_k \le x_k < p_{k+1}$ and an interval
   $(x_k, x_{k+1}]$ holding exactly one prime — a sieve-free localisation of $p_{k+1}$,
   unconditionally. Generic form: it holds for the counting function of **any** fixed set
   with poly-time membership that is infinite (so the counting function is onto).
5. **Expansion price** (*proved*, quantitative): if $\#\mathrm{SAT}$ on $m$ variables Turing-reduces
   to $\pi$ with queries of $\le cm$ bits in $2^{o(m)}$ time and queries, then $\#\mathrm{SAT}$
   runs in $2^{cm/2+o(m)}$ (Lagarias–Odlyzko, $x^{1/2+o(1)}$), so counting SETH forces
   $c \ge 2 - o(1)$: the reduction must output $x \ge 4^{m(1-o(1))}$. The exact threshold is
   $c \ge 1/\theta$ for a $x^{\theta+o(1)}$ algorithm ($\theta = 1/2$ gives $2$, the
   combinatorial $\theta = 2/3$ gives $3/2$). **Mild, not a kill**: $\pi(4^m) \gg 2^m$.

## Clauses

All eight registered clauses held, including the held-out H1 ($0/10$). Two went against the
brief's framing rather than for it: **P2 refutes the idea's own killer**, and **P5 holds but
does not kill** — I registered it as a barrier and it prices at a satisfiable level.
One refinement was found during the work and was **not** registered: the correct diagnosis of
what the parity version lacks is a *combinatorial dimension*, not bits (see the section).

## Owed

- The $c \ge 1/\theta$ bound assumes the reduction itself runs in $2^{o(m)}$ and makes
  $2^{o(m)}$ queries; a reduction with $2^{\Omega(m)}$ queries escapes it. Not tightened.
- Counting SETH is used in the form "for every $\varepsilon>0$ there is $k$ with $\#k$-SAT not
  in $O(2^{(1-\varepsilon)m})$" (*recall*, Dell–Husfeldt–Marx–Taslaman / Curticapean–Marx);
  the statement was reconstructed, not read off a source in this run.
- The self-defeat theorem covers parsimonious many-one reductions. Non-parsimonious many-one
  and Turing reductions are **not** blocked by it; for those only the mild P5 price applies.
  That gap is the only opening left in the frame and it is where any future attempt must go.

## 325. Referee of Theorem SS (section 314): **minor revision** — parts (i) and (iii) hold and are section 293's, part (ii) is exact **in the mean over $Y$ only** and rests on the theorem's own object, the balance point survives my attempt to break it, and the near-divisors are **clustered, not Poisson** (h281, adversarial referee, own code and own seed $31415926$; [`../gap/h281/NOTE.md`](../gap/h281/NOTE.md), `ref.py`, `ref_main.json`, `ref_heldout.json`)

Theorem SS is about to anchor the barrier paper (section 323), and the project's practice is one adversarial referee with its own implementation first. Eight objections were registered and hashed before any check; **seven dispositions matched the registration, O2 did not**. No h270 code was reused. **Verdict: minor revision** — no step of the proof is wrong, two statements overreach, and one credit is misassigned.

**O8 upheld — Proposition R1 (exact, proved), which replaces part (ii)'s heuristic.** For $M \ge 2$ at most one $n$ per $x$ has $x \mid Y+n$ with $|n| < x/M$, so
$$|\mathrm{ND}(Y,M)| \;=\; \sum_{|n| \le A/M}\#\{x : x \mid Y+n,\ M|n| < x \le A\} \qquad\textbf{exactly},$$
**0 failures of 6** — $(10^8, M=32)$ $743 = 743$, $(10^8, M=100)$ $225 = 225$, both again at $Y = 10^8$ itself, and held out at $(10^{13}, M=10^5)$: $79 = 79$ and $197 = 197$. **This is what part (ii) actually needs:** the divisor counts of the integers $Y+n$ in prescribed ranges over a window of length $2A/M$ around $Y$ — *the shell of a longer window, which is the very object the theorem is about*. So (ii) is **not a fixable gap**: proving it needs the information Theorem SS identifies as the obstruction. Unconditionally one gets the upper bound $|\mathrm{ND}(Y,M)| \le \sum_{|n|\le A/M}d(Y+n) \ll (A/M)Y^{o(1)}$; the **lower** bound, the direction the cost floor needs, is pointwise equivalent to equidistribution of $Y \bmod x$ and is unavailable at an individual $Y$.

**O1 upheld in substance; my own band failed.** Measured $\bigl(|\mathrm{Shell}(Y,A/M)|/|\mathrm{ND}(Y,M)|\bigr)/(1+\ln(M/2))$, medians over 12 random $Y$:

| $Y$ | $M=32$ | $100$ | $316$ | $1000$ |
|---|---|---|---|---|
| $10^8$, random | $0.9902$ | $0.9853$ | $\mathbf{0.8909}$ | $\mathbf{0.7914}$ |
| $10^8$ itself | $0.9081$ | $0.9492$ | $\mathbf{0.6290}$ | $\mathbf{0.3344}$ |
| $10^{10}$, random | $0.9989$ | $0.9934$ | $1.0111$ | $0.9524$ |
| $10^{13}$, random (held out) | $1.0040$ | $1.0020$ | $1.0142$ | $1.0291$ |

The section's boxed "**exactly**" is therefore an **average over $Y$**, and the section never says what its $\mathbb E[\cdot]$ is an expectation over. **My registered band $[0.85,1.15]$ for random $Y$ failed at $10^8$** ($0.891$, $0.791$): the cause is finite size, not divisor-richness — $2A/M$ is only $20$ at $10^8, M=1000$ — so I registered one source of deviation and there are two. At the held-out scale, where the counts are large, the constant is good to $3\,\%$, which is the real evidence for it. $\mathrm{ND}/(2A/M)$ reaches $\mathbf{3.150}$ at $Y = 10^8, M = 1000$, the divisor-richness the section itself flagged.

**Consequence beyond the section.** An averaged floor has pointwise deficits, so today's section 311 result — the realised $\min_M[M+|\mathrm{ND}(Y,M)|]$ dipping below $2\sqrt2 Y^{1/4}$ at a majority of individual $Y$ with deficit $O(Y^{-1/8})$ — is **the expected behaviour of ND3, not an anomaly**. The two sections are consistent once the expectation is named; neither says so.

**O2 withdrawn — my expectation was wrong, and the balance point is sharp pointwise.** On the full integer $M$-grid, $H^{\ast}/(Y^{1/4}/\sqrt2)$ has median $1.0679$, IQR $[0.990, 1.145]$ at $10^8$ and median $1.0071$, IQR $[0.966, 1.083]$ at $10^{10}$; held out $0.9796, 0.9758, 1.0369$ — all inside my own $\pm15\,\%$ falsifier. The boundaries are not competitive, by exact count: at one $Y \approx 1.25\cdot10^8$, $\mathrm{cost}(M=1) = 12540$ and $\mathrm{cost}(M=A) = 12557$ against a floor of $316.7$. One caveat, not an objection: the integer argmin **ties** at $4$ values of $M$ at one $Y$ ($3$ at one held-out $Y$), so "nowhere else" is right about the location, not about uniqueness of the minimiser.

**O5 upheld and strengthened: the near-divisors are clustered, not Poisson.** $\mathrm{Var}/\mathrm{mean}^2$ of the gaps, by octave in $\gamma = Y/x^2$:

| | overall | $\gamma=1$ | $4$ | $16$ | $64$ |
|---|---|---|---|---|---|
| $10^8$, $M=32$ | $0.74$–$0.83$ | $0.697$ | $0.780$ | $0.675$ | $0.894$ |
| $10^{10}$, $M=32$ | $0.93$–$1.05$ | $1.029$–$1.283$ | $0.83$–$0.89$ | $0.65$–$0.76$ | $0.71$–$0.99$ |
| **$10^{13}$, $M=32$ (held out)** | $\mathbf{1.565}$–$\mathbf{1.596}$ | $\mathbf{1.853}$–$\mathbf{1.892}$ | $1.511$–$1.667$ | $1.136$–$1.212$ | $0.764$–$0.784$ |
| $10^{13}$, $M=100$ (held out) | $1.040$–$1.077$ | $1.267$–$1.365$ | $0.918$–$0.957$ | $0.704$–$0.730$ | $0.775$–$0.831$ |

The effect is **monotone in $\gamma$ wherever it appears and grows with $Y$ at fixed $M$**: section 314 saw $1.486$ at this scale and called it "located, not established"; the octave gradient here is clean and systematic. It touches **only part (v)** — clustering leaves the mean density $2/M$ untouched, so (ii) and (iv) stand — but "the gaps are those of a Poisson process" is wrong at $10^{13}$. The correct statement is constant *intensity* with clustered *spacings*, concentrated where $Y/x^2 \approx 1$, which is the three-distance structure of section 285 item 4 seen in the gap law. (Different object from section 316's per-piece $S$, which that section found Fourier-structureless; no contradiction, and worth one line only.)

**O6 withdrawn.** Mean gap within $10\,\%$ of $M/2$ at random $Y$ at all three scales ($0.933$–$1.115$, $0.952$–$1.002$, $1.003$–$1.012$). The $10^k$ small-gap excess is confirmed independently: gap-$1$ counts at $\mathbf{1.94}$, $\mathbf{5.17}$ ($10^8$, $M = 32, 100$) and $\mathbf{2.93}$ ($10^{10}$, $M=100$) times Poisson, against $0.21$–$1.82$ at random $Y$.

**O7 upheld — priority inside our own log.** Part (i) **is** section 293 item 3's Theorem ND2, stated there in the same words and proved with $0$ failures of $104400$; both size formulas of part (ii), including the overcount $1+\ln(M/2)$ "confirmed to $1\,\%$ over four decades of $M$", are also in 293 item 3, under the heading "*Sizes, derived and then measured*". Section 314's "section 293's measured overcount, **here derived rather than fitted**" therefore misdescribes 293. What 314 genuinely adds: the explicit density argument, the window-coordinate reading $H^{\ast} = Y^{1/4}/\sqrt2$, and the forbids/permits analysis.

**O4 withdrawn.** The model qualifiers are present throughout ("Inside the approximate-and-round model", "within the model", "in the model", "not a reduction" twice). Exactly one sentence is unqualified and it is the one I named in advance: (iii)'s "*Resolving a window of length $h$ therefore requires $M \ge \sqrt Y/h$*", which does not follow from the duality alone — the duality is about the set, and "resolving" imports the model's one-unit charge.

**O3 upheld — the sentence that was to become the paper's thesis.** Branch 2 is permitted, is *not* a recursion, and by section 314's **own failed P6** is cheaper than the $Y^{1/3}$ baseline at every $Y$ below $\approx10^{20}$; the claim holds only for a *polylogarithmic target cost*. Two further routes sit outside the theorem rather than being forbidden by it — the decision form (304) and the parity form (136) change the **object**, and (iv) is explicitly about *exact parity*. And section 316's Theorem BR has since removed the output-size justification for the one-unit-per-point charge branch 1 rests on, which 314 lists as owed (b). **Amended thesis sentence:**

> *Within the approximate-and-round model of section 286, Proposition 3, and for a polylogarithmic target cost, the only escape the theorem permits is exactness, not finer approximation — branch 2 terminates but pays $\sqrt Y/h$, which beats the $Y^{1/3}$ baseline only above $Y \approx 10^{20}$.*

**Fixes for section 314** (not applied — it is h270's): (1) name the expectation in (ii) as an average over $Y$, cite Proposition R1, and state that proving it needs the theorem's own object; (2) credit 293 item 3 for (i) and the size formulas; (3) qualify (iii)'s "resolving" sentence; (4) the amended thesis sentence above; (5) part (v): "constant intensity with clustered spacings", quoting $1.60$ and $1.89$; (6) add the consistency remark linking the averaged floor to section 311's pointwise deficit.

**My own wrong expectations, four.** O2 outright (the balance point is sharp, not scattered); O1's registered band $[0.85,1.15]$ (fails at $10^8$ for two $M$, for a reason I had not registered); O1(b)'s "$10^k$ below $0.80$ at both scales" (true at $10^8$, false at $10^{10}$ and $10^{13}$); and O5's strength (I expected a mild located effect and found a factor $1.6$–$1.9$). Held-out predictions (a)–(e), written before the run, all held.

Score **47**, unmoved: a referee pass. The substantive change is that **part (ii), ND3 and hence the per-piece floor are average-over-$Y$ statements**, which the barrier paper must say, and which retrospectively explains section 311's pointwise deficit.

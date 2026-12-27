# Referee of Theorem SS (section 314) — h281

Adversarial referee, own implementation (`ref.py`), own seed **31415926**, no h270 code
reused. Objections registered in `PREDICTION.txt` (sha256 in `REGISTERED.sha256`) before any
check; verdict hashed in `VERDICT_BEFORE_HELDOUT.txt` before the held-out 10^13 run.

## Verdict: MINOR REVISION

Parts (i) and (iii) are correct and unconditional. Part (ii) is correct **in the mean over Y
and not pointwise**, and the section never says what its expectation is over. Part (iv)'s
balance point survives my attempt to break it — my own objection O2 was wrong. The
"exactly one escape" sentence needs two qualifiers. Priority inside the project's own log is
misstated: part (i) is section 293's Theorem ND2 and both size formulas of (ii) are already
in 293 item 3.

## Dispositions

| # | objection | disposition |
|---|---|---|
| O1 | (ii) is not a theorem; the expectation is undefined | **upheld** (my own band failed, see below) |
| O2 | the crossover is only an averaged interior optimum | **withdrawn — my expectation was wrong** |
| O3 | "exactly one escape" false as literally stated | **upheld** (wording) |
| O4 | reduction-vs-necessity silently upgraded | **withdrawn** (exactly one unqualified sentence, the one I named in advance) |
| O5 | top-octave over-dispersion | **upheld and strengthened** |
| O6 | constant intensity 2/M | **withdrawn** |
| O7 | priority: (i) and (ii) are already section 293 item 3 | **upheld** |
| O8 | an exact divisor identity exists, so (ii) need not be heuristic | **upheld** |

Seven of eight dispositions matched my registration; O2 did not.

## O8 and O1: what part (ii) really rests on

**Proposition R1 (exact, proved).** For `M >= 2`, at most one `n` per `x` satisfies
`x | Y+n` with `|n| < x/M`, so

    |ND(Y,M)|  =  sum over |n| <= A/M of  #{ x : x | Y+n,  M|n| < x <= A }   exactly.

Verified: **6 of 6**, 0 failures — `(10^8, M=32)` 743=743, `(10^8, M=100)` 225=225, the same
two at `Y=10^8` itself (702, 243), and held out at `10^13, M=10^5` (79=79 and 197=197).

This replaces (ii)'s heuristic by an identity and shows exactly what the density `2/M`
needs: the divisor counts of the integers `Y+n` in prescribed ranges, over a window of
length `2A/M` around `Y`. **That is the shell of a longer window — the very object Theorem
SS is about.** So (ii) is not a fixable gap: proving it requires the information the theorem
identifies as the obstruction. What *is* provable unconditionally is the upper bound
`|ND(Y,M)| <= sum_{|n|<=A/M} d(Y+n) << (A/M) Y^{o(1)}`; the matching **lower** bound, which is
the direction the cost floor needs, is pointwise equivalent to equidistribution of `Y mod x`
and is not available for an individual `Y`.

Measured `rel = (|Shell(Y,A/M)|/|ND(Y,M)|) / (1+ln(M/2))`, medians over 12 random `Y`:

| Y | M=32 | 100 | 316 | 1000 |
|---|---|---|---|---|
| 10^8, random | 0.9902 | 0.9853 | **0.8909** | **0.7914** |
| 10^8 itself | 0.9081 | 0.9492 | **0.6290** | **0.3344** |
| 10^10, random | 0.9989 | 0.9934 | 1.0111 | 0.9524 |
| 10^10 itself | 0.9699 | 0.9828 | 0.9434 | 0.9065 |
| 10^13, random (held out) | 1.0040 | 1.0020 | 1.0142 | 1.0291 |
| 10^13 itself | 0.9946 | 0.9860 | 0.9592 | 0.9134 |

**My own registered band failed.** I predicted random `Y` inside `[0.85,1.15]` at every `M`
and both scales; at `10^8` the medians are 0.891 and 0.791. The cause is finite size, not
divisor-richness: `2A/M` is only 20 at `10^8, M=1000`. So the deviation has two sources and I
registered only one. At the held-out scale, where the counts are large, the constant is good
to 3 % — which is the evidence that `1+ln(M/2)` is right **asymptotically and in the mean**.
`ND/(2A/M)` at `Y=10^k` reaches **3.150** (`10^8, M=1000`), the divisor-richness the section
itself flagged.

**Consequence beyond the section.** If (ii) and hence ND3 hold only in the mean over `Y`,
then today's section 311 (h267) finding — the realised `min_M[M+|ND(Y,M)|]` dipping below
`2 sqrt2 Y^{1/4}` at a majority of individual `Y`, deficit `O(Y^{-1/8})` — is not an anomaly
but the expected pointwise behaviour of an averaged floor. The two sections are consistent
once the expectation is named.

## O2: withdrawn, the balance point is sharp pointwise

I expected the argmin to scatter. It does not. `H*/(Y^{1/4}/sqrt2)` on the **full integer
M-grid**: median 1.0679, IQR [0.990, 1.145] at `10^8`; median 1.0071, IQR [0.966, 1.083] at
`10^10`; held out 0.9796, 0.9758, 1.0369. All inside my own +-15 % falsifier, so O2 is
withdrawn. The boundaries are not competitive, by exact count: at one `Y ~ 1.25*10^8`,
`cost(M=1) = 12540` and `cost(M=A) = 12557` against a floor of 316.7. One caveat only, not an
objection: the integer argmin **ties** at 4 values of `M` at one `Y` (3 at one held-out `Y`),
so "nowhere else" is right about the location and not about uniqueness of the minimiser.

## O5: upheld and strengthened — near-divisors are clustered, not Poisson

`Var/mean^2` of the gaps, my own code:

| | overall | gamma=1 | 4 | 16 | 64 |
|---|---|---|---|---|---|
| 10^8, M=32 | 0.74–0.83 | 0.697 | 0.780 | 0.675 | 0.894 |
| 10^10, M=32 | 0.93–1.05 | 1.029–1.283 | 0.83–0.89 | 0.65–0.76 | 0.71–0.99 |
| **10^13, M=32 (held out)** | **1.565–1.596** | **1.853–1.892** | 1.511–1.667 | 1.136–1.212 | 0.764–0.784 |
| 10^13, M=100 (held out) | 1.040–1.077 | 1.267–1.365 | 0.918–0.957 | 0.704–0.730 | 0.775–0.831 |

The effect is real, **monotone in gamma at every scale where it appears**, and it **grows with
Y at fixed M** — at `10^13, M=32` the gaps are over-dispersed by a factor 1.6 overall and 1.9
at the top octave. Section 314 reported 1.486 at this scale and called it "located, not
established"; my independent run reproduces it and shows the octave gradient cleanly, so it
is systematic rather than a fluctuation. It touches **only part (v)**: the mean density `2/M`
is unaffected by clustering, so (ii) and (iv) stand. But part (v)'s wording — "the gaps are
those of a Poisson process" — is wrong at `10^13`; the correct statement is constant
**intensity** with clustered **spacings**, concentrated where `Y/x^2 ~ 1`.

## O6: withdrawn

Mean gap within 10 % of `M/2` at random `Y` at all three scales (0.933–1.115 at `10^8`,
0.952–1.002 at `10^10`, 1.003–1.012 held out), so the constant-intensity half is right. The
`10^k` small-gap excess is confirmed independently: gap-1 counts at **1.94, 5.17** (`10^8`,
M=32/100) and **2.93** (`10^10`, M=100) times Poisson, against 0.21–1.82 at random `Y`.

## O7: upheld — priority inside the log

Part (i) is **section 293 item 3's Theorem ND2**, stated there in the same words and proved
with 0 failures of 104400. Both size formulas of part (ii), including the overcount
`1+ln(M/2)` "confirmed to 1 % over four decades of M", are also in 293 item 3, under the
heading "**Sizes, derived and then measured**". Section 314's "section 293's measured
overcount, here derived rather than fitted" therefore misdescribes 293, which states the
formulas and claims a derivation. What 314 genuinely adds is the explicit density argument,
the window-coordinate reading `H* = Y^{1/4}/sqrt2`, and the forbids/permits analysis.

## O4: withdrawn

The qualifiers are present throughout — "Inside the approximate-and-round model" in (v),
"within the model" in Forbids, "in the model" in (iv), "not a reduction" twice. Exactly one
sentence is unqualified, and it is the one I named in advance: (iii)'s "*Resolving a window of
length h therefore requires M >= sqrt Y/h*". This does not follow from the duality alone —
the duality is a statement about the set, and "resolving" imports the model's one-unit charge.

## O3: upheld — the "one escape" sentence

Branch 2 is permitted and is *not* a recursion, so it escapes the Forbids clause; by the
section's **own failed P6** it is cheaper than the `Y^{1/3}` baseline at every `Y` below
`~10^20`. The claim is defensible only for *polylogarithmic target cost*. Two further routes
sit outside the theorem rather than being forbidden by it: the decision form (304) and the
parity form (136) change the **object**, and (iv) is explicitly about *exact parity*. And
section 316's Theorem BR has since removed the output-size justification for the
one-unit-per-point charge that branch 1 rests on, which the section lists as owed (b).

## Fixes (not applied — section 314 is h270's)

1. Part (ii): state that `E[.]` is an average **over Y**, that the constant is exact in the
   mean and not pointwise, and cite Proposition R1 as the exact form. Add: proving it
   requires divisor counts of the integers near `Y`, i.e. the theorem's own object.
2. Part (i) and the size formulas: credit section 293 item 3 (Theorem ND2) and change "here
   derived rather than fitted" to name what 314 adds.
3. (iii): qualify "Resolving ... requires M >= sqrt Y/h" as model-relative.
4. The thesis sentence, amended: *"Within the approximate-and-round model of section 286,
   Proposition 3, and for a polylogarithmic target cost, the only escape the theorem permits
   is exactness, not finer approximation — branch 2 terminates but pays sqrt(Y)/h, which
   beats the Y^{1/3} baseline only above Y ~ 10^20."*
5. Part (v): replace "Poisson process" by "constant intensity with clustered spacings", and
   quote `Var/mean^2 = 1.60` (overall) and `1.89` (top octave) at `10^13, M=32`.
6. Add the consistency remark linking the averaged floor to section 311's pointwise deficit.

## Expectations of mine that were wrong

- **O2**: I predicted the balance point scatters pointwise; it is sharp (IQR inside +-15 % at
  both scales). Withdrawn.
- **O1's quantitative band**: I registered random-`Y` `rel` inside `[0.85,1.15]` at every `M`;
  it fails at `10^8` for `M=316` (0.891) and `M=1000` (0.791), because `2A/M` is small there.
  The objection stands on its substance, the clause as I wrote it does not.
- **O1(b)'s second half**: I predicted `10^k` below 0.80 at both scales; true at `10^8`
  (0.334, 0.629), false at `10^10` (lowest 0.907) and at `10^13` (lowest 0.913).
- **O5's strength**: I expected a mild located effect; the held-out scale shows a factor 1.6–1.9.

Files: `ref.py`, `ref_main.json`, `ref_heldout.json`, `PREDICTION.txt`, `REGISTERED.sha256`,
`VERDICT_BEFORE_HELDOUT.txt`. Held-out `Y` values 17506597547069, 16542886121647,
17938183175189 (seed 31415926, stated in advance, distinct from h270's and h272's).

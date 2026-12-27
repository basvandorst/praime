# h234 — assembling the barrier paper (idea 46)

Written 27 Dec 2026, 00:43–01:05 UTC. Task: assemble
[`../../notes/PAPER_BARRIER_27DEC.md`](../../notes/PAPER_BARRIER_27DEC.md) from sections 247–276 of
`notes/GAP_25DEC.md`. No new measurements; every number cited to its section; every claim checked
against the section the directive cited before being written down.

## 1. What I re-derived myself

`check.py` (sympy, exact rationals):

| quantity | result |
|---|---|
| $T(d,1)$ | $1/2$ for every $d$ (confirms 273's decisive row) |
| $T(d,1/2)$ vs $(d+3)/(2(2d+3))$ | identical |
| table at $C=1/2$ | $2/5, 5/14, 1/3, 7/22, 4/13, 3/10, 5/17, 11/38$ |
| $c^{\ast\ast}(d) = 2(d-1)/(3d-1)$ | $0, 2/5, 1/2, 6/11, 4/7, 10/17, 3/5, 14/23 \to 2/3$ |
| $c^{\ast}(d) = (2d-1)/(3d)$ | $1/3, 1/2, 5/9, 7/12$ (272's superseded requirement) |
| divided difference of $Y/t$ | $(-1)^{d+1}Y/\prod t_i$ exact for $d = 1,2,3,4$, general nodes |
| $\int_0^1 u^{d+1}$ | $1/4$ at $d=2$, $1/5$ at $d=3$ |
| $\zeta(2)/(2\pi^2)$ | $1/12$ |
| $C_d$, $4e$ | $5.656854, 6.603854, 7.228816$; $10.873127$ |

`check2.py`:

- Theorem C (275) as an algebraic identity: residual **0** symbolically. Confirms "true and vacuous".
- Proposition 8's bracket: $\theta$-average exactly $1$ at $\ell = 5, 10$, from $\int_0^1 B_2 = 0$ termwise.
- Class-number identity (265): **156 of 156** pairs $(p,a)$, $p \equiv 3 \bmod 4$ in $[7,400)$, $a \in \{1,2,3,5\}$,
  zero failures, with $h(-p)$ from Dirichlet's character sum — independent of h222's reduced-form count.
- $x\,A_2^{1/3} = Y^{1/3}$ with $A_2 = Y/x^3$: identity (270's pinning).

Everything the directive listed as verified in the main session reproduced here.

## 2. Claims I did **not** carry as stated

1. **"$K_0$ appears as the price in five coordinates (234, 248, 251 as corrected, 254, 256)."** Two of
   the five do not survive their own chain. Section 251's variance-identity form was **disproved** by 253
   (true $v = 0.1604 \pm 0.0011$, and the "match with $K_0$" shown to be the identity restated, hence
   circular); section 256's $\omega(\log K_0)$ *target* was superseded by 269/276, which put the run bound at
   $\Theta(\mu)$ with no logarithm left. 251's header does retain a non-circular deficit of $1.15\,Y^{1/6}$,
   but counting it beside 234 and 248 risks double-counting the same input. The paper therefore says
   "several independent coordinates — 234, 248, 254" and states 251's retirement explicitly. **This is the
   one place where the directive's material list overstates what its sections support.**
2. **"The fragments' sub-null cancellation is manufactured by the fragment/bulk cut."** That is section
   274's own wording, refuted by 275 ($|2P|$ only $0.006$–$0.286$ of the deficit): the sub-null is a genuine
   property of the population, unusable because the population is light. The directive's material list
   already carried 275's version; the paper uses it and notes the correction.
3. **The $1/\ell$ sign-bias law and its constant $0.137$** (274 item 3): dead by Lemma S and Q6 (275).
   Not used anywhere in the paper, including as a measured curiosity, and listed under Corrections.
4. **Section 264's run law $\ell^{1/3}$**: two-population artefact (267). Excluded, listed in Corrections.
5. **"The three faces of the obstruction"** as a quotation from section 136 (sharpness of the hull,
   exactness of the near-divisors, non-analyticity of the parity). I did not read 136 in this fork, so I did
   not attribute a list to it; §1 of the paper states the three faces in the paper's own terms (size,
   exactness, every-$Y$) and ties each to the propositions below it. If 136's triple is wanted verbatim,
   that paragraph needs one more read.
6. **Idea 50's self-similarity** is carried as **heuristic** with an explicit "not proved on 26 December".
   The only datum bearing on it is 272's Jaccard measurement, which supports self-similarity of the *class*
   and not of the instance — I said exactly that rather than letting the idea read as a result.
7. **Any claim that degree $\ge 4$ wins.** 273 refused to assemble it (missing polylog degree-$\ge4$
   primitive, and location at $\ell^{\le 6/11}$ against complete locators costing $\ge\ell$); the paper keeps
   that refusal and the reason.

## 3. Status tags used, and the two soft spots

Tags are **proved / derived / measured / classical / heuristic / recall**. Two statements carry a status
weaker than their prominence might suggest, and the paper says so in place:

- **$w_{\rm frag} \to 1$** (276): derived, but with one *measured* input (the bulk bracket's $k_b^{-1/2}$
  decay, flat to $2.2$ %, underived) and with the *direction* resting on two-sided orders for
  $N_{\rm frag}, \ell_{\rm frag}$ that 269 proves only as caps. Both caveats are in the paper's §5.4.
- **Proposition 2** is derived plus measured, not proved: the fraction $1/(d+2)$ is the expectation of a
  straddling event under a uniform model of the fractional part, confirmed to three digits at $d = 2,3$ and
  held out at $d = 4$. Worth upgrading to a proof — it is the statement that invalidated four accountings.

## 4. Name clashes fixed

Sections 261 and 270 both call their main result "Theorem 1", and 266's "Theorem L" is false while 275's
"Theorem C" is true-and-vacuous. In the paper they are Proposition 1 (model lower bound, 261),
Proposition 4 (domain pinning, 270), Proposition 10 (Theorem C, 275), with Theorem L appearing only in
Corrections. Lemma S keeps its name since it appears only there.

## 5. What the paper says is left

For 49: nothing in the linearising architecture, by Propositions 3 and 4; the open object is a
*non*-linearising locator for a degree-$\ge3$ piece beating $\ell^{1/2}$ against a $\Theta(\ell)$ gap
alphabet, plus a polylog degree-$\ge4$ exponential-sum primitive that does not exist in this repository's
reach. For 48: the size is already there ($Y^{-0.14}$ below $\mu$ on three data sets); what is missing is a
sign statement, since Proposition 8 forces the second moment and Proposition 9 makes the moment cap sharp
for every coefficient-blind method. The two non-coefficient-blind candidates named by the chain are the
window parity of point 49 and the rank-two input.

## 6. Scope note

One thing outside this fork's task, recorded and not pursued: Proposition 2's mismatch fraction makes the
*definition* of a piece an exactness condition rather than an accuracy condition, which is likely to apply
to any "approximate then correct" counting method in the literature, not only to this ladder. If that is
right it belongs in the paper's introduction as a general remark, but it needs a prior-art check first and
no network was available here.

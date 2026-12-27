# h311 — revision 6 of the barrier paper (section 356)

**Task.** Produce revision 6 from revision 5, applying §§350–355. A drafting and repair pass: no new
mathematics is mine, except the three corrections to §350's arithmetic (CHECKS6 C5, C8), the
$\varepsilon < 1/6$ threshold for K″ (C3), the $10^{14}$ check of $I_1$ (C4), and the third scale for
Conjecture RL1 (C9).

**Files.**

| file | what it is |
|---|---|
| [`PAPER_BARRIER_REV6.md`](PAPER_BARRIER_REV6.md) | the revision, 1913 lines from revision 5's 1539 |
| [`CHANGES6.md`](CHANGES6.md) | eleven changes with forcing sections; the revision-1-to-6 table; contradictions found; what my directive got wrong |
| [`CHECKS6.md`](CHECKS6.md) | 9 of 9 checks in exact arithmetic, and the list of what is quoted rather than rebuilt |
| [`chk6.py`](chk6.py), [`chk6.out`](chk6.out) | the symbolic checks (C1–C7) |
| [`im.py`](im.py) | $I_1/Y^{1/4}$ at $10^{12}$ and $10^{14}$ from exact residues |
| [`k1.py`](k1.py) | $K_1$ and $\sum\lVert\gamma\rVert$ at three scales, for RL1's rate |
| [`rendercheck.py`](rendercheck.py) | revision 5's math-span scan, re-run: 0 bad rows |
| [`PREDICTION.txt`](PREDICTION.txt), [`REGISTERED.sha256`](REGISTERED.sha256) | registered before reading the sections in depth and before any run |

**The headline.** Theorem N does not consume the pointwise K′ that revision 5 installed four hours
earlier; it consumes a **mean square per octave** (K″), which is strictly weaker. And the part of the
statement that is a *theorem* had never been in the paper: the full interval satisfies the bound
provably, by the second-derivative test at $y = m$. **The whole difficulty is the indicator $1_N$.**

**What I corrected in my own draft.** §355 landed mid-draft and showed the constant $1.4$ is a genuine
$+40\%$ **off-diagonal** excess against a null of $1$ — the diagonal alone gives exactly $M|N|$ —
rather than the Rayleigh restatement §350 gives for it. My first draft had repeated §350's framing and
called it "a prediction, not an excess". Withdrawn in five places. §354 then **located** the excess in
cross-passage pairs at $d^{\ast} = 0.74\ell$, and proved that **no counting argument can reach K″**.

**Registered clauses.** P1d holds (a sibling forced a substantive change: both did). P5 holds — my
directive's claim that revision 5 inherited revision 3's header problem is **false**. P2 holds (one
directive item misdescribed, not two or more). P3 holds with the caveat it predicted: the K″ arrow
needs a threshold §350 does not state. P4 holds (0 bad renderer rows inherited, 0 introduced).
**P1a was wrong in the useful direction** — I gave $0.15$ to §354 proving K″, and it returned an
impossibility for a whole family of proofs instead, which I had not listed.

**Process.** The log had a sibling's uncommitted §355 in it when I first went to append; I waited and
re-checked rather than staging, so no sibling's text is in my commit. §§354 and 355 both landed before
I committed and both are folded in. I stayed in `h311` throughout and touched no other fork's folder.
`notes/PAPER_BARRIER_27DEC.md` and `notes/PLAN_GAP_25DEC.md` are Bas's and are untouched.

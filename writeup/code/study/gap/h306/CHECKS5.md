# Revision 5 — re-derivations

Exact rationals and `sympy` where exactness is claimed; `mpmath` at 30 digits only for decimal
display. Run: `python3 -I chk5.py` ([`chk5.py`](chk5.py)), output [`chk5.out`](chk5.out).
Renderer scan: `python3 -I rendercheck.py PAPER_BARRIER_REV5.md` ([`rendercheck.py`](rendercheck.py)).

**Rebuilt here (my own derivation, not read off a section):**

| | claim | result |
|---|---|---|
| **C1** | the chain closes iff $\varepsilon < 1/12$ | $\tfrac13-\tfrac14 = \tfrac1{12}$ in exact rationals. **This is the revision's one new finding** and it is a one-line check that §347's own phrasing fails. |
| **C2** | $100^{-1/12}$ | $0.681292069057961$; agrees with §347's $0.6813$ |
| **C3** | the $Y^{-1/12}$ law at **both** steps, not one | $10^{-1/12} = 0.82540$ vs measured $0.78827$ (**$-4.5$ %**); $100^{-1/12} = 0.68129$ vs $0.66494$ (**$-2.4$ %**). §347 quotes only the second step. |
| **C4** | $g(c) = 1-4/c+2/c^2+2/c^3$, its critical point and exact minimum | $c^{\ast} = (1+\sqrt7)/2$; minimum $= \tfrac{67}{27}-\tfrac{28}{27}\sqrt7 = -0.2622606189$ — the exact form, where §344 gives only the decimal (agrees with revision 4) |
| **C5** | no block reaches $-1/2$ | `solve(g + 1/2 < 0)` returns `False`: **no $c$ at all**, so the statement needs no range restriction |
| **C6** | Corollary B's moments, **integrated from the band's measure** rather than read off §342 | $\mathbb E\beta = 1/2$, $\mathbb E\beta^2 = 7/24$, $6\cdot\tfrac7{24}-6\cdot\tfrac12+1 = -\tfrac14$, all exact |
| **C7** | §347's Rayleigh comparison | $\sqrt{\ln2000/\ln100} = 1.2847$ against measured $1.318$, $+2.6$ % — as §347 states |
| **C8** | where K fails in $m$ | $|m| > Y^{(1/12-\delta)/\delta}$; at $\delta = 1/12$ this is $Y^0 = O(1)$ |
| **C9** | revision 3's header | `grep -c "revision 3"` = **0**; it reads "Proposed revision 2" |
| **C10** | renderer | **0** table rows where math crosses a cell boundary (revision 4's eight inherited ones stay fixed) |

**One clause of mine failed, by my own arithmetic.** I registered (P4) that both consecutive ratios of
$W/Y^{1/3}$ would sit within 5 % of $100^{-1/12}$. The first step is $10^9 \to 10^{10}$ — **one**
decade, whose prediction is $10^{-1/12} = 0.8254$, not $100^{-1/12}$. Against the wrong target it is
$+15.7$ % off and reads as a failure; against the right one it is $-4.5$ % and the law holds at both
steps. The fault is mine and is the same family the project keeps logging: *a quantity compared
against a scale asserted from its shape instead of derived.* Corrected in C3, and the corrected
version is what the paper states.

**Quoted, labelled as their sections', not rebuilt here:** §347's $|T_m|$ medians, flatness ratios,
$m^{\ast}$, $S/G$, the weight-collapse table, the $|T_1|$ suppression and the block/$Y$ figures (I did
not rebuild `passlib.py` or the harmonic run); §343's exponent-pair arithmetic and TV table (rebuilt
in revision 4's `CHECKS4.md`); §345's $0.246671637$ (rebuilt in revision 4); §340's exponents.

**Not checked and flagged in the paper:** $K_1/\Sigma\lVert\gamma\rVert \to 1$ (measured from above,
unproved); K$'$ itself, which nothing here proves.

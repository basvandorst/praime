# Applies referee findings 1, 2, 4, 5 to KNOTS_23DEC.md and RESULT_n7_exact.md (run from the repo root).
# Each replacement asserts uniqueness; nothing is written if one fails.
p='writeup/code/study/notes/KNOTS_23DEC.md'; s=open(p).read()
reps=[
 (r"and the orthogonality regime $d < n$ gives about $-n\log q$.", r"and the orthogonality regime $d \le 2$ gives exactly $-q^n/(I_n - 1) \approx -n$ (for odd prime $n$; corrected after referee, see the end of this section)."),
 (r"| 3 | | | $-5.79$ | $-3.86$ |", r"| 3 | | | $-3.86$ | $-3.86$ |"),
 (r"| 5 | $-7.76$ | $-5.17$ |", r"| 5 | $-5.17$ | $-5.17$ |"),
 (r"$n = 3$: $-4.01, -3.21, -0.45, -0.45$; $n = 5$: $-6.27, -5.02,", r"$n = 3$: $-3.21, -3.21, -0.45, -0.45$; $n = 5$: $-5.02, -5.02,"),
 (r"and the orthogonality fall-off ($-3$ to $-4$, toward $-n\log q$) from $p/k = q$ on.", r"and the orthogonality fall-off ($-3$ to $-4$, to the exact floor $-q^n/(I_n-1) \approx -n$ at $d \le 2$) from $p/k = q$ on. *(The $d = 1$ column was first printed with $\#g_1 = q - 1$; corrected to $\#g_1 = q$ after referee: the $d = 1$ and $d = 2$ values are equal.)*"),
 (r"+ O(q^{-4}) + \frac{\tau(q)}{q^6}(1 + O(1/q)).$$", r"+ O(q^{-4}) + \frac{\tau(q)}{q^7}(1 + O(1/q)).$$"),
 (r"($\tau(3)/3^6 = 0.35$ against $2/3 + 2/9 + 4/27 = 1.04$ at $n = 5$)", r"(at $n = 5$, $q = 3$ the exact modular part of $f$ is $0.16$ against a smooth part $1.16$; corrected after referee, an earlier line had $\tau(3)/3^6 = 0.35$)"),
 (r"+ \frac{\tau(q)}{q^9} + \frac{2a_{18}(q)}{q^{12}} + \dots$$", r"+ \frac{\tau(q)}{q^8} + \frac{2a_{18}(q)}{q^{11}} + \dots$$"),
 (r"only $\tau$ and $a_{18}$ survive, both at relative order $q^{-5/2}$ below the leading $2/q$.", r"only $\tau$ and $a_{18}$ survive, both of absolute order $q^{-5/2}$ (relative order $q^{-3/2}$ below the leading $2/q$; corrected after referee)."),
 (r"modular terms enter at relative order $q^{-5/2}$ and never touch $c_1, c_2, c_3$.", r"modular terms enter at absolute order $q^{-3/2}$ ($n = 5$: $\tau/q^7$) and $q^{-5/2}$ ($n = 7$), i.e. between the $c_1$ and $c_2$ terms, resp. between $c_2$ and $c_3$; they are not powers of $q$ and leave the integer coefficients as defined, but they are larger than the $c_3/q^3$ term at $n = 7$."),
 (r"Checked exactly on all 10 cases ($q = 3, 5, 7$; $n = 3..7$).", r"Checked exactly on the ten enumerated cases ($q = 3$: $n = 3..7$; $q = 5$: $n = 3..5$; $q = 7$: $n = 3, 4$)."),
 (r"($4$ universal plus the $q^{-2}$ correction of the genus-$(n-3)/2$ family, e.g. $\varepsilon_{5,6} = -3/7 - 2/(7q^2) + \dots$ at $n = 7$)", r"($4$ universal; at $n = 3$ the extra $1$ is the normalisation $q^2/(I_3 - 1) = 3/q + 3/q^3 + \dots$; at $n = 7$ the extra $2$ is read from the closed form of $\Pi(7,6)$ as $\varepsilon_6 = -3/7 - 2/(7q^2) + \dots$, not checkable on the raw $\varepsilon_6$, where the modular terms dominate)"),
]
for a,b in reps:
    assert s.count(a)==1, a[:60]
    s=s.replace(a,b)
s=s.rstrip('\n')+"\n\n*Referee (loop 111, own code: Euler-criterion enumeration, own $\\tau$ and $a_{18}$, Weyl grid).* Confirmed: the per-pair sum rule on 209464 ordered pairs ($q = 3, 5, 7, 11$ at $n = 3$; $q = 3$ at $n = 5$), the corollary at $q = 3, 5, 7, 11$, Theorem 3 at 14 primes (also valid at $q = 3$), Theorem 5 at 6 primes, the Lemma for $G \\le 3$, the Katz–Sarnak values and the universal series, and the Rains attribution (Corollary 1.6 of arXiv math/0008079: $p \\ge 2n+1$; at $p = 2n$ an $O^+(3)$ block remains, so the Lemma's $n = 2G$ case is a real addition). Corrected above: the powers of $q$ on the modular terms (Theorems 3 and 5, loop 104, readout paragraph), the $d = 1$ column of the loop-102 table ($\\#g_1 = q$), the orthogonality floor ($-n$, not $-n \\log q$), the $c_3$ explanation at $n = 3$. Still to tidy: the derivation text of Theorem 4 should go through the sum rule (Theorem 2$'$), since the $A(d)$ are dominated by the square terms $q^i\\Pi(n,0)$ that cancel; and $c_g(n) = O(q)$ holds for prime $n$ ($O(q^{n/3})$ for composite odd $n$, still lower order). Report and scripts: [`knots/fq_selfdual/referee/`](../knots/fq_selfdual/referee/). *(checked)*\n"
open(p,'w').write(s)
p2='writeup/code/study/knots/fq_selfdual/n7/RESULT_n7_exact.md'; t=open(p2).read()
a="- Modular part: tau(q)/q^9 (1 + O(1/q)) + 2 a18(q)/q^12 (1 + O(1/q)), both O(q^{-7/2}) by Deligne."
assert t.count(a)==1
t=t.replace(a,"- Modular part: tau(q)/q^8 (1 + O(1/q)) + 2 a18(q)/q^11 (1 + O(1/q)) (denominator degree 12), both O(q^{-5/2}) by Deligne. (Powers corrected after referee; an earlier line had q^9, q^12, q^{-7/2}.)")
open(p2,'w').write(t)
print('applied')

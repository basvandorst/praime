# The parity of the number of irreducible factors of composed polynomials in characteristic 2

Draft, 2026-12-17. Merged from `x2_parity/THEOREM.md` (X2), the referee corrections `x2_parity/THEOREM_CORRECTIONS_20261217.md` (X3), and the night log `NIGHT.md` (entries W3b, W6a, W10b, W11, X2, X3). Items marked **[check]** could not be confirmed from those sources and need verification before submission.

---

## Abstract

Let $q$ be a power of $2$, let $\lambda$ be the Liouville function of $\mathbb F_q[t]$, and let $L\in\mathbb F_q[x]$ be monic of degree $d$ with $L'\neq 0$. In characteristic $2$ the derivative is a square, $L'=A^2$; put $a=\deg A$ and $R(t)=\operatorname{Res}_x(A(x),L(x)-t)$, a polynomial of degree $a$ whose roots are the critical values of $L$. We prove that for every monic $F\in\mathbb F_q[t]$ of degree $k$ coprime to $R$,
$$\lambda(F(L))=\lambda(F)^d\,\chi\bigl(k\,b_0+b_1\,s(F)+\ell(F'/F \bmod R^2/\operatorname{rad}R)\bigr),$$
where $\chi=(-1)^{\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}}$, $s(F)$ is the sum of the roots of $F$, $b_0,b_1\in\mathbb F_q$ and $\ell$ is an $\mathbb F_q$-linear form, all depending only on $L$. Equivalently, $F\mapsto\lambda(F(L))\lambda(F)^d$ is a quadratic character of the ray class group of $\mathbb F_q[t]$ of modulus $R^2\infty^2$. The proof combines Berlekamp's characteristic-2 discriminant, a norm correspondence, the residue theorem, Artin–Schreier reduction over $\mathbb F_q$-irreducible factors of $R$, and a valuation bound at infinity. We show that $b_1=0$ whenever $4a+2>d$ (in particular for all odd $d$), compute $b_1$ when $d=4a+2$, show that critical values all of whose critical points are tame do not contribute to the modulus, and give a criterion for ramification at wild critical values. Corollaries: an explicit law when $L'$ is constant; $\lambda(F(L))=+1$ for all $F$ when $L$ is an $\mathbb F_2$-affine linearized polynomial of degree $\ge 8$; a characterisation of the $L$ for which the sign depends on $\deg F$ only (geometric monodromy in $A_d$); exact vanishing of the associated character sums with a sharp onset; and a Chebotarev constant for the density of irreducible values $P(L)$. The odd-$q$ analogue, a Jacobi-symbol law modulo the discriminant, is included and is known in substance. All statements were tested by computer over $\mathbb F_2,\mathbb F_4,\mathbb F_8,\mathbb F_{16}$ (and $\mathbb F_3,\mathbb F_5,\mathbb F_7$ for the odd analogue) with zero failures among the registered predictions that follow from the theorems.

---

## 1. Introduction

### 1.1 The question

For a squarefree polynomial over a finite field, the parity of the number of irreducible factors is the sign of the Frobenius permutation of its roots. In odd characteristic this sign is read off from the discriminant (Stickelberger; rediscovered by Swan), and for a composition $F(L)$ the discriminant factors through $\operatorname{disc}(F)^d$ and a resultant of $F$ with the discriminant of $L(x)-t$. This gives a Jacobi-symbol law in $F$ (Theorem 3 below), which we regard as known in substance (Section 8).

In characteristic $2$ every discriminant is a square and carries no parity information. Berlekamp [Be76] replaced it by an Artin–Schreier invariant $\beta(f)$, and Carmon [Ca15, eq. (2.6)] restated the result as $\mu(F)=(-1)^{\deg F}\chi_2(\mathrm{Berl}\,F)$. The question addressed here is what $\lambda(F(L))$ looks like as a function of $F$ in characteristic $2$, for a fixed $L$.

### 1.2 Results in brief

The answer (Theorem 2) is that, after removing the trivial factor $\lambda(F)^d$, the sign is a quadratic character of a ray class group of $\mathbb F_q[t]$, of modulus $R^2\infty^2$, where $R$ is the critical-value polynomial of $L$. Unlike in odd characteristic, the character is wild: it can depend on $F'/F$ modulo $R^2/\operatorname{rad}R$ and, at infinity, on the second coefficient $s(F)$. Theorem 1 gives the same law as a trace (equivalently, a residue sum) of Berlekamp's invariant $B(t)=\beta(L(x)-t)$. Refinements (a)–(d) locate the conductor: the infinity part disappears when $4a+2>d$, its coefficient is $l_{d/2}^{-2}$ when $d=4a+2$, tame critical values drop out of the modulus, and a critical value carrying a single wild critical point of ramification index $2$ is always ramified. Five corollaries follow:

* **GL$_q$** ($L'$ constant): $\lambda(F(L))=\lambda(L)^{k+1}\lambda(L+s(F))$, and $a\mapsto\lambda(L)\lambda(L+a)$ is an additive character of $\mathbb F_q$.
* **AL$_q$**: $\lambda(F(L))=+1$ for every $F$ when $L$ is an $\mathbb F_2$-linearized polynomial plus a constant of degree $\ge 8$, for every even $q$.
* **TB**: the sign depends on $\deg F$ only if and only if the geometric monodromy group of $L(x)-t$ lies in $A_d$, if and only if the reduced Berlekamp invariant is constant.
* **S**: the character sums $\sum\lambda(F(L))\lambda(F)^d$ over $F$ coprime to $R$ vanish exactly from an explicit degree on.
* **I**: conditional on the predicted sign, the density of irreducible $P(L)$ is $c/d$, with an explicit group-theoretic constant $c$ (typically $c=2$).

### 1.3 Related work

* **Berlekamp's discriminant.** [Be76] proves the parity criterion in characteristic $2$ via $\beta(f)$; [Ca15, (2.2)–(2.3), (2.6)] restates it and describes $\beta(f)=\xi(f)/\operatorname{disc}(f)$ with $\xi$ polynomial in the coefficients. Carmon uses it to prove Chowla's conjecture over $\mathbb F_q[t]$ in characteristic $2$ in the large-$q$ limit; fixed-$q$ statements are not covered there.
* **Möbius and characters on special families.** Sawin and Shusterman [SS22] show, in odd characteristic, that the Möbius function restricted to certain special subspaces of $\mathbb F_q[T]$ can be mimicked by Dirichlet characters. Their Remark 1.10 leaves the extension to characteristic $2$ open ("It would be interesting to see whether our results can be extended to characteristic 2"). Theorem 2 is an exact characteristic-2 statement of a related flavour for the multiplicative family $\{F(L)\}$; we do not claim it answers their remark.
* **Prime specialization and Bateman–Horn in characteristic $p$.** Conrad, Conrad and Gross [CCG08] study corrected Bateman–Horn constants in positive characteristic, where Möbius parity of specialised polynomials is periodic and produces a correction factor (their Thm 5.12 and Def. 6.1, as summarised in the night log W9a entry; example $X^8+t^3$). Corollary I is a Bateman–Horn-type corrected density for the composition family; the precise relation to [CCG08] has not been worked out **[check]**.
* **Parity for composite polynomials.** Kim and Koepf [KK10] prove results on discriminants of compositions and the resulting parity of the number of irreducible factors. **We could not read the full text (paywall).** The Mathematical Reviews summary (MR2610704) says they use Stickelberger's theorem via "either the discriminant of the given polynomial or the discriminant of its lift to the integers"; the second method is the one used in characteristic $2$, and the reference list includes characteristic-2 papers. We therefore cannot exclude that [KK10] covers special cases of our characteristic-2 results, and we cannot confirm the night log's impression that it treats odd characteristic only **[check]**. The chain rule for resultants of McKay–Wang [MW89] is the discriminant-of-composition ingredient for Theorem 3.
* **Odd characteristic, iterates.** Gómez-Pérez, Nicolás, Ostafe and Sadornil [GNOS] use resultants and Stickelberger's theorem to study stability (irreducibility of all iterates) of polynomials over $\mathbb F_q$, $q$ odd; this is the odd-$q$ mechanism of Theorem 3 applied to iterates.
* **Linearized compositions.** The factorization of $f(L(x))$ for linearized $L$ is studied by Reis [Re18] (degree distribution of the irreducible factors); the night log W9a entry also names Long–Vaughan (1974) **[check: full reference]**. AL$_q$ uses only that Frobenius acts affinely on the roots. Swan-type results for binomials and trinomials in odd characteristic are in Hanson–Panario–Thomson [HPT] **[check: publication data]**, and recursive factor counts for rational transformations in Schulz [Sc23] **[check: publication data]**.
* **Alternating monodromy in characteristic 2.** Abhyankar–Ou–Sathaye [AOS94, (2.27)–(2.28)] give Galois groups in $A_n$ for characteristic-2 trinomials, which supplies examples for Corollary TB.

**Novelty statement.** The ingredients (Berlekamp's discriminant, the norm correspondence, the residue theorem, Artin–Schreier reduction, inertia groups) are standard, and reading the parity of the number of primes above $P$ as the sign of Frobenius is classical. In the sources searched (Section 1.3; X2's literature check, NIGHT.md 08:32 and W9a 04:44) no statement of the characteristic-2 composition law in the form of Theorem 2 was found, nor GL$_q$, Refinements (a)–(d), Corollary S, the constant in Corollary I, or the TB criteria. AL$_q$'s ingredients are classical. With [KK10] unread, this is a provisional statement.

### 1.4 Provenance

The laws were first found experimentally over $\mathbb F_2$ (night run W3b: $\lambda(F(t^2+t))$ depends on the second coefficient of $F$; for $L'=1$ the sign depends only on $\deg F$ and one further coefficient of $F$ (the night log says "top coefficient"; by GL$_q$ it is $s(F)$, the coefficient of $t^{k-1}$); additive $L$ of degree $\ge 8$ always gives $+1$). They were then proved for $L'=1$ by a valuation argument (W6a) and generalised to even $q$ and nonconstant $L'$ (W10b). An independent referee (W11) confirmed both arguments, located a gap in W10b's folding step, corrected the AL threshold and contributed Refinement (a). X2 produced the version on which this paper is based; a second referee (X3) found no mathematical error but required five statement fixes, all incorporated here (Section 11).

---

## 2. Setting and notation

Throughout, $q=2^r$, $\mathbb F_q\subset\overline{\mathbb F}_q$, and:

* $\lambda(f)=(-1)^{\Omega(f)}$ is the Liouville function of $\mathbb F_q[t]$ (or $\mathbb F_q[x]$): $\Omega$ counts prime factors with multiplicity, $\lambda(c)=1$ for constants. $\lambda$ is completely multiplicative.
* $\chi(x)=(-1)^{\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(x)}$ for $x\in\mathbb F_q$.
* For monic $F$ of degree $k$, $s(F)$ is the coefficient of $t^{k-1}$; in characteristic $2$ it equals the sum of the roots of $F$.
* $L\in\mathbb F_q[x]$ is monic of degree $d\ge1$ with $L'\ne0$. In characteristic $2$, $L'$ is a square: $L'=A^2$, $a:=\deg A$, so $2a\le d-1$, with equality iff $d$ is odd. Uniquely $L=E^2+xA^2$.
* The **critical-value polynomial**
$$R(t):=\operatorname{Res}_x\bigl(A(x),L(x)-t\bigr)=\operatorname{lc}(A)^d\prod_{A(c)=0}\bigl(L(c)-t\bigr),\qquad \deg R=a.$$
  For a monic irreducible $\pi\mid R$ let $\mu_\pi=v_\pi(R)$, and
$$M:=R^2/\operatorname{rad}(R)=\prod_{\pi\mid R}\pi^{2\mu_\pi-1}.$$
  If $R$ is squarefree, $M=R$. If $A$ is constant ($a=0$), $R$ is a nonzero constant and $M=1$.
* A **critical point** is a root $c\in\overline{\mathbb F}_q$ of $A$, of multiplicity $m_c$; its critical value $L(c)$ is a root of $R$. Its ramification index is
$$e_c=\operatorname{ord}_{x=c}\bigl(L(x)-L(c)\bigr)=\min\{j\ge1:(D_jL)(c)\ne0\},$$
  with $D_j$ the $j$-th Hasse derivative. Since $\operatorname{ord}_c L'=2m_c$, either $e_c=2m_c+1$ (odd: $c$ is **tame**) or $e_c$ is even and $e_c\le 2m_c$ ($c$ is **wild**). For $m_c=1$: $c$ is tame iff $(D_2L)(c)=0$, and $D_2L=E'^2+xA'^2$.
* **Berlekamp's invariant** of a separable $f=\prod_{i=1}^n(x-x_i)$ over a field of characteristic $2$:
$$\beta(f)=\sum_{i<j}\frac{x_ix_j}{(x_i+x_j)^2}.$$
  Put $B(t):=\beta(L(x)-t)\in\mathbb F_q(t)$ (symmetric in the roots).
* For monic $F$ coprime to $R$ define
$$\varepsilon(F):=\lambda(F(L))\,\lambda(F)^d .$$
* $F'/F \bmod N$ denotes $F'F^{-1}$ in $\mathbb F_q[t]/(N)$ when $F$ is a unit modulo $N$.

---

## 3. Statements

**Theorem 1 (trace and residue form; corrected).** For every monic $F\in\mathbb F_q[t]$ coprime to $R$,
$$\varepsilon(F)=\chi\Bigl(\sum_{F(\alpha)=0}B(\alpha)\Bigr)\qquad\text{(roots counted with multiplicity)},\tag{T}$$
and equivalently
$$\lambda(F(L))=\lambda(F)^d\,\chi\Bigl(\sum_{v\in\{\infty\}\cup\{R=0\}}\operatorname{Res}_v\Bigl(B(t)\,\frac{F'(t)}{F(t)}\,dt\Bigr)\Bigr),$$
the sum running over the point $\infty$ and all zeros of $R$ in $\overline{\mathbb F}_q$, that is, over all poles of $B\,F'/F\,dt$ other than the roots of $F$.

*Remark.* The residue at $\infty$ cannot be omitted, even when $B$ has no pole there. For $q=2$, $L=x^3$, $F=t+1$: here $B=1$ (constant, no poles), $F(L)=(x+1)(x^2+x+1)$, $\varepsilon(F)=(+1)(-1)^3=-1$, while a sum over the poles of $B$ alone would be empty and predict $+1$. The residue of $dt/(t+1)$ at $\infty$ equals $1$ in characteristic $2$ and gives the correct $\chi(1)=-1$. (Correction 1 of X3; see Section 11.)

**Theorem 2 (character form).** There are $b_0,b_1\in\mathbb F_q$ and an $\mathbb F_q$-linear form $\ell$ on $\mathbb F_q[t]/(M)$, depending only on $L$, such that for every monic $F$ of degree $k$ coprime to $R$
$$\lambda(F(L))=\lambda(F)^d\,\chi\bigl(k\,b_0+b_1\,s(F)+\ell(F'/F\bmod M)\bigr).$$
Equivalently, $\varepsilon$ depends on $F$ only through $\deg F$, $s(F)$ and $F\bmod R^2$, and is a character of the ray class group of $\mathbb F_q[t]$ of modulus $R^2\cdot\infty^2$.

The constants are explicit: write the Artin–Schreier-reduced form of $B$ (Section 5, Step 4) as
$$\widetilde B=b_0+b_1t+\sum_{\pi\mid R}h_\pi,\qquad h_\pi=\sum_{\substack{e\text{ odd}\\ e\le 2\mu_\pi-1}}\frac{u_{\pi,e}}{\pi^{e}},\quad \deg u_{\pi,e}<\deg\pi;$$
then $\ell(G)=\sum_{\pi\mid R}\ell_\pi(G)$ with $\ell_\pi(G)=\sum_{\pi(\gamma)=0}\operatorname{Res}_\gamma(h_\pi\,G\,dt)$. Let $j_\pi\in\{0,1,3,5,\dots\}$ denote the exact pole order of $h_\pi$ at $\pi$ ($j_\pi=0$ iff $h_\pi=0$).

**Coprimality is essential.** Without $\gcd(F,R)=1$ the sign is in general not a function of $(\deg F,s(F),F\bmod R^2)$: in a test of $40$ random $L$ over $\mathbb F_2$ with $a\ge1$, $34$ showed $F$ with the same data and different signs (X3, `noncoprime.py`, seed 1213; Correction 5).

**Refinements.**

* **(a)** If $4a+2>d$ then $b_1=0$. In particular $b_1=0$ for every odd $d$.
* **(b)** If every critical point above the roots of $\pi$ is tame, then $h_\pi=0$; hence Theorem 2 holds with $M$ replaced by
$$M_{\rm wild}:=\prod_{\pi\ \text{wild}}\pi^{2\mu_\pi-1},$$
  the product over those $\pi$ for which some critical point above a root of $\pi$ is wild.
* **(c)** If $d=4a+2$ then $b_1=l_{2a+1}^{-2}\ne0$, where $l_{2a+1}$ is the coefficient of $x^{2a+1}=x^{d/2}$ in $L$.
* **(d)** If some critical value $\gamma$, a root of $\pi\mid R$, has exactly one wild critical point above it and that point has $e=2$, then $h_\pi\ne0$ and $\chi\circ\ell_\pi\circ\operatorname{dlog}$ is a nontrivial character of $(\mathbb F_q[t]/\pi^{2\mu_\pi})^\times$; so $\varepsilon$ is ramified at $\pi$, with conductor exponent $j_\pi+1\ge2$.

---

## 4. Three lemmas

**Lemma 4.1 (Berlekamp [Be76]).** Let $f$ be separable of degree $n$ over $\mathbb F_Q$, $Q$ a power of $2$, with $r$ irreducible factors. Then $(-1)^r=(-1)^n(-1)^{\operatorname{Tr}_{\mathbb F_Q/\mathbb F_2}(\beta(f))}$.

*Proof.* Put $\delta=\sum_{i<j}x_i/(x_i+x_j)$. In characteristic $2$,
$$\delta^2+\delta=\sum_{i<j}\frac{x_i^2+x_i(x_i+x_j)}{(x_i+x_j)^2}=\sum_{i<j}\frac{x_ix_j}{(x_i+x_j)^2}=\beta(f).$$
A permutation $\sigma$ of the roots replaces the term of the pair $\{i,j\}$ by itself or by itself plus $1$ (since $x_j/(x_i+x_j)=x_i/(x_i+x_j)+1$), the latter exactly for the pairs it inverts; so $\delta^\sigma=\delta+[\sigma\text{ odd}]$. Hence the Frobenius is even iff $\delta\in\mathbb F_Q$ iff $y^2+y=\beta(f)$ is solvable in $\mathbb F_Q$ iff $\operatorname{Tr}_{\mathbb F_Q/\mathbb F_2}\beta(f)=0$. A permutation with $r$ cycles on $n$ points has sign $(-1)^{n-r}$. $\square$

**Lemma 4.2 (Artin–Schreier invariance).** Let $y\in\mathbb F_q(t)$ have poles only at zeros of $R$ and at $\infty$, and let $F$ be monic coprime to $R$. Then $\chi\bigl(\sum_{F(\alpha)=0}(y(\alpha)^2+y(\alpha))\bigr)=1$.

*Proof.* $y$ is regular at the roots of $F$; $z:=\sum_{F(\alpha)=0}y(\alpha)$ lies in $\mathbb F_q$ because the multiset of roots is Galois-stable. In characteristic $2$, $\sum(y(\alpha)^2+y(\alpha))=z^2+z$, and $\operatorname{Tr}_{\mathbb F_q/\mathbb F_2}(z^2+z)=0$. $\square$

**Lemma 4.3 (dlog lemma; X3).** Let $\pi\mid R$ with $h_\pi\ne0$, of top (odd) pole order $j=j_\pi$ and leading numerator $u_j:=u_{\pi,j}\not\equiv0\bmod\pi$. Put $R_\pi:=\prod_{\pi''\mid R,\ \pi''\ne\pi}\pi''^{\mu_{\pi''}}$. For $c\in\mathbb F_q[t]$ let $G_c:=1+c\,\pi^{j}R_\pi^2$. Then $G_c$ is a unit modulo $R$, $\ell_{\pi''}(G_c'/G_c)=0$ for every $\pi''\ne\pi$, and
$$\ell(G_c'/G_c)=\ell_\pi(G_c'/G_c)=\operatorname{Tr}_{\mathbb F_\pi/\mathbb F_q}\bigl(c\,R_\pi^2\,u_j\bmod\pi\bigr),\qquad \mathbb F_\pi=\mathbb F_q[t]/(\pi).$$
In particular there is $c$ with $\chi(\ell(G_c'/G_c))=-1$, so $\chi\circ\ell\circ\operatorname{dlog}$ is nontrivial on $(\mathbb F_q[t]/R^2)^\times$, and already on its $\pi$-component.

*Proof.* $G_c\equiv1$ modulo every prime factor of $R$, so it is a unit. In characteristic $2$, $(R_\pi^2)'=0$, so $G_c'=(c\pi^j)'R_\pi^2$ is divisible by $\pi''^{2\mu_{\pi''}}$ for each $\pi''\ne\pi$, whence $G_c'/G_c\equiv0\bmod\pi''^{2\mu_{\pi''}-1}$ and $\ell_{\pi''}(G_c'/G_c)=0$. At $\pi$: $G_c^{-1}\equiv1\bmod\pi^j$ and, $j$ being odd, $(c\pi^j)'=c'\pi^j+c\pi^{j-1}\pi'$, so $G_c'/G_c\equiv c\,R_\pi^2\,\pi^{j-1}\pi'\bmod\pi^j$. Since $\operatorname{Res}_\gamma(h_\pi G\,dt)$ depends only on $G\bmod(t-\gamma)^j$, and in $h_\pi\cdot cR_\pi^2\pi^{j-1}\pi'$ only the term $e=j$ has a pole, namely $c R_\pi^2u_j\,\pi'/\pi$, we get $\ell_\pi=\sum_{\pi(\gamma)=0}(cR_\pi^2u_j)(\gamma)$, since $\pi$ is separable and $\operatorname{Res}_\gamma(\pi'/\pi\,dt)=1$. That is the stated trace. As $R_\pi^2u_j$ is a unit in $\mathbb F_\pi$ and the trace form of $\mathbb F_\pi/\mathbb F_2$ is nondegenerate, some $c$ gives $\operatorname{Tr}_{\mathbb F_\pi/\mathbb F_2}=1$. $\square$

(The corrections file states the lemma in one line, with $F=1+c\pi^j$; the factor $R_\pi^2$ is added here to kill the other components.)

---

## 5. Proof of Theorems 1 and 2

**Step 1 (Berlekamp parity for one prime).** This is Lemma 4.1.

**Step 2 (norm).** Let $P\in\mathbb F_q[t]$ be monic irreducible of degree $m$, coprime to $R$; let $\alpha$ be a root and $Q=q^m$, so $\mathbb F_q[t]/(P)\cong\mathbb F_Q$ via $t\mapsto\alpha$. Since $\mathbb F_q[x]=\mathbb F_q[t][x]/(L(x)-t)$ is free over $\mathbb F_q[t]$,
$$\mathbb F_q[x]/(P(L(x)))\;\cong\;\mathbb F_q[x]\otimes_{\mathbb F_q[t]}\mathbb F_q[t]/(P)\;\cong\;\mathbb F_Q[x]/(L(x)-\alpha)$$
as $\mathbb F_q[x]$-algebras. $L(x)-\alpha$ is separable iff it has no common root with $L'=A^2$ iff $R(\alpha)\ne0$, which holds because $P\nmid R$. Hence both algebras are reduced, $P(L)$ is squarefree, and its irreducible factors (maximal ideals) correspond bijectively to the irreducible factors of $L(x)-\alpha$ over $\mathbb F_Q$; equivalently, to the primes of $\mathbb F_q(x)$ above $(P)$ in $\mathbb F_q(x)/\mathbb F_q(t)$, $t=L(x)$. So $\Omega(P(L))=r$, the number of irreducible factors of $L(x)-\alpha$ over $\mathbb F_Q$. By Lemma 4.1 with $n=d$,
$$\lambda(P(L))=(-1)^d\chi\bigl(\operatorname{Tr}_{\mathbb F_Q/\mathbb F_q}B(\alpha)\bigr)=(-1)^d\chi\Bigl(\sum_{P(\alpha')=0}B(\alpha')\Bigr).$$
Equivalently, $\varepsilon(P)=\operatorname{sgn}(\mathrm{Frob}_P)$, the sign of the Frobenius of $\mathbb F_Q$ on the $d$ roots of $L(x)=\alpha$. Since $\lambda(P)^d=(-1)^d$ and $\lambda$, hence $\varepsilon$, is completely multiplicative, we obtain (T) for every monic $F=\prod P^{e_P}$ coprime to $R$.

**Step 3 (poles at the roots of $R$).** $\beta(f)=\xi(f)/\operatorname{disc}(f)$ with $\xi$ a polynomial in the coefficients of $f$ ([Be76]; [Ca15, (2.2)–(2.3)]). For $f=L(x)-t$, monic in $x$, in characteristic $2$:
$$\operatorname{disc}(f)=\prod_i f'(x_i)=\prod_iA(x_i)^2=\operatorname{Res}_x(L-t,A)^2=R(t)^2$$
up to a nonzero constant. So $B\in\mathbb F_q[t,1/R]$, with a pole of order at most $2\mu_\pi$ at each root of $\pi\mid R$.

**Step 4 (Artin–Schreier folding over $\mathbb F_q$-irreducible factors).** By Lemma 4.2, $B$ may be replaced in (T) by any $\widetilde B$ with $B-\widetilde B=y^2+y$, $y\in\mathbb F_q(t)$ having poles only at zeros of $R$ and at $\infty$. Fix $\pi\mid R$ irreducible; $\mathbb F_\pi=\mathbb F_q[t]/(\pi)$ is perfect. Write the principal part of $B$ at $\pi$ as $\sum_{e\le2\mu_\pi}u_e/\pi^e$ with $\deg u_e<\deg\pi$. If the highest order present is even, $e=2f$, choose $w$ with $\deg w<\deg\pi$ and $w^2\equiv u_e\bmod\pi$, and subtract $(w/\pi^f)^2+w/\pi^f$. This $y=w/\pi^f$ is admissible; since $w^2=u_e+\pi v$ with $\deg v<\deg\pi$, the subtraction removes the order-$2f$ term and creates only terms of lower order at $\pi$, regular elsewhere and vanishing at $\infty$. Repeating from the top down, for every even order and every $\pi$, gives
$$\widetilde B=b_0+b_1t+\sum_{\pi\mid R}h_\pi,\qquad h_\pi=\sum_{e\text{ odd}\le2\mu_\pi-1}u_e/\pi^e,$$
where $b_0+b_1t$ is the polynomial part of $B$ (unchanged by folding, by Step 5 of degree $\le1$). Equivalently, folding commutes with $\operatorname{Gal}(\overline{\mathbb F}_q/\mathbb F_q)$, so it can be carried out over $\mathbb F_q$. (An earlier draft, W10b's `proof.txt`, folded at roots $\gamma$ of $R$ that need not lie in $\mathbb F_q$; this is the gap flagged by W11, closed by folding over $\mathbb F_q$-irreducible factors.)

**Step 5 (valuation bound at infinity).** Let $K=\mathbb F_q((1/t))$, $v(1/t)=1$, and let $x_1,\dots,x_d$ be the roots of $L(X)=t$ in a splitting field, with $v$ extended; $v(x_i)=-1/d$. Fix $x=x_i$. The differences $z_j=x_j-x$ are the roots of
$$g(z)=\frac{L(x+z)-L(x)}{z}=\sum_{j=0}^{d-1}c_jz^j,\qquad c_j=(D_{j+1}L)(x),$$
with $v(c_j)\ge-(d-1-j)/d$, $c_{d-1}=1$, $c_0=L'(x)=A(x)^2$, $v(c_0)=-2a/d$. For a root $z$, $c_0=\sum_{j\ge1}c_jz^j$ gives some $j\ge1$ with
$$v(z)\le\frac{v(c_0)-v(c_j)}{j}\le\frac{d-1-2a-j}{dj}\le\frac{d-2-2a}{d},$$
the last step because $d-1-2a\ge0$, so $j=1$ dominates. Hence every summand of $B$ satisfies
$$v\Bigl(\frac{x_ix_j}{(x_i+x_j)^2}\Bigr)\ge-\frac2d-\frac{2(d-2-2a)}{d}=-\frac{2d-2-4a}{d}>-2.$$
Since $B\in\mathbb F_q(t)$, $v(B)$ is an integer, so $v(B)\ge-1$: the polynomial part of $B$ is $b_0+b_1t$. If $4a+2>d$, the bound exceeds $-1$, so $v(B)\ge0$ and $b_1=0$. This proves Refinement (a) for $4a+2>d$, and for odd $d$ in particular, since then $2a=d-1$. Integrality is essential: single summands can have valuation below $-1$, e.g. $-5/3$ for $L=x^6+x$ (W11); only the sum is integral. This is W6a's valuation route, which replaces the Herbrand/Hasse–Arf conductor argument of W10b and needs no folding at infinity.

**Step 6 (residue summation).** The differential $\omega=B\,F'/F\,dt$ on $\mathbb P^1$ has simple poles at the roots $\alpha$ of $F$ with residue $(\text{multiplicity})\cdot B(\alpha)$ ($B$ is regular there, $F$ being coprime to $R$); its other poles lie in $\{\infty\}\cup\{R=0\}$. By the residue theorem (signs are irrelevant in characteristic $2$), $\sum_{F(\alpha)=0}B(\alpha)=\sum_{v\in\{\infty\}\cup\{R=0\}}\operatorname{Res}_v\omega$; with (T) this is **Theorem 1**.

For Theorem 2 apply the same reasoning to $\widetilde B$:
$$\sum_{F(\alpha)=0}\widetilde B(\alpha)=k\,b_0+b_1\,s(F)+\sum_{\pi\mid R}\ \sum_{\pi(\gamma)=0}\operatorname{Res}_\gamma\Bigl(h_\pi\frac{F'}{F}dt\Bigr),$$
using the residue theorem for each $h_\pi$ ($h_\pi F'/F=O(t^{-2})$ at $\infty$, so there is no residue there). $\operatorname{Res}_\gamma(h_\pi G\,dt)$ depends only on $G\bmod(t-\gamma)^{2\mu_\pi-1}$, and the sum over the conjugate roots $\gamma$ of $\pi$ is an $\mathbb F_q$-linear function of $G\bmod\pi^{2\mu_\pi-1}$ with values in $\mathbb F_q$. With $\ell=\sum_\pi\ell_\pi$ as in Section 3 this is **Theorem 2**. That $\varepsilon$ depends on $F$ only through $F\bmod R^2$ (beyond $\deg F$, $s(F)$) follows because $G\mapsto G'/G$ is well defined on $(\mathbb F_q[t]/R^2)^\times$: if $G_1=G+R^2H$ then $G_1'=G'+R^2H'$ in characteristic $2$, and $G_1'/G_1-G'/G=R^2(H'G-G'H)/(GG_1)$. $\square$

---

## 6. Proofs of the refinements

**Step 7 (inertia and the sign character).** By Lemma 4.1 and Step 2, the Artin–Schreier extension $y^2+y=B$ of $\mathbb F_q(t)$ is the fixed field of the even part of $\operatorname{Gal}(\Omega/\mathbb F_q(t))$, $\Omega$ the Galois closure of $\mathbb F_q(x)/\mathbb F_q(t)$; its character is $\operatorname{sgn}$ on the $d$ roots. In the reduced form $\widetilde B$ all pole orders are odd, so the extension is unramified at a place iff $\widetilde B$ has no pole there ([St, Prop. 3.7.8]). Let $I$ be an inertia group above a root $\gamma$ of $R$ and $P\trianglelefteq I$ its wild ($2$-)subgroup; $I/P$ is cyclic of odd order. The $I$-orbits on the roots are the points $c$ above $\gamma$, of sizes $e_c$. Since $P$ is normal, its orbits inside an $I$-orbit have equal size, a power of $2$ dividing $e_c$.

* *Refinement (b).* If every $c$ above $\gamma$ is tame, every $e_c$ is odd, so $P$ acts trivially on every orbit, hence $P=1$. Then $I$ is cyclic, and a generator acts on each orbit as an $e_c$-cycle, of odd length, hence evenly. So $\operatorname{sgn}$ is unramified at $\gamma$, $\widetilde B$ has no pole at $\pi$, and $h_\pi=0$. Removing the tame $\pi$ from $M$ gives $M_{\rm wild}$.
* *Refinement (d).* If exactly one $c$ above $\gamma$ is wild and $e_c=2$, then $P$ fixes the (odd-sized) tame orbits pointwise. On the $2$-element orbit of $c$, $P$ cannot act trivially, since otherwise the odd-order group $I/P$ would act transitively on two points. So some $\sigma\in P$ acts as a single transposition, $\operatorname{sgn}$ is ramified at $\gamma$, and $h_\pi\ne0$. By Lemma 4.3, $\chi\circ\ell_\pi\circ\operatorname{dlog}$ is nontrivial; the conductor statement is Corollary S (sharp form).
* *At infinity.* $\infty$ is totally ramified in $\mathbb F_q(x)/\mathbb F_q(t)$ with $e=d$. If $d$ is odd the inertia is tame, generated by a $d$-cycle, which is even; so $b_1=0$. This is a second proof of Refinement (a) for odd $d$.

**Proof of Refinement (c) ($d=4a+2$).** In Step 5, $D_2L$ has leading term $\binom d2x^{d-2}$ with $\binom d2$ odd ($d\equiv2\bmod4$), so $v(c_1)=-(d-2)/d$ exactly. Then $(v(c_0)-v(c_1))/1=2a/d$, while for $j\ge2$, $(v(c_0)-v(c_j))/j\le(2a+1-j)/(dj)<2a/d$. So the first Newton segment of $g$ has length $1$ and is strictly steeper than the rest: every root $x$ has exactly one partner $x'$ with $v(x'-x)=2a/d$, and $z=x'-x=(c_0/c_1)(1+o(1))$. With $A(x)=\alpha x^a(1+o(1))$, where $\alpha=\operatorname{lc}(A)\in\mathbb F_q$ and $\alpha^2=l_{2a+1}$ (the leading coefficient of $L'$ is $(2a+1)l_{2a+1}=l_{2a+1}$), and $x^d=t(1+o(1))$, the pair term is
$$\frac{xx'}{z^2}=\frac{x^2c_1^2}{c_0^2}(1+o(1))=\alpha^{-4}x^{2d-2-4a}(1+o(1))=\alpha^{-4}t\,(1+o(1)),$$
since $2d-2-4a=d$. The $d/2=2a+1$ closest pairs contribute $(2a+1)\alpha^{-4}t$ plus terms of valuation $>-1$, and $2a+1$ is odd. Every other summand has valuation $>-2/d-4a/d=-1$. The set of closest pairs is Galois-stable, so $B-\alpha^{-4}t\in K$ has valuation $>-1$, hence $\ge0$. Thus $b_1=\alpha^{-4}=l_{2a+1}^{-2}$. (For $d\equiv2\bmod4$ with $4a+2<d$ the same leading terms cancel: the leading coefficients of the roots run over the $(d/2)$-th roots of unity and $\sum_\zeta\zeta^{2d-2-4a}=0$, so $b_1$ is decided by lower-order terms; see Section 10.) $\square$

---

## 7. Corollaries

**Corollary GL$_q$ ($L'$ constant).** Let $d\ge2$ and $L'$ a nonzero constant; then $d$ is even, $a=0$, $R$ is constant, $M=1$, and for every monic $F$ of degree $k$
$$\lambda(F(L))=\chi(k\,b_0+b_1\,s(F))=\lambda(L)^{k+1}\lambda(L+s(F)),$$
and $a\mapsto\lambda(L)\lambda(L+a)$ is an additive character of $\mathbb F_q$.

*Proof.* Theorem 2 with $\lambda(F)^d=1$. $F=t$ gives $\chi(b_0)=\lambda(L)$; $F=t+a$ gives $\chi(b_0+b_1a)=\lambda(L+a)$. $\square$

For $q=2$ this is W3b's law GL. For $d=2$, $L=x^2+c_1x+c_0$ ($c_1\ne0$), Refinement (c) gives $b_1=c_1^{-2}$; directly, the roots are $x_1$ and $x_1+c_1$ and $B=(t+c_0)/c_1^2$. For $L=x^2+x$ over $\mathbb F_2$ this is the classical rule $\lambda(F(x^2+x))=(-1)^{s(F)}$ (W3b's AS1).

**Corollary AL$_q$.** Let $L=b+\sum_{i=0}^{e}a_ix^{2^i}$ with $a_0a_e\ne0$ (an $\mathbb F_2$-linearized polynomial plus a constant; this includes every $\mathbb F_q$-linearized $L=b+\sum a_ix^{q^i}$ with $a_0\ne0$). If $e\ge3$, i.e. $\deg L\ge8$, then $\lambda(F(L))=+1$ for every monic $F$, for every even $q$. For $\mathbb F_q$-linearized $L$ the threshold is therefore $\deg L\ge8$ for every $q\ge8$ (so $x^8+ax$ over $\mathbb F_8$ qualifies) and $\deg L\ge16$ for $q=4$. For $e=2$ (degree $4$) the statement is false in general, and only GL$_q$ applies.

*Proof.* $L'=a_0$ is constant, so $R$ is constant. The roots of $L(x)=\alpha$ form a coset $y+V$ of the $\mathbb F_2$-space $V=\ker(L-b)$, of dimension $e$ (separable since $a_0\ne0$). The Frobenius $x\mapsto x^Q$ is additive and preserves the coset, so it acts on it by an element of $\mathrm{AGL}(e,2)$. This group is generated by translations (a nonzero translation is a product of $2^{e-1}$ disjoint transpositions) and transvections (which fix a hyperplane pointwise and swap the remaining $2^{e-1}$ points in $2^{e-2}$ pairs); for $e\ge3$ both are even (also e.g. [WZ, Thm 15.67] **[check: theorem number]**). So $\varepsilon(P)=\operatorname{sgn}(\mathrm{Frob}_P)=+1$; with $d=2^e$ even, $\lambda(P(L))=+1$ for every irreducible $P$, and $\lambda(F(L))=\prod_P\lambda(P(L))^{e_P}=+1$. $\square$

(The earlier threshold "degree $\ge64$ for $q=8$" in W10b's `proof.txt` was too conservative; W11.)

**Corollary TB (totally biased $L$; corrected).** The following are equivalent:

1. $\varepsilon(F)=c^{\deg F}$ for all monic $F$ coprime to $R$, for some $c\in\{\pm1\}$;
2. $b_1=0$ and $h_\pi=0$ for every $\pi\mid R$ (equivalently $\widetilde B=b_0$ is constant; equivalently $b_1=0$ and $\ell=0$);
3. the geometric monodromy group $G_0$ of $L(x)-t$ over $\overline{\mathbb F}_q(t)$ lies in $A_d$.

They hold if every critical point is tame and $4a+2>d$, by Refinements (a), (b). They fail if $d=4a+2$, by (c), or if the hypothesis of (d) holds. Example: binomials $L=x^n+ax^t$ with $\gcd(n,t)=1$ and $t\ne2\ne n-t$ have alternating geometric monodromy by [AOS94, (2.27)–(2.28)], hence are TB.

*Proof.* (2)⇒(1): Theorem 2 gives $\varepsilon(F)=\chi(b_0)^{\deg F}$.
(1)⇒(2): fix $k\ge2a+1$. The map $F\mapsto(s(F),F\bmod R^2)$ from monic $F$ of degree $k$ coprime to $R$ onto $\mathbb F_q\times(\mathbb F_q[t]/R^2)^\times$ is surjective, with fibres of equal size (the conditions are affine in the coefficients). On degree $k$, $\varepsilon=\chi(kb_0)\,\psi$, where $\psi(s,G)=\chi(b_1s+\ell(G'/G))$ is a character of this group. Under (1), $\psi$ is trivial. Taking $G=1$ gives $\chi(b_1s)=1$ for all $s$, so $b_1=0$. If some $h_\pi\ne0$, Lemma 4.3 produces $G$ with $\chi(\ell(G'/G))=-1$, a contradiction. So all $h_\pi=0$.
(2)⇔(3): $\operatorname{sgn}|_{G_0}$ is trivial iff the extension $y^2+y=\widetilde B$ becomes trivial over $\overline{\mathbb F}_q(t)$. A reduced Artin–Schreier generator with a pole gives a ramified, hence geometrically nontrivial, extension, so this happens iff $\widetilde B$ has no pole, i.e. iff (2). Alternatively, $\varepsilon(P)=\operatorname{sgn}(\mathrm{Frob}_P)$ and Chebotarev: $\operatorname{sgn}$ is constant on the cosets of $G_0$ in $G$ iff it is trivial on $G_0$. $\square$

(The lemma was missing in X2's version, which asserted (1)⇒(2) by "equidistribution"; Correction 3.)

**Corollary S (exact character sums; corrected).** All sums run over $F$ coprime to $R$. Put
$$S(k)=\sum_{\substack{F\text{ monic},\ \deg F=k\\ \gcd(F,R)=1}}\varepsilon(F).$$
If $L$ is not TB, then $S(k)=0$ for every $k\ge2a+1$, and for every $k\ge2a$ when $b_1=0$. For even $d$ this reads $\sum_{\deg F=k,\ \gcd(F,R)=1}\lambda(F(L))=0$. For odd $d$,
$$\sum_{k\ge0}u^k\sum_{\substack{\deg F=k\\ \gcd(F,R)=1}}\lambda(F(L))=\frac{Z_R(u^2)}{E(u)},\qquad E(u)=\sum_{\gcd(F,R)=1}\varepsilon(F)u^{\deg F},\quad Z_R(u)=\frac{\prod_{P\mid R}(1-u^{\deg P})}{1-qu},$$
where $E$ is a polynomial of degree $\le2a-1$. (THEOREM.md states $\le2a$; the sharper bound is immediate from the vanishing for $k\ge2a$, since $b_1=0$ for odd $d$.)

*Without the coprimality condition both statements fail:* for $L=x^6+x^3$ over $\mathbb F_2$ ($A=x$, $R=t$, $a=1$, $d=4a+2$), the sums over all monic $F$ of degree $k=3,4$ are $-2,+2$, but $0,0$ over $F$ coprime to $t$ (Correction 2).

*Sharp form.* Let $j_\pi$ be the pole order of $h_\pi$ at $\pi$ (Section 3), and $\mathfrak f=\prod_{j_\pi>0}\pi^{j_\pi+1}$ the finite conductor. If $L$ is not TB, $S(k)$ vanishes exactly from
$$k^*=\deg\mathfrak f+[b_1\ne0]+\sum_{\pi\mid R,\ j_\pi=0}\deg\pi$$
on, and $S(k^*-1)\ne0$ (when $k^*\ge1$).

*Proof.* Vanishing: by the proof of TB, on degree $k\ge2a+1$ the character $\psi$ is nontrivial (not TB) and $F\mapsto(s(F),F\bmod R^2)$ is equidistributed, so $S(k)=0$. If $b_1=0$, only $F\bmod R^2$ matters, which is equidistributed already for $k\ge2a$. Generating function: by complete multiplicativity, $\sum\lambda(F)\varepsilon(F)u^{\deg F}=\prod_{P\nmid R}(1+\varepsilon(P)u^{\deg P})^{-1}=\prod_{P\nmid R}(1-\varepsilon(P)u^{\deg P})/(1-u^{2\deg P})=Z_R(u^2)/E(u)$, and for odd $d$, $\lambda(F(L))=\lambda(F)\varepsilon(F)$.
Sharp form (sketch, as in X2). The $\pi$-part of $\ell$ is $G\mapsto\sum\operatorname{Res}(h_\pi G\,dt)$ with $h_\pi$ of exact odd pole order $j_\pi$, so it depends on $G\bmod\pi^{j_\pi}$ and not on $G\bmod\pi^{j_\pi-1}$. Since $F'/F\bmod\pi^{j}$ depends on $F\bmod\pi^{j+1}$, and genuinely so for odd $j$, the conductor exponent of $\varepsilon$ at $\pi$ is $j_\pi+1$ (this agrees with the Artin–Schreier conductor of $y^2+y=\widetilde B$). At $\infty$ the conductor exponent is $2$ if $b_1\ne0$ and $0$ otherwise. The complete $L$-function of the primitive character on $\mathbb P^1$ is a polynomial of degree $\deg(\text{conductor})-2$ with nonzero leading coefficient (functional equation). The sum over monic $F$ differs from it by the Euler factor at $\infty$, of degree $1$, when $\varepsilon$ is unramified at $\infty$ (X2 writes this factor as $1-u$, arguing that $\varepsilon$ is even; given the $k\,b_0$ term it may be $1-\chi(b_0)u$ **[check]**; only its degree is used), and equals it when $b_1\ne0$. Removing the $F$ divisible by a $\pi\mid R$ with $j_\pi=0$ multiplies by $1-\varepsilon(\pi)u^{\deg\pi}$. So $\deg E=\deg\mathfrak f-1+[b_1\ne0]+\sum_{j_\pi=0}\deg\pi$ with nonzero leading coefficient, and $S(k)$ is the coefficient of $u^k$ in $E$. $\square$

**Corollary I (irreducible values; corrected).** Let $P$ be irreducible of degree $m$, coprime to $R$. If $P(L)$ is irreducible then $\varepsilon(P)=(-1)^{d-1}$, i.e. $\lambda(P(L))=-1$ is predicted by the law. Quantitatively: $P(L)$ is irreducible iff $\mathrm{Frob}_P$ acts on the $d$ roots of $L(x)=\alpha$ as a $d$-cycle (Step 2), whose sign is $(-1)^{d-1}$. Let $G_0\trianglelefteq G\le S_d$ be the geometric and arithmetic monodromy groups of $L(x)-t$, and $C_m$ the coset of $G_0$ containing the Frobenius of $\mathbb F_{q^m}$. By Chebotarev (Weil bound), as $m\to\infty$,
$$\frac{\#\{P:\deg P=m,\ P(L)\text{ irreducible}\}}{\#\{P:\deg P=m,\ \varepsilon(P)=(-1)^{d-1}\}}\longrightarrow\frac{\#\{d\text{-cycles in }C_m\}}{\#\{g\in C_m:\operatorname{sgn}g=(-1)^{d-1}\}}=:\frac cd .$$
So $c$ is the factor relative to the naive density $1/d$. In general:

* $c=2$ whenever $G_0=G=S_d$ (any $d$), or $G_0=G=A_d$ with $d$ **odd**. For even $d$, $A_d$ contains no $d$-cycle and the $A_d$ case does not arise in this form (Correction 4).
* For **prime** $d$ and $C_m=G_0$: a Sylow $d$-subgroup is a $C_d$ with $d-1$ generators, so
$$c=\frac{d(d-1)}{|N_{G_0}(C_d)|}\ \text{ if }G_0\le A_d,\qquad c=\frac{2d(d-1)}{|N_{G_0}(C_d)|}\ \text{ otherwise}.$$

Values for prime $d$ (the list in X2's version, "2, or $d-1$", was incomplete; Correction 4):

| $G_0$ | $\lvert N_{G_0}(C_d)\rvert$ | in $A_d$? | $c$ |
|---|---|---|---|
| $S_d$ | $d(d-1)$ | no | $2$ |
| $A_d$ | $d(d-1)/2$ | yes | $2$ |
| $\mathrm{AGL}(1,d)=C_d\rtimes C_{d-1}$ | $d(d-1)$ | no | $2$ |
| $C_d\rtimes C_k$, $k\mid d-1$ | $dk$ | iff $(k-1)(d-1)/k$ even | $(d-1)/k$ or $2(d-1)/k$ |
| $C_d\rtimes C_{(d-1)/2}$ | $d(d-1)/2$ | yes | $2$ |
| cyclic $C_d$ (e.g. $L=x^d$) | $d$ | yes | $d-1$ |
| dihedral $D_d$, $d\equiv1\bmod4$ | $2d$ | yes | $(d-1)/2$ |
| dihedral $D_d$, $d\equiv3\bmod4$ | $2d$ | no | $d-1$ |
| $\mathrm{PSL}(n,q')$ with Singer normaliser, $d=(q'^n-1)/(q'-1)$ | $dn$ **[check]** | yes | $(d-1)/n$ |

Examples: $\mathrm{PSL}(2,4)\cong A_5$ ($d=5$): $c=2$; $\mathrm{PSL}(3,2)$ ($d=7$): $c=2$; Dickson $D_7$: $c=6$; $D_{13}$: $c=6$; $D_{17}$: $c=8$; $D_5$: $c=2$. The reflections of $D_d$ are products of $(d-1)/2$ transpositions, which explains the split by $d\bmod4$; the sign of $C_d\rtimes C_k$ is that of multiplication by an element of order $k$ on $\mathbb F_d^\times$, which has $(d-1)/k$ cycles of length $k$.

---

## 8. Odd characteristic (known in substance)

**Theorem 3.** Let $q$ be odd, $\eta$ the quadratic character of $\mathbb F_q$, $L$ monic of degree $d$ with $L'\ne0$, $e=\deg L'$, and
$$D(t)=\operatorname{disc}_x(L(x)-t)=(-1)^{d(d-1)/2+de+e}\operatorname{lc}(L')^d\,\chi_L(t),$$
with $\chi_L$ the characteristic polynomial of multiplication by $L$ on $\mathbb F_q[x]/(L')$. For $F$ monic of degree $k$ coprime to $D$:
$$\lambda(F(L))=\lambda(F)^d\,\epsilon^k\,\Bigl(\frac F{D_1}\Bigr),\qquad\epsilon=\eta\bigl((-1)^{d(d-1)/2+de}\operatorname{lc}(L')^d\bigr),$$
where $D_1$ is the product of the irreducible factors of $D$ of odd multiplicity and $(F/D_1)=\prod_{\pi\mid D_1}\eta(\operatorname{Res}(\pi,F))$ is the Jacobi symbol. So $\varepsilon$ is a quadratic Dirichlet character modulo $D_1$ times $\epsilon^{\deg F}$: there is no dependence on $s(F)$ and no infinity part. In characteristic $2$, by contrast, the sign character is an Artin–Schreier character, wild at infinity when $d=4a+2$, and wild at wild critical values.

*Proof.* Stickelberger over $\mathbb F_Q$: $(-1)^{d-r}=\eta_Q(\operatorname{disc}(L-\alpha))=\eta_Q(D(\alpha))$, so with the norm step $\lambda(P(L))=(-1)^d\eta(N(D(\alpha)))=(-1)^d\eta(\operatorname{Res}(P,D))$. Multiplying over $P\mid F$ gives $\lambda(F)^d\eta(\operatorname{Res}(F,D))$, and $\operatorname{Res}(F,D)=(-1)^{k\deg D}\operatorname{lc}(D)^k\prod_{D(\beta)=0}F(\beta)$ with $\deg D=e$ gives the Jacobi form; factors of even multiplicity contribute squares. The formula for $D$: $\operatorname{disc}=(-1)^{d(d-1)/2}\operatorname{Res}(L-t,L')$ and $\operatorname{Res}(L-t,L')=(-1)^{de}\operatorname{lc}(L')^d\prod_{L'(c)=0}(L(c)-t)$. Equivalently (Kim–Koepf's route, as far as the review indicates), $\operatorname{disc}(F(L))$ is a constant times $\operatorname{disc}(F)^d\operatorname{Res}(F,D)$ (McKay–Wang [MW89]), and Stickelberger is applied to $F(L)$ directly. $\square$

*Status.* Theorem 3 is Stickelberger's theorem plus the discriminant of a composition [KK10, MW89], the mechanism also used in [GNOS] for iterates, and is very likely known in substance. It is included for contrast and because Corollary I has an odd-$q$ analogue that was tested (LAW H2).

---

## 9. Computational verification

All tests were registered (prediction files hashed with sha256 before the test data were generated; ordering verified in NIGHT.md). Code: C over $\mathbb F_2$ (`f2lib.h`, `f2fit.h`), Python over $\mathbb F_4,\mathbb F_8$ (`gf.py`, `c5.py`, from W10b), over $\mathbb F_3,\mathbb F_5$ (`fp.py`); the referee X3 used independent Python (`fq.py`, `core.py`, `f2.py`). In "fit" tests, $\varepsilon$ is fitted as an $\mathbb F_2$-linear function of the features ($\deg F\bmod2$, bits of $s(F)$, bits of $F'/F\bmod N$) on irreducible $P$ of small degree and must predict held-out $F$ with no inconsistency and no unpredictable value.

### 9.1 X2 (`/home/bas/tien-experimenten/nacht/x2_parity/`)

| test | seed | setting | result |
|---|---|---|---|
| `validate.txt`, `xcheck.txt` | – | Liouville sums over $\mathbb F_2$ ($\sum\lambda=\pm2^{\lceil n/2\rceil}$) and irreducible counts $n\le16$; 40 compositions vs W10b's independent factor counter | 0 mismatches |
| `check_T12_q2.txt` | 2026121702 | 300 random $L$ over $\mathbb F_2$, $d=8..13$ | Thm 2 (modulus $M$, with $s$): 0/18,000; Ref. (a) (no $s$; 269 $L$): 0/16,140; Ref. (b) ($M_{\rm wild}$): 0/18,000 and 0/16,140 |
| controls (same file) | | | dropping $s(F)$ for even $d$, $4a+2\le d$: fails for 11/31 $L$; lowering one wild exponent by 1: fails for 172/272 $L$ (the other 100: $M_{\rm wild}$ is an upper bound, not the conductor) |
| LAW A | 2026121711 | 40 $L$ over $\mathbb F_2$, $d\in\{6,..,9\}$, $a\le4$, $k=1..12$ | A1 (TB, or vanishing from $k_0$): 40/40; A2 (odd-$d$ generating function): 18/18 |
| LAW B | 2026121712 ($d=11$) | all $L$, $d=5,7$, $l_0=l_{d-1}=0$ (8, 32), 30 random $d=11$; excluded in advance: $x^d$, Dickson $D_7$, $D_{11}$; $m\in\{12,13\}$ | B1: 0 exceptions; B2 pooled $c$ below; B3: 128/128 cells |
| LAW C | exhaustive | all monic $L$ with $l_0=0$, $d=11,12,13$ (1024, 2016, 4096) and 512 $L$ of $d=14$, $a=3$ | C1, C2 PASS; C3 FAIL (see 9.4) |
| LAW D | 2026121713 | $q=4$: 12 $L$ ($d=6,a=1$), 6 $L$ ($d=10,a=2$); $q=8$: 8 $L$ ($d=6,a=1$) | $b_1=l_{2a+1}^{-2}$: 26/26 |
| LAW E | 2026121714 | Theorem 3, $q=3,5$: 30 $L$ × 20 $F$ each | 0 mismatches in 600 + 600 |
| LAW F | 2026121731 | 60 $L$ over $\mathbb F_2$, $d=6..10$ | F1 ($j_\pi$ odd or 0): 0 bad of 75 $(L,\pi)$; F2 (sharp onset $k^*$): 60/60; F3 (tame ⇒ $j=0$, single wild $e=2$ ⇒ $j\ge1$): 0 exceptions |
| LAW G | 2026121741 | 30 $L$ over $\mathbb F_4$, $d=5..9$ (non-rational critical values) | G1 0/28, G2 0/30, G3 0/40, G4 0/37 exceptions |
| LAW H1 | 2026121751 | Cor. I over $\mathbb F_2$, 30 $L$ each for $d=6,8,9,10$ | H1a 0 exceptions; H1b all pools pass; H1c 182/183 cells |
| LAW H2 | 2026121752 | Cor. I analogue, $q=3$, $d=4,5$, $m=7,8$ | H2a 0 exceptions; H2b all pools pass; H2c 77/77 cells |
| `check_AL_q8.txt` | 2026121721 | $q=8$: degree 8 ($x^8+ax+b$ and $\mathbb F_2$-linearized), 240 cases; control $x^4+ax+b$, 100; GL$_8$ at $d=6$, 90 | $\lambda=-1$ in 0/240; control 48/100; GL$_8$ 0/90 mismatches |

Pooled constants $c$ (prediction $c=2$, tolerance $3\,\mathrm{SE}+0.05$):

| law | $d$ | $m$ | $\sum N_{\rm pred}$ | $\sum N_{\rm irr}$ | $c_{\rm pool}$ | tol |
|---|---|---|---|---|---|---|
| B2 | 5 | 12 | 1497 | 591 | 1.9739 | 0.2399 |
| B2 | 5 | 13 | 1573 | 622 | 1.9771 | 0.2353 |
| B2 | 7 | 12 | 6137 | 1793 | 2.0451 | 0.1711 |
| B2 | 7 | 13 | 11640 | 3303 | 1.9863 | 0.1379 |
| B2 | 11 | 12 | 5651 | 1070 | 2.0828 | 0.2193 |
| B2 | 11 | 13 | 8217 | 1526 | 2.0428 | 0.1904 |
| H1b | 6 | 12 | 2344 | 772 | 1.9761 | 0.2253 |
| H1b | 6 | 13 | 8226 | 2781 | 2.0284 | 0.1436 |
| H1b | 8 | 12 | 2874 | 654 | 1.8205 | 0.2439 |
| H1b | 8 | 13 | 7249 | 1956 | 2.1586 | 0.1721 |
| H1b | 9 | 12 | 5266 | 1223 | 2.0902 | 0.2047 |
| H1b | 9 | 13 | 10120 | 2177 | 1.9361 | 0.1616 |
| H1b | 10 | 12 | 4250 | 868 | 2.0424 | 0.2341 |
| H1b | 10 | 13 | 9137 | 1826 | 1.9985 | 0.1755 |
| H2b ($q=3$) | 4 | 7 | 3066 | 1524 | 1.9883 | 0.1584 |
| H2b | 4 | 8 | 8191 | 4100 | 2.0022 | 0.1163 |
| H2b | 5 | 7 | 2658 | 1016 | 1.9112 | 0.1925 |
| H2b | 5 | 8 | 9227 | 3697 | 2.0034 | 0.1265 |

LAW C census over $\mathbb F_2$ ($l_0=0$; "suff" = every critical point tame and ($d$ odd or $4a+2>d$); "nec" = some critical value with exactly one wild point, of $e=2$; "residual" = neither):

| $d$ | total | TB | suff (TB) | nec (TB) | residual (TB) |
|---|---|---|---|---|---|
| 11 | 1024 | 136 | 24 (24) | 758 (0) | 242 (112) |
| 12 | 2016 | 410 | 88 (88) | 1326 (0) | 602 (322) |
| 13 | 4096 | 392 | 24 (24) | 3140 (0) | 932 (368) |
| 14, $a=3$ | 512 | 0 | 0 | 296 (0) | 216 (0) |

Disclosed incidents: LAW B's first run had a harness bug (exclusions not applied; glibc `iszero` shadowing), disclosed, kept as `test_lawB_run1_exclusion_bug.txt`, and rerun. In the earlier W10b round, 12 claims were registered, 11 passed, and C4b (modulus $R$ instead of $R^2/\operatorname{rad}R$) failed, only for $R$ with repeated roots. That failure is consistent with Theorem 2.

### 9.2 X3, independent referee (`/home/bas/tien-experimenten/nacht/x3_referee/`)

Theorem 2 and Refinements (`test_t2.py`). Clauses per $L$: T2 (modulus $M$, with $s$), (a), (b) ($M_{\rm wild}$), (c) (the unique working shift equals $b_1$), c\_nos (for $d=4a+2$ the fit without $s$ fails), (d), jodd ($j_\pi$ odd or $0$), tame\_j0.

| run | seeds | $q$: number of $L$ ($d$ range) | failures |
|---|---|---|---|
| `t2_out.txt` | 31337, 4242, 2718 | 2: 400 (2–14); 4: 200 (2–11); 8: 120 (2–9) | 0 |
| `t2c_out.txt` (structured: non-squarefree $A$, repeated critical values, $\mu\ge2$, wild $e\ge4$, non-rational critical values, two wild points over one value, $d=4a+2$, $a=0$) | 70001, 70002, 70003 | 2: 1500 (2–15); 4: 600 (2–11); 8: 300 (2–9) | 0 |
| `big_out.txt` | 55501–55504 | 2: 2000 (2–16); 4: 800 (2–12); 8: 400 (2–10); 16: 120 (2–7) | 0 |

Total: 6,440 $L$ over $\mathbb F_2,\mathbb F_4,\mathbb F_8,\mathbb F_{16}$, 0 failures.

Other X3 checks:

* Literal Theorem 1 of X2: counterexample $L=x^3$, $F=t+1$ over $\mathbb F_2$ (Section 3).
* GL$_q$ (seed 8128): $q=2$: 480 $F$; $q=4$: 320; $q=8$: 240; 0 mismatches, 0 violations of the additive-character property and of $b_1$ at $d=2$.
* AL$_q$: $\lambda=-1$ in 0/100 ($q=2$, deg 8), 0/16 (deg 16), 0/100 ($q=4$, deg 8), 0/16 ($q=4$, deg 16), 0/100 ($q=8$, deg 8); degree-4 controls: 27/100, 20/100, 12/100.
* Binomials $x^n+x^t$ over $\mathbb F_2$ with $\gcd(n,t)=1$, $t\ne2\ne n-t$, $n\le13$: all TB on all $F$ of degree $\le7$.
* Corollary S (`test_s.py`): seed 6062 ($q=2$, 150 $L$, $d=3..12$, 100 non-TB): vanishing bound 100/100, sharp onset 100/100, generating function over $F$ coprime to $R$ 54/54 but over all $F$ 0/54, even-$d$ vanishing over all $F$ only 18/44. Seed 6063 ($q=4$, 40 $L$, 37 non-TB): 37/37, 37/37, 23/23 vs 0/23, 3/12.
* Coprimality (`noncoprime.py`, seed 1213): 34/40 $L$ inconsistent over non-coprime $F$. The figure is taken from the corrections file; no output file is on disk **[check]**.
* Corollary I (`cor_i.py`), counting $\alpha\in\mathbb F_{4096}$ with $L-\alpha$ irreducible against $\alpha$ with sign $(-1)^{d-1}$: Dickson $D_5$: $c=2.000$; $D_7$: $6.001$; $D_{13}$: $5.999$; $D_{17}$: $8.002$; one random $L$ of degree 13: $c=2.286$ (338 vs 1922; not analysed further **[check]**).
* Theorem 3 (`oddq.py`, seed 3141): $p=3$: 501 tests; $p=5$: 379; $p=7$: 259; 0 mismatches.

### 9.3 Earlier rounds (NIGHT.md)

W3b found GL and AL over $\mathbb F_2$ empirically. W6a proved GL for $L'=1$ and AL for additive $L$ of degree $2^j$, $j\ge3$. W10b registered the general law over $\mathbb F_4$/$\mathbb F_8$ and nonconstant $L'$ over $\mathbb F_2$ (11/12 claims pass, see above). W11 ran an independent GL$_4$ test: 315/315.

### 9.4 Failed registered conjectures (not consequences of the theorems)

* LAW C3 (X2): $\mathrm{TB}(d)=\frac{d+1}2\,2^{(d-3)/2}$, fitted on $d=3,5,7,9$, predicted 96 and 224 at $d=11,13$; the true values are 136 and 392.
* CONJ\_1 (X3, sha256 `1c46baac…`, `test_conj1.py`): for fixed $A$, the set $\{E: E^2+xA^2\text{ TB}\}$ is empty or an affine $\mathbb F_2$-subspace. Holds at $d=7,9$ (training), fails from $d=10$: 7/31 $A$ ($d=10$), 14/32 (11), 29/63 (12), 37/64 (13), 67/127 (14), 74/128 (15). Clause C2 was void (false on its own training data).

---

## 10. Open problems

1. **Counting TB polynomials.** Over $\mathbb F_2$, among monic $L$ with $L(0)=0$ and $L'\ne0$ (populations $4,6,16,28,64,120,256,496,1024,2016,4096,8128,16384,32640$ for $d=3..16$), the numbers of TB $L$ are (X3, `tb_count.py`, seeds 1601–1603; $d\le13$ agree with X2's census):
   * odd $d=3,5,\dots,15$: $2,\ 6,\ 16,\ 40,\ 136,\ 392,\ 810$;
   * even $d=4,6,\dots,16$: $4,\ 12,\ 40,\ 124,\ 410,\ 1064,\ 3214$.

   No formula is known. The registered guess $\frac{d+1}2 2^{(d-3)/2}$ and the affine-fibre structure both fail (9.4). Partial data at $d=12$ by $(a,\text{all critical points tame?})$: $(0,\text{tame})$ 24/32, $(1,\text{tame})$ 16/32, $(1,\text{wild})$ 0/32, $(2,\text{tame})$ 32/32, $(2,\text{wild})$ 32/96, $(3,\text{tame})$ 32/32, $(3,\text{wild})$ 44/224, $(4,\text{tame})$ 32/32, $(4,\text{wild})$ 66/480, $(5,\text{tame})$ 24/24, $(5,\text{wild})$ 108/1000; at $d=13$ ($a=6$): tame 24/24, wild 368/4072.
2. **A complete local criterion for TB.** Refinements (a)–(d) decide TB except in the residual class of the census (242, 602, 932 polynomials at $d=11,12,13$, of which 112, 322, 368 are TB). What decides the residual cases, for instance several wild points over one critical value or wild points with $e\ge4$?
3. **$b_1$ in the uncovered cases.** For even $d$ with $4a+2<d$ the leading contributions cancel (Section 6), and $b_1$ is decided by lower-order terms of $L$. This includes GL$_q$ for $d\ge4$ ($a=0$). A closed formula is open.
4. **Exact conductor.** The conductor is $\mathfrak f\,\infty^{2[b_1\ne0]}$ with $\mathfrak f=\prod\pi^{j_\pi+1}$, but $j_\pi$ is known from the local data of $L$ only in the cases of Refinements (b) ($j_\pi=0$) and (d) ($j_\pi\ge1$); $M_{\rm wild}$ is in general only an upper bound (100 of 272 $L$ in `check_T12_q2.txt`). Determine $j_\pi$ from the ramification data ($e_c$, Hasse derivatives, higher ramification groups) of the critical points over $\pi$.
5. **The monodromy constant in Corollary I for composite $d$.** LAW H1 shows $c\approx2$ for random $L$ of degree $6,8,9,10$. A classification of the monodromy groups of $L(x)-t$ in characteristic 2 with $c\ne2$ is open; so is the single deviating sample in 9.2 ($c=2.286$).
6. **Literature.** Read [KK10] in full and compare. Determine the exact relation to [CCG08].

---

## 11. History and errata

Changes relative to W10b's `proof.txt` (made in X2): the statement was made precise (F monic coprime to $R$; $F'/F\bmod M$ as $F'F^{-1}$; dependence on $F\bmod R^2$); the residue form was added; folding was done over $\mathbb F_q$-irreducible factors (closes W11's gap); the Herbrand/Hasse–Arf argument at infinity was replaced by the valuation bound with integrality (W6a/W11); Refinements (a)–(d) and Corollaries TB, S, I were added; the AL threshold was corrected.

Corrections of X3 (`THEOREM_CORRECTIONS_20261217.md`), all incorporated here:

1. X2's Theorem 1 summed residues over the poles of $B$ only. That is false ($L=x^3$, $F=t+1$). The sum must run over $\infty$ and all zeros of $R$. Corrected in Section 3.
2. Corollary S (even-$d$ vanishing, odd-$d$ generating function) holds only for $F$ coprime to $R$ ($L=x^6+x^3$ counterexample). Corrected in Section 7.
3. Refinement (d) and TB (i)⇒(ii) need the dlog lemma. Added as Lemma 4.3 and used in Sections 6 and 7; TB (ii) is now stated via $h_\pi$.
4. Corollary I: the formula $c=d(d-1)/|N|$ or $2d(d-1)/|N|$ is correct, but the value list "2, or $d-1$" was incomplete (dihedral with $d\equiv1\bmod4$: $(d-1)/2$; $C_d\rtimes C_k$: $(d-1)/k$ or $2(d-1)/k$; PSL Singer normalisers: $(d-1)/n$), and the $A_d$ case only makes sense for odd $d$. Corrected in Section 7.
5. $\gcd(F,R)=1$ is essential (34/40 $L$). Stated after Theorem 2.

X3's verdicts: Theorem 2 and Refinements (a)–(c) proved; (d) and TB proved with the lemma; GL$_q$, AL$_q$, S (with gcd), I (formula), Theorem 3 proved.

---

## References

Bibliographic data are taken from the source files where available; entries marked **[check]** need confirmation.

* [AOS94] S. S. Abhyankar, J. Ou, A. Sathaye, *Alternating group coverings of the affine line for characteristic two*, Discrete Math. 133 (1994) 25–46.
* [Be76] E. R. Berlekamp, *An analog to the discriminant over fields of characteristic two*, J. Algebra 38 (1976) 315–317. **[check: title]**
* [Ca15] D. Carmon, *The autocorrelation of the Möbius function and Chowla's conjecture for the rational function field in characteristic 2*, Phil. Trans. R. Soc. A 373 (2015); arXiv:1409.3694.
* [CCG08] B. Conrad, K. Conrad, R. Gross, *Prime specialization in genus 0*, 2008 **[check: title, journal (Trans. Amer. Math. Soc.?), volume, pages]**.
* [GNOS] D. Gómez-Pérez, A. P. Nicolás, A. Ostafe, D. Sadornil, *Stable polynomials over finite fields*, arXiv:1206.4979 **[check: journal]**.
* [HPT] B. Hanson, D. Panario, D. Thomson, *Swan-like results for binomials and trinomials over finite fields of odd characteristic* **[check: journal, year]**.
* [KK10] R. Kim, W. Koepf, *Parity of the number of irreducible factors for composite polynomials*, Finite Fields Appl. 16 (2010), no. 3, 137–143; MR2610704. (Full text not read.)
* [LV74] Long, Vaughan, 1974 **[check: full reference; cited in NIGHT.md W9a only]**.
* [MW89] J. H. McKay, S. S.-S. Wang, *A chain rule for the resultant of two polynomials*, Arch. Math. 53 (1989) 347–351.
* [Re18] L. Reis, *Factorization of a class of composed polynomials*, arXiv:1809.01762 (2018) **[check: journal]**.
* [Sc23] M. Schulz, *The recursive behavior of the number of irreducible factors of certain rational transformations over finite fields*, arXiv:2310.01872 **[check: journal]**.
* [SS22] W. Sawin, M. Shusterman, *On the Chowla and twin primes conjectures over $\mathbb F_q[T]$*, arXiv:1808.04001; published 2022 **[check: journal, volume]**. Remark 1.10.
* [St] H. Stichtenoth, *Algebraic Function Fields and Codes*, Springer, Prop. 3.7.8 **[check: edition]**.
* [Sti] L. Stickelberger, *Über eine neue Eigenschaft der Diskriminanten algebraischer Zahlkörper* (1897) **[check]**; R. G. Swan, 1962 **[check: full reference]**.
* [WZ] H. Wu, L. Zhu, *Finite Fields: Root Sets, Frobenius, and Algebraic Structure*, arXiv:2610.36727 (2026), Thm 15.67 **[check: theorem number]**.

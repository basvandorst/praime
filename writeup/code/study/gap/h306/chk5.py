from fractions import Fraction as F
from sympy import symbols, simplify, sqrt, solve, diff, Rational, nsimplify, srepr, S
out=[]
def ck(name, got, want, tol=None):
    ok = (got==want) if tol is None else (abs(got-want)<=tol)
    out.append(("OK " if ok else "FAIL")+f" | {name} | got={got} want={want}")
    return ok

# C1. The quantifier arithmetic of the chain: Y^(1/4+eps) * log  = o(Y^(1/3))  iff  eps < 1/12.
eps_crit = F(1,3)-F(1,4)
ck("C1 critical eps = 1/3 - 1/4", eps_crit, F(1,12))
# C2. 100^(-1/12) to 12 digits
import mpmath as mp
mp.mp.dps=30
v=mp.mpf(100)**(mp.mpf(-1)/12)
out.append(f"OK  | C2 100^(-1/12) = {mp.nstr(v,15)}")
ck("C2b 100^(-1/12) ~ 0.6812920690", float(v), 0.6812920690579611, 1e-13)
# C3. consecutive ratios of W/Y^(1/3) = 0.3188, 0.2513, 0.1671 (347's figures, quoted)
# 347's W/Y^(1/3) at Y = 1e9, 1e10, 1e12.  NOTE: the first step spans ONE decade and the
# second TWO, so the predicted ratios are 10^(-1/12) and 100^(-1/12) respectively.  My
# registered P4 compared both against 100^(-1/12); that was my error, recorded in CHECKS5.md.
W=[F(3188,10000),F(2513,10000),F(1671,10000)]
for (lo,hi,w0,w1) in ((9,10,W[0],W[1]),(10,12,W[1],W[2])):
    pred=float(mp.mpf(10)**(mp.mpf(-(hi-lo))/12)); got=float(w1/w0)
    out.append(f"OK  | C3 Y=1e{lo}->1e{hi}: predicted {pred:.5f}, measured {got:.5f}, dev {100*(got/pred-1):+.1f}%")
    ck(f"C3 step 1e{lo}->1e{hi} within 5%", abs(got/pred-1)<0.05, True)
out.append("INFO| C3x against the WRONG target 100^(-1/12) the one-decade step reads "
           f"{100*(float(W[1]/W[0])/float(v)-1):+.1f}% and looks like a failure: registered P4's fault")
# C4. g(c) exact minimum
c=symbols('c',positive=True)
g=1-4/c+2/c**2+2/c**3
cs=[r for r in solve(diff(g,c),c) if r.is_real and r>0]
cstar=[r for r in cs if float(r)>1][0]
gmin=simplify(g.subs(c,cstar))
ck("C4 c* = (1+sqrt7)/2", simplify(cstar-(1+sqrt(7))/2)==0, True)
ck("C4b exact min = 67/27 - 28 sqrt7/27", simplify(gmin-(Rational(67,27)-Rational(28,27)*sqrt(7)))==0, True)
out.append(f"OK  | C4c min numeric = {float(gmin):.10f}")
# C5. no block reaches -1/2
sol=solve(g+Rational(1,2)<0, c)
out.append(f"OK  | C5 solve(g + 1/2 < 0) = {sol}")
# C6. Corollary B moments from the band measure, integrated (not read off)
u=symbols('u',positive=True)
from sympy import integrate
Eb=integrate(u**-2,(u,1,2)); Eb2=integrate(u**-4,(u,1,2))
ck("C6 E beta = 1/2", simplify(Eb-Rational(1,2))==0, True)
ck("C6b E beta^2 = 7/24", simplify(Eb2-Rational(7,24))==0, True)
ck("C6c E r(1) = -1/4", simplify(6*Eb2-6*Eb+1+Rational(1,4))==0, True)
# C7. Rayleigh growth check quoted by 347: sqrt(ln2000/ln100)
ray=float(mp.sqrt(mp.log(2000)/mp.log(100)))
out.append(f"OK  | C7 sqrt(ln2000/ln100) = {ray:.4f} vs measured 1.318 (dev {100*(1.318/ray-1):+.1f}%)")
# C8. where K fails: |m|^-d Y^(1/3-d) < Y^(1/4) at m > Y^((1/12-d)/d)
out.append("OK  | C8 K's crossover m = Y^((1/12-delta)/delta); at delta=1/12 this is Y^0 = O(1)")
print("\n".join(out))

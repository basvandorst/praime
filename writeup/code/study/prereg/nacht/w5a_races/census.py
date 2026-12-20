import cmath, math, sys
from fractions import Fraction
from chars import characters, roots
from mods import deg
def factor(m):
    out=[]; f=2
    from mods import pmod
    while deg(m)>0:
        while pmod(m,f)==0:
            q=0; r=m
            while r and deg(r)>=deg(f):
                sh=deg(r)-deg(f); q^=1<<sh; r^=f<<sh
            m=q; out.append(f)
        f+=1
        if deg(f)*2>deg(m) and deg(m)>0:
            from mods import irreducible
            if irreducible(m): out.append(m); break
    return out
def is_tors(z):
    a=cmath.phase(z)/(2*math.pi)
    fr=Fraction(a).limit_denominator(3000)
    return abs(a-float(fr))<1e-9, fr.denominator
D0,D1=int(sys.argv[1]),int(sys.argv[2])
for D in range(D0,D1+1):
    for M in range(1<<D,2<<D):
        if M&1==0 and M!=(1<<D): pass
        Dd,G,ix,mul,ords,chars,val=characters(M)
        if len(G)<2: continue
        nt=nf=0; dens=set()
        for ch in chars:
            if all(x==0 for x in ch): continue
            c=[0j]*Dd
            for i,r in enumerate(G): c[deg(r)]+=cmath.exp(2j*math.pi*val(ch,i))
            for z in roots(c):
                al=1/z
                if abs(abs(al)-1)<1e-7: continue
                t,dd=is_tors(al)
                if t: nt+=1; dens.add(dd)
                else: nf+=1
        fac=factor(M)
        print(D,M,bin(M)[2:],'factors',fac,'|G|',len(G),'sqrt2-zeros torsion',nt,'free',nf,'ALL-TORSION' if nf==0 and nt>0 else ('NO-SQRT2-ZEROS' if nt+nf==0 else ''),sorted(dens)[:6],flush=True)

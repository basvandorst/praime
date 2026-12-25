#!/usr/bin/env python3
"""gapH118 referee: independent band hull, V_band, B_band, F1 bound ratio, Lemma B4' check, edge-length check (Lemma B2)."""
import sys, math
from fractions import Fraction
def lower_hull(pts):
    h=[]
    for p in pts:
        while len(h)>=2:
            (x1,y1),(x2,y2)=h[-2],h[-1]
            if (x2-x1)*(p[1]-y1)-(y2-y1)*(p[0]-x1)<=0: h.pop()
            else: break
        h.append(p)
    return h
for arg in sys.argv[1:]:
    Y=int(float(arg)); A=math.isqrt(Y); z=int(round(Y**(1/3)))
    pts=[(x,Y//x+1) for x in range(1,A+1)]
    full=lower_hull(pts); band=lower_hull(pts[z:])
    Vf=len(full)-1; Vb=len(band)-1
    # exactness: every point strictly above chain? check chain below all b+ in band
    ok=True; j=0
    for (x,y) in pts[z:]:
        while j+1<len(band) and band[j+1][0]<x: j+=1
        (x1,y1),(x2,y2)=band[j],band[min(j+1,len(band)-1)]
        if x2==x1: cy=Fraction(y1)
        else: cy=Fraction(y1)+Fraction(y2-y1,x2-x1)*(x-x1)
        if cy>y: ok=False
    Bb=sum(math.gcd(x2-x1,abs(y2-y1)) for (x1,y1),(x2,y2) in zip(band[:-1],band[1:]))
    boundF1=8.205*(Y+1)**(1/3)*(math.log2(Y+1)+2)+2
    b4=Vb+9.4*math.sqrt(2*math.sqrt(Y)*Vb)+29*Y**0.25*(math.log(2*Vb)+1)
    # Lemma B2 check: k q <= 2 x2^{3/2} Y^{-1/2} (1-1/k^2)^{-1/2}
    mx=0.0
    for (x1,y1),(x2,y2) in zip(band[:-1],band[1:]):
        g=math.gcd(x2-x1,abs(y2-y1)); k=g; q=(x2-x1)//g
        if k>=2: mx=max(mx,k*q*math.sqrt(Y)/x2**1.5*math.sqrt(1-1/k**2))
    # vertices of band chain vs full chain in band
    fin=set(p for p in full if z<p[0]<=A); bs=set(band)
    print(f"Y={Y:.0e} V_full={Vf} V_band={Vb} chain_below_all={ok} extra={len(bs-fin)} missing={len(fin-bs)} B={Bb} B/V={Bb/Vb:.3f} F1/Vb={boundF1/Vb:.1f} (F1/2)/Vb={boundF1/2/Vb:.1f} B4'/B={b4/Bb:.1f} maxB2ratio={mx:.3f}")

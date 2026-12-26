"""h225 verification, independent of ladder.py/cost.py:
(V1) per-piece cost exponent theta/3 at x = Y^theta, by direct minimisation in exponent space;
(V2) every scale contributes Y^(1/3) -> total = Y^(1/3) ln Y;
(V3) the corrected ladder threshold c < 1/(d+2), by explicit piece-by-piece summation with
     each piece charged its own length (vs h223's charge at x ~ z)."""
import json, math
import numpy as np
out={}

# V1: exponents only.  terms: M, ell/M, ell*sqrt(A*M) with ell=Y^((4t-1)/3), A=Y^(1-3t)
print("=== V1: per-piece cost exponent vs theta (predicted theta/3) ===")
rows=[]
for th in (0.26,0.30,0.35,0.40,0.45,0.50):
    ell_e=(4*th-1)/3; lA_e=(1-th)/6              # exponent of ell*sqrt(A)
    best=min(((max(m, ell_e-m, lA_e+m/2)), m) for m in np.linspace(-0.2,0.6,8001))
    rows.append((th,best[0],th/3,best[1]))
    print(f"  theta={th:.2f}: min-max exponent {best[0]:.4f}  theta/3={th/3:.4f}  M=Y^{best[1]:.4f}")
out['V1']=[dict(theta=t,measured=round(a,4),predicted=round(b,4),Mexp=round(m,4)) for t,a,b,m in rows]
err=max(abs(a-b) for _,a,b,_ in rows); print(f"  max |measured - theta/3| = {err:.4f}")
out['V1_maxerr']=round(err,4)

# V2: contribution per scale = piececount * percost = Y^((1-th)/3 + th/3) = Y^(1/3), flat
print("\n=== V2: contribution of each dyadic scale (predicted flat 1/3) ===")
contrib=[round((1-th)/3 + th/3,6) for th,_,_,_ in rows]
print("  exponents:", contrib)
out['V2_contrib']=contrib

# V3: corrected ladder threshold, independent summation
print("\n=== V3: ladder total, each piece charged its OWN length (d=2) ===")
def tot_own(Y,c,z_exp=0.25,d=2):
    z=Y**z_exp; x=z; s=0.0
    while x<math.sqrt(Y):
        L=max(1.0,(x**(d+2)/Y)**(1.0/(d+1))); s+=L**c; x+=L
    return s+z
def tot_at_z(Y,c,z_exp=0.25,d=2):          # h223's model: every piece charged ell(z)
    z=Y**z_exp; Lz=max(1.0,(z**(d+2)/Y)**(1.0/(d+1)))
    n=0; x=z
    while x<math.sqrt(Y):
        L=max(1.0,(x**(d+2)/Y)**(1.0/(d+1))); n+=1; x+=L
    return n*Lz**c+z
Ys=[float(10**k) for k in (10,14,18,22)]
v3={}
for c in (0.0,0.25,0.5,0.75):
    a=np.polyfit(np.log(Ys),np.log([tot_own(Y,c) for Y in Ys]),1)[0]
    b=np.polyfit(np.log(Ys),np.log([tot_at_z(Y,c) for Y in Ys]),1)[0]
    pred_own=0.25 if c<=0.25 else (1+c*2)/(2*3)
    v3[str(c)]=dict(own=round(float(a),4),at_z=round(float(b),4),pred_own=round(float(pred_own),4))
    print(f"  c={c}: own-length {a:.4f} (pred {pred_own:.4f})   h223 charge-at-z {b:.4f}")
out['V3']=v3
json.dump(out,open('verify.json','w'),indent=1)
print("\nwrote verify.json")

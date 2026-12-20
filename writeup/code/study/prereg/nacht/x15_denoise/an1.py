import math
exec(open('tab15.py').read())
R=[row(x) for x in TRAIN]
a,b=1.3203388914270233,25.13633931694903
print(f"{'x':>10} {'kappa':>8} {'c':>6} {'res_ab':>8} {'res_3':>8} "+" ".join(f"{'V'+str(q):>8}" for q in (2,6,30,210,2310))+"  dpsi/sqrt")
for r in R:
    x=r['x'];L=math.log(x)
    r['ra']=r['kappa']-(r['m0']+(a+b/L)*r['w1']);r['r3']=r['kappa']-(r['m0']+3*r['w1'])
    print(f"{x:>10} {r['kappa']:.5f} {(r['kappa']-r['m0'])/r['w1']:6.3f} {r['ra']:+.5f} {r['r3']:+.5f} "+" ".join(f"{r['V'+str(q)]:.6f}" for q in (2,6,30,210,2310)),f" {(r['psi']-x)/math.sqrt(x):+.3f}")

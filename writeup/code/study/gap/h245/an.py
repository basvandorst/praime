import json, numpy as np
rows = json.load(open("main.json"))
print("== C1: degree-2 piece vs the Coppersmith single-N range, at x0 = sqrt(Y) ==")
rs = []
for Y in (1e8, 1e10, 1e12):
    x0 = int(round(Y**0.5)); l = (x0**4/Y)**(1/3.); r = l/Y**0.25
    rs.append((Y, l, Y**0.25, r)); print("  Y=%.0e  l_2=%.0f  Y^(1/4)=%.0f  ratio=%.2f" % (Y,l,Y**0.25,r))
ex = np.polyfit([np.log(r[0]) for r in rs], [np.log(r[3]) for r in rs], 1)[0]
print("  fitted exponent of the ratio in Y: %.4f   (predicted 1/12 = %.4f)" % (ex, 1/12))
l1 = [( (int(round(Y**0.5))**3/Y)**0.5, Y**0.25) for Y in (1e8,1e10,1e12)]
print("  degree-1 cell for contrast: l_1 =", ["%.0f" % a for a,b in l1], "vs Y^(1/4)", ["%.0f" % b for a,b in l1])

print("== C2: n_exc(1/M) vs 2 l / M ==")
for M in (8,16,32,64):
    for Y in (10**8,10**10,10**12):
        sub = [r for r in rows if r["Y"]==Y]
        num = sum(r["n_exc_%d"%M] for r in sub); den = sum(2.0*r["l"]/M for r in sub)
        print("  M=%2d Y=%.0e  pooled ratio = %.3f  (n_exc=%d, 2l/M=%.0f)" % (M,Y,num/den,num,den))

print("== C4: min_M [M + n_exc(1/M)] ==")
L = np.array([r["l"] for r in rows], float); C = np.array([r["minMcost"] for r in rows], float)
A = np.array([r["argminM"] for r in rows], float)
p = np.polyfit(np.log(L), np.log(C), 1)
print("  fitted exponent in l: %.4f  (predicted 0.50)   prefactor exp(%.3f)=%.2f" % (p[0], p[1], np.exp(p[1])))
print("  cost/(2 sqrt(2 l)): min %.2f max %.2f mean %.2f" % tuple(np.percentile(C/(2*np.sqrt(2*L)), [0,100]).tolist()+[float(np.mean(C/(2*np.sqrt(2*L))))]))
print("  argmin M / sqrt(l): min %.2f max %.2f mean %.2f" % (float((A/np.sqrt(L)).min()), float((A/np.sqrt(L)).max()), float((A/np.sqrt(L)).mean())))

print("== C5: break-even M* = 2 x0 / l for the lattice union ==")
for Y in (1e8,1e10,1e12,1e13):
    x0 = int(round(Y**0.5)); l = (x0**4/Y)**(1/3.)
    print("  Y=%.0e  x0=%d  l=%.0f  M* = %.1f" % (Y, x0, l, 2*x0/l))

print("== C7 (corr3): honest cost of the corrected scheme ==")
c3 = json.load(open("corr3.json"))
rr = np.array([r["cost"]/r["sqrtl"] for r in c3]); l3 = np.array([r["l"] for r in c3], float)
cc = np.array([r["cost"] for r in c3], float)
print("  cost/sqrt(l): mean %.2f  range %.2f-%.2f ; fitted exponent %.4f"
      % (rr.mean(), rr.min(), rr.max(), np.polyfit(np.log(l3), np.log(cc),1)[0]))
print("  M/sqrt(l) mean %.2f ; n_corr/sqrt(l) mean %.2f"
      % (float(np.mean([r["M"]/r["sqrtl"] for r in c3])), float(np.mean([r["n_corr"]/r["sqrtl"] for r in c3]))))

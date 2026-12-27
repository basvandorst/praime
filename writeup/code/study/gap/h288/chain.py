# Referee of the reduction chain. Own implementation, exact integers only.
import math, json, sys
def pieces(Y, npieces=25, minell=20):
    x0 = math.isqrt(Y); out=[]
    while len(out) < npieces:
        ell = round((x0**4 / Y)**(1.0/3))          # error-1 cut (section 316's own ell)
        if ell >= minell: out.append((x0, ell))
        x0 += max(ell,1)
    return out
def stats(Y, x0, ell, M):
    D = x0**3
    nm=np=0; sm=0; sp=0; sumr=0; nS=0
    for t in range(ell):
        r = (Y*(x0*x0 - x0*t + t*t)) % D
        if M*r < D:
            nm+=1; sm+=r; sumr+=r; nS+=1
        elif M*(D-r) < D:
            np+=1; sp+=(D-r); sumr+=r; nS+=1
    # E = (sm - sp)/D ; Delta = np - nm ; R(S) = (2*sumr - nS*D)/(2D)
    # identity check: 2D*R = 2*sumr - nS*D   must equal 2D*(Delta/2 + E) = D*Delta + 2*(sm-sp)
    lhs = 2*sumr - nS*D
    rhs = D*(np-nm) + 2*(sm-sp)
    return dict(nS=nS, nm=nm, npl=np, Delta=np-nm, E_num=sm-sp, D=D, ok=(lhs==rhs))
def run(Y, label):
    res={"Y":Y,"label":label,"pieces":[]}
    bad=0
    for (x0, ell) in pieces(Y):
        Ms = max(2, int(round(4*math.sqrt(ell))))          # section 316's stated threshold
        Mstar = max(2, int(round(math.sqrt(2*ell))))       # the table's own optimum
        row={"x0":x0,"ell":ell}
        for nm_,M in (("M4",Ms),("Mstar",Mstar)):
            s = stats(Y,x0,ell,M)
            if not s["ok"]: bad+=1
            absE = abs(s["E_num"])/s["D"]
            row[nm_]={"M":M,"nS":s["nS"],"Delta":s["Delta"],"absE":absE,
                      "ratio":(s["nS"]*M)/(2.0*ell)}
        res["pieces"].append(row)
    res["identity_failures"]=bad
    return res
out={}
for Y,lab in ((10**8,"1e8"),(10**10,"1e10")):
    out[lab]=run(Y,lab)
json.dump(out, open("chain_main.json","w"), indent=1)
for lab in out:
    r=out[lab]; P=r["pieces"]
    for key in ("M4","Mstar"):
        rat=[p[key]["ratio"] for p in P]; aE=[p[key]["absE"] for p in P]
        frac=sum(1 for v in aE if v>=0.5)/len(aE)
        print("%s %s: pieces=%d  max|S|M/(2l)=%.3f median=%.3f   max|E|=%.4f  frac|E|>=0.5 = %.3f"
              %(lab,key,len(P),max(rat),sorted(rat)[len(rat)//2],max(aE),frac))
    print("   identity failures:", r["identity_failures"])

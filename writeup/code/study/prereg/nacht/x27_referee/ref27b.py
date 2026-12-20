exec(open('ref27.py').read().split('print("\\nblind rows')[0])
Kf=1.8246993251660262
a2,b2=1.2085420693742845,27.694758897343146
def chis(K,smcs=1.0):
    c3=cab=0
    for r in rows:
        kc=r['k']-(r['V']-K*r['q'])
        s=math.sqrt(r['s']**2+(smcs**2-1)*r['se']**2)
        c3+=((kc-r['m0']-3*r['w1'])/s)**2;cab+=((kc-r['m0']-(a2+b2/math.log(r['x']))*r['w1'])/s)**2
    return c3,cab
def root(f,lo,hi):
    for _ in range(60):
        m=(lo+hi)/2
        if f(m)>0:lo=m
        else:hi=m
    return m
kr=root(lambda K:chis(K)[0]-16.81,Kf,2.5);print(f"K where chi2_const = 16.81: {kr:.3f} (dK {kr-Kf:+.3f}, {(kr-Kf)/0.111:.1f} naive se)")
ku=root(lambda K:(chis(K)[0]-chis(K)[1])-4,Kf,2.5);print(f"K where race becomes UNDECIDED (dchi2=4): {ku:.3f} (dK {ku-Kf:+.3f}, {(ku-Kf)/0.111:.1f} se)")
mL=sum(math.log(t['x']) for t in tr)/len(tr);mB=sum(math.log(r['x']) for r in rows)/len(rows)
Kt=Kf+0.0742*(mB-mL);print(f"mean log x train {mL:.2f}, blind {mB:.2f}; trend-extrapolated K {Kt:.3f}: chi2_const {chis(Kt)[0]:.2f} ab2 {chis(Kt)[1]:.2f}")
for s in [1.25]:
    print(f"hl17 se x{s}: chi2_const {chis(Kf,s)[0]:.2f} ab2 {chis(Kf,s)[1]:.2f}")
def gls(sk,st4,sth,smcs=1.0,model=3.0):
    nr=len(rows);y=[];M=[[0.0]*nr for _ in range(nr)]
    for r in rows:
        kc=r['k']-(r['V']-Kf*r['q']);c=model if model else a2+b2/math.log(r['x']);y.append(kc-r['m0']-c*r['w1'])
    for i,ri in enumerate(rows):
        for j,rj in enumerate(rows):
            M[i][j]=sk**2*ri['q']*rj['q']+st4**2+sth**2*abs(ri['m0']+3*ri['w1']-1)*abs(rj['m0']+3*rj['w1']-1)
            if i==j:
                th=(abs(ri['m0']+3*ri['w1']-1)*5e-4)**2 if sth>0 else 0
                M[i][j]+=ri['s']**2-th+(smcs**2-1)*ri['se']**2
    A=[row[:]+[y[i]] for i,row in enumerate(M)]
    for i in range(nr):
        for j in range(i+1,nr):
            f=A[j][i]/A[i][i]
            for k in range(nr+1):A[j][k]-=f*A[i][k]
    z=[0]*nr
    for i in reversed(range(nr)):z[i]=(A[i][nr]-sum(A[i][k]*z[k] for k in range(i+1,nr)))/A[i][i]
    return sum(a*b for a,b in zip(y,z))
print("GLS with common-mode systematics (sigma_K, common T4 bias, theory 5e-4|Z-1| made fully correlated, hl17 se scale):")
for sk,st4,sth,ss in [(0.111,0,0,1),(0.111,0.0005,5e-4,1),(0.111,0.0005,5e-4,1.25),(0.15,0.0005,5e-4,1.25),(0.2,0.0005,5e-4,1.25)]:
    print(f"  sK {sk} sT4 {st4} theory-common {sth>0} se x{ss}: chi2_const {gls(sk,st4,sth,ss):.2f}  chi2_ab2 {gls(sk,st4,sth,ss,model=None):.2f}")
cs=[];ws=[]
for r in rows:
    kc=r['k']-(r['V']-Kf*r['q']);cs.append((kc-r['m0'])/r['w1']);ws.append((r['w1']/r['s'])**2)
cw=sum(c*w for c,w in zip(cs,ws))/sum(ws);se=1/math.sqrt(sum(ws))
for sk in [0.111,0.15,0.2]:
    tot=math.hypot(se,0.4346*sk);print(f"weighted c {cw:.3f} +- {se:.3f} stat +- {0.4346*sk:.3f} K-common (sK {sk}) = +- {tot:.3f}: 3 is {(3-cw)/tot:.1f} sigma")
cr=[(r['k']-r['m0'])/r['w1'] for r in rows];print(f"same-weight mean of raw c {sum(c*w for c,w in zip(cr,ws))/sum(ws):.3f} vs corrected {cw:.3f}: mean shift from correction {cw-sum(c*w for c,w in zip(cr,ws))/sum(ws):+.3f}")

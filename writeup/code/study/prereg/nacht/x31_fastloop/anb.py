import sys, math
G=0.5772156649015329; C2=0.6601618158468695739; KMS=G+math.log(2*math.pi)
def Sser(D):
    S=[0.0]*D
    spf=list(range(D))
    for i in range(2,int(D**0.5)+1):
        if spf[i]==i:
            for j in range(i*i,D,i):
                if spf[j]==j: spf[j]=i
    for d in range(2,D,2):
        x=d; v=2*C2; last=0
        while x>1:
            p=spf[x]
            if p!=last and p>2: v*=(p-1)/(p-2)
            last=p; x//=p
        S[d]=v
    return S
def load(fn):
    cps=[]; cur=None
    for ln in open(fn):
        p=ln.split()
        if p[0]=='CP': cur={'A0':int(p[1]),'cnt':int(p[2]),'sL':float(p[3]),'sL2':float(p[4]),'slog':float(p[5]),'H':{}}; cps.append(cur)
        elif p[0]=='H': cur['H'][int(p[1])]=[float(x) for x in p[2:6]]
        elif p[0]=='R': cur['R']=[0.0]+[float(x) for x in p[1:]]
    return cps
def diff(a,b):
    if b is None: return a
    o={'A0':a['A0']+b['cnt'],'cnt':a['cnt']-b['cnt'],'sL':a['sL']-b['sL'],'sL2':a['sL2']-b['sL2'],'slog':a['slog']-b['slog'],'H':{},'R':[x-y for x,y in zip(a['R'],b['R'])]}
    for h in a['H']: o['H'][h]=[x-y for x,y in zip(a['H'][h],b['H'][h])]
    return o
_S=None; _T=None
def tables(D):
    global _S,_T
    if _S is None or len(_S)<D:
        _S=Sser(D); c0=[0.0]*(D+1); c1=[0.0]*(D+1)
        for d in range(1,D): c0[d+1]=c0[d]+_S[d]; c1[d+1]=c1[d]+d*_S[d]
        _T=(c0,c1)
    return _S,_T
def stats(w,h,D=4096):
    cnt=w['cnt']; s1,s2,s3,s4=w['H'][h]
    Vh=s2/(cnt*h); Lbar=w['slog']/cnt
    o={'h':h,'Vh':Vh,'Lbar':Lbar,'predMS':Lbar+1-math.log(h)-KMS,'m1':s1/cnt,'skew':(s3/cnt)/((s2/cnt)**1.5),'m3h':s3/(cnt*h),'kurt':(s4/cnt)/((s2/cnt)**2)}
    o['sdG']=math.sqrt(4*h/(3*cnt))*Vh  # sliding-window Gaussian noise of V/h
    if h<=D-1 and 'R' in w:
        S,(c0,c1)=tables(D)
        ss=h*c0[h]-c1[h]   # sum_{d<h}(h-d)S(d)
        o['predEX']=Lbar+2*ss/h-h
        o['predEXL']=w['sL2']/cnt+2*ss/h-h
        R=w['R']; rr=sum((h-d)*R[d] for d in range(1,h))
        o['Vrec']=w['sL2']/cnt+2*rr/(h*cnt)-2*h*w['sL']/cnt+h
        o['ssMS']=(h*h/2-(h/2)*math.log(h)+(h/2)*(1-KMS))
        o['ss']=ss
    return o
if __name__=='__main__':
    cps=load(sys.argv[1]); mode=sys.argv[2] if len(sys.argv)>2 else 'cum'
    ws=[]
    if mode=='cum': ws=cps
    elif mode=='win':
        k=int(sys.argv[3]) if len(sys.argv)>3 else 1
        ws=[diff(cps[i],cps[i-k] if i-k>=0 else None) for i in range(k-1,len(cps),k)]
    for w in ws:
        print("window A0=%d cnt=%d  psi-mean %.6f  Lam2-mean %.5f  meanlog %.5f"%(w['A0'],w['cnt'],w['sL']/w['cnt'],w['sL2']/w['cnt'],w['slog']/w['cnt']))
        for h in sorted(w['H']):
            o=stats(w,h)
            ex=("EX %.4f res %+.4f (EXL res %+.4f) rec-gate %+.1e"%(o['predEX'],o['Vh']-o['predEX'],o['Vh']-o['predEXL'],o['Vrec']-o['Vh'])) if 'predEX' in o else ""
            print("  h %6d V/h %.4f MS %.4f res %+.4f sdG %.4f | %s | skew %+.4f m3/h %+.3f kurt %.3f"%(h,o['Vh'],o['predMS'],o['Vh']-o['predMS'],o['sdG'],ex,o['skew'],o['m3h'],o['kurt']))

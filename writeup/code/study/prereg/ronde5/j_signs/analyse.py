import sys, math, statistics as st
def load_hl(files):
    hl={}
    for fn in files:
        for l in open(fn):
            t=l.split()
            if not t or t[0]!='n': continue
            n=int(t[1]); f=t[2]; d=dict(zip(t[3::2],t[4::2]))
            hl.setdefault((f,n),{}).update(d)
    return hl
def Ipoly(n):
    s=0
    for e in range(1,n+1):
        if n%e==0:
            m=n//e; mu=1; x=m; p=2
            while p<=x:
                if x%p==0:
                    x//=p
                    if x%p==0: mu=0; break
                    mu=-mu
                p+=1
            s+=mu*2**e
    return s//n
def load_meas(fn):
    M={'fam':{},'perm':[],'sgn':{}}
    fams=[]
    for l in open(fn):
        t=l.split()
        if not t: continue
        if t[0]=='n' and 'sumA' in t: M['head']=dict(zip(t[0::2],t[1::2]))
        elif t[0]=='nadm': M['adm']=dict(zip(t[0::2],t[1::2]))
        elif t[0]=='FAM':
            d=dict(zip(t[2::2],t[3::2])); M['fam'][t[1]]=d; fams.append(t[1])
        elif t[0]=='SPEC': M['spec_'+t[1]]=[float(t[3]),float(t[5]),float(t[7]),float(t[9])]
        elif t[0]=='SGNCORR': M['sgn'][t[1]]=float(t[2])
        elif t[0]=='PERM':
            parts=l.split('|')
            a=[float(x) for x in parts[0].split()[2:]]
            s1=[float(x) for x in parts[1].split()]; s2=[float(x) for x in parts[2].split()]
            g=[float(x) for x in parts[3].split()]
            M['perm'].append((a,s1,s2,g))
    M['fams']=fams
    return M
def dbar_extrap(hl,f,n,nfit):
    pts=[]
    for m in nfit:
        d=hl.get((f,m))
        if d and 'Dbar' in d: pts.append((m,float(d['Dbar'])+m*2*float(d['D3'])/2**m))
    vals=[v for _,v in pts[-4:]]
    dconst=st.mean(vals); sd=max(0.15,st.pstdev(vals)*2)
    d=hl[(f,n)]
    return dconst-n*2*float(d['D3'])/2**n, sd

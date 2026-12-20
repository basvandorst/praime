import sys
Q4={8:2.174567042744960E+05,10:4.064822346386662E+06,12:6.841216671639329E+07,14:1.112835981604013E+09,16:1.789890426740468E+10,17:7.167054774969846E+10,18:2.868481236643085E+11,19:1.147758167755860E+12,20:4.591834673756379E+12,21:1.836909043011957E+13,22:7.348017292227598E+13,23:2.939289548902135E+14,24:1.175733677752142E+15}
def load(fn):
    cls={};F={};H={}
    for ln in open(fn):
        p=ln.split()
        if p[0]=='n': n=int(p[1]);m=int(p[3]);N=int(p[5]);I=int(p[7])
        elif p[0]=='class': cls[int(p[1])]={p[i]:float(p[i+1]) for i in range(2,len(p),2)}
        elif p[0]=='F': F[(int(p[1]),int(p[2]))]=float(p[3])
        elif p[0]=='H': H[(int(p[1]),int(p[2]))]=float(p[3])
    return n,m,N,I,cls,F,H
def analyse(fn,verbose=True):
    n,m,N,I,cls,F,H=load(fn)
    rho4N=I**4/N**3; base=I*I/N
    sumH=sum(H.values()); sumF=sum(F.values())
    sA2=sum(c['sA2'] for c in cls.values()); sA=sum(c['sA'] for c in cls.values())
    out={'n':n,'m':m,'N':N,'I':I}
    out['gateQ4']=64*3*sumH/Q4[n]-1 if n in Q4 else None
    out['gateF']=sA2-2*I*(I-1)-3*sumF; out['gateA']=sA-I*(I-1)
    Htot=3*sumH*rho4N; bias=sA2-2*I*(I-1)-Htot
    out['c_tot']=N*bias/Htot
    lin=sum(2*base*(c['sSA']-base*c['sS2']) for c in cls.values())
    out['clin_tot']=N*lin/Htot
    prof=[]
    for j in range(m):
        Hj=rho4N*(2*sum(H[(j,k)] for k in range(j))+sum(H[(k,j)] for k in range(j+1,m)))
        c=cls[j]; b=c['sA2']-2*c['sA']-Hj; l=2*base*(c['sSA']-base*c['sS2'])
        prof.append((j,N*b/Hj,N*l/Hj,N*(b-l)/Hj,Hj/Htot))
    out['prof']=prof
    cells={}
    for (j,k),h in H.items():
        hh=h*rho4N; ex=F[(j,k)]-hh
        linlow=(2**j/N)*2*base*(cls[k]['sSA']-base*cls[k]['sS2'])
        linhigh=(2**k/N)*2*base*(cls[j]['sSA']-base*cls[j]['sS2'])
        if hh<=0: continue
        cells[(j,k)]=(N*ex/hh, N*(ex-linlow)/hh, N*(ex-linlow-2*linhigh)/hh, 3*hh/Htot)
    out['cells']=cells
    if verbose:
        print("n",n,"I",I,"gateQ4 %.2e"%out['gateQ4'] if out['gateQ4'] is not None else "", "gateF",out['gateF'],"gateA",out['gateA'],"c_tot %.3f clin_tot %.3f"%(out['c_tot'],out['clin_tot']))
        print(" g-class profile: j, c_j(raw), lin_j, cq_j, massfrac")
        for p in prof[max(0,m-9):]: print("  %2d %8.3f %8.3f %8.3f %.4f"%p)
        print(" cells r_raw(j,k) top 6x6 (rows j=m-1.., cols k=j-1 down)")
        for j in range(m-1,m-7,-1):
            print("  j=%2d "%j+" ".join("%7.2f"%cells.get((j,k),(0,0,0,0))[0] for k in range(j-1,max(j-7,-1),-1)))
        print(" cells E-form (shift=low elt removed) ")
        for j in range(m-1,m-7,-1):
            print("  j=%2d "%j+" ".join("%7.2f"%cells.get((j,k),(0,0,0,0))[1] for k in range(j-1,max(j-7,-1),-1)))
        print(" cells de-linearised r3 = N(ex - linlow - 2 linhigh)/H ")
        for j in range(m-1,m-7,-1):
            print("  j=%2d "%j+" ".join("%7.2f"%cells.get((j,k),(0,0,0,0))[2] for k in range(j-1,max(j-7,-1),-1)))
        r3tot=sum(v[2]*v[3] for v in cells.values()); print(" r3_tot (mass-weighted) %.3f ; 3*clin_tot %.3f ; c_tot %.3f"%(r3tot,3*out['clin_tot'],out['c_tot']))
        print(" excess share by k (lowest degree in plane), cumulative from k=0: raw")
        tot=sum(v[0]*v[3] for v in cells.values())
        for k in range(0,m-1):
            s=sum(v[0]*v[3] for (j,kk),v in cells.items() if kk==k); ms=sum(v[3] for (j,kk),v in cells.items() if kk==k)
            print("  k=%2d excess_share %7.4f mass_share %7.4f ratio(c_k) %8.3f"%(k,s/tot,ms,s/ms))
    return out
if __name__=='__main__':
    for fn in sys.argv[1:]: analyse(fn)

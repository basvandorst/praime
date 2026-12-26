import numpy as np, json
M=1<<20; b=(np.arange(M)+0.5)/M; out={}
for gamma in [1e-4]:
    K0=1.1447*gamma**(-1/3); W=int(3*K0)+1
    a=np.full(M,np.inf)
    for k in range(1,W+1):
        kb=k*b; a=np.minimum(a,k*k*gamma+np.abs(kb-np.rint(kb)))
    delta=a.copy(); a=1.0-a
    T0=1.3104*gamma**(1/3)
    res={'K0':K0,'T0':T0,'T0*K0':T0*K0,'max_delta':float(delta.max()),'max_delta*K0':float(delta.max()*K0)}
    rows=[]
    for h in [1,2,3,5,8,12]:
        Phi=(np.exp(2j*np.pi*h*a)-1)/(2j*np.pi*h)   # coefficient of e(h beta) in psi(b)-psi(b-a)
        F=np.fft.fft(Phi)/M                           # F[R] = int Phi e(-R b) db
        l1=float(np.abs(F).sum()); l2=float((np.abs(F)**2).sum())
        rows.append({'h':h,'L1_R':l1,'L2_R':l2,'sup_Phi':float(np.abs(Phi).max()),'sup_Phi*K0':float(np.abs(Phi).max()*K0),
                     'Phi_h(0)':[float(Phi[0].real),float(Phi[0].imag)],'sum_R_F':[float(F.sum().real),float(F.sum().imag)],
                     'F0':[float(F[0].real),float(F[0].imag)]})
    res['rows']=rows
    # box total sum_{h<=N} sum_{|R|<=N'} |w|, eps=0.25
    for eps in [0.25]:
        rho=0.69254*gamma**(1/3); N=int(round(1/(eps*rho))); Np=int(round(1.5*K0*N))
        tot=0.0; perh=[]
        for h in range(1,N+1):
            Phi=(np.exp(2j*np.pi*h*a)-1)/(2j*np.pi*h); F=np.abs(np.fft.fft(Phi))/M
            s=float(F[:Np+1].sum()+F[M-Np:].sum()); tot+=s
            if h in (1,2,3,5,8,12,20,40,80,N): perh.append((h,s))
        res['eps%g'%eps]={'N':N,'Np':Np,'box_total':tot,'box_total_over_K0':tot/K0,'per_h_box':perh}
    out['gamma=%g'%gamma]=res
print(json.dumps(out,indent=1))
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH194/ref_fft.json','w'),indent=1)

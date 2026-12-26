import numpy as np, json
out=[]
for gamma in [1e-6,1e-4]:
    M=1<<22; b=(np.arange(M)+0.5)/M
    K0=1.1447*gamma**(-1/3); W=int(3*K0)+1
    d=np.full(M,np.inf)
    for k in range(1,W+1):
        kb=k*b; d=np.minimum(d,k*k*gamma+np.abs(kb-np.rint(kb)))
    del b; a=1.0-d
    for h in [1,3,10,30,64,114,200,300]:
        F=np.abs(np.fft.fft((np.exp(2j*np.pi*h*a)-1)/(2j*np.pi*h)))/M
        Rs=int(np.sqrt(h/gamma)); tot=float(F.sum())
        small=float(F[:Rs+1].sum()+F[M-Rs:].sum())
        rec={'gamma':gamma,'h':h,'L1':tot,'m_small':small,'share':small/tot,'h*m_small':h*small,'h*m_small/K0':h*small/K0,'Rsmall':Rs,'Rsmall/K0^2':Rs/K0**2}
        print({k:(round(v,4) if isinstance(v,float) else v) for k,v in rec.items()}); out.append(rec)
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH194/ref_fft3.json','w'),indent=1)

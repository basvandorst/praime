import numpy as np, json
out=[]
for gamma,Mexp in [(1e-4,20),(1e-4,21),(1e-4,22),(1e-6,22)]:
    M=1<<Mexp; b=(np.arange(M)+0.5)/M
    K0=1.1447*gamma**(-1/3); W=int(3*K0)+1
    d=np.full(M,np.inf)
    for k in range(1,W+1):
        kb=k*b; d=np.minimum(d,k*k*gamma+np.abs(kb-np.rint(kb)))
    del b
    meand=float(d.mean()); a=1.0-d
    for h in [1,3]:
        Phi=(np.exp(2j*np.pi*h*a)-1)/(2j*np.pi*h)
        F=np.abs(np.fft.fft(Phi))/M
        Rs=int(np.sqrt(h/gamma))
        small=float(F[:Rs+1].sum()+F[M-Rs:].sum())
        wrong=float(np.abs(np.fft.fft(np.exp(-2j*np.pi*h*a))).sum()/M/(2*np.pi*h))
        rec={'gamma':gamma,'M':Mexp,'h':h,'K0':K0,'mean_delta*K0':meand*K0,'L1_true':float(F.sum()),'L1_hprof_def':wrong,
             'F0':float(F[0]),'smallR_frac':small/float(F.sum()),'Rsmall':Rs}
        print(rec); out.append(rec)
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH194/ref_fft2.json','w'),indent=1)

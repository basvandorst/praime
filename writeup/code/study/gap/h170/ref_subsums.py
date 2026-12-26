import numpy as np, json
Y=10**8; X=int(round(Y**0.45)); xs=np.arange(X+1,2*X+1); u=Y/xs.astype(float)
psi=lambda v: v-np.floor(v)-0.5
out={}
for t in [0.0,0.01,0.03,0.1,0.2]:
    S=np.cumsum(psi(u)-psi(u+t)) if t>0 else np.cumsum(psi(u))
    out[str(t)]={"max_abs_partial_sum":float(np.abs(S).max()),"full_sum":float(S[-1])}
out["sqrtX"]=X**0.5; out["Y^131/416"]=Y**(131/416); out["Y^(1/3)"]=Y**(1/3)
json.dump(out,open("ref_subsums.json","w"),indent=1); print(out)

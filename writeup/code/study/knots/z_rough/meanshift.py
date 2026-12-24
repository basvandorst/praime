import numpy as np, sys
tag = sys.argv[1]
d = np.load(f"data_{tag}.npz"); di = np.load(f"int_{tag}.npz")
S = d["S"].astype(float); Si = di["Sint"].astype(float); P = len(d["primes"]); J = int(di["J"]); delta = P / J
Ssm = d["S_sm7"].astype(float); Sismo = di["Ssm"].astype(float)
dk = S - delta * Si; K = len(S)
print(f"[{tag}] E[S^p]={S.mean():.2f} delta*E[S^int]={delta*Si.mean():.2f} mean shift Delta={dk.mean():.2f} +- {dk.std()/np.sqrt(K):.2f} (k-wise s.e.; 10-block s.e. {np.array([x.mean() for x in np.array_split(dk,10)]).std()/np.sqrt(10):.2f})")
dsm = Ssm - delta * Sismo; dro = (S - Ssm) - delta * (Si - Sismo)
print(f"  smooth part shift {dsm.mean():.2f} +- {dsm.std()/np.sqrt(K):.2f}; rough part shift {dro.mean():.2f} +- {dro.std()/np.sqrt(K):.2f}")
print(f"  mean-shift contribution to the cross term 2*Delta_ro*E[S_sm]/P = {2*dro.mean()*Ssm.mean()/P:.4f}; delta*cross^int = {delta*2*(Sismo*(Si-Sismo)).mean()/J:.4f}; sum = {2*dro.mean()*Ssm.mean()/P + delta*2*(Sismo*(Si-Sismo)).mean()/J:.4f}; measured prime cross = {2*(Ssm*(S-Ssm)).mean()/P:.4f}")

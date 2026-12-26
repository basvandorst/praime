# gapH163: share of the arithmetic (shift-dependent) weight sitting in blocks with p'/q < Y^0.039 (no residue-split saving with pairs up to A^12).
import math, json, numpy as np
import sys; sys.path.insert(0,'.')
from common import *
ratio = {(0,0.1):0.0,(0.1,0.5):0.03,(0.5,1):0.11,(1,2):0.28,(2,4):0.24,(4,8):0.53}   # sup|g-gbar|/sup|g| per lambda bin (h157 and own run, averaged)
out={}
for Y0 in (10**8,10**10,10**12):
    tab=np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
    Q,Pp,Nn,F,M,kap=(tab[k] for k in ("Q","Pp","Nn","F","M","kap"))
    G=F-kap[:,None]*M; G-=G.mean(1,keepdims=True); sup=np.abs(G).max(1)
    lam=2*Nn**1.5/math.sqrt(Y0+1); w=np.zeros(len(Q))
    for (lo,hi),r in ratio.items():
        s=(lam>=lo)&(lam<hi); w[s]=sup[s]*r
    sq=(Pp/Q) < Y0**0.039
    out[str(Y0)]=dict(arith_total=float(w.sum()), arith_share_of_trivial=float(w.sum()/sup[lam<8].sum()), share_in_square_blocks=float(w[sq].sum()/w.sum()), nsq=int(sq.sum()))
    print(Y0, {k:(round(v,4) if isinstance(v,float) else v) for k,v in out[str(Y0)].items()})
json.dump(out,open('ref_arshare.json','w'),indent=1)

# Convert the z_psi class profiles into the three column objects via the exact identity
# S1=(S+E)/2, S5=(S-E)/2  =>  X_oo=(Psi11+Psi55+2Psi15)/4, X_ee=(Psi11+Psi55-2Psi15)/4, X_oe=(Psi11-Psi55)/4
import json, numpy as np
P='/home/bas/praime/writeup/code/study/knots/z_psi/'
cells={t:json.load(open(P+'psi_%s.json'%t)) for t in 'ABT'}
lams=['0.2500','0.5000','1.0000']
out={}
print('training values (kernel units): X_oo, X_ee, X_oe per cell; combined = inverse-variance mean, se = max(weighted se, half spread)')
for lam in lams:
    rows=[]
    for t in 'ABT':
        r=cells[t]['res'][lam]; a,sa=r['11']; b,sb=r['55']; c,sc=r['15']
        # errors: treat the three as independent (conservative-ish); the bootstrap covariances are not stored
        Xoo=(a+b+2*c)/4; Xee=(a+b-2*c)/4; Xoe=(a-b)/4
        soo=np.sqrt(sa**2+sb**2+4*sc**2)/4; see=soo; soe=np.sqrt(sa**2+sb**2)/4
        rows.append((Xoo,soo,Xee,see,Xoe,soe)); print(lam,t,'%.2f+-%.2f  %.2f+-%.2f  %.2f+-%.2f'%rows[-1])
    R=np.array(rows); comb=[]
    for i in range(3):
        v=R[:,2*i]; s=R[:,2*i+1]; w=1/s**2; m=(w*v).sum()/w.sum(); se=max(1/np.sqrt(w.sum()),(v.max()-v.min())/2)
        comb.append((m,se))
    out[lam]=comb; print(lam,'COMBINED  X_oo %.2f+-%.2f  X_ee %.2f+-%.2f  X_oe %.2f+-%.2f'%(comb[0]+comb[1]+comb[2]))
json.dump(out,open('pred.json','w'),indent=1)
# plateau check on existing z_mod8 test-cell data (lam 4,10,20): pair11, pair55, pair15 with s.e. (RESULT.md table)
mod8={4:((-0.88,0.53),(-0.78,0.44),(0.61,0.33)),10:((-1.51,0.29),(-1.31,0.29),(0.35,0.22)),20:((-1.68,0.21),(-1.77,0.20),(0.30,0.16))}
print('\nexisting z_mod8 [60000,90000) data converted (not blind): lam, X_oo, X_ee, X_oe ; derived plateaus -1, -1, 0')
for lam,((a,sa),(b,sb),(c,sc)) in mod8.items():
    print(lam,'X_oo %.2f+-%.2f  X_ee %.2f+-%.2f  X_oe %.2f+-%.2f'%((a+b+2*c)/4,np.sqrt(sa**2+sb**2+4*sc**2)/4,(a+b-2*c)/4,np.sqrt(sa**2+sb**2+4*sc**2)/4,(a-b)/4,np.sqrt(sa**2+sb**2)/4))

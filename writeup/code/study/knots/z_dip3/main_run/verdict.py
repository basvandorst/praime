import json, numpy as np
pred=json.load(open('pred_G.json')); Lv=json.load(open('decomp_G_levels.json')); Pr=json.load(open('decomp_G_prime.json'))
nb=0; passb=0; cres=[]; dres=[]
for key,v in pred.items():
    L=Lv[key]; Q=Pr[key]; Pp=Q['J'][0]
    def u(E,J): return Pp*np.array(E)/np.array(J)**2
    R7=u(L['E_oro'],L['J'])[0]-u(L['E_Dro'],L['J'])[0]-u([sum(c) for c in L['E_CR']],L['J'])[0]
    XR7=u(L['E_X'],L['J'])[0]-u([sum(c) for c in L['E_CX']],L['J'])[0]
    Rp=u(Q['E_oro'],Q['J'])[0]-u(Q['E_Dro'],Q['J'])[0]-u([sum(Q['E_CR'][0])],Q['J'])[0]
    XRp=u(Q['E_X'],Q['J'])[0]-u([sum(Q['E_CX'][0])],Q['J'])[0]
    Vp=(u(Q['E_osm'],Q['J'])+u(Q['E_oro'],Q['J'])+u(Q['E_X'],Q['J']))[0]
    RXp=Rp+XRp; ok=abs(RXp-v['pred_RXp'])<=v['tol_RXp']; nb+=1; passb+=ok
    print('%-7s P %.0f (pred %.0f)  V_p %.3f (thin %.3f)  (R+XR)_p meas %.3f pred %.3f tol %.3f %s | R_p/R_7 %.3f XR_p/XR_7 %.3f (R+XR) ratio %.3f pred %.3f'%(
        key,Pp,v['P'],Vp,v['T31'],RXp,v['pred_RXp'],v['tol_RXp'],'PASS' if ok else 'FAIL',Rp/R7,XRp/XR7 if XR7 else float('nan'),RXp/(R7+XR7),v['pred_ratio_RX']))
    cls=int(key.split('|')[1])
    if cls==1: cres.append(abs(Rp/R7-XRp/XR7)/abs(Rp/R7)<=0.03)
    if cls==3 and not key.startswith('a2.0'): dres.append(abs(RXp/(R7+XR7)/v['pred_ratio_RX']-1)<=0.05)
print('clause b %d/%d  clause c %d/%d  clause d %d/%d'%(passb,nb,sum(cres),len(cres),sum(dres),len(dres)))

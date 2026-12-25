import json, numpy as np
D='/home/bas/praime/writeup/code/study/knots/z_roughladder/'
for cell,P in (('A',None),('B',None)):
    lev=json.load(open(D+f'decomp_{cell}_levels.json')); pr=json.load(open(D+f'decomp_{cell}_prime.json'))
    print('cell',cell)
    for key in lev:
        L=lev[key]; Q=pr[key]
        J=np.array(L['J']+Q['J']); Jsm=np.array(L['Jsm']+Q['Jsm']); Jro=np.array(L['Jro']+Q['Jro'])
        oro=np.array(L['E_oro']+Q['E_oro']); osm=np.array(L['E_osm']+Q['E_osm']); X=np.array(L['E_X']+Q['E_X'])
        Dro=np.array(L['E_Dro']+Q['E_Dro']); Dsm=np.array(L['E_Dsm']+Q['E_Dsm'])
        CR=np.array([sum(c) for c in L['E_CR']]+[sum(Q['E_CR'][0])]); CX=np.array([sum(c) for c in L['E_CX']]+[sum(Q['E_CX'][0])])
        R=oro-Dro-CR; XR=X-CX; tot=osm+oro+X   # E[S^2]-J
        Pp=Q['J'][0]  # primes count in window = J_prime
        # delta-units: P*E/J^2 with P = prime count of the window (same for all levels)
        u=lambda E: Pp*E/J**2
        print(f" {key}: J {J.astype(int).tolist()}")
        print(f"   R    {np.round(u(R),3).tolist()}  ratio/7 {np.round(u(R)/u(R)[0],3).tolist()}")
        print(f"   Dro  {np.round(u(Dro),3).tolist()}  ratio {np.round(u(Dro)/u(Dro)[0],3).tolist()}")
        print(f"   XR   {np.round(u(XR),3).tolist()}  ratio {np.round(u(XR)/u(XR)[0],3).tolist()}")
        print(f"   osm  {np.round(u(osm),3).tolist()}  ratio {np.round(u(osm)/u(osm)[0],3).tolist()}")
        print(f"   tot  {np.round(u(tot),3).tolist()}  CR {np.round(u(CR),3).tolist()} CX {np.round(u(CX),3).tolist()}")
        print(f"   oro  {np.round(u(oro),3).tolist()}  Jsm/J {np.round(Jsm/J,3).tolist()}")

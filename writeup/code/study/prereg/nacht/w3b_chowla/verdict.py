import sys,re,math
def tol_v1(n): return 2**(-n/4)
def tol_k(n): return 2**(-(n-8)/4)
FR={2:[1/2,1/4,1/4],7:[3/4,3/16,1/16],11:[7/8,7/64,1/64]}
res=[]
for line in open(sys.argv[1]):
    t=line.split()
    if 'V1' in t:
        n=int(t[0][2:]); R=float(t[2][2:]); k=float(t[3][5:])
        res.append(('V1',n,R,1,tol_v1(n),abs(R-1)<=tol_v1(n)))
        res.append(('V2',n,k,3,tol_k(n),abs(k-3)<=tol_k(n)))
    elif 'V3' in t:
        n=int(t[0][2:]); P=int(t[2][2:])
        for c in range(3):
            v=float(t[3+c].split('=')[1]); tl=tol_v1(n)/math.sqrt(FR[P][c])
            res.append((f'V3 P={P} v={c}',n,v,1,tl,abs(v-1)<=tl))
    elif t[0].startswith('n=') and 'LV' in line:
        n=int(t[0][2:]); v=float(t[1][3:]); res.append(('LV',n,v,1,tol_v1(n),abs(v-1)<=tol_v1(n)))
    elif t[0]=='X':
        kind=t[1]; n=int(t[2][2:]); m=int(t[3][2:]); Q=int(t[4][2:]); c=int(t[5][6:]); rho=float(t[6][4:]); pred=float(t[7][5:]); K=int(t[8][2:])
        d=m-n
        if kind=='L': pred=2**(-d/2)
        tl=2*tol_v1(n)*pred+3*math.sqrt(2/K)
        res.append((f'X{kind} Q={Q} v={c}',f'{n}->{m}',rho,pred,tl,abs(rho-pred)<=tl))
for r in res: print(f'{r[0]:16s} n={r[1]!s:7s} obs={r[2]:.5f} pred={r[3]:.5f} tol={r[4]:.5f} {"PASS" if r[5] else "FAIL"}')
print('total',len(res),'pass',sum(r[5] for r in res))

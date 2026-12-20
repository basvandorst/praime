import sys
P={'k1':1.33,'k2':1.29,'k4':1.24,'near':1.29,'far':1.03,'F3_N10':0.0268,'F3_N11':0.0244,'F3_N13':0.0206}
O={k:0.0 for k in P}
def tol(k): return 0.0067 if k.startswith('F3') else 0.35
a=sys.argv[1:]
if not a: print('usage: verdict1.py name value se ...'); sys.exit()
for i in range(0,len(a),3):
    k,m,se=a[i],float(a[i+1]),float(a[i+2])
    cp=abs(m-P[k])<=2.58*se+tol(k); co=abs(m-O[k])<=2.58*se+tol(k)
    print('%-8s measured %.4f +- %.4f   P\' %.4f: %s   O 0: %s'%(k,m,se,P[k],'compatible' if cp else 'NOT compatible','compatible' if co else 'NOT compatible'))

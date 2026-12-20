from sympy import isprime
from itertools import combinations
mine={5:'10213053251',6:'1012031234062461463',7:'1021304150624354652361',8:'10203123405142534560716273657467',9:'1021304150617082342536273845647687581',10:'101203123405142534560716273647567809182938495869789'}
emm={5:'10213053251',6:'1021302341504253451',7:'1021304150624354652361',8:'10213041506170234253456275637467',9:'1021304150617082342536273845647687581',10:'102031405123416071809152453627382938465749676859789'}
for K in range(5,11):
    for name,s in (('mine',mine[K]),('emm',emm[K])):
        D=set(s); pairs={frozenset((a,b)) for a,b in zip(s,s[1:]) if a!=b}
        ok=len(D)==K and all(frozenset(p) in pairs for p in combinations(D,2)) and all(a!=b for a,b in zip(s,s[1:]))
        print(K,name,len(s),'digits ok' if ok else 'BAD', 'prime' if isprime(int(s)) else 'COMPOSITE', 'smaller' if name=='mine' and int(s)<int(emm[K]) else ('equal' if name=='mine' and s==emm[K] else ''))

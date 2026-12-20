import itertools, numpy as np, sys
from sympy import isprime
L={
'en':{'two':2,'three':3,'five':5,'seven':7,'eleven':11,'thirteen':13,'seventeen':17,'nineteen':19},
'es':{'dos':2,'tres':3,'cinco':5,'siete':7,'once':11,'trece':13,'diecisiete':17,'diecinueve':19},
'fr':{'deux':2,'trois':3,'cinq':5,'sept':7,'onze':11,'treize':13,'dixsept':17,'dixneuf':19},
'it':{'due':2,'tre':3,'cinque':5,'sette':7,'undici':11,'tredici':13,'diciassette':17,'diciannove':19},
'de':{'zwei':2,'drei':3,'fuenf':5,'sieben':7,'elf':11,'dreizehn':13,'siebzehn':17,'neunzehn':19},
'pt':{'dois':2,'tres':3,'cinco':5,'sete':7,'onze':11,'treze':13,'dezessete':17,'dezenove':19},
'nl':{'twee':2,'drie':3,'vijf':5,'zeven':7,'elf':11,'dertien':13,'zeventien':17,'negentien':19},
}
PERM={}
def perms(k):
    if k not in PERM: PERM[k]=np.array(list(itertools.permutations(range(10),k)),dtype=np.int8)
    return PERM[k]
maxl=int(sys.argv[1]) if len(sys.argv)>1 else 5; maxr=int(sys.argv[2]) if len(sys.argv)>2 else 3
out=[]
for lang,W in L.items():
    words=list(W)
    for nl in range(2,maxl+1):
        for lhs in itertools.combinations_with_replacement(words,nl):
            s=sum(W[w] for w in lhs)
            for nr in range(1,maxr+1):
                for rhs in itertools.combinations_with_replacement(words,nr):
                    if sum(W[w] for w in rhs)!=s or set(lhs)&set(rhs): continue
                    if nr>nl: continue
                    used=set(lhs)|set(rhs); letters=sorted(set(''.join(used)))
                    if len(letters)>10: continue
                    coef=np.zeros(len(letters),dtype=np.int64)
                    for w in lhs:
                        for i,c in enumerate(reversed(w)): coef[letters.index(c)]+=10**i
                    for w in rhs:
                        for i,c in enumerate(reversed(w)): coef[letters.index(c)]-=10**i
                    P=perms(len(letters))
                    m=(P.astype(np.int64)@coef)==0
                    for w in used: m&=P[:,letters.index(w[0])]!=0
                    sols=[]
                    for row in P[m]:
                        val={w:int(''.join(str(row[letters.index(c)]) for c in w)) for w in used}
                        sols.append(val)
                    if not sols: continue
                    good=[v for v in sols if all(isprime(x) for x in v.values())]
                    if good:
                        for v in good:
                            out.append((lang,'+'.join(lhs)+'='+'+'.join(rhs),len(sols),v))
                            print(lang,'+'.join(lhs),'=','+'.join(rhs),'nsol=',len(sols),v,flush=True)

import json,sys
ex=json.load(open('exact30.json'))
for M,E in ex.items():
    G=E['G']; g=len(G); row=[]
    for n in range(10,25):
        pi=E['pi'][str(n)]
        vals={}
        for v in pi: vals[v]=vals.get(v,0)+1
        row.append(sum(c*(c-1)//2 for c in vals.values()))
    print(M,g,row)

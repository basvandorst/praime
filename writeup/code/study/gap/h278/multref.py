import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s1ref import S1_spectrum, W_spectrum
out=[]
for p,e,n in [(3,1,2),(3,1,3),(5,1,2)]:
    F,sv=S1_spectrum(p,e,n); sv.pop('BAD',None); wv=W_spectrum(p,e,n)
    d={"q":p**e,"n":n,"S1_mult":sorted(sv.values()),"S1_total":sum(sv.values()),
       "W_mult":sorted(wv.values()),"W_total":sum(wv.values())}
    out.append(d); print(json.dumps(d))
json.dump(out,open("mult.json","w"),indent=1)

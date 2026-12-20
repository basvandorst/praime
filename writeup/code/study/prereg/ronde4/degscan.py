import math,collections,sys
exec(open('analyse_b.py').read().split('data=collections')[0])
n=int(sys.argv[2]) if len(sys.argv)>2 else 24
g=collections.defaultdict(list)
for line in open(sys.argv[1]):
    w=line.split()
    if w[0]!='T': continue
    h=int(w[1]); A=int(w[2]); base=I(n)**2/2**n
    g[deg(h)].append((A-S(h)*base)/math.sqrt(base))
print(f"n = {n}   Var(w) by degree of the shift   (experiment B used deg h <= 11)")
for k in sorted(g):
    v=g[k]; m=sum(v)/len(v); var=sum((x-m)**2 for x in v)/(len(v)-1)
    print(f"  deg h = {k:>2}   shifts {len(v):>4}   mean(w) {m:+7.3f}   Var(w) {var:7.3f}   sd(w) {math.sqrt(var):6.3f}")

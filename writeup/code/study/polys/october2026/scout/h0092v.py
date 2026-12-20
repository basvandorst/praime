import sys, ast, gmpy2
def check(bottom):
    n=len(bottom); levels=[bottom]
    while len(levels[-1])>1:
        B=levels[-1]; k=len(B)-1
        levels.append([[B[i][j]+B[i+1][j]+B[i+1][j+1] for j in range(i+1)] for i in range(k)])
    vals=[v for L in levels for r in L for v in r]
    return len(vals), len(set(vals))==len(vals), all(gmpy2.is_prime(v) for v in vals), levels[-1][0][0], sum(vals)
haga5=[[15373],[23173,8443],[30253,8053,2063],[4283,7283,6653,1213],[10903,14923,6803,16673,21313]]
print("Haga n=5 latest:",check(haga5))
for line in sys.stdin:
    if line.startswith("BOTTOM"): print(check(ast.literal_eval(line[6:])), line[6:].strip())

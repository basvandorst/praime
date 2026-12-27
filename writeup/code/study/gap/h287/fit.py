import json, math, random
res = json.load(open("f_main.json"))
P = [(p["ell"], abs(p["E"]), p["E"], r["tag"]) for r in res for p in r["pieces"]]
xs = [math.log(e) for e,a,_,_ in P]; ys = [math.log(max(a,1e-9)) for e,a,_,_ in P]
def ols(xs, ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys)); sxx=sum((x-mx)**2 for x in xs)
    b=sxy/sxx; a=my-b*mx
    r=[y-(a+b*x) for x,y in zip(xs,ys)]; s2=sum(v*v for v in r)/(n-2)
    return b, math.sqrt(s2/sxx), a
b, se, a = ols(xs, ys)
rnd=random.Random(99); bs=[]
for _ in range(2000):
    idx=[rnd.randrange(len(xs)) for _ in xs]
    try: bs.append(ols([xs[i] for i in idx],[ys[i] for i in idx])[0])
    except ZeroDivisionError: pass
bs.sort()
print("pooled OLS exponent of |E| vs ell: %.4f +- %.4f (nominal), bootstrap 95%% [%.3f, %.3f]"
      % (b, se, bs[len(bs)//40], bs[-len(bs)//40]))
print("n = %d pieces, ell range %d..%d" % (len(P), min(p[0] for p in P), max(p[0] for p in P)))
for r in res:
    E=[p["E"] for p in r["pieces"]]; A=sorted(abs(x) for x in E)
    print("  %-22s |E| median %.3f  max %.3f  frac|E|<0.5: %.2f  mean E %+.3f  (ell med %d)"
          % (r["tag"], A[len(A)//2], A[-1], sum(1 for x in A if x<0.5)/len(A),
             sum(E)/len(E), sorted(p["ell"] for p in r["pieces"])[len(E)//2]))
# candidate-window view: how many integers lie within +-|E|max of sum_delta
for r in res:
    mx=max(abs(p["E"]) for p in r["pieces"]); el=sorted(p["ell"] for p in r["pieces"])[len(r["pieces"])//2]
    print("  %-22s max|E| %.2f -> %d candidate integers; sqrt(ell)=%.1f; max|E|/sqrt(ell)=%.3f"
          % (r["tag"], mx, int(2*mx)+1, math.sqrt(el), mx/math.sqrt(el)))

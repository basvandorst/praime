import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep("""["Riemann pointwise: next odd spike","next odd n > p where Λ̂(n) = 2 − (4/√n) · Σ cos(γ ln n), over the chosen zeros with γ ≤ πn/2, is above ¾ ln n","riemann-point",""]
""","""["Riemann pointwise: next odd spike","next odd n > p where Λ̂(n) = 2 − (4/√n) · Σ cos(γ ln n), over the chosen zeros with γ ≤ πn/2, is above ¾ ln n","riemann-point",""],
["Riemann pointwise on 6k ± 1","next n = 6k ± 1 > p where Λ̂₆(n) = 3 − (4√3/√n) · Σ cos(γ ln n ± π/6), over the chosen zeros with γ ≤ πn/3, less the known steps at powers of 2 and 3, is above ¾ ln n","riemann-wheel6",""]
""")
rep("""function riemannPoint(p,K){""","""const wheelCache={K:-1,m:new Map()};
function lambdaHat6(n,K){
 if(wheelCache.K!==K||wheelCache.m.size>300000){wheelCache.K=K;wheelCache.m=new Map();}
 let v=wheelCache.m.get(n);if(v!==undefined)return v;
 const G=zetaZeros(K),L=Math.log(n),cap=Math.PI*n/3,sh=(n%6===1?1:-1)*Math.PI/6,a=n%6===1?4:2;let s=0,i=0;
 for(;i<K&&G[i]<=cap;i++)s+=Math.cos(G[i]*L+sh);
 const full=i<K,T=full?cap:(K?G[K-1]:0);
 v=T>0?(cap/T)*(3-4*Math.sqrt(3)*s/Math.sqrt(n)):0;
 if(full)for(const q of [2,3])for(let m=q;m<=8*n;m*=q){const d=m-n,x=Math.PI*d/6;v-=Math.log(q)*(Math.sin(x)/x)*Math.sin(Math.PI*(d-a)/6)/Math.sin(-Math.PI*a/6);}
 wheelCache.m.set(n,v);return v;
}
function riemannWheel6(p,K){if(p<2)return 2;if(p<3)return 3;for(let n=p+1;n<=p+400;n++){if(n%6!==1&&n%6!==5)continue;if(lambdaHat6(n,K)>0.75*Math.log(n))return n;}return null;}
function riemannPoint(p,K){""")
rep(""" case "riemann-point": y=riemannPoint(p,zeroCount());break;
""",""" case "riemann-point": y=riemannPoint(p,zeroCount());break;
 case "riemann-wheel6": y=riemannWheel6(p,zeroCount());break;
""")
rep(""""riemann-next","riemann-point"]""",""""riemann-next","riemann-point","riemann-wheel6"]""")
rep("""With fewer zeros than πn/2 needs, the sum stops at the last chosen zero.</p>""","""With fewer zeros than πn/2 needs, the sum stops at the last chosen zero. Transformation 127 does the same on the numbers 6k ± 1 only and needs the zeros up to πn/3.</p>""")
open(f,'w',encoding='utf-8').write(t)

import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep("""from the chosen zeros with γ ≤ 0.2·πn, the primes below the circle and its own earlier decisions","riemann-decode",""]
""","""from the chosen zeros with γ ≤ 0.2·πn, the primes below the circle and its own earlier decisions","riemann-decode",""],
["Least witness of 1 + 8k·p! (prime by theorem)","least n > p with Kronecker symbol (1 + 8k·p! / n) = −1; the symbol is +1 on every number built from factors ≤ p and multiplies, so the first −1 is a prime (p ≤ 200000)","least-witness","1305"]
""")
rep("""const DEC_OM=0.2*Math.PI""","""function leastWitness(p,k){
 if(p<2||p>200000)return null;
 for(let n=p+1;n<=p+600;n++){
   let m=n;while(m%2===0)m/=2;
   if(m===1)continue;
   let f=1;for(let i=2;i<=p&&f;i++)f=f*i%m;
   if(jacobi((1+(8*k)%m*f)%m,m)===-1)return n;
 }
 return null;
}
const DEC_OM=0.2*Math.PI""")
rep(""" case "riemann-decode": y=riemannDecode(p,S,zeroCount());break;
""",""" case "riemann-decode": y=riemannDecode(p,S,zeroCount());break;
 case "least-witness": y=leastWitness(p,k);break;
""")
open(f,'w',encoding='utf-8').write(t)

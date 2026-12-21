import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
i=t.index('["Riemann recursion (formula only)"'); j=t.index('"riemann-recursion",""]',i)+len('"riemann-recursion",""]')
t=t[:j]+''',
["Golomb’s zeta formula","round((ζ(s) · ∏ (1 − q^(−s)) − 1)^(−1/s)) with s = p + 16 and the product over the primes q ≤ p; ζ(s) times those factors is 1 + (next prime)^(−s) + smaller terms, so the root is the next prime (p ≤ 1500)","golomb","10606"]'''+t[j:]
rep("const recStates=new Map();","""const golombCache=new Map();let golombPrimes=[2];
function golombNext(p){
 if(p<2)return 2;if(p>1500)return null;
 let y=golombCache.get(p);if(y!==undefined)return y;
 for(let q=golombPrimes[golombPrimes.length-1]+1;q<=p;q++){if(prime(q))golombPrimes.push(q);}
 const s=p+16,bits=Math.ceil(s*Math.log2(p+420))+64,one=1n<<BigInt(bits),S=BigInt(s);
 let X=0n;
 for(let m=1;;m++){const t=one/(BigInt(m)**S);if(t===0n)break;X+=t;}
 for(const q of golombPrimes){if(q>p)break;X-=X/(BigInt(q)**S);}
 const Y=X-one;
 if(Y<=0n)y=null;
 else{const len=Y.toString(2).length,sh=Math.max(0,len-60),lnY=Math.log(Number(Y>>BigInt(sh)))+sh*Math.LN2;y=Math.round(Math.exp((bits*Math.LN2-lnY)/s));}
 golombCache.set(p,y);return y;
}
const recStates=new Map();""")
rep(''' case "riemann-recursion": y=riemannRecursion(p,S,zeroCount());break;
''',''' case "riemann-recursion": y=riemannRecursion(p,S,zeroCount());break;
 case "golomb": y=golombNext(p);break;
''')
open(f,'w',encoding='utf-8').write(t)

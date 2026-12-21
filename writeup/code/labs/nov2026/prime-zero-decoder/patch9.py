import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
i=t.index('["Riemann decoder on sieve survivors"'); j=t.index(']',t.index('"riemann-decode-sieve"',i))+1
t=t[:j]+''',
["Riemann recursion (formula only)","next odd n > p with a(n) above ½ ln n, where a(n) = (π/Ω)·(1 − (2/√n)·Σ cos(γ ln n)) − Σ Λ(m)·√(n/m)·sinc(Ω·n·ln(m/n)); the first sum is over the chosen zeros with γ ≤ Ωn, Ω = 0.4π, the second over the numbers m ≠ n near n, with Λ(m) taken from its own earlier outputs below n and set to its mean above n","riemann-recursion",""]'''+t[j:]
rep("function riemannDecode(p,S,K,depth=1){","""const recStates=new Map();
function riemannRecursion(p,S,K){
 if(!K)return null;if(p<2)return 2;
 const key=S+"|"+K;let st=recStates.get(key);
 if(!st){if(recStates.size>40)recStates.clear();const lo=Math.max(5,S);st={lo,c:lo+1-(lo%2),G:zetaZeros(K),K,val:new Map(),truth:new Map(),gmax:zetaZeros(K)[K-1]};recStates.set(key,st);}
 const fill=m=>{if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}if(m%2===0)return (m&(m-1))===0?Math.LN2:0;const v=st.val.get(m);return v===undefined?1:v;};
 const step=()=>{
   const c=st.c,root=powerRoot(c);st.c+=2;
   if(root){st.val.set(c,root<st.lo?lamOf(root):(st.val.get(root)||0));return;}
   const om=Math.min(0.4*Math.PI,st.gmax/c),T=om*c,L=Math.log(c);let s=0;
   for(let i=0;i<st.K&&st.G[i]<=T;i++)s+=Math.cos(st.G[i]*L);
   let a=(Math.PI/om)*(1-2*s/Math.sqrt(c));
   for(let m=Math.max(2,c-600);m<=c+600;m++){if(m===c)continue;const f=fill(m);if(f!==0)a-=f*decR(c,m,om);}
   st.val.set(c,a>0.5*L?L:0);
 };
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(n%2===0)continue;
   while(st.c<=n)step();
   if(st.val.get(n)&&!powerRoot(n))return n;
 }
 return null;
}
function riemannDecode(p,S,K,depth=1){""")
rep(''' case "riemann-decode-sieve": y=riemannDecode(p,S,zeroCount(),k);break;
''',''' case "riemann-decode-sieve": y=riemannDecode(p,S,zeroCount(),k);break;
 case "riemann-recursion": y=riemannRecursion(p,S,zeroCount());break;
''')
rep('''"riemann-decode","riemann-decode-sieve"]''','''"riemann-decode","riemann-decode-sieve","riemann-recursion"]''')
rep('''so the same zeros reach several times farther.</p>''','''so the same zeros reach several times farther. Transformation 131 is the plain formula in between: the zero sum at n minus the echo of the primes it has already produced, with no search and no sieve. It needs the zeros up to 0.4·πn.</p>''')
rep('''["127 on 6k ± 1","0.333·πn",p=>riemannWheel6(p,K)],''','''["127 on 6k ± 1","0.333·πn",p=>riemannWheel6(p,K)],["131 recursion","0.4·πn",p=>riemannRecursion(p,S,K)],''')
rep("Compare the four detectors on this circle","Compare the detectors on this circle")
open(f,'w',encoding='utf-8').write(t)

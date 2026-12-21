import sys,re
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
i=t.index("const DEC_OM=0.2*Math.PI"); j=t.index("let sieveCache=null;")
new='''const DEC_J=12,DEC_P=500,DEC_DECAY=0.25,DEC_LEAD=24,decStates=new Map(),DEC_PRIMES=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
function lamOf(m){if(m<2)return 0;for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);}
function powerRoot(c){for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;}
function decoderState(S,K,depth){
 const key=S+"|"+K+"|"+depth;let st=decStates.get(key);if(st)return st;
 if(decStates.size>40)decStates.clear();
 const qs=DEC_PRIMES.slice(0,depth),top=qs[qs.length-1],lo=Math.max(5,S,top+1);let rho=1;for(const q of qs)rho*=1-1/q;
 st={lo,qs,K,G:zetaZeros(K),dec:new Map(),truth:new Map(),D:new Map(),gmax:K?zetaZeros(K)[K-1]:0,om:depth===1?0.2*Math.PI:0.5*Math.PI*rho};
 st.P=Math.round(Math.min(3000,Math.max(DEC_P,12*Math.PI/st.om)));
 st.c=lo;while(!decCand(st,st.c))st.c++;
 decStates.set(key,st);return st;
}
function decCand(st,m){for(const q of st.qs){if(m%q===0)return false;}return true;}
function decOm(st,x){return Math.min(st.om,st.gmax/x);}
function decR(x,m,om){const z=om*x*Math.log(m/x);return Math.sqrt(x/m)*(Math.abs(z)<1e-9?1:Math.sin(z)/z);}
function decFill(st,m){
 if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}
 if(!decCand(st,m)){for(const q of st.qs){if(m%q===0){let t=m;while(t%q===0)t/=q;return t===1?Math.log(q):0;}}}
 const v=st.dec.get(m);return v===undefined?1:v;
}
function decSample(st,x){
 let v=st.D.get(x);if(v!==undefined)return v;
 const om=decOm(st,x),T=om*x,L=Math.log(x),G=st.G;let s=0;
 for(let i=0;i<st.K&&G[i]<=T;i++)s+=Math.cos(G[i]*L);
 v=(Math.PI/om)*(1-2*s/Math.sqrt(x));
 for(let m=Math.max(2,x-st.P);m<=x+st.P;m++){const f=decFill(st,m);if(f!==0)v-=f*decR(x,m,om);}
 st.D.set(x,v);return v;
}
function decCommit(st,c,v){
 st.dec.set(c,v);
 for(const [x,d] of st.D){if(x<c-DEC_LEAD-8)st.D.delete(x);else st.D.set(x,d-(v-1)*decR(x,c,decOm(st,x)));}
}
function decStep(st){
 const c=st.c,root=powerRoot(c);st.c++;while(!decCand(st,st.c))st.c++;
 if(root){decCommit(st,c,root<st.lo?lamOf(root):(st.dec.get(root)||0));return;}
 const J=DEC_J,win=[c],xs=[],base=[],w=[],A=[];
 for(let m=c+1;win.length<J;m++){if(decCand(st,m))win.push(m);}
 for(let x=Math.max(3,c-DEC_LEAD);x<=win[J-1];x++)xs.push(x);
 const n=xs.length;
 for(let j=0;j<J;j++)A.push(new Float64Array(n));
 for(let i=0;i<n;i++){const x=xs[i],om=decOm(st,x);let b=decSample(st,x);
   for(let j=0;j<J;j++){const r=decR(x,win[j],om);b+=r;A[j][i]=Math.log(win[j])*r;}
   base.push(b);w.push(Math.exp(-DEC_DECAY*Math.max(0,x-c)));}
 const res=Float64Array.from(base,v=>-v);let best=Infinity,bestBit=0,bits=0;
 for(let g=0;g<(1<<J);g++){
   if(g){const j=31-Math.clz32(g&-g),on=(bits^=1<<j)>>j&1,a=A[j];for(let i=0;i<n;i++)res[i]+=on?a[i]:-a[i];}
   let e=0;for(let i=0;i<n;i++)e+=w[i]*res[i]*res[i];
   if(e<best){best=e;bestBit=bits&1;}
 }
 decCommit(st,c,bestBit?Math.log(c):0);
}
function riemannDecode(p,S,K,depth=1){
 if(!K)return null;if(p<2)return 2;
 const st=decoderState(S,K,Math.min(DEC_PRIMES.length,Math.max(1,depth)));
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(!decCand(st,n))continue;
   while(st.c<=n)decStep(st);
   const v=st.dec.get(n);if(v&&!powerRoot(n))return n;
 }
 return null;
}
'''
t=t[:i]+new+t[j:]
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
rep('''["Least witness of 1 + 8k·p! (prime by theorem)"''','''["Riemann decoder on sieve survivors","as 128, but only on the numbers with no prime factor among the first k primes; needs the zeros up to about 0.5·π·ρ·n, where ρ is the share of survivors","riemann-decode-sieve",""],
["Least witness of 1 + 8k·p! (prime by theorem)"''')
rep(''' case "least-witness": y=leastWitness(p,k);break;
''',''' case "least-witness": y=leastWitness(p,k);break;
 case "riemann-decode-sieve": y=riemannDecode(p,S,zeroCount(),k);break;
''')
rep('''"riemann-wheel6","riemann-decode"]''','''"riemann-wheel6","riemann-decode","riemann-decode-sieve"]''')
rep('''It needs the zeros up to 0.2·πn.</p>''','''It needs the zeros up to 0.2·πn. Transformation 129 runs the same decoder only on the survivors of a sieve by the first k primes (the Parameter k slider): sieve and zeros multiply, so the same zeros reach several times farther.</p>''')
open(f,'w',encoding='utf-8').write(t)

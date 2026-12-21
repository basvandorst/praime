import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep("""is above ¾ ln n","riemann-wheel6",""]
""","""is above ¾ ln n","riemann-wheel6",""],
["Riemann decoder on odd numbers","next odd n > p that a joint on/off fit of the next 12 odd numbers marks as prime, from the chosen zeros with γ ≤ 0.2·πn, the primes below the circle and its own earlier decisions","riemann-decode",""]
""")
rep("""let sieveCache=null;""","""const DEC_OM=0.2*Math.PI,DEC_J=12,DEC_P=500,DEC_DECAY=0.25,decStates=new Map();
function lamOf(m){if(m<2)return 0;for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);}
function powerRoot(c){for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;}
function decoderState(S,K){
 const key=S+"|"+K;let st=decStates.get(key);if(st)return st;
 if(decStates.size>40)decStates.clear();
 const lo=Math.max(5,S);
 st={lo,c:lo+1-(lo%2),K,G:zetaZeros(K),dec:new Map(),truth:new Map(),D:new Map(),gmax:K?zetaZeros(K)[K-1]:0};
 decStates.set(key,st);return st;
}
function decOm(st,x){return Math.min(DEC_OM,st.gmax/x);}
function decR(x,m,om){const z=om*x*Math.log(m/x);return Math.sqrt(x/m)*(Math.abs(z)<1e-9?1:Math.sin(z)/z);}
function decFill(st,m){
 if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}
 if(m%2===0)return (m&(m-1))===0?Math.LN2:0;
 const v=st.dec.get(m);return v===undefined?1:v;
}
function decSample(st,x){
 let v=st.D.get(x);if(v!==undefined)return v;
 const om=decOm(st,x),T=om*x,L=Math.log(x),G=st.G;let s=0;
 for(let i=0;i<st.K&&G[i]<=T;i++)s+=Math.cos(G[i]*L);
 v=(Math.PI/om)*(1-2*s/Math.sqrt(x));
 for(let m=Math.max(2,x-DEC_P);m<=x+DEC_P;m++){const f=decFill(st,m);if(f!==0)v-=f*decR(x,m,om);}
 st.D.set(x,v);return v;
}
function decCommit(st,c,v){
 st.dec.set(c,v);
 for(const [x,d] of st.D){if(x<c-8)st.D.delete(x);else st.D.set(x,d-(v-1)*decR(x,c,decOm(st,x)));}
}
function decStep(st){
 const c=st.c,root=powerRoot(c);st.c+=2;
 if(root){decCommit(st,c,root<st.lo?lamOf(root):(st.dec.get(root)||0));return;}
 const J=DEC_J,xs=[],base=[],w=[],A=[];
 for(let x=Math.max(3,c-3);x<=c+2*(J-1);x++)xs.push(x);
 const n=xs.length;
 for(let j=0;j<J;j++)A.push(new Float64Array(n));
 for(let i=0;i<n;i++){const x=xs[i],om=decOm(st,x);let b=decSample(st,x);
   for(let j=0;j<J;j++){const cj=c+2*j,r=decR(x,cj,om);b+=r;A[j][i]=Math.log(cj)*r;}
   base.push(b);w.push(Math.exp(-DEC_DECAY*(x-c)));}
 const res=Float64Array.from(base,v=>-v);let best=Infinity,bestBit=0,bits=0;
 for(let g=0;g<(1<<J);g++){
   if(g){const j=31-Math.clz32(g&-g),on=(bits^=1<<j)>>j&1,a=A[j];for(let i=0;i<n;i++)res[i]+=on?a[i]:-a[i];}
   let e=0;for(let i=0;i<n;i++)e+=w[i]*res[i]*res[i];
   if(e<best){best=e;bestBit=bits&1;}
 }
 decCommit(st,c,bestBit?Math.log(c):0);
}
function riemannDecode(p,S,K){
 if(!K)return null;if(p<2)return 2;
 const st=decoderState(S,K);
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(n%2===0)continue;
   while(st.c<=n)decStep(st);
   const v=st.dec.get(n);if(v&&!powerRoot(n))return n;
 }
 return null;
}
let sieveCache=null;""")
rep(""" case "riemann-wheel6": y=riemannWheel6(p,zeroCount());break;
""",""" case "riemann-wheel6": y=riemannWheel6(p,zeroCount());break;
 case "riemann-decode": y=riemannDecode(p,S,zeroCount());break;
""")
rep(""""riemann-point","riemann-wheel6"]""",""""riemann-point","riemann-wheel6","riemann-decode"]""")
rep("""Transformation 127 does the same on the numbers 6k ± 1 only and needs the zeros up to πn/3.</p>""","""Transformation 127 does the same on the numbers 6k ± 1 only and needs the zeros up to πn/3. Transformation 128 goes further: every step has the known height ln n or 0, so it tries all on/off patterns of the next 12 odd numbers at once against the zero sum and keeps the best fit. It needs the zeros up to 0.2·πn.</p>""")
open(f,'w',encoding='utf-8').write(t)

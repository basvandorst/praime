import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
i=t.index('["Golomb’s zeta formula"'); j=t.index('"golomb","10606"]',i)+len('"golomb","10606"]')
t=t[:j]+''',
["Two-point zero formula","next odd n > p with a(n) above ½ ln n; a(n) combines r at two points just below n, chosen so that n + 2 is invisible to both, with coefficients that tend to 9π/8 and 15π/8: a(n) ≈ (9π/8)·r(n − 2) + (15π/8)·r(n − 6); r(x) = 4·(1 − (2/√x)·Σ cos(γ ln x)) − Σ Λ(m)·√(x/m)·sinc(π·x·ln(m/x)/4), zeros with γ ≤ πx/4, Λ(m) from its own earlier outputs below n and its mean above","riemann-two-point",""],
["Left-sample zero formula","next odd n > p with a(n) above ½ ln n; a(n) is the least-squares value at n of the 12 next odd numbers fitted to r(n − 1), …, r(n − 40), where r(x) is the zero sum at x (zeros with γ ≤ 0.2·πx) minus the echo of its own earlier outputs; linear, no pattern search","riemann-left",""]'''+t[j:]
rep("const recStates=new Map();","""const twoStates=new Map();
function riemannTwoPoint(p,S,K){
 if(!K)return null;if(p<2)return 2;
 const key=S+"|"+K;let st=twoStates.get(key);
 if(!st){if(twoStates.size>40)twoStates.clear();const lo=Math.max(17,S);st={lo,c:lo+1-(lo%2),G:zetaZeros(K),K,val:new Map(),truth:new Map(),gmax:zetaZeros(K)[K-1]};twoStates.set(key,st);}
 const fill=m=>{if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}if(m%2===0)return (m&(m-1))===0?Math.LN2:0;const v=st.val.get(m);return v===undefined?1:v;};
 const omAt=x=>Math.min(Math.PI/4,st.gmax/x);
 const nullPoint=(c,k)=>{let a=c-14,b=c-0.01;for(let i=0;i<50;i++){const x=(a+b)/2;if(omAt(x)*x*Math.log((c+2)/x)>k*Math.PI)a=x;else b=x;}return (a+b)/2;};
 const resid=(x,c)=>{const om=omAt(x),T=om*x,L=Math.log(x);let s=0;for(let i=0;i<st.K&&st.G[i]<=T;i++)s+=Math.cos(st.G[i]*L);
   let r=(Math.PI/om)*(1-2*s/Math.sqrt(x));const m0=Math.max(2,Math.floor(x)-600);
   for(let m=m0;m<=m0+1200;m++){if(m===c||m===c+4)continue;const f=fill(m);if(f!==0)r-=f*decR(x,m,om);}return r;};
 const step=()=>{
   const c=st.c,root=powerRoot(c);st.c+=2;
   if(root){st.val.set(c,root<st.lo?lamOf(root):(st.val.get(root)||0));return;}
   const xa=nullPoint(c,1),xb=nullPoint(c,2),oa=omAt(xa),ob=omAt(xb);
   const a0=decR(xa,c,oa),a4=decR(xa,c+4,oa),b0=decR(xb,c,ob),b4=decR(xb,c+4,ob);
   const a=(b4*resid(xa,c)-a4*resid(xb,c))/(a0*b4-a4*b0);
   st.val.set(c,a>0.5*Math.log(c)?Math.log(c):0);
 };
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(n%2===0)continue;
   while(st.c<=n)step();
   if(st.val.get(n)&&!powerRoot(n))return n;
 }
 return null;
}
const recStates=new Map();""")
# linear left-sample mode inside the decoder machinery
rep("""function decoderState(S,K,depth){
 const key=S+"|"+K+"|"+depth;""","""function decoderState(S,K,depth,linear){
 const key=S+"|"+K+"|"+depth+(linear?"|L":"");""")
rep("""st.P=Math.round(Math.min(3000,Math.max(DEC_P,12*Math.PI/st.om)));""","""st.P=Math.round(Math.min(3000,Math.max(DEC_P,12*Math.PI/st.om)));st.linear=!!linear;st.keep=linear?48:DEC_LEAD+8;st.mu=1/rho;""")
rep("""if(x<c-DEC_LEAD-8)st.D.delete(x)""","""if(x<c-st.keep)st.D.delete(x)""")
rep("""function decStep(st){
 const c=st.c,root=powerRoot(c);st.c++;while(!decCand(st,st.c))st.c++;
 if(root){decCommit(st,c,root<st.lo?lamOf(root):(st.dec.get(root)||0));return;}""","""function decStepLinear(st,c){
 const U=12,fut=[c],M=[],rhs=new Float64Array(U),row=new Float64Array(U);
 for(let m=c+1;fut.length<U;m++){if(decCand(st,m))fut.push(m);}
 for(let i=0;i<U;i++)M.push(new Float64Array(U+1));
 for(let d=1;d<=40;d++){const x=c-d;if(x<3)break;const om=decOm(st,x);let b=decSample(st,x);
   for(let j=0;j<U;j++){row[j]=decR(x,fut[j],om);b+=(1-st.mu)*row[j];}
   for(let j=0;j<U;j++){M[j][U]+=row[j]*b;for(let k2=0;k2<U;k2++)M[j][k2]+=row[j]*row[k2];}}
 for(let j=0;j<U;j++)M[j][j]+=0.03;
 for(let i=0;i<U;i++){let piv=i;for(let r2=i+1;r2<U;r2++)if(Math.abs(M[r2][i])>Math.abs(M[piv][i]))piv=r2;[M[i],M[piv]]=[M[piv],M[i]];
   for(let r2=i+1;r2<U;r2++){const fct=M[r2][i]/M[i][i];for(let k2=i;k2<=U;k2++)M[r2][k2]-=fct*M[i][k2];}}
 const v=new Float64Array(U);for(let i=U-1;i>=0;i--){let acc=M[i][U];for(let k2=i+1;k2<U;k2++)acc-=M[i][k2]*v[k2];v[i]=acc/M[i][i];}
 decCommit(st,c,st.mu+v[0]>0.5*Math.log(c)?Math.log(c):0);
}
function decStep(st){
 const c=st.c,root=powerRoot(c);st.c++;while(!decCand(st,st.c))st.c++;
 if(root){decCommit(st,c,root<st.lo?lamOf(root):(st.dec.get(root)||0));return;}
 if(st.linear){decStepLinear(st,c);return;}""")
rep("""function riemannDecode(p,S,K,depth=1){
 if(!K)return null;if(p<2)return 2;
 const st=decoderState(S,K,Math.min(DEC_PRIMES.length,Math.max(1,depth)));""","""function riemannDecode(p,S,K,depth=1,linear=false){
 if(!K)return null;if(p<2)return 2;
 const st=decoderState(S,K,Math.min(DEC_PRIMES.length,Math.max(1,depth)),linear);""")
rep(''' case "golomb": y=golombNext(p);break;
''',''' case "golomb": y=golombNext(p);break;
 case "riemann-two-point": y=riemannTwoPoint(p,S,zeroCount());break;
 case "riemann-left": y=riemannDecode(p,S,zeroCount(),1,true);break;
''')
rep('''"riemann-decode-sieve","riemann-recursion"]''','''"riemann-decode-sieve","riemann-recursion","riemann-two-point","riemann-left"]''')
open(f,'w',encoding='utf-8').write(t)

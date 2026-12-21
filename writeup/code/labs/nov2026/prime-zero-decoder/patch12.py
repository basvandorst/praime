import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
z=[float(x) for x in open("/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/night/zeros_chi4.txt")]
z=[x for x in z if x<=3300]
table=",".join(("%.3f"%x).rstrip("0").rstrip(".") for x in z)
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
i=t.index('["Left-sample zero formula"'); j=t.index('"riemann-left",""]',i)+len('"riemann-left",""]')
t=t[:j]+''',
["Left-sample formula with a second zero set","as 134, run separately on the numbers ≡ 1 and ≡ 3 (mod 4): the zeros of ζ give the sum of the two classes and the zeros of the Dirichlet L-function mod 4 their difference, so the candidates in each class are 4 apart and zeros with γ ≤ 0.1·πx suffice (0.125·πx below 1500; L-function zeros built in up to 3300)","riemann-class",""]'''+t[j:]
rep("const twoStates=new Map();","""const LCHI4=[%s];
const clsStates=new Map();
function riemannClass(p,S,K){
 if(!K)return null;if(p<2)return 2;
 const key=S+"|"+K;let st=clsStates.get(key);
 if(!st){if(clsStates.size>40)clsStates.clear();const lo=Math.max(__CLSLO__,S);st={lo,c:lo+1-(lo%%2),G:zetaZeros(K),K,val:new Map(),truth:new Map(),E:new Map(),gmax:Math.min(zetaZeros(K)[K-1],LCHI4[LCHI4.length-1])};clsStates.set(key,st);}
 const fill=m=>{if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}const v=st.val.get(m);return v===undefined?2:v;};
 const omAt=x=>Math.min((x<1500?0.125:0.1)*Math.PI,st.gmax/x);
 const pair=x=>{let e=st.E.get(x);if(e)return e;const om=omAt(x),T=om*x,L=Math.log(x),rx=Math.sqrt(x);let sz=0,sx=0;
   for(let i=0;i<st.K&&st.G[i]<=T;i++)sz+=Math.cos(st.G[i]*L);
   for(let i=0;i<LCHI4.length&&LCHI4[i]<=T;i++)sx+=Math.cos(LCHI4[i]*L);
   let ez=(Math.PI/om)*(1-2*sz/rx);const ex=(Math.PI/om)*(-2*sx/rx);
   for(let q=2;q<x+600;q*=2){if(q>x-600)ez-=Math.LN2*decR(x,q,om);}
   e=[0.5*(ez+ex),0.5*(ez-ex)];st.E.set(x,e);if(st.E.size>4000)st.E.clear();return e;};
 const step=()=>{
   const c=st.c,root=powerRoot(c);st.c+=2;
   if(root){st.val.set(c,root<st.lo?lamOf(root):(st.val.get(root)||0));return;}
   const U=6,cl=c%%4,M=[],row=new Float64Array(U);for(let i=0;i<U;i++)M.push(new Float64Array(U+1));
   for(let d=1;d<=16;d++){const x=c-d,om=omAt(x);let r=pair(x)[cl===1?0:1];
     let m0=x-600;m0+=((cl-m0)%%4+4)%%4;
     for(let m=Math.max(m0,cl);m<=x+600;m+=4){if(m>=c&&m<c+4*U)continue;const f=fill(m);if(f!==0)r-=f*decR(x,m,om);}
     for(let j=0;j<U;j++){row[j]=decR(x,c+4*j,om);r-=2*row[j];}
     for(let j=0;j<U;j++){M[j][U]+=row[j]*r;for(let k2=0;k2<U;k2++)M[j][k2]+=row[j]*row[k2];}}
   for(let j=0;j<U;j++)M[j][j]+=0.03;
   for(let i=0;i<U;i++){let piv=i;for(let r2=i+1;r2<U;r2++)if(Math.abs(M[r2][i])>Math.abs(M[piv][i]))piv=r2;[M[i],M[piv]]=[M[piv],M[i]];
     for(let r2=i+1;r2<U;r2++){const fct=M[r2][i]/M[i][i];for(let k2=i;k2<=U;k2++)M[r2][k2]-=fct*M[i][k2];}}
   const v=new Float64Array(U);for(let i=U-1;i>=0;i--){let acc=M[i][U];for(let k2=i+1;k2<U;k2++)acc-=M[i][k2]*v[k2];v[i]=acc/M[i][i];}
   st.val.set(c,2+v[0]>0.5*Math.log(c)?Math.log(c):0);
 };
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(n%%2===0)continue;
   while(st.c<=n)step();
   if(st.val.get(n)&&!powerRoot(n))return n;
 }
 return null;
}
const twoStates=new Map();"""%table)
rep(''' case "riemann-left": y=riemannDecode(p,S,zeroCount(),1,true);break;
''',''' case "riemann-left": y=riemannDecode(p,S,zeroCount(),1,true);break;
 case "riemann-class": y=riemannClass(p,S,zeroCount());break;
''')
rep('''"riemann-two-point","riemann-left"]''','''"riemann-two-point","riemann-left","riemann-class"]''')
open(f,'w',encoding='utf-8').write(t)
print(len(z),"L zeros embedded,",len(table),"bytes")

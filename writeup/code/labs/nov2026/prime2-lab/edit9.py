s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
rep('"atlas","spectrum"],LXW=["survivors"],','"atlas","spectrum","parity","classrows"],LXW=["survivors","parity"],')
new=r'''
 else if(name==="parity"){const pr=[];for(let n=2;n<=N;n++)if(isP(n))pr.push(n);const m=pr.length,W2=Math.max(2,Math.min(w,m)),bands=Math.ceil(m/W2),sf=new Int32Array(N+2),lam=new Int8Array(N+2);
  for(let i=2;i<=N+1;i++)if(!sf[i])for(let j=i;j<=N+1;j+=i)if(!sf[j])sf[j]=i;lam[1]=1;for(let n=2;n<=N+1;n++)lam[n]=-lam[n/sf[n]];
  const bu=new Int32Array(bands),bd=new Int32Array(bands);let U=0,D=0,hi=0,eq=0,lo=0,L=0,f1=0,f0=0,neg=0,np=0,mxu=0,mxp=0;for(let n=1;n<=N;n++)L+=lam[n];
  for(let i=0;i<m;i++){const end=i+1<m?pr[i+1]:N+1,b=Math.floor(i/W2);let u=0,d=0;for(let n=pr[i]+1;n<end;n++){if(lam[n]>0)u++;else d++;}U+=u;D+=d;if(u>bu[b])bu[b]=u;if(d>bd[b])bd[b]=d;if(u>d)hi++;else if(u<d)lo++;else eq++;if(u+d>mxu){mxu=u+d;mxp=pr[i];}
   if(pr[i]>2){f1+=lam[pr[i]+1];f0+=lam[pr[i]-1];np++;if(f1<0)neg++;}}
  const top=new Int32Array(bands+1);for(let b=0;b<bands;b++)top[b+1]=top[b]+bu[b]+bd[b]+2;out.cols=W2;out.rows=top[bands];pos[2]=-1;pos[3]=-1;
  for(let i=0;i<m;i++){const b=Math.floor(i/W2),c=i%W2,base=top[b]+bu[b],end=i+1<m?pr[i+1]:N+1;pos[2*pr[i]]=c;pos[2*pr[i]+1]=base;let u=0,d=0;for(let n=pr[i]+1;n<end;n++){pos[2*n]=c;if(lam[n]>0){u++;pos[2*n+1]=base-u;}else{d++;pos[2*n+1]=base+d;}}}
  const kc=[2,3,5,6].map(k=>{let c=0;for(let x=1;k*x*x-1<=N;x++)if(isP(k*x*x-1))c++;return c;});
  out.pa={m,W2,bands,U,D,L,hi,eq,lo,f1,f0,neg,np,kc,ok:U-D===m+L-1};out.tip=n=>{if(n<2)return "";let k=0,x=n;const fs=[];while(x>1){fs.push(sf[x]);x/=sf[x];k++;}return isP(n)?"":` = ${fs.join("·")}: ${k} prime factors, ${k%2?"odd, below":"even, above"}`;};}
 else if(name==="classrows"){const Hc=new Int32Array(N+1),A=Math.floor(Math.sqrt(4*N/3))+1,T=[];
  for(let a=1;a<=A;a++)for(let b=0;2*b<=a;b++){const g0=gcd(a,2*b);let tb=null;if(g0>1){tb=T[g0];if(!tb){tb=new Uint8Array(g0);for(let r=1;r<g0;r++)tb[r]=gcd(g0,r)===1?1:0;T[g0]=tb;}}
   const b2=b*b,edge=b===0||2*b===a;for(let c=a;;c++){const n=a*c-b2;if(n>N)break;if(tb&&!tb[c%g0])continue;Hc[n]+=(edge||c===a)?1:2;}}
  const row=new Uint8Array(N+1),cnt=new Int32Array(40),pcn=new Int32Array(40),rk=new Int32Array(N+1),sf=new Int32Array(N+1);for(let i=2;i<=N;i++)if(!sf[i])for(let j=i;j<=N;j+=i)if(!sf[j])sf[j]=i;
  let K=0,bad8=0,bad32=0,badG=0,c18=0,c32=0,po=0,mxh=0,mxn=0;const odd0=[];
  for(let n=1;n<=N;n++){let h=Hc[n],k=0;while(h%2===0){h/=2;k++;}row[n]=k;rk[n]=cnt[k]++;if(k>K)K=k;if(Hc[n]>mxh){mxh=Hc[n];mxn=n;}
   let r=0,x=n;while(x%2===0)x/=2;while(x>1){const q=sf[x];r++;while(x%q===0)x/=q;}const mu=n%4===3?r:n%8===0?r+2:r+1;if(k<mu-1)badG++;
   if(isP(n)&&n>2){po++;pcn[k]++;const want=n%4===3?0:n%8===5?1:2;if((want<2&&k!==want)||(want===2&&k<2))bad8++;
    if(n%8===1){c18++;let f=false;for(let y=1;32*y*y<n;y++){const t=n-32*y*y,q=Math.round(Math.sqrt(t));if(q*q===t){f=true;break;}}if(f)c32++;if(f!==(k>=3))bad32++;}}
   else if(k===0&&odd0.length<12)odd0.push(n);}
  const sp=1396/(K+1);out.dw=2;hid(1400,1400,n=>[(rk[n]+0.5)/cnt[row[n]]*1396,row[n]*sp+((n*0.6180339887498949)%1)*0.7*sp]);
  out.cr2={K,cnt:Array.from(cnt.slice(0,K+1)),pcn:Array.from(pcn.slice(0,K+1)),po,bad8,bad32,badG,c18,c32,odd0,mxh,mxn,ex:MEXP.filter(e=>e>2&&e<=N).reduce((a,e)=>{a[row[e]]=(a[row[e]]||0)+1;return a;},[])};
  out.tip=n=>` · class number h(−${4*n}) = ${Hc[n]}`+(row[n]?` = ${2**row[n]}·${Hc[n]/2**row[n]}`:" (odd)");}
 return out;}
function lxNotes(){'''
rep('\n return out;}\nfunction lxNotes(){',new)
notes=r'''
 if(L==="parity"&&o.pa){const p=o.pa,sg=x=>(x<0?"−":"")+f(Math.abs(x));return {parity:`Every prime stands on the line of its band (${f(p.W2)} primes per band, set by the width). The numbers up to the next prime are sorted by one question: is the number of their prime factors, counted with repeats, even or odd? Even goes above the line, odd below (12 = 2·2·3 has three: below). No sieve can answer that question: a sieve cannot tell an even number of prime factors from an odd one (the parity problem). Above the lines stand ${f(p.U)} numbers and below ${f(p.D)}. The difference is exactly π(N) + L(N) − 1 = ${f(p.m)} ${p.L<0?"−":"+"} ${f(Math.abs(p.L))} − 1 (${p.ok?"checked":"NOT equal"}), with L Liouville's sum: every prime, a number with one factor, is balanced by one extra number above. ${pc(p.hi,p.m)} of the towers are taller above, ${pc(p.lo,p.m)} taller below, ${pc(p.eq,p.m)} level. The first number after a prime leans the other way: over the odd primes, p + 1 above minus p + 1 below is ${sg(p.f1)}, and that running difference is below zero at ${pc(p.neg,p.np)} of the primes (the last number before a prime, p − 1: ${sg(p.f0)}; coin flips would stray by about ${f(Math.sqrt(p.np))}). An exact identity sorts the first one: write p + 1 = k·m² with k square-free; then p + 1 goes above or below with k alone. So the primes 2m² − 1 (${f(p.kc[0])} here), 3m² − 1 (${f(p.kc[1])}) and 5m² − 1 (${f(p.kc[2])}) all pull down and the primes 6m² − 1 (${f(p.kc[3])}) pull up. Whether the lean lasts is open.`};}
 if(L==="classrows"&&o.cr2){const c=o.cr2,sh=c.pcn.map(v=>(100*v/Math.max(1,c.po)).toFixed(1)+"%");return {classrows:`Row k holds the numbers n whose class number h(−4n) is divisible by 2^k and by no higher power of 2 (row 0, the top: odd class numbers). The class number counts the reduced forms ax² + 2bxy + cy² with ac − b² = n; the page counts them one by one and never divides n by anything. Yet the rows know the factors: by Gauss's theory of genera a number with r odd prime factors lies in row r − 1 or deeper (row r when n ≡ 1 or 2 mod 4; ${f(c.badG)} exceptions here). So the primes float. The top row holds ${f(c.cnt[0])} numbers, ${f(c.pcn[0])} of them prime: every prime ≡ 3 (mod 4), and besides them only 1, 2, 4 and powers of such primes (${c.odd0.join(", ")}, …). Row 1 holds the primes ≡ 5 (mod 8), and every prime ≡ 1 (mod 8) lies deeper (${f(c.bad8)} exceptions). Of those, the ones in row 3 or deeper are exactly the primes x² + 32y² (${f(c.c32)} of ${f(c.c18)}; ${f(c.bad32)} exceptions; Barrucand and Cohn, 1969). Each row holds half as many primes as the row above: ${sh.join(", ")}. For rows 0 to 2 a remainder mod 8 decides and for row 3 one quadratic form; from row 4 on no such rule is known, only the halving. The largest class number here is ${f(c.mxh)}, for n = ${f(c.mxn)}. The odd exponents by row: ${Array.from(c.ex,(v,i)=>(i)+": "+(v||0)).join(", ")}; they follow their remainders mod 8.`};}
 return {};}'''
rep('\n return {};}',notes)
open('lx.js','w').write(s)
g=open('gen.py').read()
a="rep('sqW(){return Math.ceil(Math.sqrt(S.N*((LWR.includes(S.layout)||LSW.includes(S.layout))?4:1)));}','sqW(){return Math.ceil(Math.sqrt(S.N*((LWR.includes(S.layout)||LSW.includes(S.layout))?4:1)));}')"
assert g.count(a)==1
g=g.replace(a,"rep('sqW(){return Math.ceil(Math.sqrt(S.N*((LWR.includes(S.layout)||LSW.includes(S.layout))?4:1)));}','sqW(){return Math.ceil(Math.sqrt(S.N*((LWR.includes(S.layout)||LSW.includes(S.layout)||S.layout===\"parity\")?4:1)));}')")
open('gen.py','w').write(g)

lx=open('lx.js').read()
names=["twinrows","twinulam","quiz","rope","quiet","race","comet","gapsdouble","xray","firstfactor"]
seeded=["twinrows","twinulam","quiz","rope","quiet","race","comet","gapsdouble","xray"]
a='const LXN=["chaosgap",'; assert lx.count(a)==1
lx=lx.replace(a,'const LXN=['+",".join('"%s"'%n for n in names)+',"chaosgap",')
a='LXP=["chaoslane",'; assert lx.count(a)==1
lx=lx.replace(a,'LXP=['+",".join('"%s"'%n for n in seeded)+',"chaoslane",')
a='const LXSC={'; assert lx.count(a)==1
lx=lx.replace(a,'const LXSC={'+",".join('"%s":0'%n for n in names)+',')
helpers=r'''
const LXM=["twinrows","twinulam","quiz","rope","quiet","race","comet","gapsdouble","xray","firstfactor"];
function lxRng(seed){let a=seed>>>0;return ()=>{a=(a+0x6D2B79F5)|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};}
function lxClassModel(N,comp,z0,seed){const m=new Uint8Array(N+1).fill(1),rnd=lxRng(seed);m[0]=0;m[1]=0;let P=1,zmax=0;
 for(let q=2;q<=N;q++){if(comp[q])continue;const nq=P<1?Math.exp(1/P):2;if(nq>N)break;P*=1-1/q;zmax=q;const lo=Math.ceil(nq);let st;if(q<=z0)st=Math.max(2*q,Math.ceil(lo/q)*q);else{const a=Math.floor(rnd()*q);st=lo+(((a-lo)%q)+q)%q;}for(let n=st;n<=N;n+=q)m[n]=0;}
 return {m,zmax};}
function lxCoinModel(N,comp,seed){const z=Math.round(Math.pow(N,0.4027)),m=new Uint8Array(N+1).fill(1),rnd=lxRng(seed);m[0]=0;m[1]=0;
 for(let q=2;q<=z;q++){if(comp[q])continue;for(let n=2*q;n<=N;n+=q)m[n]=0;}
 for(let b=0;b<=N;b+=4096){const e=Math.min(N,b+4095);let pc=0,sc=0;for(let n=b;n<=e;n++){if(n>1&&!comp[n])pc++;if(m[n])sc++;}const r=sc?pc/sc:0;for(let n=b;n<=e;n++)if(m[n]&&rnd()>=r)m[n]=0;}
 return {m,z};}
function lxUlamXY(h){const s=Math.ceil(Math.sqrt(h))+2,c=Math.floor(s/2),o=new Int32Array(2*h+2);let x=c,y=c,dx=1,dy=0,len=1,run=0,turn=0;for(let j=1;j<=h;j++){o[2*j]=x;o[2*j+1]=y;x+=dx;y+=dy;run++;if(run===len){run=0;const t=dx;dx=dy;dy=-t;turn++;if(turn%2===0)len++;}}return {o,s};}
function lxVarScale(L,N){const A=N>>1,M=N-A,c=new Int32Array(M+1);for(let i=0;i<M;i++)c[i+1]=c[i]+(L(A+i)?1:0);const out=[];
 for(let e=4;(1<<e)<=M/24;e++){const H=1<<e,st=Math.max(1,H>>1),k=Math.floor((M-H)/st)+1;let s0=0,s1=0,s2=0,s3=0,s4=0,t0=0,t1=0,t2=0;
  for(let i=0;i<k;i++){const x=2*i/(k-1)-1,y=c[i*st+H]-c[i*st],x2=x*x;s0++;s1+=x;s2+=x2;s3+=x2*x;s4+=x2*x2;t0+=y;t1+=x*y;t2+=x2*y;}
  const det=(a,b,cc,d,e2,f,g,hh,ii)=>a*(e2*ii-f*hh)-b*(d*ii-f*g)+cc*(d*hh-e2*g),D=det(s0,s1,s2,s1,s2,s3,s2,s3,s4),c0=det(t0,s1,s2,t1,s2,s3,t2,s3,s4)/D,c1=det(s0,t0,s2,s1,t1,s3,s2,t2,s4)/D,c2=det(s0,s1,t0,s1,s2,t1,s2,s3,t2)/D;
  let ss=0;for(let i=0;i<k;i++){const x=2*i/(k-1)-1,r=c[i*st+H]-c[i*st]-(c0+c1*x+c2*x*x);ss+=r*r;}
  out.push({e,H,v:ss/(k-3)/(t0/k),ms:(Math.log(0.75*N/H)+1-0.5772156649-Math.log(2*Math.PI))/Math.log(0.75*N)});}
 return out;}
function lxFirstK(p,K){if(p===2)return 0;for(let k=1;k<=K;k++){const q=2*k*p+1,m=q%8;if(m!==1&&m!==7)continue;if(q%3===0||q%5===0||q%7===0)continue;let r=1,b=2,e=p;const mm=(x,y)=>{const yh=Math.floor(y/65536),yl=y-yh*65536;return(((x*yh)%q)*65536+x*yl)%q;};while(e>0){if(e&1)r=mm(r,b);b=mm(b,b);e=Math.floor(e/2);}if(r===1)return k;}return 0;}
function lxM(name,N,P,comp,out,hid,isP){const sh=out.sh={kind:name,seed:P},par=out.parity=new Uint8Array(N+1),f=x=>x.toLocaleString("en-US");out.noexp=true;out.dw=1;
 if(name==="twinrows"||name==="twinulam"||name==="quiz"){const h=N>>1,M=lxClassModel(h,comp,31,P),sw=name==="quiz"&&lxRng(P*7919+1)()<0.5,U=name==="twinulam"?lxUlamXY(h):null,side=U?U.s:Math.ceil(Math.sqrt(h)),gap=Math.ceil(side/12);let np=0,nm=0,both=0;
  for(let j=2;j<=h;j++){const a=isP(j),b=M.m[j]===1;if(a)np++;if(b)nm++;if(a&&b)both++;par[j]=a?1:0;par[h+j]=b?(name==="quiz"?1:2):0;}
  hid(2*side+gap,side,n=>{const j=n<=h?n:n-h;if(n>2*h)return null;const right=(n>h)!==sw,x=U?U.o[2*j]:(j-1)%side,y=U?U.o[2*j+1]:Math.floor((j-1)/side);return[x+(right?side+gap:0),y];});
  out.label=n=>n<=h?n:n-h;out.tipFull=n=>{const j=n<=h?n:n-h;return name==="quiz"?`<b>${f(j)}</b>`:`<b>${f(j)}</b> ${n<=h?(isP(j)?"prime":"not prime"):(M.m[j]?"in the model":"not in the model")}`;};
  Object.assign(sh,{h,np,nm,both,zmax:M.zmax,sw});}
 else if(name==="rope"){const C=lxClassModel(N,comp,31,P).m,K=lxCoinModel(N,comp,P+1).m,W=1400,H=800,ya=new Float32Array(N+1),yb=new Float32Array(N+1),yc=new Float32Array(N+1);let e=0,a=0,b=0,c=0,ma=0,mb=0,mc=0;
  for(let n=2;n<=N;n++){e+=1/Math.log(n);if(isP(n))a++;if(C[n])b++;if(K[n])c++;ya[n]=a-e;yb[n]=b-e;yc[n]=c-e;ma=Math.max(ma,Math.abs(a-e));mb=Math.max(mb,Math.abs(b-e));mc=Math.max(mc,Math.abs(c-e));}
  const mx=Math.max(ma,mb,mc,1);for(let n=2;n<=N;n++)par[n]=n%3===0?1:n%3===1?2:0;
  hid(W,H,n=>n<2?null:[n/N*W,H/2-(n%3===0?ya[n]:n%3===1?yb[n]:yc[n])/mx*H*0.48]);
  out.tipFull=n=>`<b>${f(n)}</b> ${n%3===0?"primes":n%3===1?"class model":"coin model"}: count minus expected ${(n%3===0?ya[n]:n%3===1?yb[n]:yc[n]).toFixed(1)}`;Object.assign(sh,{ma,mb,mc,ea:ya[N],eb:yb[N],ec:yc[N]});}
 else if(name==="quiet"){const C=lxClassModel(N,comp,31,P).m,K=lxCoinModel(N,comp,P+1).m,R=[lxVarScale(n=>isP(n),N),lxVarScale(n=>C[n]===1,N),lxVarScale(n=>K[n]===1,N)],ne=R[0].length,W=1200,H=800,ST=Math.max(8,Math.min(120,Math.floor((N-1)/(4*Math.max(1,ne-1))))),pts=new Float32Array(2*(N+1)).fill(-1),info=new Array(N+1);let n=1;
  const Y=v=>H-Math.min(1,Math.max(0,v))*H,Xe=i=>ne>1?i/(ne-1)*W:W/2;
  for(let c=0;c<4;c++)for(let i=0;i<ne-1;i++)for(let t=0;t<ST&&n<=N;t++,n++){const u=t/ST,g=k=>c<3?R[c][k].v:R[0][k].ms,v=g(i)*(1-u)+g(i+1)*u;if(c===3&&t%4>1){pts[2*n]=-1;continue;}pts[2*n]=Xe(i+u);pts[2*n+1]=Y(v);par[n]=c===0?1:c===1?2:0;info[n]=[c,i+(u>0.5?1:0)];}
  hid(W,H,k=>pts[2*k]<0?null:[pts[2*k],pts[2*k+1]]);out.dw=2;
  out.tipFull=k=>{const q=info[k];if(!q)return"";const r=q[0]<3?R[q[0]][q[1]]:R[0][q[1]];return`<b>${["Primes","Class model","Coin model","Montgomery–Soundararajan"][q[0]]}</b> windows of ${f(r.H)} numbers: ${(q[0]<3?r.v:r.ms).toFixed(3)} of a random count`;};out.label=()=>"";Object.assign(sh,{R,ne});}
 else if(name==="race"){const C=lxClassModel(N,comp,31,P).m,W=1400,H=800,ya=new Int32Array(N+1),yb=new Int32Array(N+1);let a=0,b=0,mx=1,pa=0,pb=0;
  for(let n=3;n<=N;n++){if(n&1){const s=n%4===3?1:-1;if(isP(n))a+=s;if(C[n])b+=s;}ya[n]=a;yb[n]=b;mx=Math.max(mx,Math.abs(a),Math.abs(b));if(a>0)pa++;if(b>0)pb++;par[n]=n&1?2:1;}
  hid(W,H,n=>n<3?null:[n/N*W,H/2-(n&1?yb[n]:ya[n])/mx*H*0.48]);out.tipFull=n=>`<b>${f(n)}</b> ${n&1?"class model":"primes"}: the remainder 3 leads by ${n&1?yb[n]:ya[n]}`;Object.assign(sh,{pa:pa/(N-2),pb:pb/(N-2),ea:a,eb:b});}
 else if(name==="comet"){const Nc=Math.min(N,60000)&~1,C=lxClassModel(Nc,comp,31,P).m,ra=new Int32Array(Nc+1),rb=new Int32Array(Nc+1),A=[],B=[];for(let n=3;n<=Nc;n+=2){if(isP(n))A.push(n);if(C[n])B.push(n);}
  for(let i=0;i<A.length;i++)for(let j=i;j<A.length&&A[i]+A[j]<=Nc;j++)ra[A[i]+A[j]]++;for(let i=0;i<B.length;i++)for(let j=i;j<B.length&&B[i]+B[j]<=Nc;j++)rb[B[i]+B[j]]++;
  let mx=1,za=0,zb=0;for(let n=6;n<=Nc;n+=2){mx=Math.max(mx,ra[n],rb[n]);if(!ra[n])za++;if(!rb[n])zb++;}const W=1400,H=800;
  for(let n=6;n<=Nc;n++)par[n]=n&1?2:1;hid(W,H,n=>n<6||n>Nc?null:[n/Nc*W,H-(n&1?rb[n-1]:ra[n])/mx*H]);
  out.label=n=>n&1?n-1:n;out.tipFull=n=>n&1?`<b>${f(n-1)}</b> is a sum of two odd members of the class model in ${f(rb[n-1])} ways`:`<b>${f(n)}</b> is a sum of two odd primes in ${f(ra[n])} ways`;Object.assign(sh,{Nc,za,zb,mx});}
 else if(name==="gapsdouble"){const C=lxClassModel(N,comp,31,P).m,ga=new Int32Array(N+1),gb=new Int32Array(N+1);let la=0,lb=0,ma=0,mb=0,ca=0,cb=0;
  for(let n=2;n<=N;n++){if(isP(n)){if(la){ga[la]=n-la;ma=Math.max(ma,n-la);ca++;}la=n;}if(C[n]){if(lb){gb[lb]=n-lb;mb=Math.max(mb,n-lb);cb++;}lb=n;}}
  const W=1400,H=800,mx=Math.max(ma,mb,1);for(let n=2;n<=N;n++)par[n]=ga[n]?1:gb[n]?2:0;hid(W,H,n=>ga[n]?[n/N*W,H-ga[n]/mx*H]:gb[n]?[n/N*W,H-gb[n]/mx*H]:null);
  out.tipFull=n=>ga[n]?`<b>${f(n)}</b> prime, next prime ${ga[n]} further`:`<b>${f(n)}</b> in the class model, next member ${gb[n]} further`;Object.assign(sh,{ma,mb,ca,cb});}
 else if(name==="xray"){const N1=Math.min(N,100000),Q=5040,G=Q/2,C=lxClassModel(N1,comp,31,P).m,co=new Float64Array(Q),si=new Float64Array(Q);for(let i=0;i<Q;i++){co[i]=Math.cos(2*Math.PI*i/Q);si[i]=Math.sin(2*Math.PI*i/Q);}
  const A=[],B=[];for(let n=2;n<=N1;n++){if(isP(n))A.push(n%Q);if(C[n])B.push(n%Q);}const sa=new Float64Array(G+1),sb=new Float64Array(G+1);
  const sp=(L,o)=>{for(let i=1;i<=G;i++){let x=0,y=0;for(let k=0;k<L.length;k++){const t=(L[k]*i)%Q;x+=co[t];y+=si[t];}o[i]=(x*x+y*y)/(L.length*L.length);}};sp(A,sa);sp(B,sb);
  const lo=-6,W=1400,H=800,Y=v=>H-Math.max(0,(Math.log10(Math.max(v,1e-9))-lo)/(-lo))*H,ok=G<=(N-1)/2;
  for(let n=2;n<=Math.min(N,2*G+1);n++)par[n]=n&1?2:1;hid(W,H,n=>n<2||n>2*G+1?null:[(n>>1)/G*W,Y(n&1?sb[n>>1]:sa[n>>1])]);out.dw=2;
  const fr=i=>{let a=i,b=Q;while(b){const t=a%b;a=b;b=t;}return`${i/a}/${Q/a}`;};out.label=n=>fr(n>>1);out.tipFull=n=>`<b>${fr(n>>1)}</b> of a turn per step, ${n&1?"class model":"primes"}: strength ${(n&1?sb[n>>1]:sa[n>>1]).toExponential(2)}`;
  const pk=q=>{let i=Q/q;return[sa[i],sb[i]];};Object.assign(sh,{N1,p2:pk(2),p3:pk(3),p5:pk(5),p6:pk(6),p7:pk(7),p4:pk(4),p30:pk(30),ca:A.length,cb:B.length});}
 else if(name==="firstfactor"){const K=500,W=1400,H=800,kk=new Int32Array(N+1);let np=0,nr=0,ne=0;const cnt=[0,0,0,0],res=[0,0,0,0],ci={1:0,5:1,7:2,11:3};
  for(let p=3;p<=N;p++){if(!isP(p))continue;np++;const k=lxFirstK(p,K);kk[p]=k;if(!k)nr++;const c=ci[p%12];if(c!==undefined){cnt[c]++;if(!k)res[c]++;}par[p]=k?1:2;}
  hid(W,H,n=>n<3||!isP(n)?null:[n/N*W,kk[n]?H-Math.log(kk[n])/Math.log(K)*(H-60):8+((n*7919)%23)]);out.noexp=false;
  out.tipFull=n=>kk[n]?`<b>${f(n)}</b>: 2<sup>${f(n)}</sup> − 1 is divisible by ${f(2*kk[n]*n+1)} = 2·${kk[n]}·${f(n)} + 1`:`<b>${f(n)}</b>: no factor 2k·${f(n)} + 1 of 2<sup>${f(n)}</sup> − 1 with k up to ${K}`;Object.assign(sh,{K,np,nr,cnt,res});}}
'''
a='function LX(name,N,w,P,pos,comp){'; assert lx.count(a)==1
lx=lx.replace(a,helpers.strip('\n')+'\n'+a)
a=' if(name==="chaosgap"){'; assert lx.count(a)==1
lx=lx.replace(a,' if(LXM.includes(name)){lxM(name,N,P,comp,out,hid,isP);}\n else if(name==="chaosgap"){')
open('lx.js','w').write(lx)
o=open('opts.txt').read().rstrip('\n')+'\n'
o+='''twinrows|Primes and a model side by side (rows; P = seed)
twinulam|Primes and a model side by side (Ulam spirals; P = seed)
quiz|Which half is real? (P = a new puzzle)
rope|Three walks: primes, class model, coin model (count minus expected)
quiet|How quiet are the primes? Scatter by window length
race|Race mod 4: primes against the model
comet|Goldbach's comet, real and model
gapsdouble|Gaps of the primes and of the model
xray|Diffraction: primes and model under the same light
firstfactor|Mersenne: how soon 2^p − 1 gives up a factor
'''
open('opts.txt','w').write(o)

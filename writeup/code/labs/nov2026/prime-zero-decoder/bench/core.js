const fs=require('fs');
const PAGE=process.env.PAGE||'/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/new_prime.html';
const html=fs.readFileSync(PAGE,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
const OMRE=/om:linear\?\(depth===1\?([0-9.]+):([0-9.]+)\)\*Math\.PI:/,HIRE=/st\.omHi=\(depth===1\?([0-9.]+):([0-9.]+)\)\*Math\.PI;/;

const jsx=js.replace(OMRE,(m,a,b)=>`om:linear?(globalThis.OMX||(depth===1?${a}:${b}))*Math.PI:`).replace(HIRE,(m,a,b)=>`st.omHi=(globalThis.OMX||(depth===1?${a}:${b}))*Math.PI;`);
const page=new Function('$',jsx.slice(jsx.indexOf('const Z30='),jsx.indexOf('let sieveCache'))+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const lamOf=m=>{if(m<2)return 0;for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
const powerRoot=c=>{for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;};
const PR=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const sinc=z=>Math.abs(z)<1e-9?1:Math.sin(z)/z;
const TAPERS={sharp:null,fejer:s=>1-s,hann:s=>0.5*(1+Math.cos(Math.PI*s)),
 tukey10:s=>s<0.9?1:0.5*(1+Math.cos(Math.PI*(s-0.9)/0.1)),tukey6:s=>s<5/6?1:0.5*(1+Math.cos(Math.PI*(s-5/6)*6)),tukey7:s=>s<6/7?1:0.5*(1+Math.cos(Math.PI*(s-6/7)*7)),tukey05:s=>s<0.95?1:0.5*(1+Math.cos(Math.PI*(s-0.95)/0.05)),tukey15:s=>s<0.85?1:0.5*(1+Math.cos(Math.PI*(s-0.85)/0.15)),tukey03:s=>s<0.97?1:0.5*(1+Math.cos(Math.PI*(s-0.97)/0.03)),tukey25:s=>s<0.75?1:0.5*(1+Math.cos(Math.PI*(s-0.75)/0.25)),tukey50:s=>s<0.5?1:0.5*(1+Math.cos(Math.PI*(s-0.5)/0.5)),
 gauss:s=>Math.exp(-2*s*s),lanczos:s=>sinc(Math.PI*s),welch:s=>1-s*s};
const KTAB={};
function kernelTab(name){if(KTAB[name])return KTAB[name];const w=TAPERS[name],dz=0.02,n=20000,t=new Float64Array(n+2),NS=400;
 for(let i=0;i<n+2;i++){const z=i*dz;let acc=0;for(let k=0;k<=NS;k++){const s=k/NS,c=(k===0||k===NS)?1:(k%2?4:2);acc+=c*w(s)*Math.cos(s*z);}t[i]=acc/(3*NS);}
 return KTAB[name]={t,dz,n};}
function kap(name,z){if(name==='sharp')return sinc(z);const T=kernelTab(name);z=Math.abs(z)/T.dz;const i=Math.floor(z);if(i>=T.n)return 0;const f=z-i;return T.t[i]*(1-f)+T.t[i+1]*f;}
let G=null,ZSETS={};
function zeros(K){G=page.zetaZeros(K).slice(0,K);ZSETS={true:G};return G;}
function zset(name){if(ZSETS[name])return ZSETS[name];let z;
 if(name==='round3')z=G.map(g=>Math.round(g*1e3)/1e3);else if(name==='round2')z=G.map(g=>Math.round(g*1e2)/1e2);else if(name==='round1')z=G.map(g=>Math.round(g*10)/10);
 else if(name==='r03')z=G.map(g=>Math.round(g/0.03)*0.03);else if(name==='r3')z=G.map(g=>Math.round(g/0.3)*0.3); else if(name==='drop1pct')z=G.filter((g,i)=>(i*2654435761>>>0)%100!==0);else if(name==='dropfirst100')z=G.slice(100);
 else if(name[0]==='q'){const e=Number(name.slice(1));z=G.map(g=>Math.round(g/e)*e);}
 else if(name==='mid'){z=[];for(let i=0;i+1<G.length;i++)z.push((G[i]+G[i+1])/2);}
 else throw new Error(name);return ZSETS[name]=Array.from(z);}
const RAW=new Map();
function raw(x,om,taper,zs){const key=x+'|'+om+'|'+taper+'|'+zs;let v=RAW.get(key);if(v!==undefined)return v;
 const Z=zset(zs),T=om*x,L=Math.log(x);let s=0;
 if(taper==='sharp'){for(let i=0;i<Z.length&&Z[i]<=T;i++)s+=Math.cos(Z[i]*L);}else{const w=TAPERS[taper];for(let i=0;i<Z.length&&Z[i]<=T;i++)s+=w(Z[i]/T)*Math.cos(Z[i]*L);}
 v=(Math.PI/om)*(1-2*s/Math.sqrt(x));RAW.set(key,v);return v;}
const DEF={om:0.13*Math.PI,depth:4,U:6,NS:16,ridge:0.03,look:10,win:0.2,fill:'one',P:500,off:0,step:1,taper:'sharp',zs:'true',thr:0.5,metric:'l2',tree:0,bands:[1],wdecay:0,ridgeGrow:0,prior:'mu',recheck:0,beam:0,priorW:0,ml:0,mlW:96,far:300,kmax:20,nodeLim:300000,wiener:0,sig2:0.01,s0scale:1,sdWin:0,nuis:0,nuisF:1,nuisScale:1,nuisRidge:1e-4,swapLag:0,swapGaps:[2],swapW:12,swapGain:1,sampleAt:'int',countRow:0,box:0,sic:0,tailU:0,fillScale:1,qnorm:'log'};
class Dec{
 constructor(S,o){this.o=Object.assign({},DEF,o);const o2=this.o;this.qs=PR.slice(0,o2.depth);this.lo=Math.max(5,S,this.qs[this.qs.length-1]+1);let rho=1;for(const q of this.qs)rho*=1-1/q;this.mu=1/rho;
  this.fillv=(o2.fill==='mu'?this.mu:1)*o2.fillScale;this.dec=new Map();this.D=new Map();this.c=this.lo;while(!this.cand(this.c))this.c++;this.raws=new Map();this.hist=[];}
 cand(m){for(const q of this.qs)if(m%q===0)return false;return true;}
 R(x,m,om){return Math.sqrt(x/m)*kap(this.o.taper,om*x*Math.log(m/x));}
 fillOf(m){if(m<this.lo)return lamOf(m);if(!this.cand(m)){for(const q of this.qs){if(m%q===0){let t=m;while(t%q===0)t/=q;return t===1?Math.log(q):0;}}}
  const v=this.dec.get(m);return v===undefined?this.fillv:v;}
 sample(x,bi){const key=x*4+bi*1e9;let v=this.D.get(key);if(v!==undefined)return v;const om=this.o.om*this.o.bands[bi],P=this.o.P;
  v=raw(x,om,this.o.taper,this.o.zs);const m0=Math.max(2,Math.ceil(x-P)),m1=Math.floor(x+P);
  for(let m=m0;m<=m1;m++){const f=this.fillOf(m);if(f!==0)v-=f*this.R(x,m,om);}
  this.D.set(key,v);return v;}
 commit(c,v){this.dec.set(c,v);const d=v-this.fillv;if(d!==0)for(const [key,val] of this.D){const bi=Math.floor(key/1e9),x=(key-bi*1e9)/4;this.D.set(key,val-d*this.R(x,c,this.o.om*this.o.bands[bi]));}}
 undo(c){const v=this.dec.get(c);this.dec.delete(c);const d=v-this.fillv;if(d!==0)for(const [key,val] of this.D){const bi=Math.floor(key/1e9),x=(key-bi*1e9)/4;this.D.set(key,val+d*this.R(x,c,this.o.om*this.o.bands[bi]));}}
 xs(c){const o=this.o,out=[];
  if(o.sampleAt==='int'){for(let d=1;d<=o.NS;d++){const x=c-o.off-d*o.step;if(x<3)break;out.push([x,0]);}}
  else if(o.sampleAt==='null'){const h=Math.PI/o.om;for(let d=1;d<=o.NS;d++){const x=Math.round((c-d*h*o.step)*4)/4;if(x<3)break;out.push([x,0]);}}
  else if(o.sampleAt==='geo'){let d=1;for(let i=0;i<o.NS;i++){const x=c-Math.round(d);if(x<3)break;out.push([x,0]);d=Math.max(d+1,d*1.2);}}
  else if(o.sampleAt==='both'){for(let d=1;d<=o.NS;d++){const x=c-d;if(x<3)break;out.push([x,0]);}for(let d=0;d<o.right;d++)out.push([c+d,0]);}
  for(let bi=1;bi<o.bands.length;bi++){for(let d=1;d<=o.NS;d++){const x=c-d;if(x<3)break;out.push([x,bi]);}}
  return out;}
 solve(c){const o=this.o,U=o.U,NU=o.nuis,W=U+NU,fut=[c];for(let m=c+1;fut.length<U;m++)if(this.cand(m))fut.push(m);
  const M=[];for(let i=0;i<W;i++)M.push(new Float64Array(W+1));const row=new Float64Array(W),pm=this.mu-this.fillv,xs=this.xs(c);
  for(const [x,bi] of xs){const om=o.om*o.bands[bi];let b=this.sample(x,bi);const w=o.wdecay?Math.exp(-o.wdecay*(c-x)):1;
   for(let j=0;j<U;j++){row[j]=this.R(x,fut[j],om);b-=pm*row[j];}
   if(NU){const ph=om*o.nuisF*(x-c),sc=o.nuisScale;row[U]=sc*Math.cos(ph);row[U+1]=sc*Math.sin(ph);if(NU>=4){const t=(x-c)/16;row[U+2]=sc*t*Math.cos(ph);row[U+3]=sc*t*Math.sin(ph);}if(NU>=5)row[U+4]=sc;if(NU>=6)row[U+5]=sc*(x-c)/16;}
   for(let j=0;j<W;j++){M[j][W]+=w*row[j]*b;for(let k=0;k<W;k++)M[j][k]+=w*row[j]*row[k];}}
  for(let j=0;j<U;j++)M[j][j]+=o.ridge*(1+o.ridgeGrow*j);for(let j=U;j<W;j++)M[j][j]+=o.nuisRidge;
  for(let i=0;i<W;i++){let piv=i;for(let r=i+1;r<W;r++)if(Math.abs(M[r][i])>Math.abs(M[piv][i]))piv=r;[M[i],M[piv]]=[M[piv],M[i]];
   for(let r=i+1;r<W;r++){const f=M[r][i]/M[i][i];for(let k=i;k<=W;k++)M[r][k]-=f*M[i][k];}}
  const v=new Float64Array(W);for(let i=W-1;i>=0;i--){let acc=M[i][W];for(let k=i+1;k<W;k++)acc-=M[i][k]*v[k];v[i]=acc/M[i][i];}
  return {v,fut};}
 wiener(c){const o=this.o,xs=this.xs(c),n=xs.length,Kc=[];for(let i=0;i<n;i++){Kc.push(new Float64Array(n+1));Kc[i][i]=o.sig2;}
  const pm=this.mu-this.fillv,a0=new Float64Array(n),col=new Float64Array(n),L0=Math.log(c),p0=Math.min(0.95,this.mu/L0),s0=p0*(1-p0)*L0*L0;let cnt=0;
  const bvec=new Float64Array(n);for(let i=0;i<n;i++)bvec[i]=this.sample(xs[i][0],xs[i][1]);
  for(let m=c;m<=c+o.wiener;m++){if(!this.cand(m))continue;const L=Math.log(m),p=Math.min(0.95,this.mu/L),s2=p*(1-p)*L*L*(cnt===0?o.s0scale:1);
   for(let i=0;i<n;i++){col[i]=this.R(xs[i][0],m,o.om*o.bands[xs[i][1]]);bvec[i]-=pm*col[i];}
   if(cnt===0)a0.set(col);cnt++;
   for(let i=0;i<n;i++){const ci=s2*col[i];if(ci!==0)for(let k=0;k<n;k++)Kc[i][k]+=ci*col[k];}}
  for(let i=0;i<n;i++)Kc[i][n]=bvec[i];
  const A2=Kc.map(r=>Float64Array.from(r)),rhs2=Float64Array.from(a0);
  const solve=(M,rh)=>{const N=n,X=M.map((r,i)=>{const t=new Float64Array(N+1);t.set(r.subarray(0,N));t[N]=rh[i];return t;});
   for(let i=0;i<N;i++){let piv=i;for(let r=i+1;r<N;r++)if(Math.abs(X[r][i])>Math.abs(X[piv][i]))piv=r;[X[i],X[piv]]=[X[piv],X[i]];for(let r=i+1;r<N;r++){const f=X[r][i]/X[i][i];if(f!==0)for(let k=i;k<=N;k++)X[r][k]-=f*X[i][k];}}
   const v=new Float64Array(N);for(let i=N-1;i>=0;i--){let acc=X[i][N];for(let k=i+1;k<N;k++)acc-=X[i][k]*v[k];v[i]=acc/X[i][i];}return v;};
  const w=solve(Kc,a0);let d0=0,gain=0;for(let i=0;i<n;i++){d0+=w[i]*bvec[i];gain+=w[i]*a0[i];}
  const s0s=s0*o.s0scale;this.lastSd=Math.sqrt(Math.max(1e-12,s0s*(1-s0s*gain)))/L0;return (this.mu+s0s*d0)/L0;}
 q(c){const o=this.o;if(o.wiener)return this.wiener(c);const {v,fut}=this.solve(c);
  if(o.sic){let best=0,bd=-1;for(let j=0;j<Math.min(o.sic,v.length);j++){const qq=(this.mu+v[j])/Math.log(fut[j]),d=Math.abs(qq-0.5);if(d>bd){bd=d;best=j;}}
   if(best!==0){const fb=fut[best],val=(this.mu+v[best])/Math.log(fb)>0.5?Math.log(fb):0;this.commit(fb,val);const r=this.solveSkip(c,fb);this.undo(fb);return r;}}
  return (this.mu+v[0])/Math.log(c);}
 solveSkip(c,skip){const o=this.o,U=o.U,fut=[c];for(let m=c+1;fut.length<U;m++)if(this.cand(m)&&m!==skip)fut.push(m);
  const M=[];for(let i=0;i<U;i++)M.push(new Float64Array(U+1));const row=new Float64Array(U),pm=this.mu-this.fillv;
  for(const [x,bi] of this.xs(c)){const om=o.om*o.bands[bi];let b=this.sample(x,bi);for(let j=0;j<U;j++){row[j]=this.R(x,fut[j],om);b-=pm*row[j];}
   for(let j=0;j<U;j++){M[j][U]+=row[j]*b;for(let k=0;k<U;k++)M[j][k]+=row[j]*row[k];}}
  for(let j=0;j<U;j++)M[j][j]+=o.ridge;
  for(let i=0;i<U;i++){let piv=i;for(let r=i+1;r<U;r++)if(Math.abs(M[r][i])>Math.abs(M[piv][i]))piv=r;[M[i],M[piv]]=[M[piv],M[i]];
   for(let r=i+1;r<U;r++){const f=M[r][i]/M[i][i];for(let k=i;k<=U;k++)M[r][k]-=f*M[i][k];}}
  const v=new Float64Array(U);for(let i=U-1;i>=0;i--){let acc=M[i][U];for(let k=i+1;k<U;k++)acc-=M[i][k]*v[k];v[i]=acc/M[i][i];}
  return (this.mu+v[0])/Math.log(c);}
 pen(q){const e=Math.min(Math.abs(q),Math.abs(q-1));return this.o.metric==='l1'?e:this.o.metric==='max'?e:e*e;}
 trial(c,v,depth){const o=this.o,done=[c];this.commit(c,v);let bad=0,cc=c;
  for(let i=0;i<o.look;i++){cc++;while(!this.cand(cc))cc++;const root=powerRoot(cc);
   if(root)this.commit(cc,root<this.lo?lamOf(root):(this.dec.get(root)||0));
   else{const q=this.q(cc),L=Math.log(cc);
    if(depth<o.tree&&Math.abs(q-0.5)<o.win&&i<o.look-2){const sv=o.look;o.look=sv-i-1;const b1=this.trial(cc,L,depth+1),b0=this.trial(cc,0,depth+1);o.look=sv;const pick=b1<b0;bad+=Math.min(b1,b0);this.commit(cc,pick?L:0);done.push(cc);break;}
    const e=this.pen(q);if(o.metric==='max')bad=Math.max(bad,e);else bad+=e;this.commit(cc,q>o.thr?L:0);}
   done.push(cc);}
  for(let i=done.length-1;i>=0;i--)this.undo(done[i]);return bad;}
 step(){const c=this.c,o=this.o,root=powerRoot(c);this.c++;while(!this.cand(this.c))this.c++;
  if(this.dec.has(c))return;
  if(root){this.commit(c,root<this.lo?lamOf(root):(this.dec.get(root)||0));return;}
  if(o.ml&&o.lag){const old=this.hist.slice(-o.lag);for(const m of old)this.undo(m);this.mlDecide(old.length?old[0]:c);const U=this.lastU,best=this.lastBest,k=U.length;
   for(let j=0;j<k;j++){const m=U[j];if(m>c)break;this.commit(m,best[k-1-j]?Math.log(m):0);}this.hist.push(c);if(this.hist.length>64)this.hist.splice(0,32);return;}
  if(o.ml){const bit=this.mlDecide(c);this.commit(c,bit?Math.log(c):0);this.hist.push(c);return;}
  const q=this.q(c),L=Math.log(c);let prime=q>o.thr;
  if((o.sdWin?Math.abs(q-o.thr)<o.sdWin*this.lastSd:Math.abs(q-o.thr)<o.win)&&o.look>0){const b1=this.trial(c,L,0),b0=this.trial(c,0,0);prime=b1<b0;}
  this.commit(c,prime?L:0);this.hist.push(c);
  if(o.swapLag){const k=this.hist.length-1-o.swapLag;if(k>=0){const h=this.hist[k];for(const g of o.swapGaps){const h2=h+g;if(!this.cand(h2)||!this.dec.has(h2)||powerRoot(h2)||h2>=c)continue;const v1=this.dec.get(h),v2=this.dec.get(h2);if((v1>0)===(v2>0))continue;
     let between=false;for(let m=h+1;m<h2;m++)if(this.cand(m))between=true;if(between)continue;
     const e0=this.energy2(h,h2);this.undo(h);this.undo(h2);this.commit(h,v1?0:Math.log(h));this.commit(h2,v2?0:Math.log(h2));const e1=this.energy2(h,h2);
     if(!(e1<e0*o.swapGain)){this.undo(h);this.undo(h2);this.commit(h,v1);this.commit(h2,v2);}else{this.swaps=(this.swaps||0)+1;}}}}
  if(o.recheck){const k=this.hist.length-1-o.recheck;if(k>=0){const h=this.hist[k];const e0=this.energy(h);const v=this.dec.get(h),v2=v?0:Math.log(h);this.undo(h);this.commit(h,v2);const e1=this.energy(h);if(!(e1<e0*o.recheckGain)){this.undo(h);this.commit(h,v);}}}}
 mlDecide(c,force){const o=this.o,U=[];for(let m=c;m<=c+o.ml+(o.lag?40:0)&&U.length<o.kmax;m++){if(!this.cand(m))continue;const rt=powerRoot(m);if(rt){if(!this.dec.has(m))this.commit(m,rt<this.lo?lamOf(rt):(this.dec.get(rt)||0));continue;}if(this.dec.has(m))continue;U.push(m);}
  const F=U[U.length-1]+1,xs=[];for(let x=Math.max(3,c-o.mlW);x<F+(o.mlR||0);x++)xs.push(x);const nx=xs.length,k=U.length,om=o.om;
  const C=[];for(let i=0;i<nx;i++){const r=new Float64Array(nx);r[i]=o.sig2;C.push(r);}const col=new Float64Array(nx);
  for(let m=F;m<=F+o.far;m++){if(!this.cand(m)||this.dec.has(m))continue;const L=Math.log(m),p=Math.min(0.95,this.mu/L),s2=p*(1-p)*L*L;for(let i=0;i<nx;i++)col[i]=this.R(xs[i],m,om);for(let i=0;i<nx;i++){const ci=s2*col[i];if(ci!==0){const r=C[i];for(let q=0;q<=i;q++)r[q]+=ci*col[q];}}}
  for(let i=0;i<nx;i++){const ri=C[i];for(let q=0;q<=i;q++){let acc=ri[q];const rq=C[q];for(let t=0;t<q;t++)acc-=ri[t]*rq[t];ri[q]=q===i?Math.sqrt(Math.max(acc,1e-300)):acc/rq[q];}}
  const fs=v=>{const y=new Float64Array(nx);for(let i=0;i<nx;i++){let acc=v[i];const ri=C[i];for(let t=0;t<i;t++)acc-=ri[t]*y[t];y[i]=acc/ri[i];}return y;};
  const t0=new Float64Array(nx);for(let i=0;i<nx;i++)t0[i]=this.sample(xs[i],0);
  const A=[];for(let j=0;j<k;j++){const m=U[k-1-j],L=Math.log(m),v=new Float64Array(nx);for(let i=0;i<nx;i++){const r=this.R(xs[i],m,om);v[i]=L*r;t0[i]+=this.fillv*r;}A.push(v);}
  const t=fs(t0),Q=[],Rm=[];for(let j=0;j<k;j++){Rm.push(new Float64Array(k));}
  for(let j=0;j<k;j++){let v=fs(A[j]);for(let i=0;i<j;i++){let d=0;const qi=Q[i];for(let z=0;z<nx;z++)d+=qi[z]*v[z];Rm[i][j]=d;for(let z=0;z<nx;z++)v[z]-=d*qi[z];}let nn=0;for(let z=0;z<nx;z++)nn+=v[z]*v[z];nn=Math.sqrt(nn)||1e-150;Rm[j][j]=nn;for(let z=0;z<nx;z++)v[z]/=nn;Q.push(v);}
  const y=new Float64Array(k);for(let j=0;j<k;j++){let d=0;const qj=Q[j];for(let z=0;z<nx;z++)d+=qj[z]*t[z];y[j]=d;}
  const bcur=new Uint8Array(k),best=new Uint8Array(k);let bestCost=Infinity,nodes=0;const lim=o.nodeLim;
  const pri=new Float64Array(k);if(o.priorW){for(let j=0;j<k;j++){const L=Math.log(U[k-1-j]),p=Math.min(0.95,this.mu/L);pri[j]=o.priorW*2*Math.log((1-p)/p);}}
  const rec=(lev,cost)=>{if(cost>=bestCost||nodes>lim)return;if(lev<0){bestCost=cost;best.set(bcur);return;}nodes++;let s0=y[lev];const rl=Rm[lev];for(let j=lev+1;j<k;j++)if(bcur[j])s0-=rl[j];
   const e0=s0*s0,e1=(s0-rl[lev])*(s0-rl[lev])+pri[lev];if(lev===k-1&&force!==undefined){bcur[lev]=force;rec(lev-1,cost+(force?e1:e0));bcur[lev]=0;return;}if(e0<=e1){bcur[lev]=0;rec(lev-1,cost+e0);bcur[lev]=1;rec(lev-1,cost+e1);}else{bcur[lev]=1;rec(lev-1,cost+e1);bcur[lev]=0;rec(lev-1,cost+e0);}bcur[lev]=0;};
  if(o.beam){let paths=[{c:0,b:new Uint8Array(k)}];
   for(let lev=k-1;lev>=0;lev--){const rl=Rm[lev],nx2=[];for(const pth of paths){let s0=y[lev];for(let j=lev+1;j<k;j++)if(pth.b[j])s0-=rl[j];const e0=s0*s0,e1=(s0-rl[lev])*(s0-rl[lev])+pri[lev];
      nx2.push({c:pth.c+e0,b:pth.b,v:0});nx2.push({c:pth.c+e1,b:pth.b,v:1});}
    nx2.sort((p,q)=>p.c-q.c);if(nx2.length>o.beam)nx2.length=o.beam;paths=nx2.map(p=>{const b=Uint8Array.from(p.b);b[lev]=p.v;return {c:p.c,b};});nodes+=paths.length;}
   bestCost=paths[0].c;best.set(paths[0].b);}
  else   rec(k-1,0);this.lastU=U;this.lastBest=best;this.lastCost=bestCost;this.nodes=(this.nodes||0)+nodes;if(o.dbg){let tc=0;const tb=new Uint8Array(k);for(let j=0;j<k;j++)tb[j]=isP(U[k-1-j])?1:0;for(let lev=k-1;lev>=0;lev--){let s0=y[lev];for(let j=lev;j<k;j++)if(tb[j])s0-=Rm[lev][j];tc+=s0*s0;}this.info={U,best:Array.from(best).reverse().join(''),truth:Array.from(tb).reverse().join(''),bestCost,truthCost:tc,nodes,diag:Array.from({length:k},(_,j)=>Rm[j][j].toFixed(1)).reverse().join(' ')};}return best[k-1];}
 energy2(h,h2){const W=this.o.swapW;let e=0;for(let x=h-W;x<=h2+W;x++){if(x>=this.c)break;const r=this.sample(x,0);e+=r*r;}return e;}
 energy(h){let e=0;for(let x=h-8;x<=h+8;x++){const r=this.sample(x,0);e+=r*r;}return e;}
 isPrime(n){while(this.c<=n)this.step();const v=this.dec.get(n);return !!v&&!powerRoot(n);}
}
function runCircle(S,C,o){const d=new Dec(S,o);let bad=0,tot=0;const lo=d.lo;
 for(let n=lo;n<=S+C;n++){if(!d.cand(n))continue;const got=d.isPrime(n),tr=isP(n);if(got!==tr)bad++;if(tr)tot++;}return [bad,tot];}
function cloneDec(d){const e=Object.create(Dec.prototype);Object.assign(e,d);e.dec=new Map(d.dec);e.D=new Map(d.D);e.hist=d.hist.slice();return e;}
module.exports={cloneDec,page,isP,zeros,runCircle,Dec,DEF,RAW,raw,PR};

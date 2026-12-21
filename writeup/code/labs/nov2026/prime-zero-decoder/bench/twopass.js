const B=require('./core.js');const K=60000;const G=B.zeros(K);const {Dec,isP}=B;
const powerRoot=c=>{for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;};
function chol(C,n){for(let i=0;i<n;i++){const ri=C[i];for(let q=0;q<=i;q++){let acc=ri[q];const rq=C[q];for(let t=0;t<q;t++)acc-=ri[t]*rq[t];ri[q]=q===i?Math.sqrt(Math.max(acc,1e-300)):acc/rq[q];}}}
function refineWindow(d,U,end,o){
 const om=d.o.om,k=U.length,vals=U.map(m=>d.dec.get(m));for(const m of U)d.undo(m);
 const x0=Math.max(3,U[0]-o.WL),x1=Math.min(U[k-1]+o.WR,end-o.edge),xs=[];for(let x=x0;x<=x1;x++)xs.push(x);const n=xs.length;
 const C=[];for(let i=0;i<n;i++){const r=new Float64Array(n);r[i]=d.o.sig2;C.push(r);}const col=new Float64Array(n);
 for(let m=end+1;m<=end+o.far;m++){if(!d.cand(m))continue;const L=Math.log(m),p=Math.min(0.95,d.mu/L),s2=p*(1-p)*L*L;for(let i=0;i<n;i++)col[i]=d.R(xs[i],m,om);for(let i=0;i<n;i++){const ci=s2*col[i];if(ci!==0){const r=C[i];for(let q=0;q<=i;q++)r[q]+=ci*col[q];}}}
 chol(C,n);const white=v=>{const y=new Float64Array(n);for(let i=0;i<n;i++){let acc=v[i];const ri=C[i];for(let t=0;t<i;t++)acc-=ri[t]*y[t];y[i]=acc/ri[i];}return y;};
 const t0=new Float64Array(n);for(let i=0;i<n;i++)t0[i]=d.sample(xs[i],0);
 const A=[];for(let j=0;j<k;j++){const m=U[k-1-j],L=Math.log(m),v=new Float64Array(n);for(let i=0;i<n;i++){const r=d.R(xs[i],m,om);v[i]=L*r;t0[i]+=d.fillv*r;}A.push(v);}
 const t=white(t0),Q=[],R=[];for(let j=0;j<k;j++)R.push(new Float64Array(k));
 for(let j=0;j<k;j++){const v=white(A[j]);for(let i=0;i<j;i++){let dd=0;const qi=Q[i];for(let z=0;z<n;z++)dd+=qi[z]*v[z];R[i][j]=dd;for(let z=0;z<n;z++)v[z]-=dd*qi[z];}let nn=0;for(let z=0;z<n;z++)nn+=v[z]*v[z];nn=Math.sqrt(nn)||1e-150;R[j][j]=nn;for(let z=0;z<n;z++)v[z]/=nn;Q.push(v);}
 const y=new Float64Array(k);for(let j=0;j<k;j++){let dd=0;const qj=Q[j];for(let z=0;z<n;z++)dd+=qj[z]*t[z];y[j]=dd;}
 const cur=new Uint8Array(k),best=new Uint8Array(k);let bestCost=Infinity,nodes=0;
 const rec=(lev,cost)=>{if(cost>=bestCost||nodes>300000)return;if(lev<0){bestCost=cost;best.set(cur);return;}nodes++;let s0=y[lev];const rl=R[lev];for(let j=lev+1;j<k;j++)if(cur[j])s0-=rl[j];
  const e0=s0*s0,e1=(s0-rl[lev])*(s0-rl[lev]);if(e0<=e1){cur[lev]=0;rec(lev-1,cost+e0);cur[lev]=1;rec(lev-1,cost+e1);}else{cur[lev]=1;rec(lev-1,cost+e1);cur[lev]=0;rec(lev-1,cost+e0);}cur[lev]=0;};
 rec(k-1,0);let changed=0;
 for(let j=0;j<k;j++){const m=U[k-1-j],v=best[j]?Math.log(m):0;if((v>0)!==(vals[k-1-j]>0))changed++;d.commit(m,v);}
 return changed;}
function run(S,C,om,o){const d=new Dec(S,{om:om*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80});const end=S+C+o.M;
 while(d.c<=end)d.step();
 const score=()=>{let bad=0;for(let n=d.lo;n<=S+C;n++){if(!d.cand(n)||powerRoot(n))continue;if((d.dec.get(n)>0)!==isP(n))bad++;}return bad;};
 if(process.env.ORACLE){for(let n=d.lo;n<=end;n++){if(!d.cand(n)||powerRoot(n)||!d.dec.has(n))continue;const v=isP(n)?Math.log(n):0;if((d.dec.get(n)>0)!==(v>0)){d.undo(n);d.commit(n,v);}}}
 const b1=score();const list=[];for(let n=d.lo;n<=end-o.edge;n++){if(d.cand(n)&&!powerRoot(n)&&d.dec.has(n))list.push(n);}
 let sweeps=0,ch=1;while(ch&&sweeps<o.sweeps){ch=0;for(let i=0;i+o.k<=list.length+o.k-1;i+=o.stride){const U=list.slice(i,Math.min(list.length,i+o.k));if(U.length<2)break;ch+=refineWindow(d,U,end,o);}sweeps++;}
 return [b1,score(),sweeps];}
let seed=Number(process.env.SEED||3);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.env.NC||24),circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(3000+rnd()*100000));
const o={M:260,edge:40,WL:96,WR:96,far:300,k:Number(process.env.KW||16),stride:Number(process.env.STRIDE||8),sweeps:4};
for(const om of process.argv[2].split(',').map(Number)){const t=Date.now();let a=0,b=0,ca=0,cb=0,sw=0;
 for(const S of circles){const r=run(S,300,om,o);a+=r[0];b+=r[1];if(r[0])ca++;if(r[1])cb++;sw+=r[2];}
 console.log(`height ${om}: one pass ${a} wrong (${ca} circles), after refinement ${b} wrong (${cb} circles), sweeps ${sw} [${((Date.now()-t)/1000).toFixed(0)}s]`);}

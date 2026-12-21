const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const powerRoot=c=>{for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;};
let seed=Number(process.env.SEED||3);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.env.NC||60),circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(3000+rnd()*100000));
const TRY=Number(process.env.TRY||24),BACK=Number(process.env.BACK||60),ROUNDS=Number(process.env.ROUNDS||3),FAC=Number(process.env.FAC||3);
function energy(d,lo,hi){let e=0;for(let x=lo;x<=hi;x++){const r=d.sample(x,0);e+=r*r;}return e;}
function snapshot(d,n){const out=[];for(const [m,v] of d.dec)if(m>=n)out.push([m,v]);return out;}
function rewind(d,n){for(const m of [...d.dec.keys()])if(m>=n)d.undo(m);d.c=n;while(!d.cand(d.c))d.c++;d.hist=d.hist.filter(m=>m<n);}
function redo(d,n,v,end){rewind(d,n);d.commit(n,v);d.hist.push(n);d.c=n+1;while(!d.cand(d.c))d.c++;while(d.c<=end)d.step();}
function restore(d,n,snap){rewind(d,n);for(const [m,v] of snap)d.commit(m,v);d.c=snap.length?Math.max(...snap.map(a=>a[0]))+1:n;while(!d.cand(d.c))d.c++;}
function run(S,C,om){const d=new Dec(S,{om:om*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80});const end=S+C+200,lo=d.lo,hi=end-100;
 while(d.c<=end)d.step();let E=energy(d,lo,hi),tries=0;
 for(let round=0;round<ROUNDS;round++){
  const e=[];for(let x=lo;x<=hi;x++){const r=d.sample(x,0);e.push(r*r);}const W=20,sm=[];for(let i=0;i<e.length;i++){let s=0,c=0;for(let j=Math.max(0,i-W);j<=Math.min(e.length-1,i+W);j++){s+=e[j];c++;}sm.push(s/c);}
  const med=[...sm].sort((a,b)=>a-b)[Math.floor(sm.length/2)];let xb=-1;for(let i=0;i<sm.length;i++)if(sm[i]>FAC*med&&sm[i]>0.2){xb=lo+i;break;}if(xb<0)break;
  const cands=[];for(let n=Math.max(lo,xb-BACK);n<=Math.min(hi,xb+20);n++)if(d.cand(n)&&!powerRoot(n)&&d.dec.has(n))cands.push(n);
  let best=null;for(const n of cands.slice(-TRY)){const snap=snapshot(d,n),v=d.dec.get(n);redo(d,n,v>0?0:Math.log(n),end);tries++;const E2=energy(d,lo,hi);if(E2<E*0.98&&(!best||E2<best[1]))best=[n,E2,snapshot(d,n)];restore(d,n,snap);}
  if(!best)break;restore(d,best[0],best[2]);E=best[1];}
 let bad=0;for(let n=lo;n<=S+C;n++){if(!d.cand(n)||powerRoot(n))continue;if((d.dec.get(n)>0)!==isP(n))bad++;}return [bad,tries];}
for(const om of process.argv[2].split(',').map(Number)){const t=Date.now();let bad=0,cb=0,tr=0;for(const S of circles){const r=run(S,300,om);bad+=r[0];if(r[0])cb++;tr+=r[1];}
 console.log(`height ${om}: backtracking ${bad} wrong (${cb} circles), ${tr} re-decodes [${((Date.now()-t)/1000).toFixed(0)}s]`);}

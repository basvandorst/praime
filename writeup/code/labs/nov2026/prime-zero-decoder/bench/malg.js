const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP,cloneDec}=B;
const powerRoot=c=>{for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;};
let seed=Number(process.env.SEED||3);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.env.NC||60),circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(3000+rnd()*100000));
const M=Number(process.env.M||4),DELTA=Number(process.env.DELTA||6);
function run(S,C,om){let paths=[{d:new Dec(S,{om:om*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80}),m:0}];const end=S+C+40;let br=0;
 while(paths[0].d.c<=end){const c=paths[0].d.c,next=[];
  for(const p of paths){const d=p.d;if(d.dec.has(c)||powerRoot(c)){d.step();next.push(p);continue;}
   const b1=d.mlDecide(c),c1=d.lastCost,b0=d.mlDecide(c,b1?0:1),c0=d.lastCost;
   const adv=(e,v)=>{e.commit(c,v?Math.log(c):0);e.hist.push(c);e.c=c+1;while(!e.cand(e.c))e.c++;};
   if(c0-c1<DELTA){const e=cloneDec(d);adv(e,b1?0:1);next.push({d:e,m:p.m+c0});br++;}
   adv(d,b1);next.push({d,m:p.m+c1});}
  next.sort((a,b)=>a.m-b.m);paths=next.slice(0,M);}
 const d=paths[0].d;let bad=0;for(let n=d.lo;n<=S+C;n++){if(!d.cand(n)||powerRoot(n))continue;if((d.dec.get(n)>0)!==isP(n))bad++;}return [bad,br];}
for(const om of process.argv[2].split(',').map(Number)){const t=Date.now();let bad=0,cb=0,br=0;for(const S of circles){const r=run(S,300,om);bad+=r[0];if(r[0])cb++;br+=r[1];}
 console.log(`height ${om}: M=${M} delta ${DELTA}: ${bad} wrong (${cb} circles), ${br} branches [${((Date.now()-t)/1000).toFixed(0)}s]`);}

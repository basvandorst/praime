const B=require('./core.js');const K=2000000;const G=B.zeros(K);const isP=B.isP,pg=B.page;
let seed=606;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const depth=Number(process.argv[2]||4),oms=process.argv[3].split(',').map(Number);
for(const [lo,hi] of [[2000,6000],[20000,60000],[200000,600000],[2000000,6000000]]){const starts=[];for(let i=0;i<24;i++)starts.push(Math.floor(lo+rnd()*(hi-lo)));let out=`n ${lo}-${hi}:`;const t=Date.now();
 for(const om of oms){globalThis.OMX=om;let bad=0,cb=0;for(const S of starts){if(om*Math.PI*(S+500)>G[K-1]){continue;}pg.decStates.clear();let b0=bad;for(let p=S;p<=S+300;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(pg.riemannDecode(p,S,K,depth,true)!==q)bad++;}if(bad>b0)cb++;}
  out+=`  ${om}: ${bad} (${cb})`;}
 console.log(out+`  [${((Date.now()-t)/1000).toFixed(0)}s]`);}

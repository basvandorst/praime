const B=require('./core.js');const K=2000000;const G=B.zeros(K);const isP=B.isP,pg=B.page;
let seed=Number(process.argv[4]||99);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const depth=Number(process.argv[2]),oms=process.argv[3].split(',').map(Number),lo=Number(process.argv[5]||200000),nC=Number(process.argv[6]||60);
const top=Math.floor(G[K-1]/(Math.max(...oms)*Math.PI))-600;const starts=[];for(let i=0;i<nC;i++)starts.push(Math.floor(lo+rnd()*(top-lo)));
for(const om of oms){globalThis.OMX=om;let bad=0,cb=0,tot=0,w=[];const t=Date.now();for(const S of starts){pg.decStates.clear();let b0=bad;for(let p=S;p<=S+400;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(pg.riemannDecode(p,S,K,depth,true)!==q)bad++;}if(bad>b0){cb++;w.push(S);}}
 console.log(`depth ${depth}, ${nC} random circles ${lo}-${top} at ${om}: ${bad} wrong of ${tot} in ${cb} circles ${w.slice(0,5)} [${((Date.now()-t)/1000).toFixed(0)}s]`);}

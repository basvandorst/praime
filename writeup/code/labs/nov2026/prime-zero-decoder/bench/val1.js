const B=require('./core.js');const K=60000;const G=B.zeros(K);
let seed=Number(process.argv[2]||1);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.argv[3]||150),top=Math.floor(G[K-1]/(0.095*Math.PI))-500;const circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(1000+rnd()*(top-1000)));
const o={taper:'tukey10',tree:1,U:8,NS:32};
for(const om of [0.095,0.09,0.085]){const t=Date.now();let bad=0,cb=0,tot=0,w=[];for(const S of circles){const r=B.runCircle(S,400,Object.assign({},o,{om:om*Math.PI}));bad+=r[0];tot+=r[1];if(r[0]){cb++;w.push(S);}}
 console.log(`${nC} random circles 1000-${top} at ${om}: ${bad} wrong decisions, ${cb} circles ${w.slice(0,8)} (${tot} primes) [${((Date.now()-t)/1000).toFixed(0)}s]`);}

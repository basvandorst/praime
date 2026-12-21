const B=require('./core.js');const K=60000;const G=B.zeros(K);
let seed=Number(process.argv[2]||1);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.argv[3]||100),oms=process.argv[4].split(',').map(Number),top=Math.min(300000,Math.floor(G[K-1]/(Math.max(...oms)*Math.PI))-600);const circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(1000+rnd()*(top-1000)));
const o={fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80};
for(const om of oms){const t=Date.now();let bad=0,cb=0,tot=0,w=[];for(const S of circles){const r=B.runCircle(S,350,Object.assign({},o,{om:om*Math.PI}));bad+=r[0];tot+=r[1];if(r[0]){cb++;w.push(S);}}
 console.log(`exact window decoder, ${nC} random circles 1000-${top} at ${om}: ${bad} wrong decisions in ${cb} circles ${w.slice(0,8)} (${tot} primes) [${((Date.now()-t)/1000).toFixed(0)}s]`);}

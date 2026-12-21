const B=require('./core.js');const K=60000;B.zeros(K);const isP=B.isP;
const o={fill:'mu',wiener:120,NS:96,sig2:0.01,tree:1,taper:'tukey7',P:1000};let seed=5;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const om of [0.065,0.05,0.045]){let pb=0,bb=0;const t=Date.now();
 for(let i=0;i<16;i++){const S=Math.floor(3000+rnd()*120000);bb+=B.runCircle(S,400,Object.assign({},o,{om:om*Math.PI}))[0];
  globalThis.OMX=om;B.page.decStates.clear();for(let p=S;p<=S+400;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;if(B.page.riemannDecode(p,S,K,4,true)!==q)pb++;}}
 console.log(`height ${om}: bench wrong decisions ${bb}, page wrong arrows ${pb} [${Date.now()-t} ms]`);}

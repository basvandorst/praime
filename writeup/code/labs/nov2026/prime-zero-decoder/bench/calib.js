const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
const starts=[49518,32727,48561,79981,26654,61000,90500];
const OM=Number(process.argv[2]);for(const [lab,o] of JSON.parse(process.argv[3])){
 let sum=0,n=0,wrong=0,dec=0,gap=0,nodes=0;const t0=Date.now();
 for(const S of starts){const d=new Dec(S,Object.assign({om:OM*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80,dbg:1},o));
  for(let c=d.lo;c<=S+200;c++){if(!d.cand(c)||d.dec.has(c))continue;const L=lamOf(c);if(L>0&&!isP(c)){d.commit(c,L);continue;}const bit=d.mlDecide(c);const i=d.info;sum+=i.truthCost/(OM*(i.U[i.U.length-1]+1-Math.max(3,c-96)));n++;dec++;if(!!bit!==isP(c))wrong++;nodes+=i.nodes;gap+=i.truthCost-i.bestCost;d.commit(c,L);}}
 console.log(`${lab.padEnd(34)} cost of the truth per in-band degree of freedom ${(sum/n).toFixed(2)} (1 = model fits); first-candidate decisions wrong with true past ${wrong}/${dec}; mean (truth cost - best cost) ${(gap/n).toFixed(0)}; nodes per decision ${(nodes/n).toFixed(0)} [${((Date.now()-t0)/1000).toFixed(0)}s]`);}

const B=require('./core.js');const K=60000;B.zeros(K);
let seed=Number(process.env.SEED||3);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const nC=Number(process.env.NC||60),circles=[];for(let i=0;i<nC;i++)circles.push(Math.floor(3000+rnd()*100000));
const base={fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80};
const cfgs=JSON.parse(process.argv[2]),oms=process.argv[3].split(',').map(Number);
for(const [name,o] of cfgs){let out=name.padEnd(34);const t=Date.now();
 for(const om of oms){let bad=0,cb=0;for(const S of circles){const r=B.runCircle(S,300,Object.assign({},base,o,{om:om*Math.PI}));bad+=r[0];if(r[0])cb++;}out+=`  ${om}: ${String(bad).padStart(4)} (${String(cb).padStart(2)})`;}
 console.log(out+`  [${((Date.now()-t)/1000).toFixed(0)}s]`);}

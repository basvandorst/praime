const B=require('./core.js');const K=60000;const G=B.zeros(K);
let seed=7;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const circles=[];for(let i=0;i<24;i++)circles.push(Math.floor(3000+rnd()*100000));
const o={fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80};
const sets=process.argv[2].split(','),oms=process.argv[3].split(',').map(Number);
for(const zs of sets){let out=`zeros ${zs.padEnd(8)}`;for(const om of oms){const t=Date.now();let bad=0,cb=0;
 for(const S of circles){const r=B.runCircle(S,300,Object.assign({},o,{om:om*Math.PI,zs}));bad+=r[0];if(r[0])cb++;}
 out+=`  ${om}: ${bad} wrong (${cb} circles)`;}
 console.log(out);}

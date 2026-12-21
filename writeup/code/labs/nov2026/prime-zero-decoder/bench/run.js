const B=require('./core.js');const K=60000;B.zeros(K);
let seed=20261111;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const circles=[26654,49518,49695,38625,27015,16325];while(circles.length<36)circles.push(Math.floor(3000+rnd()*108000));
const OMS=(process.env.OMS||'0.13,0.115,0.1,0.085').split(',').map(Number);
const ideas=require('./'+process.argv[2]);const t00=Date.now();
for(const [name,o] of ideas){const t0=Date.now();let out='';
 for(const om of OMS){let bad=0,cb=0;for(const S of circles){let r;try{r=B.runCircle(S,400,Object.assign({},o,{om:om*Math.PI*(o.omScale||1)}));}catch(e){r=[999,0];out+=' ERR '+String(e).slice(0,60);}bad+=r[0];if(r[0])cb++;}
  out+=`  ${om}: ${String(bad).padStart(4)} (${String(cb).padStart(2)})`;}
 console.log(name.padEnd(46)+out+`  [${((Date.now()-t0)/1000).toFixed(0)}s]`);if(Date.now()-t00>540000){console.log('time limit, stopping');break;}}

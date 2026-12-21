const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const powerRoot=c=>{for(let k=2;2**k<=c;k++){const r=Math.round(Math.pow(c,1/k));for(const q of [r-1,r,r+1]){if(q>1&&q**k===c)return q;}}return 0;};
let seed=3;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const circles=[];for(let i=0;i<60;i++)circles.push(Math.floor(3000+rnd()*100000));
for(const om of process.argv[2].split(',').map(Number)){let nT=0,nD=0;
 for(const S of circles){const d=new Dec(S,{om:om*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80});const end=S+300+200;while(d.c<=end)d.step();
  let bad=0,first=0;for(let n=d.lo;n<=S+300;n++){if(!d.cand(n)||powerRoot(n))continue;if((d.dec.get(n)>0)!==isP(n)){bad++;if(!first)first=n;}}if(!bad)continue;
  const lo=Math.max(d.lo,first-150),hi=end-100;const E=()=>{let e=0;for(let x=lo;x<=hi;x++){const r=d.sample(x,0);e+=r*r;}return e;};const Ed=E();
  for(let n=d.lo;n<=end;n++){if(!d.cand(n)||powerRoot(n)||!d.dec.has(n))continue;const v=isP(n)?Math.log(n):0;if((d.dec.get(n)>0)!==(v>0)){d.undo(n);d.commit(n,v);}}
  const Et=E();if(Et<Ed)nT++;else nD++;
  console.log(`height ${om} circle ${S}: ${bad} wrong from ${first}; residual energy decoded ${Ed.toFixed(2)}, truth ${Et.toFixed(2)} over ${hi-lo+1} samples`);}
 console.log(`height ${om}: truth lower in ${nT} circles, decoded lower in ${nD}`);}

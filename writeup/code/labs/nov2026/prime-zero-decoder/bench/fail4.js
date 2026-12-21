const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
let seed=4;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[];for(let i=0;i<70;i++)starts.push(Math.floor(5000+rnd()*110000));
const cand=m=>m%2&&m%3&&m%5&&m%7;
const kind=c=>{const prev=[];for(let m=c-1;prev.length<2;m--)if(cand(m))prev.push(c-m);const next=[];for(let m=c+1;next.length<3;m++)if(cand(m))next.push(m-c);
 const inQuad=(next[0]===2&&next[1]===6&&next[2]===8)||(prev[0]===2&&next[0]===4&&next[1]===6)||(prev[0]===4&&prev[1]===6&&next[0]===2)||(prev[0]===2&&prev[1]===6&&false);
 const g=next[0];if(g!==2)return 'next '+(g>=6?'6+':g);
 if((next[1]===6&&next[2]===8)||(prev[0]===4&&prev[1]===6))return 'twin inside 2-4-2';if(next[1]===6||prev[0]===4)return 'twin with a neighbour 4 away';return 'isolated twin';};
for(const [label,o] of [['sharp cut, 6 unknowns (old 139)',{}],['faded cut, 8 unknowns, 32 samples (new 139)',{taper:'tukey10',U:8,NS:32}]]){
 for(const om of [0.1,0.085,0.07]){const stat={};
  for(const S of starts){const d=new Dec(S,Object.assign({om:om*Math.PI,look:0},o));
   for(let c=d.lo;c<=S+300;c++){if(!d.cand(c))continue;const L=lamOf(c);if(L>0&&!isP(c)){d.commit(c,L);continue;}const q=d.q(c),k=kind(c);stat[k]=stat[k]||[0,0,0];stat[k][0]++;if((q>0.5)!==isP(c))stat[k][1]++;if(Math.abs(q-0.5)<0.2)stat[k][2]++;d.commit(c,L);}}
  console.log(`${label}, height ${om}: `+Object.keys(stat).sort().map(k=>`${k}: ${(100*stat[k][1]/stat[k][0]).toFixed(1)}% wrong, ${(100*stat[k][2]/stat[k][0]).toFixed(0)}% close (${stat[k][0]})`).join(' | '));}}

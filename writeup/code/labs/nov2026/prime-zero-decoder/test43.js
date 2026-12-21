const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannAuto,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;let seed=31337;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
const run=(S,C,Kc,f)=>{let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=f(p,S,Kc);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
const f139=(p,S,Kc)=>m.riemannDecode(p,S,Kc,4,true);
let r=run(1,3000,K,f139);console.log(`139 from 1 to 3000, all zeros: ${r[0]} wrong of ${r[1]} ${r[2]}`);
for(const S of [1,2,7,11,97,211,600,997]){r=run(S,500,cnt(0.25*Math.PI*(S+600)),f139);if(r[0])console.log(`139 start ${S}: ${r[0]} wrong of ${r[1]} ${r[2]}`);}
let B=0,T=0,BA=0,w='';for(let i=0;i<60;i++){const S=Math.floor(1+Math.pow(rnd(),2)*1460000),C=100+Math.floor(rnd()*600);const Kc=cnt((S<600?0.25:0.13)*Math.PI*(S+C+60)*1.02);r=run(S,C,Kc,f139);B+=r[0];T+=r[1];if(r[0]&&!w)w=`S=${S} ${r[2]}`;BA+=run(S,C,K,m.riemannAuto)[0];}
console.log(`60 random circles 1-1,580,000 with just enough zeros: 139 ${B} wrong of ${T} ${w}; automatic (all zeros) ${BA} wrong`);
r=run(1469000,400,K,f139);console.log(`top circle 1,469,000: ${r[0]} wrong of ${r[1]}; height needed ${(0.13*Math.PI*1469400).toFixed(0)} of ${G[K-1].toFixed(0)}`);

const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannAuto,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const KK=Number(process.argv[3]||2000000);let t=Date.now();const G=m.zetaZeros(KK),K=G.length;console.log(`${K} zeros, ${Date.now()-t} ms`);
let seed=Number(process.argv[4]||31337);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
const run=(S,C,Kc,f)=>{let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=f(p,S,Kc);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
const f139=(p,S,Kc)=>m.riemannDecode(p,S,Kc,4,true);
let r=run(1,4000,K,f139);console.log(`139 from 1 to 4000, all zeros: ${r[0]} wrong of ${r[1]} ${r[2]}`);
for(const S of [1,2,7,11,97,211,500,600,997]){r=run(S,500,cnt(0.3*Math.PI*(S+600)),f139);if(r[0])console.log(`139 start ${S}: ${r[0]} wrong of ${r[1]} ${r[2]}`);}
const top=Math.floor(G[K-1]/(0.065*Math.PI))-500;let B=0,T=0,BA=0,w=[];t=Date.now();const nC=Number(process.argv[5]||80);
for(let i=0;i<nC;i++){const S=Math.floor(1+Math.pow(rnd(),1.5)*top),C=150+Math.floor(rnd()*450);const Kc=cnt((S<600?0.3:0.065)*Math.PI*(S+C+60)*1.02);m.decStates.clear();r=run(S,C,Kc,f139);B+=r[0];T+=r[1];if(r[0])w.push(`S=${S} ${r[2]}`);BA+=run(S,C,K,m.riemannAuto)[0];}
console.log(`${nC} random circles 1-${top}, just enough zeros: 139 ${B} wrong of ${T} ${w.slice(0,5).join('; ')}; automatic (all zeros) ${BA} wrong [${Date.now()-t} ms]`);
t=Date.now();r=run(top,400,K,f139);console.log(`top circle ${top}: ${r[0]} wrong of ${r[1]} [${Date.now()-t} ms]`);

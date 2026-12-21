const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannClass,riemannMod24,riemannMod840,riemannAuto,clsStates,m24States,m840States,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
const P=Math.PI;
const F={'135':[m.riemannClass,m.clsStates,x=>Math.max(0.125*P*1500,0.045*P*x),100,23000],'136':[m.riemannMod24,m.m24States,x=>Math.max(0.033*P*4400,0.0075*P*x),100,85000],'137':[m.riemannMod840,m.m840States,x=>82,4000,79500],'138':[m.riemannAuto,null,x=>Math.max(0.033*P*4400,0.045*P*x),1,200000]};
const clear=()=>{m.clsStates.clear();m.m24States.clear();m.m840States.clear();m.decStates.clear();};
for(const name of process.argv[3].split(',')){const [f,stt,need,lo,hi]=F[name];let seed=Number(process.argv[4]||5)+Number(name);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
 const run=(S,C,Kc)=>{clear();let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=f(p,S,Kc);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
 let t=Date.now(),out=`${name}:`;if(name!=='137'){const r=run(1,4000,cnt(need(4500)*1.02));out+=` from 1 to 4000 ${r[0]} wrong of ${r[1]} ${r[2]};`;}
 let B=0,T=0,w=[];const nC=Number(process.argv[5]||60);for(let i=0;i<nC;i++){const C=150+Math.floor(rnd()*450),S=Math.floor(lo+rnd()*(hi-lo-C));const r=run(S,C,cnt(need(S+C+600)*1.02));B+=r[0];T+=r[1];if(r[0])w.push(`S=${S} ${r[2]}`);}
 console.log(out+` ${nC} random circles ${lo}-${hi}, just enough zeros: ${B} wrong of ${T} ${w.slice(0,4).join('; ')} [${((Date.now()-t)/1000).toFixed(0)}s]`);}

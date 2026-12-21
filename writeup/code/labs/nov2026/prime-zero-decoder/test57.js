const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
for(const [name,depth,om] of [['134',1,0.075],['139',4,0.045]]){
 const run=(S,C,Kc)=>{m.decStates.clear();let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,Kc,depth,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
 let t=Date.now(),r=run(1,4000,K);console.log(`${name} from 1 to 4000: ${r[0]} wrong of ${r[1]} ${r[2]} [${Date.now()-t} ms]`);
 for(const S of [1,2,7,11,97,211,500,600,997]){r=run(S,400,cnt(0.3*Math.PI*(S+500)));if(r[0])console.log(`${name} start ${S}: ${r[0]} wrong of ${r[1]} ${r[2]}`);}
 let seed=Number(process.argv[3]||4);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};const top=Math.min(199000,Math.floor(G[K-1]/(om*Math.PI))-700);let B=0,T=0,w=[];t=Date.now();
 for(let i=0;i<100;i++){const S=Math.floor(1+rnd()*top),C=150+Math.floor(rnd()*300);r=run(S,C,cnt((S<600?0.3:om)*Math.PI*(S+C+100)*1.02));B+=r[0];T+=r[1];if(r[0])w.push(`S=${S} ${r[2]}`);}
 console.log(`${name}: 100 random circles 1-${top}, just enough zeros: ${B} wrong of ${T} ${w.slice(0,4).join('; ')} [${Date.now()-t} ms]`);}

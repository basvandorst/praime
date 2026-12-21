const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
const depth=Number(process.argv[3]),om=Number(process.argv[4]);
for(const S of process.argv[5].split(',').map(Number)){const C=Number(process.env.C||300);for(const Kc of [cnt(om*Math.PI*(S+C+100)*1.02),K]){m.decStates.clear();let bad=0,tot=0,first='';
 for(let p=S;p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,Kc,depth,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}
 console.log(`S=${S} K=${Kc}: ${bad} wrong of ${tot} ${first}`);}}

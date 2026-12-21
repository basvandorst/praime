const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannAuto,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
let t=Date.now();const G=m.zetaZeros(2000000),K=G.length;console.log(`${K} zeros, ${Date.now()-t} ms`);
let seed=1234;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const [name,depth,om] of [['134',1,0.1],['139',4,0.065]]){const top=Math.floor(G[K-1]/(om*Math.PI))-500;let B=0,T=0,BA=0;t=Date.now();
 for(let i=0;i<25;i++){const S=Math.floor(200000+rnd()*(top-200000));m.decStates.clear();for(let p=S;p<=S+300;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,depth,true)!==q)B++;if(depth===4&&m.riemannAuto(p,S,K)!==q)BA++;}}
 let Bt=0,Tt=0;for(let p=top;p<=top+300;p++)if(isP(p)){Tt++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,top,K,depth,true)!==q)Bt++;}
 console.log(`${name}: 25 random circles 200,000-${top}: ${B} wrong of ${T}${depth===4?`, automatic ${BA} wrong`:''}; top circle ${Bt} wrong of ${Tt} [${Date.now()-t} ms]`);}

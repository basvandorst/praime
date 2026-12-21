const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);let seed=Number(process.argv[3]);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const top=Math.floor(G[K-1]/(0.065*Math.PI))-600;let B=0,T=0,w=[];const t=Date.now();
for(let i=0;i<200;i++){const S=Math.floor(600+rnd()*(top-600));m.decStates.clear();let b0=B;for(let p=S;p<=S+500;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,4,true)!==q)B++;}if(B>b0)w.push(S);}
console.log(`200 random circles 600-${top}: ${B} wrong of ${T} ${w.slice(0,6)} [${Date.now()-t} ms]`);

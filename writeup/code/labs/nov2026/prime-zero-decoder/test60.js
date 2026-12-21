const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannAuto,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
let t=Date.now();const G=m.zetaZeros(2000000),K=G.length;
const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
let seed=Number(process.argv[3]||777);const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const [name,depth,omLo,omHi,nC] of [['134',1,0.075,0.06,24],['139',4,0.045,0.045,40]]){const top=Math.floor(G[K-1]/(omHi*Math.PI))-600;let B=0,T=0,w=[];t=Date.now();
 const run=(S,C,Kc)=>{m.decStates.clear();let b0=B;for(let p=S;p<=S+C;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,Kc,depth,true)!==q)B++;}if(B>b0)w.push(S);};
 const t1=Date.now();run(100000,400,K);const one=Date.now()-t1;
 for(const S of [199700,199950,200000])run(S,500,K);const Bs=B,Ts=T;
 for(let i=0;i<nC;i++){const S=Math.floor(200000+rnd()*(top-200000)),C=250;run(S,C,cnt(omHi*Math.PI*(S+C+100)*1.02));}
 run(top,250,K);
 console.log(`${name}: a 400-number circle at 100,000 takes ${one} ms; across 200,000 ${Bs} wrong of ${Ts}; ${nC} random circles 200,000-${top} with just enough zeros + top circle: ${B-Bs} wrong of ${T-Ts} ${w.slice(0,5)} [${Date.now()-t} ms]`);}

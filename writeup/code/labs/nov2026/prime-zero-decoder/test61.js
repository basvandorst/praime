const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates,DEC_PRIMES};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=60000,G=m.zetaZeros(K);const cnt=T=>{let lo=0,hi=K;while(lo<hi){const md=(lo+hi)>>1;if(G[md]<=T)lo=md+1;else hi=md;}return Math.min(K,lo+1);};
const F=Number(process.env.F||1);
for(const depth of process.argv[3].split(',').map(Number)){let rho=1;for(const q of m.DEC_PRIMES.slice(0,depth))rho*=1-1/q;const om=0.23*rho;
 const run=(S,C,Kc)=>{m.decStates.clear();let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,Kc,depth,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}return [bad,tot,first];};
 let t=Date.now(),r=run(1,3000,K),out=`k=${depth} (primes to ${m.DEC_PRIMES[depth-1]}, ${(100*rho).toFixed(1)}% survive, height ${(om*F).toFixed(4)}·πn): from 1 to 3000 ${r[0]} wrong of ${r[1]} ${r[2]};`;
 let seed=depth*7+1;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};const top=Math.min(300000,Math.floor(G[K-1]/(om*Math.PI))-900);let B=0,T=0,w=[];
 for(let i=0;i<30;i++){const S=Math.floor(600+rnd()*top),C=350;r=run(S,C,F===1?cnt(om*Math.PI*(S+C+450)*1.02):cnt(om*F*Math.PI*(S+C/2)));B+=r[0];T+=r[1];if(r[0])w.push(`S=${S} ${r[2]}`);}
 console.log(out+` 30 random circles 600-${top}: ${B} wrong of ${T} ${w.slice(0,3).join('; ')} [${((Date.now()-t)/1000).toFixed(0)}s]`);}

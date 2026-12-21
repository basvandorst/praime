const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannClass,riemannMod24,riemannMod840,clsStates,m24States,m840States};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
m.zetaZeros(20000);const f={'135':m.riemannClass,'136':m.riemannMod24,'137':m.riemannMod840}[process.argv[3]];
for(const [S,C,K] of JSON.parse(process.argv[4])){m.clsStates.clear();m.m24States.clear();m.m840States.clear();const t=Date.now();let bad=0,first='',tot=0;for(let p=S;p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=f(p,S,K);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}console.log(`${process.argv[3]} S=${S} to ${S+C} K=${K}: ${bad} wrong of ${tot} ${first} [${((Date.now()-t)/1000).toFixed(0)}s]`);}

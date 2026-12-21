const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});
if(process.env.CLSJ)globalThis.CLS=JSON.parse(process.env.CLSJ);
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannMod24,m24States};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
m.zetaZeros(60000);
for(const [S,C,K] of JSON.parse(process.argv[3])){m.m24States.clear();let bad=0,first='',tot=0;for(let p=S;p<=S+C;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannMod24(p,S,K);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}console.log(`S=${S} C=${C} K=${K}: ${bad} wrong of ${tot} ${first}`);}

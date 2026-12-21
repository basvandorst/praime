const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const K=6000;m.zetaZeros(K);
for(const depth of [1,4])for(const S of [1,2,3,5,7,11,50,300,550,700]){m.decStates.clear();let bad=0,first='';for(let p=Math.max(2,S);p<=S+2500;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,K,depth,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}if(bad)console.log(`depth ${depth} S=${S}: ${bad} wrong, first ${first}`);}
console.log('small starts done');

const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js0=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
for(const [lab,from,to] of [['as is','x<600?0.25*Math.PI','x<600?0.25*Math.PI'],['0.3 below 600','x<600?0.25*Math.PI','x<600?0.3*Math.PI'],['0.35 below 600','x<600?0.25*Math.PI','x<600?0.35*Math.PI'],['0.5 below 100, 0.3 below 600','x<600?0.25*Math.PI','x<100?0.5*Math.PI:x<600?0.3*Math.PI']]){
 const js=js0.replace(from,to);const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
 const K=3000;m.zetaZeros(K);let out=lab+':';
 for(const depth of [1,4]){for(const S of [1,7,50,97]){let bad=0,tot=0,first='';for(let p=Math.max(2,S);p<=S+1500;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,K,depth,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}out+=`  d${depth} S=${S}: ${bad} ${first}`;}}
 console.log(out);}

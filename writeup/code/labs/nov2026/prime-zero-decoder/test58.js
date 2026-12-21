const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js0=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const from="st.linear?(x<600?0.3*Math.PI:x<200000?st.om:st.omHi):st.om";if(!js0.includes(from))throw 1;
for(const [lab,to] of [['0.15 below 3000',"st.linear?(x<600?0.3*Math.PI:x<3000&&st.qs.length===1?0.15*Math.PI:x<200000?st.om:st.omHi):st.om"],['0.12 below 3000',"st.linear?(x<600?0.3*Math.PI:x<3000&&st.qs.length===1?0.12*Math.PI:x<200000?st.om:st.omHi):st.om"],['0.1 below 2000',"st.linear?(x<600?0.3*Math.PI:x<2000&&st.qs.length===1?0.1*Math.PI:x<200000?st.om:st.omHi):st.om"]]){
 const js=js0.replace(from,to);const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
 const K=6000;m.zetaZeros(K);let out=lab+':';
 for(const S of [1,300,550,700,1500,2500]){m.decStates.clear();let bad=0,first='';for(let p=Math.max(2,S);p<=S+2500;p++)if(isP(p)){let q=p+1;while(!isP(q))q++;const y=m.riemannDecode(p,S,K,1,true);if(y!==q){bad++;if(!first)first=`${p}->${y}`;}}out+=`  S=${S}: ${bad} ${first}`;}
 console.log(out);}

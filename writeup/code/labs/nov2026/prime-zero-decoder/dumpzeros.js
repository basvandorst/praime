const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('function zeroCount');
const G=new Function(js.slice(a,b)+';return zetaZeros(10000);')();
fs.writeFileSync(process.argv[3],G.map(x=>x.toFixed(9)).join('\n')+'\n');console.log(G.length);

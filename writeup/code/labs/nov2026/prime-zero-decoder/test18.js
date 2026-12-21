const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannTwoPoint};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
m.zetaZeros(10000);
function run(f,S,N){let bad=[],tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(f(p,S)!==q)bad.push(p);}return `${bad.length}/${tot}${bad.length?' first '+bad[0]:''}`;}
for(const S of [30,60,100,150,200,300,500,1000]){console.log(`given the primes below ${String(S).padStart(4)}, next 1500 numbers: two-point ${run((p,S)=>m.riemannTwoPoint(p,S,10000),S,S+1500).padEnd(18)} left-sample ${run((p,S)=>m.riemannDecode(p,S,10000,1,true),S,S+1500)}`);}
for(const [S,N] of [[3000,6000],[9000,12400]])console.log(`circle ${S}-${N}: two-point ${run((p,S)=>m.riemannTwoPoint(p,S,10000),S,N)}   left-sample ${run((p,S)=>m.riemannDecode(p,S,10000,1,true),S,N)}`);
console.log(`circle 12400-15600: left-sample ${run((p,S)=>m.riemannDecode(p,S,10000,1,true),12400,15600)}`);

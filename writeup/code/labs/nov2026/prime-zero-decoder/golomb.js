function golombNext(p,primesBelow){
 if(p<2)return 2;
 const s=p+16,bits=Math.ceil(s*Math.log2(p+420))+64,one=1n<<BigInt(bits),S=BigInt(s);
 let X=0n;
 for(let m=1;;m++){const t=one/(BigInt(m)**S);if(t===0n)break;X+=t;}
 for(const q of primesBelow)X-=X/(BigInt(q)**S);
 const Y=X-one;if(Y<=0n)return null;
 const len=Y.toString(2).length,top=Number(Y>>BigInt(Math.max(0,len-60))),lnY=Math.log(top)+Math.max(0,len-60)*Math.LN2;
 return Math.round(Math.exp((bits*Math.LN2-lnY)/s));
}
if(require.main===module){
 const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
 let ps=[],bad=[],tot=0,t=Date.now(),worst=0;
 for(let p=2;p<=1300;p++){if(!isP(p))continue;ps.push(p);let q=p+1;while(!isP(q))q++;const t0=Date.now();const y=golombNext(p,ps);worst=Math.max(worst,Date.now()-t0);tot++;if(y!==q)bad.push(p+'->'+y+' (true '+q+')');}
 console.log(`Golomb with s = p + 16: ${tot} primes up to 1300, wrong: ${bad.length} ${bad.slice(0,6).join(', ')}  total ${Date.now()-t} ms, slowest single ${worst} ms`);
 // also from a non-prime start (uses primes <= start)
 let bad2=0,n2=0;for(let a=4;a<=400;a+=7){const pp=[];for(let q=2;q<=a;q++)if(isP(q))pp.push(q);let q=a+1;while(!isP(q))q++;n2++;if(golombNext(a,pp)!==q)bad2++;}
 console.log('from non-prime starts:',n2,'tried, wrong',bad2);
}
module.exports={golombNext};

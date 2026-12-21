const B=require('./core.js');const K=60000;B.zeros(K);
for(const om of [0.12,0.13]){const r=B.runCircle(26654,700,{om:om*Math.PI});console.log('bench S=26654 om',om,'wrong decisions',r[0],'primes',r[1]);}

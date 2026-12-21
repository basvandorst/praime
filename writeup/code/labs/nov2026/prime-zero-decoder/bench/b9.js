const X=o=>Object.assign({fill:'mu',wiener:120,NS:64,sig2:0.01,tree:1,taper:'tukey10'},o);
module.exports=[
['W27 64 samples, noise 0.01',X({})],
['W31 96 samples, noise 0.01',X({NS:96})],
['W32 96 samples, noise 0.003',X({NS:96,sig2:0.003})],
['W33 128 samples, noise 0.003, window 200',X({NS:128,sig2:0.003,wiener:200})],
['W34 96 samples, noise 0.01, P=1000',X({NS:96,P:1000})],
['W35 96 samples, faded 15%',X({NS:96,taper:'tukey15'})],
['W36 96 samples, tree 2 look 12',X({NS:96,tree:2,look:12})],
['W37 96 samples, look 6',X({NS:96,look:6})],
];

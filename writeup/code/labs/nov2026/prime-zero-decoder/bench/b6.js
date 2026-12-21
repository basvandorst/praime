const X=o=>Object.assign({fill:'mu'},o);
module.exports=[
['48 current best (faded, tree 1, 8/32)',{taper:'tukey10',tree:1,U:8,NS:32}],
['W1 full model, window 200, noise 0.01, sharp cut',X({wiener:200,NS:32})],
['W2 same, noise 0.1',X({wiener:200,NS:32,sig2:0.1})],
['W3 same, noise 1',X({wiener:200,NS:32,sig2:1})],
['W4 same, noise 0.001',X({wiener:200,NS:32,sig2:0.001})],
['W5 window 500, noise 0.1',X({wiener:500,NS:32,sig2:0.1})],
['W6 window 200, 64 samples, noise 0.1',X({wiener:200,NS:64,sig2:0.1})],
['W7 window 200, noise 0.1, tree 1',X({wiener:200,NS:32,sig2:0.1,tree:1})],
['W8 window 200, noise 0.1, faded cut, tree 1',X({wiener:200,NS:32,sig2:0.1,tree:1,taper:'tukey10'})],
['W9 window 200, noise 0.1, samples incl. x=c..c+3, tree 1',X({wiener:200,NS:32,sig2:0.1,tree:1,sampleAt:'both',right:4})],
['W10 window 200, noise 0.1, samples incl. x=c..c+15, tree 1',X({wiener:200,NS:32,sig2:0.1,tree:1,sampleAt:'both',right:16})],
];

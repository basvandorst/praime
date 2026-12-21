const X=o=>Object.assign({fill:'mu',wiener:120,NS:96,sig2:0.01,tree:1,taper:'tukey15',P:1000},o);
module.exports=[
['W38 96 samples, faded 15%, echo window 1000',X({})],
['W39 echo window 2000',X({P:2000})],
['W40 echo window 2000, unknown window 300',X({P:2000,wiener:300})],
['W41 echo window 2000, faded 25%',X({P:2000,taper:'tukey25'})],
['W42 echo window 2000, noise 0.003',X({P:2000,sig2:0.003})],
['W43 echo window 2000, tree 2 look 12',X({P:2000,tree:2,look:12})],
];

const X=o=>Object.assign({fill:'mu',wiener:120,NS:96,sig2:0.01,tree:1,taper:'tukey15',P:1000},o);
module.exports=[
['W38 faded 15%',X({})],
['W44 faded 1/6',X({taper:'tukey6'})],
['W45 faded 1/7',X({taper:'tukey7'})],
['W46 faded 1/6, 64 samples',X({taper:'tukey6',NS:64})],
['W47 faded 1/6, unknown window 60',X({taper:'tukey6',wiener:60})],
];

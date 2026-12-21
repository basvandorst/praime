const X=o=>Object.assign({fill:'mu',wiener:120,NS:48,sig2:0.03,tree:1,taper:'tukey10'},o);
module.exports=[
['W23 noise 0.03, 48 samples, window 120',X({})],
['W24 noise 0.01',X({sig2:0.01})],
['W25 noise 0.05',X({sig2:0.05})],
['W26 64 samples',X({NS:64})],
['W27 64 samples, noise 0.01',X({NS:64,sig2:0.01})],
['W28 faded 5%',X({taper:'tukey05'})],
['W29 look 14',X({look:14})],
['W30 first unknown spread x2',X({s0scale:2})],
];

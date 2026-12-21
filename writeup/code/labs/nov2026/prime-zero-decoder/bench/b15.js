const X=o=>Object.assign({fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80},o);
module.exports=[
['page decoder (fade 1/7, noise 0.01)',X({})],
['fade 1/7, noise 0.0001, far 1000, P 3000',X({sig2:1e-4,far:1000,P:3000})],
['fade 1/4, noise 0.001',X({taper:'tukey25',sig2:1e-3})],
['fade 1/2, noise 0.001',X({taper:'tukey50',sig2:1e-3})],
['hann, noise 0.001',X({taper:'hann',sig2:1e-3})],
['hann, noise 0.0001',X({taper:'hann',sig2:1e-4})],
['hann, noise 0.0001, look right 120 (30 cand.)',X({taper:'hann',sig2:1e-4,ml:120,kmax:30})],
['welch, noise 0.0001',X({taper:'welch',sig2:1e-4})],
];

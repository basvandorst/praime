const X=o=>Object.assign({fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80},o);
module.exports=[
['look right 80, left 96',X({})],
['look right 80, left 200',X({mlW:200})],
['look right 120 (up to 30 candidates), left 200',X({ml:120,kmax:30,mlW:200})],
['look right 160 (up to 40), left 300, far 600',X({ml:160,kmax:40,mlW:300,far:600})],
['look right 120, left 200, echo window 2000',X({ml:120,kmax:30,mlW:200,P:2000})],
];

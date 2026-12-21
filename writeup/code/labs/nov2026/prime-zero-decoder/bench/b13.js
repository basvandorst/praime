const X=o=>Object.assign({fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:40},o);
module.exports=[
['exact window decode, look right 20',X({ml:20})],
['exact window decode, look right 40',X({ml:40})],
['exact window decode, look right 80',X({ml:80})],
['look right 80 + density prior',X({ml:80,priorW:1})],
['look right 80 + density prior, noise 0.001',X({ml:80,priorW:1,sig2:0.001})],
];

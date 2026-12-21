const X=o=>Object.assign({fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80},o);
module.exports=[
['zeros exact',X({})],
['zeros rounded to 0.01',X({zs:'round2'})],
['zeros rounded to 0.03',X({zs:'r03',sig2:0.03})],
['zeros rounded to 0.1',X({zs:'round1',sig2:0.1})],
['zeros rounded to 0.1, noise 0.3',X({zs:'round1',sig2:0.3})],
['zeros rounded to 0.3, noise 1',X({zs:'r3',sig2:1})],
];

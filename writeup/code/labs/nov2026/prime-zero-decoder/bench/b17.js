const X=o=>Object.assign({fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80},o);
module.exports=[
['coprime to 210 (page)',X({})],
['also not divisible by 11',X({depth:5})],
['also not divisible by 11, 13',X({depth:6})],
['also not divisible by 11 .. 31',X({depth:11,ml:120})],
['not divisible by any prime up to 97',X({depth:25,ml:160})],
];

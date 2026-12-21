const X=o=>Object.assign({fill:'mu',wiener:120,NS:96,sig2:0.01,tree:1,taper:'tukey7',P:1000},o);
module.exports=[
['134 as on the page (odd numbers, sharp, 6/16)',{depth:1}],
['D1 odd numbers, full model',X({depth:1})],
['D1b odd numbers, full model, window 60',X({depth:1,wiener:60})],
['D1c odd numbers, full model, noise 0.03',X({depth:1,sig2:0.03})],
['D2 coprime to 6, full model',X({depth:2})],
['D3 coprime to 30, full model',X({depth:3})],
['D4 coprime to 210, full model (139)',X({depth:4})],
['D5 coprime to 2310, full model',X({depth:5})],
];

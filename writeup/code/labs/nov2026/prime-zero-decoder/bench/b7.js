const X=o=>Object.assign({fill:'mu',wiener:200,NS:32,sig2:0.1,tree:1,taper:'tukey10'},o);
module.exports=[
['W8 full model, faded cut, tree 1',X({})],
['W11 noise 0.03',X({sig2:0.03})],
['W12 noise 0.3',X({sig2:0.3})],
['W13 48 samples',X({NS:48})],
['W14 tree 2, look 12',X({tree:2,look:12})],
['W15 close call = within 3 model sd',X({sdWin:3})],
['W16 close call = within 5 model sd',X({sdWin:5})],
['W17 window 0.3',X({win:0.3})],
['W18 faded 25%',X({taper:'tukey25'})],
['W19 faded 5%',X({taper:'tukey05'})],
['W20 look 16',X({look:16})],
['W21 window 400',X({wiener:400})],
['W22 window 80',X({wiener:80})],
];

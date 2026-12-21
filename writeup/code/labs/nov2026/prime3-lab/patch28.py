"""Machine 24 on prime3.html: the gaps between Mersenne exponents as ticks (19 November 2026).
Fixed numbers in the description come from ~/scratch/expgaps/mexp_gaps.json."""
import json, os
J = json.load(open(os.path.expanduser('~/scratch/expgaps/mexp_gaps.json')))
s = open('prime3.html', encoding='utf-8').read()


def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (a[:70], s.count(a))
    s = s.replace(a, b)


W = J['wheels']
mods = {r['m']: r for r in J['mods']['rows']}
odd = [w for w in W['rows'] if w['p'] < 0.05]
assert [w['m'] for w in odd] == [15, 21, 30, 42]
rep('<option value="inh">23. Wheels that light each other (all 669 primes below 5,000 in three rounds, each with a proof)</option>',
    '<option value="inh">23. Wheels that light each other (all 669 primes below 5,000 in three rounds, each with a proof)</option>\n      <option value="mgap">24. Gaps between Mersenne exponents as ticks (is there a remainder rule?)</option>')
rep('sq:"sq",sf:"sf",cnt:"cnt",inh:"inh"}', 'sq:"sq",sf:"sf",cnt:"cnt",inh:"inh",mgap:"mgap"}')
rep('"sq","sf","cnt","inh"]', '"sq","sf","cnt","inh","mgap"]')
rep('case"flip":return((DIC[T]%k)+k)%k;', 'case"mgap":return T>=1&&T<MGG.length+1?MGG[T-1]%k:k>1?1:0;case"flip":return((DIC[T]%k)+k)%k;')
rep('const MXS=new Set(MX);', '''const MXS=new Set(MX);
const MGE=[2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423,9689,9941,11213,19937,21701,23209,44497,86243,110503,132049,216091,756839,859433,1257787,1398269,2976221,3021377,6972593,13466917,20996011,24036583,25964951,30402457,32582657,37156667,42643801,43112609,57885161,74207281,77232917,82589933,136279841],MGG=MGE.slice(1).map((p,i)=>p-MGE[i]);
function mgPhi(m){let r=m,t=m;for(let q=2;q*q<=t;q++)if(t%q===0){while(t%q===0)t/=q;r-=r/q;}if(t>1)r-=r/t;return r;}
function mgLine(T){const f=x=>x.toLocaleString("en-US"),n=Math.min(T,MGG.length),a=MGE[n-1],b=MGE[n],g=MGG[n-1],dv=[];for(let m=2;m<=Math.min(S.N,60);m++)if(g%m===0)dv.push(m);
 let k=0;const c={3:0,4:0,5:0,7:0};for(let i=8;i<Math.min(n,50);i++){k++;for(const m of [3,4,5,7])if(MGG[i]%m===0)c[m]++;}
 return` The gap from the exponent ${f(a)} to ${f(b)} is ${f(g)}${n===51?" (the last one: GIMPS has not yet checked every exponent below "+f(b)+" twice, so this gap is not certain)":""}. The wheels at home are its divisors: ${dv.length?dv.join(", ")+(S.N>60?" and more above 60":""):"none from 2 on"}.`+(k?` Gaps between exponents from 61 on so far: ${k}. Multiples of 3: ${c[3]} (random primes: ${(k/2).toFixed(1)}), of 4: ${c[4]} (${(k/2).toFixed(1)}), of 5: ${c[5]} (${(k/4).toFixed(1)}), of 7: ${c[7]} (${(k/6).toFixed(1)}).`:"");}''')
rep(' else{let v="";if(r==="double")', ' else if(r==="mgap"){let v=T<1?" Tick n jumps to the gap between the n-th and the next Mersenne exponent. Wheel m is home when m divides that gap.":T>MGG.length?` All ${MGG.length} gaps between the 52 known exponents have been shown.`:mgLine(T);s=`Tick <b>${f(T)}</b>.${v} At home: ${hl}.`;}\n else{let v="";if(r==="double")')
desc = ('Is there a rule in the gaps between Mersenne exponents? The 52 known exponents are 2, 3, 5, 7, 13, 17, 19, 31, 61, … , 136,279,841. Here a tick is not one step of time but one gap: tick n jumps to the gap between the n-th and the next exponent (1, 2, 2, 6, 4, 2, 12, 30, 28, …). Wheel m is home when m divides the gap, that is when the two exponents leave the same remainder after division by m. If the exponents were random primes, wheel m would be home at about one gap in φ(m), the number of remainders a prime can have (one in 2 for wheel 3 and 4, one in 4 for wheel 5, one in 6 for wheel 7). '
        'We counted it for the %d gaps between the exponents from 61 on, which GIMPS has checked twice, against random primes of the same sizes (%s runs, also with primes that survive trial division of 2^p − 1 by 2kp + 1 up to k = %d). '
        'Wheel 3: %d (expected %.1f), wheel 4: %d (%.1f), wheel 5: %d (%.1f), wheel 7: %d (%.1f). Of the wheels 2 to 60, %d are off at the 5%% level: 15 and 30 (home %s where %.1f are expected) and 21 and 42 (%d times where %.1f). A random sequence of exponents gives %.1f such wheels on average, and %d or more in %d%% of runs: not unusual. '
        'The sizes of the gaps do not show a rule either: the ratio of two consecutive exponents is 2 to the power of a random number with mean %.2f (the model of Lenstra, Pomerance and Wagstaff says %.2f), spread as that model says, and a large jump is not followed by a small one more often than chance. '
        'Said plainly: the gaps look like those of random primes chosen at the right rate. If the model holds and no exponent below 142,351,031 is missing, the next exponent is about %s million (median) and below %s million with 90%% chance. The figures and the method are in the results below.') % (
    J['mods']['pairs'], format(J['mods']['sims'], ','), J['mods']['K'], mods[3]['real'], mods[3]['B'], mods[4]['real'], mods[4]['B'], mods[5]['real'], mods[5]['B'], mods[7]['real'], mods[7]['B'],
    len(odd), 'once' if odd[0]['real'] == 1 else '%d times' % odd[0]['real'], odd[0]['B'], odd[1]['real'], odd[1]['B'], W['null_mean'], len(odd), round(100 * W['p_global']),
    J['sizes_from_5']['mean'], J['sizes_from_5']['model'], format(round(J['next']['median'] / 1e6), ','), format(round(J['next']['q90'] / 1e6), ','))
rep(' sq:"The same wheel as machine 19, but it does not wait.', ' mgap:"' + desc + '",\n sq:"The same wheel as machine 19, but it does not wait.')
open('prime3.html', 'w', encoding='utf-8').write(s)
print(desc)

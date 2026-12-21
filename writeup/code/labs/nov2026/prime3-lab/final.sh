#!/bin/bash
# usage: final.sh "site commit message" "repo commit message"
set -e
SP=/tmp/claude-1000/-home-bas-praime/52b2b02f-2d97-4f9b-8ee9-39a606d0659e/scratchpad
cp ~/scratch/expgaps/mexp_gaps.json ~/scratch/prime3-lab/tour/mexp_gaps.json
cd ~/scratch/expgaps
/home/bas/praime/.venv/bin/python3 mexp_gaps_check.py > mexp_gaps_check.txt
grep -q 'recomputed: 0 differ' mexp_gaps_check.txt
python3 section21.py > /dev/null
cd ~/scratch/prime3-lab
node early_node.js prime3.html $SP/early_js.json
node inherit_node.js prime3.html $SP/inherit_js.json tour/inherit_box_numbers.txt
cd tour
/home/bas/praime/.venv/bin/python3 early_js_check.py $SP/early_js.json > early_js_check.txt
/home/bas/praime/.venv/bin/python3 inherit_js_check.py $SP/inherit_js.json > inherit_js_check.txt
/home/bas/praime/.venv/bin/python3 inherit_box_check.py check $SP/inherit_js.json 2>/dev/null | grep '^box\|^the primes\|^helpers' > inherit_box_check.txt
grep -q ', 0 differ' early_js_check.txt
grep -q ', 0 differ' inherit_js_check.txt
grep -q 'failed: 0;' inherit_box_check.txt
cd ..
python3 page_check_new.py > /dev/null
cd ~/scratch/prime3-lab/tour
nice /home/bas/praime/.venv/bin/python3 count_check.py > count_check.txt
if grep -q 'equal: False' count_check.txt; then echo count_check failed; exit 1; fi
python3 summary.py > /dev/null
python3 section20.py > /dev/null
python3 section20b.py > /dev/null
/home/bas/praime/.venv/bin/python3 chain_summary.py > /dev/null
python3 section20c.py > /dev/null
/home/bas/praime/.venv/bin/python3 receipt_summary.py > /dev/null
python3 section20d.py > /dev/null
/home/bas/praime/.venv/bin/python3 norm2_summary.py > /dev/null
python3 section20e.py > /dev/null
/home/bas/praime/.venv/bin/python3 early_summary.py > /dev/null
/home/bas/praime/.venv/bin/python3 inherit_summary.py > /dev/null
python3 section20f.py > /dev/null
python3 findings20.py > /dev/null
grep -q 'Primes before their tick' section20.md
grep -q 'A lemma turns the scan' findings20.txt
cd ~/scratch/prime3-lab
python3 notes_fill.py > /dev/null
python3 notes_check.py > /dev/null
python3 gen_panel3.py > /dev/null
[ "$(grep -c '<!--\|/\*' prime3.html)" = "0" ]
timeout 200 node t3.js $PWD/prime3.html '[{"q":"v=pascal&t=241&n=250","tag":"fin1","wait":900},{"q":"v=duo&t=241&n=250","tag":"fin2","wait":900},{"q":"v=tri&t=241&n=250","tag":"fin4","wait":900},{"q":"v=wil&t=241&n=250","tag":"fin5","wait":900},{"q":"v=luc&t=241&n=250","tag":"fin6","wait":900},{"q":"v=np&t=241&n=250","tag":"fin7","wait":900},{"q":"v=ec&t=241&n=250","tag":"fin8","wait":1200},{"q":"v=ch&t=241&n=250","tag":"fin9","wait":1200},{"q":"v=rc&t=241&n=250","tag":"fin10","wait":1500},{"q":"v=n2&t=241&n=250","tag":"fin11","wait":1200},{"q":"v=sq&t=7&n=250","tag":"fin12","wait":1200},{"q":"v=sf&t=6&n=250","tag":"fin13","wait":1200},{"q":"v=cnt&t=241&n=250","tag":"fin14","wait":1200},{"q":"v=inh&t=3&n=250","tag":"fin15","wait":1200},{"q":"v=mgap&t=50&n=60","tag":"fin16","wait":800},{"q":"v=ratchet&t=12&n=30","tag":"fin3","wait":600}]' 2>&1 | grep -o "^[a-z0-9]* \|sw [0-9/]* errors [0-9]*.*" | paste - -
if ! cmp -s prime3.html $LIVE_SITE/public/prime3.html; then cp prime3.html $LIVE_SITE/public/prime3.html; (cd /projects/livesite && git add apps/website/public/prime3.html && git commit -q -m "$1" && git push -q; git log --oneline -1 | cut -c1-70); fi
if ! cmp -s ~/scratch/prime2-lab/prime2.html $LIVE_SITE/public/prime2.html; then cp ~/scratch/prime2-lab/prime2.html $LIVE_SITE/public/prime2.html; (cd /projects/livesite && git add apps/website/public/prime2.html && git commit -q -m "prime2: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime4-lab/prime4.html)" = "0" ]
if ! cmp -s ~/scratch/prime4-lab/prime4.html $LIVE_SITE/public/prime4.html; then cp ~/scratch/prime4-lab/prime4.html $LIVE_SITE/public/prime4.html; (cd /projects/livesite && git add apps/website/public/prime4.html && git commit -q -m "prime4: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime5-lab/prime5.html)" = "0" ]
if ! cmp -s ~/scratch/prime5-lab/prime5.html $LIVE_SITE/public/prime5.html; then cp ~/scratch/prime5-lab/prime5.html $LIVE_SITE/public/prime5.html; (cd /projects/livesite && git add apps/website/public/prime5.html && git commit -q -m "prime5: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime6-lab/prime6.html)" = "0" ]
if ! cmp -s ~/scratch/prime6-lab/prime6.html $LIVE_SITE/public/prime6.html; then cp ~/scratch/prime6-lab/prime6.html $LIVE_SITE/public/prime6.html; (cd /projects/livesite && git add apps/website/public/prime6.html && git commit -q -m "prime6: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime7-lab/prime7.html)" = "0" ]
if ! cmp -s ~/scratch/prime7-lab/prime7.html $LIVE_SITE/public/prime7.html; then cp ~/scratch/prime7-lab/prime7.html $LIVE_SITE/public/prime7.html; (cd /projects/livesite && git add apps/website/public/prime7.html && git commit -q -m "prime7: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime8-lab/prime8.html)" = "0" ]
if ! cmp -s ~/scratch/prime8-lab/prime8.html $LIVE_SITE/public/prime8.html; then cp ~/scratch/prime8-lab/prime8.html $LIVE_SITE/public/prime8.html; (cd /projects/livesite && git add apps/website/public/prime8.html && git commit -q -m "prime8: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime9-lab/prime9.html)" = "0" ]
if ! cmp -s ~/scratch/prime9-lab/prime9.html $LIVE_SITE/public/prime9.html; then cp ~/scratch/prime9-lab/prime9.html $LIVE_SITE/public/prime9.html; (cd /projects/livesite && git add apps/website/public/prime9.html && git commit -q -m "prime9: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime10-lab/prime10.html)" = "0" ]
if ! cmp -s ~/scratch/prime10-lab/prime10.html $LIVE_SITE/public/prime10.html; then cp ~/scratch/prime10-lab/prime10.html $LIVE_SITE/public/prime10.html; (cd /projects/livesite && git add apps/website/public/prime10.html && git commit -q -m "prime10: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime11-lab/prime11.html)" = "0" ]
if ! cmp -s ~/scratch/prime11-lab/prime11.html $LIVE_SITE/public/prime11.html; then cp ~/scratch/prime11-lab/prime11.html $LIVE_SITE/public/prime11.html; (cd /projects/livesite && git add apps/website/public/prime11.html && git commit -q -m "prime11: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime12-lab/prime12.html)" = "0" ]
if ! cmp -s ~/scratch/prime12-lab/prime12.html $LIVE_SITE/public/prime12.html; then cp ~/scratch/prime12-lab/prime12.html $LIVE_SITE/public/prime12.html; (cd /projects/livesite && git add apps/website/public/prime12.html && git commit -q -m "prime12: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime13-lab/prime13.html)" = "0" ]
if ! cmp -s ~/scratch/prime13-lab/prime13.html $LIVE_SITE/public/prime13.html; then cp ~/scratch/prime13-lab/prime13.html $LIVE_SITE/public/prime13.html; (cd /projects/livesite && git add apps/website/public/prime13.html && git commit -q -m "prime13: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime14-lab/prime14.html)" = "0" ]
if ! cmp -s ~/scratch/prime14-lab/prime14.html $LIVE_SITE/public/prime14.html; then cp ~/scratch/prime14-lab/prime14.html $LIVE_SITE/public/prime14.html; (cd /projects/livesite && git add apps/website/public/prime14.html && git commit -q -m "prime14: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime15-lab/prime15.html)" = "0" ]
if ! cmp -s ~/scratch/prime15-lab/prime15.html $LIVE_SITE/public/prime15.html; then cp ~/scratch/prime15-lab/prime15.html $LIVE_SITE/public/prime15.html; (cd /projects/livesite && git add apps/website/public/prime15.html && git commit -q -m "prime15: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime16-lab/prime16.html)" = "0" ]
if ! cmp -s ~/scratch/prime16-lab/prime16.html $LIVE_SITE/public/prime16.html; then cp ~/scratch/prime16-lab/prime16.html $LIVE_SITE/public/prime16.html; (cd /projects/livesite && git add apps/website/public/prime16.html && git commit -q -m "prime16: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime17-lab/prime17.html)" = "0" ]
if ! cmp -s ~/scratch/prime17-lab/prime17.html $LIVE_SITE/public/prime17.html; then cp ~/scratch/prime17-lab/prime17.html $LIVE_SITE/public/prime17.html; (cd /projects/livesite && git add apps/website/public/prime17.html && git commit -q -m "prime17: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime18-lab/prime18.html)" = "0" ]
if ! cmp -s ~/scratch/prime18-lab/prime18.html $LIVE_SITE/public/prime18.html; then cp ~/scratch/prime18-lab/prime18.html $LIVE_SITE/public/prime18.html; (cd /projects/livesite && git add apps/website/public/prime18.html && git commit -q -m "prime18: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime19-lab/prime19.html)" = "0" ]
if ! cmp -s ~/scratch/prime19-lab/prime19.html $LIVE_SITE/public/prime19.html; then cp ~/scratch/prime19-lab/prime19.html $LIVE_SITE/public/prime19.html; (cd /projects/livesite && git add apps/website/public/prime19.html && git commit -q -m "prime19: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime20-lab/prime20.html)" = "0" ]
if ! cmp -s ~/scratch/prime20-lab/prime20.html $LIVE_SITE/public/prime20.html; then cp ~/scratch/prime20-lab/prime20.html $LIVE_SITE/public/prime20.html; (cd /projects/livesite && git add apps/website/public/prime20.html && git commit -q -m "prime20: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime21-lab/prime21.html)" = "0" ]
if ! cmp -s ~/scratch/prime21-lab/prime21.html $LIVE_SITE/public/prime21.html; then cp ~/scratch/prime21-lab/prime21.html $LIVE_SITE/public/prime21.html; (cd /projects/livesite && git add apps/website/public/prime21.html && git commit -q -m "prime21: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime22-lab/prime22.html)" = "0" ]
if ! cmp -s ~/scratch/prime22-lab/prime22.html $LIVE_SITE/public/prime22.html; then cp ~/scratch/prime22-lab/prime22.html $LIVE_SITE/public/prime22.html; (cd /projects/livesite && git add apps/website/public/prime22.html && git commit -q -m "prime22: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime23-lab/prime23.html)" = "0" ]
if ! cmp -s ~/scratch/prime23-lab/prime23.html $LIVE_SITE/public/prime23.html; then cp ~/scratch/prime23-lab/prime23.html $LIVE_SITE/public/prime23.html; (cd /projects/livesite && git add apps/website/public/prime23.html && git commit -q -m "prime23: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime24-lab/prime24.html)" = "0" ]
if ! cmp -s ~/scratch/prime24-lab/prime24.html $LIVE_SITE/public/prime24.html; then cp ~/scratch/prime24-lab/prime24.html $LIVE_SITE/public/prime24.html; (cd /projects/livesite && git add apps/website/public/prime24.html && git commit -q -m "prime24: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime25-lab/prime25.html)" = "0" ]
if ! cmp -s ~/scratch/prime25-lab/prime25.html $LIVE_SITE/public/prime25.html; then cp ~/scratch/prime25-lab/prime25.html $LIVE_SITE/public/prime25.html; (cd /projects/livesite && git add apps/website/public/prime25.html && git commit -q -m "prime25: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
if ! cmp -s ~/scratch/primes-index/primes.html $LIVE_SITE/public/primes.html; then cp ~/scratch/primes-index/primes.html $LIVE_SITE/public/primes.html; (cd /projects/livesite && git add apps/website/public/primes.html && git commit -q -m "primes.html: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime26-lab/prime26.html)" = "0" ]
if ! cmp -s ~/scratch/prime26-lab/prime26.html $LIVE_SITE/public/prime26.html; then cp ~/scratch/prime26-lab/prime26.html $LIVE_SITE/public/prime26.html; (cd /projects/livesite && git add apps/website/public/prime26.html && git commit -q -m "prime26: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime27-lab/prime27.html)" = "0" ]
if ! cmp -s ~/scratch/prime27-lab/prime27.html $LIVE_SITE/public/prime27.html; then cp ~/scratch/prime27-lab/prime27.html $LIVE_SITE/public/prime27.html; (cd /projects/livesite && git add apps/website/public/prime27.html && git commit -q -m "prime27: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime28-lab/prime28.html)" = "0" ]
if ! cmp -s ~/scratch/prime28-lab/prime28.html $LIVE_SITE/public/prime28.html; then cp ~/scratch/prime28-lab/prime28.html $LIVE_SITE/public/prime28.html; (cd /projects/livesite && git add apps/website/public/prime28.html && git commit -q -m "prime28: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime29-lab/prime29.html)" = "0" ]
if ! cmp -s ~/scratch/prime29-lab/prime29.html $LIVE_SITE/public/prime29.html; then cp ~/scratch/prime29-lab/prime29.html $LIVE_SITE/public/prime29.html; (cd /projects/livesite && git add apps/website/public/prime29.html && git commit -q -m "prime29: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime30-lab/prime30.html)" = "0" ]
if ! cmp -s ~/scratch/prime30-lab/prime30.html $LIVE_SITE/public/prime30.html; then cp ~/scratch/prime30-lab/prime30.html $LIVE_SITE/public/prime30.html; (cd /projects/livesite && git add apps/website/public/prime30.html && git commit -q -m "prime30: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime31-lab/prime31.html)" = "0" ]
if ! cmp -s ~/scratch/prime31-lab/prime31.html $LIVE_SITE/public/prime31.html; then cp ~/scratch/prime31-lab/prime31.html $LIVE_SITE/public/prime31.html; (cd /projects/livesite && git add apps/website/public/prime31.html && git commit -q -m "prime31: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime32-lab/prime32.html)" = "0" ]
if ! cmp -s ~/scratch/prime32-lab/prime32.html $LIVE_SITE/public/prime32.html; then cp ~/scratch/prime32-lab/prime32.html $LIVE_SITE/public/prime32.html; (cd /projects/livesite && git add apps/website/public/prime32.html && git commit -q -m "prime32: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime33-lab/prime33.html)" = "0" ]
if ! cmp -s ~/scratch/prime33-lab/prime33.html $LIVE_SITE/public/prime33.html; then cp ~/scratch/prime33-lab/prime33.html $LIVE_SITE/public/prime33.html; (cd /projects/livesite && git add apps/website/public/prime33.html && git commit -q -m "prime33: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime34-lab/prime34.html)" = "0" ]
if ! cmp -s ~/scratch/prime34-lab/prime34.html $LIVE_SITE/public/prime34.html; then cp ~/scratch/prime34-lab/prime34.html $LIVE_SITE/public/prime34.html; (cd /projects/livesite && git add apps/website/public/prime34.html && git commit -q -m "prime34: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime35-lab/prime35.html)" = "0" ]
if ! cmp -s ~/scratch/prime35-lab/prime35.html $LIVE_SITE/public/prime35.html; then cp ~/scratch/prime35-lab/prime35.html $LIVE_SITE/public/prime35.html; (cd /projects/livesite && git add apps/website/public/prime35.html && git commit -q -m "prime35: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime36-lab/prime36.html)" = "0" ]
if ! cmp -s ~/scratch/prime36-lab/prime36.html $LIVE_SITE/public/prime36.html; then cp ~/scratch/prime36-lab/prime36.html $LIVE_SITE/public/prime36.html; (cd /projects/livesite && git add apps/website/public/prime36.html && git commit -q -m "prime36: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
[ "$(grep -c '<!--\|/\*' ~/scratch/prime37-lab/prime37.html)" = "0" ]
if ! cmp -s ~/scratch/prime37-lab/prime37.html $LIVE_SITE/public/prime37.html; then cp ~/scratch/prime37-lab/prime37.html $LIVE_SITE/public/prime37.html; (cd /projects/livesite && git add apps/website/public/prime37.html && git commit -q -m "prime37: $1" && git push -q; git log --oneline -1 | cut -c1-70); fi
python3 to_repo.py
cd ~/praime && .venv/bin/python3 writeup/code/stamp.py > /dev/null
python3 - <<'P'
import subprocess,os
SP='/tmp/claude-1000/-home-bas-praime/52b2b02f-2d97-4f9b-8ee9-39a606d0659e/scratchpad'
blk=open(os.path.expanduser('~/scratch/prime3-lab/tour/findings20.txt')).read()
key='\nFrom the contest of wheels that decide alone'
w=open('FINDINGS.txt').read(); assert w.count(key)==1
open('FINDINGS.txt','w').write(w[:w.index(key)]+blk)
h=subprocess.run(['git','show','HEAD:FINDINGS.txt'],capture_output=True,text=True).stdout; assert h.count(key)==1
open(SP+'/F_new.txt','w').write(h[:h.index(key)]+blk)
H=subprocess.run(['git','hash-object','-w',SP+'/F_new.txt'],capture_output=True,text=True).stdout.strip()
subprocess.run(['git','update-index','--cacheinfo','100644,%s,FINDINGS.txt'%H],check=True)
P
git add writeup/code/mersenne/prime37.html writeup/code/mersenne/strategies/ten/gaps/*.py writeup/code/mersenne/strategies/ten/gaps/*.txt writeup/code/mersenne/strategies/ten/gaps/*.js writeup/code/mersenne/prime36.html writeup/code/mersenne/strategies/ten/squares/*.py writeup/code/mersenne/strategies/ten/squares/*.txt writeup/code/mersenne/strategies/ten/squares/*.js writeup/code/mersenne/prime35.html writeup/code/mersenne/strategies/ten/pairclocks/*.py writeup/code/mersenne/strategies/ten/pairclocks/*.txt writeup/code/mersenne/strategies/ten/pairclocks/*.js writeup/code/mersenne/prime34.html writeup/code/mersenne/strategies/ten/champion writeup/code/mersenne/prime33.html writeup/code/mersenne/strategies/ten/needle writeup/code/mersenne/prime32.html writeup/code/mersenne/strategies/ten/tiles writeup/code/mersenne/prime31.html writeup/code/mersenne/strategies/ten/euler writeup/code/mersenne/prime30.html writeup/code/mersenne/strategies/ten/mobius writeup/code/mersenne/prime29.html writeup/code/mersenne/strategies/ten/rabbits writeup/code/mersenne/prime28.html writeup/code/mersenne/strategies/ten/brun writeup/code/mersenne/prime27.html writeup/code/mersenne/strategies/ten/lighthouse writeup/code/mersenne/prime26.html writeup/code/mersenne/strategies/ten/clusters writeup/code/mersenne/primes.html writeup/code/mersenne/prime25.html writeup/code/mersenne/strategies/ten/orchard writeup/code/mersenne/prime24.html writeup/code/mersenne/strategies/ten/impostors writeup/code/mersenne/prime23.html writeup/code/mersenne/strategies/ten/highjump writeup/code/mersenne/prime22.html writeup/code/mersenne/strategies/ten/window writeup/code/mersenne/prime21.html writeup/code/mersenne/strategies/ten/doorman writeup/code/mersenne/prime20.html writeup/code/mersenne/strategies/ten/compass writeup/code/mersenne/prime19.html writeup/code/mersenne/strategies/ten/trains writeup/code/mersenne/prime18.html writeup/code/mersenne/strategies/ten/spot writeup/code/mersenne/prime17.html writeup/code/mersenne/strategies/ten/bricks writeup/code/mersenne/prime16.html writeup/code/mersenne/strategies/ten/baskets writeup/code/mersenne/prime15.html writeup/code/mersenne/strategies/ten/carousel writeup/code/mersenne/prime14.html writeup/code/mersenne/strategies/ten/census writeup/code/mersenne/prime13.html writeup/code/mersenne/strategies/ten/dance writeup/code/mersenne/prime12.html writeup/code/mersenne/strategies/ten/rain writeup/code/mersenne/prime11.html writeup/code/mersenne/strategies/ten/radio writeup/code/mersenne/prime10.html writeup/code/mersenne/strategies/ten/comet writeup/code/mersenne/prime9.html writeup/code/mersenne/strategies/ten/waterfall writeup/code/mersenne/prime8.html writeup/code/mersenne/strategies/ten/turtle writeup/code/mersenne/prime7.html writeup/code/mersenne/strategies/ten/galton writeup/code/mersenne/prime6.html writeup/code/mersenne/strategies/ten/race writeup/code/mersenne/prime5.html writeup/code/mersenne/strategies/ten/balance writeup/code/mersenne/prime4.html writeup/code/mersenne/prime2.html writeup/code/mersenne/strategies/ten/lx.js writeup/code/mersenne/strategies/ten/opts.txt writeup/code/mersenne/strategies/ten/expgaps
git add MERSENNE.md README.md writeup/code/mersenne/prime3.html writeup/code/mersenne/strategies/ten/gears/gen_panel3.py writeup/code/mersenne/strategies/ten/gears/chain.js writeup/code/mersenne/strategies/ten/gears/chain_node.js writeup/code/mersenne/strategies/ten/gears/receipt.js writeup/code/mersenne/strategies/ten/gears/receipt_node.js writeup/code/mersenne/strategies/ten/gears/n2_node.js writeup/code/mersenne/strategies/ten/gears/early_node.js writeup/code/mersenne/strategies/ten/gears/inherit_node.js writeup/code/mersenne/strategies/ten/gears/page_check_new.py writeup/code/mersenne/strategies/ten/gears/tour
git add -f writeup/code/mersenne/strategies/ten/gaps/*.json writeup/code/mersenne/strategies/ten/squares/*.json writeup/code/mersenne/strategies/ten/pairclocks/*.json writeup/code/mersenne/strategies/ten/gears/tour/*.json writeup/code/mersenne/strategies/ten/expgaps/*.json writeup/code/mersenne/strategies/ten/balance/*.json writeup/code/mersenne/strategies/ten/race/*.json writeup/code/mersenne/strategies/ten/galton/*.json writeup/code/mersenne/strategies/ten/turtle/*.json writeup/code/mersenne/strategies/ten/waterfall/*.json writeup/code/mersenne/strategies/ten/comet/*.json writeup/code/mersenne/strategies/ten/radio/*.json writeup/code/mersenne/strategies/ten/rain/*.json writeup/code/mersenne/strategies/ten/dance/*.json writeup/code/mersenne/strategies/ten/census/*.json writeup/code/mersenne/strategies/ten/carousel/*.json writeup/code/mersenne/strategies/ten/baskets/*.json writeup/code/mersenne/strategies/ten/bricks/*.json writeup/code/mersenne/strategies/ten/spot/*.json writeup/code/mersenne/strategies/ten/trains/*.json writeup/code/mersenne/strategies/ten/compass/*.json writeup/code/mersenne/strategies/ten/doorman/*.json writeup/code/mersenne/strategies/ten/window/*.json writeup/code/mersenne/strategies/ten/highjump/*.json writeup/code/mersenne/strategies/ten/impostors/*.json writeup/code/mersenne/strategies/ten/orchard/*.json writeup/code/mersenne/strategies/ten/lighthouse/*.json writeup/code/mersenne/strategies/ten/brun/*.json writeup/code/mersenne/strategies/ten/rabbits/*.json writeup/code/mersenne/strategies/ten/mobius/*.json writeup/code/mersenne/strategies/ten/euler/*.json writeup/code/mersenne/strategies/ten/tiles/*.json writeup/code/mersenne/strategies/ten/needle/*.json writeup/code/mersenne/strategies/ten/champion/*.json
git commit -q -m "$2" && git push -q
git log --oneline -1 | cut -c1-90; git diff --stat FINDINGS.txt | tail -1; git status --short | grep "^[AM]" | wc -l

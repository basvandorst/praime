def edit(fn, pairs):
    s = open(fn, encoding='utf-8').read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:80], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w', encoding='utf-8').write(s)
add = open('gp_mgap.txt', encoding='utf-8').read()
edit('gen_panel3.py', [
 ("html=html.replace('@@EARLY_LI@@',early_li)", add.rstrip('\n') + "\nhtml=html.replace('@@EARLY_LI@@',early_li)"),
 (".replace('@@EARLY@@',early_html)", ".replace('@@EARLY@@',early_html+mgap_html)"),
])
copy = '''EG=os.path.expanduser('~/scratch/expgaps'); DG=R+'/writeup/code/mersenne/strategies/ten/expgaps'; os.makedirs(DG+'/shots',exist_ok=True)
for x in ('mexp_gaps.py','mexp_gaps.json','mexp_gaps.txt','mexp_gaps_check.py','mexp_gaps_check.txt','section21.py','edit32.py','page_check_24.txt'): shutil.copy(EG+'/'+x,DG+'/'+x)
for x in glob.glob(EG+'/shots/*.jpg'): shutil.copy(x,DG+'/shots/'+os.path.basename(x))
P2=os.path.expanduser('~/scratch/prime2-lab'); shutil.copy(P2+'/prime2.html',R+'/writeup/code/mersenne/prime2.html'); shutil.copy(P2+'/lx.js',R+'/writeup/code/mersenne/strategies/ten/lx.js'); shutil.copy(P2+'/opts.txt',R+'/writeup/code/mersenne/strategies/ten/opts.txt')
for x in glob.glob(DG+'/*'):
    if os.path.isfile(x) and not x.endswith('.jpg'): assert 'livesite' not in open(x,errors='replace').read().lower(),x
'''
bul = '''s=re.sub(r'\\n- Section 21: [^\\n]*','',s)
GG='writeup/code/mersenne/strategies/ten/expgaps/'
bul+='\\n- Section 21: [mexp_gaps_check.py]('+GG+'mexp_gaps_check.py) → [mexp_gaps_check.txt]('+GG+'mexp_gaps_check.txt) recomputes the gaps, the size statistics and every remainder count of [mexp_gaps.py]('+GG+'mexp_gaps.py) with sympy and plain integers and compares model A with n/φ(m); [page_check_24.txt]('+GG+'page_check_24.txt) checks the counts of machine 24 on the page.'
'''
edit('to_repo.py', [
 ("m=R+'/MERSENNE.md'; s=open(m,encoding='utf-8').read()", copy + "m=R+'/MERSENNE.md'; s=open(m,encoding='utf-8').read()"),
 ("sec=open('tour/section20.md',encoding='utf-8').read()", "sec=open('tour/section20.md',encoding='utf-8').read()+(open('tour/section21.md',encoding='utf-8').read() if os.path.exists('tour/section21.md') else '')"),
 ("s=re.sub(r'\\n- Section 20: [^\\n]*','',s)", "s=re.sub(r'\\n- Section 20: [^\\n]*','',s)\n" + bul.rstrip('\n')),
])
fs = open('final.sh').read()
for a, b in [
 ("cd ~/scratch/prime3-lab\nnode early_node.js", "cp ~/scratch/expgaps/mexp_gaps.json ~/scratch/prime3-lab/tour/mexp_gaps.json\ncd ~/scratch/expgaps\n/home/bas/praime/.venv/bin/python3 mexp_gaps_check.py > mexp_gaps_check.txt\ngrep -q 'recomputed: 0 differ' mexp_gaps_check.txt\npython3 section21.py > /dev/null\ncd ~/scratch/prime3-lab\nnode early_node.js"),
 ("python3 to_repo.py", "if ! cmp -s ~/scratch/prime2-lab/prime2.html $LIVE_SITE/public/prime2.html; then cp ~/scratch/prime2-lab/prime2.html $LIVE_SITE/public/prime2.html; (cd /projects/livesite && git add apps/website/public/prime2.html && git commit -q -m \"prime2: $1\" && git push -q; git log --oneline -1 | cut -c1-70); fi\npython3 to_repo.py"),
 ("git add MERSENNE.md README.md writeup/code/mersenne/prime3.html", "git add writeup/code/mersenne/prime2.html writeup/code/mersenne/strategies/ten/lx.js writeup/code/mersenne/strategies/ten/opts.txt writeup/code/mersenne/strategies/ten/expgaps\ngit add MERSENNE.md README.md writeup/code/mersenne/prime3.html"),
 ('{"q":"v=ratchet&t=12&n=30","tag":"fin3","wait":600}]', '{"q":"v=mgap&t=50&n=60","tag":"fin16","wait":800},{"q":"v=ratchet&t=12&n=30","tag":"fin3","wait":600}]'),
]:
    assert fs.count(a) == 1, a[:50]
    fs = fs.replace(a, b)
open('final.sh', 'w').write(fs)
print('ok')

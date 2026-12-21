import sys,io,contextlib,re
sys.path.insert(0,'/home/bas/praime/writeup/code/study')
src=open('/home/bas/praime/writeup/code/study/tables.py').read()
i=src.index('def r23():'); j=src.index('def tails():')
first=src[i:j].replace('def r23():','def r3_main():')
import tables
ns=dict(tables.__dict__); exec(first,ns)
buf=io.StringIO()
with contextlib.redirect_stdout(buf): ns['r3_main']()
study=open('/home/bas/praime/STUDY.md').read()
bad=[l for l in buf.getvalue().splitlines() if l.replace('H(next | gap)','H(next \\| gap)') not in study]
print(len(buf.getvalue().splitlines()),'lines; not found:',bad)

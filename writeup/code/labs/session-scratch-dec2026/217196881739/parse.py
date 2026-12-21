import re,sys
s=open(sys.argv[1]).read()
for e in s.split('<entry>')[1:]:
  t=re.search(r'<title>(.*?)</title>',e,re.S).group(1); i=re.search(r'<id>(.*?)</id>',e).group(1); a=re.search(r'<summary>(.*?)</summary>',e,re.S).group(1)
  au=re.findall(r'<name>(.*?)</name>',e); j=re.search(r'<arxiv:journal_ref[^>]*>(.*?)</arxiv:journal_ref>',e,re.S)
  print('==',i,'|',' '.join(t.split()),'|',', '.join(au),'|',j.group(1) if j else ''); print(' '.join(a.split())); print()

import subprocess,resource,time
resource.setrlimit(resource.RLIMIT_AS,(700000*1024,700000*1024))
def dump(co,m): return subprocess.run(['nice','-n','10','./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
out=open('test3/A.txt','w')
for l in open('scanA_train.txt'):
    p=l.split(); A=p[0][2:]; c=p[1][2:]
    for m in range(8,15):
        s=dump([c,'0','0','0',A],m); p_=s.count('+')+s.count('J'); q=s.count('-')+s.count('I'); I=s.count('I')+s.count('J')
        out.write('%s %s %d plus=%d minus=%d I=%d\n'%(A,c,m,p_,q,I)); out.flush()
out.write('DONE %s\n'%time.strftime('%H:%M:%S',time.gmtime()))

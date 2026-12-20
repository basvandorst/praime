import glob
mu={}
for fn in glob.glob('/home/bas/tien-experimenten/nacht/w3a_digits/sparse*.txt'):
    for line in open(fn):
        t=line.split()
        if len(t)>=10 and t[2]=='total':
            mu[(int(t[0]),int(t[1]))]=(int(t[7]),int(t[9]))
print(" n  w  n%8  sqf_data sqf_mine  m(n,w)   det_part  rest_part  covered_share")
for fn in ('det5.txt','det7.txt'):
    for line in open(fn):
        t=line.split(); n,w=int(t[0]),int(t[1]); sq,cov,ds=int(t[3]),int(t[5]),int(t[7])
        if (n,w) not in mu: continue
        sqd,ms=mu[(n,w)]
        print("%2d %d %d %8d %8d %+.4f %+.4f %+.4f %.3f"%(n,w,n%8,sqd,sq,ms/sqd,ds/sq,(ms-ds)/sq,cov/sq))

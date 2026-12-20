from sympy import isprime
def tri(vals,R):
    rows=[];k=0
    for r in range(R): rows.append(vals[k:k+r+1]); k+=r+1
    S=[]
    for r in range(R-1):
        for c in range(r+1):
            S.append(rows[r][c]+rows[r+1][c]+rows[r+1][c+1])
            if c<r: S.append(rows[r][c]+rows[r][c+1]+rows[r+1][c+1])
    return S
t10="263 257 241 251 211 239 233 199 197 223 229 181 191 103 173 227 137 149 163 167 139 193 67 73 151 53 43 17 23 11 101 107 79 41 13 59 47 37 19 61 71 7 5 179 109 3 29 83 131 31 89 97 127 113 157"
t11="331 317 293 313 277 311 307 263 271 281 283 239 199 269 223 257 229 193 251 127 227 241 101 191 233 109 137 139 211 89 157 19 167 103 181 179 197 163 107 17 5 7 53 79 131 61 73 47 43 37 11 29 67 83 97 149 173 151 13 71 23 3 41 31 59 113"
for t,R in ((t10,10),(t11,11)):
    v=list(map(int,t.split())); S=tri(v,R)
    print(R,len(v),len(S),all(isprime(s) for s in S),len(set(S))==len(S), len(set(S)&set(v)))

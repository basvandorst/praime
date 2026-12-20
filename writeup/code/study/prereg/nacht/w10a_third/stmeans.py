import sys
from cum import load_st
for path in sys.argv[1:]:
    st = load_st(path)
    D = len(bin(next(iter(st)))) - 3
    ks = sorted(next(iter(st.values())).keys())
    print(D, len(st), ' '.join(f"{k}:{sum(v[k] for v in st.values())/len(st):.4f}" for k in ks if k <= D + 8))

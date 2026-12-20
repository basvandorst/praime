import struct, array
def load(kind, n):
    a = array.array('i' if kind == 'W' else 'I')
    with open(f'data/{kind}_{n}.bin', 'rb') as f:
        a.frombytes(f.read())
    return a
def loadD(n):
    a = array.array('I')
    with open(f'data/D_{n}.bin', 'rb') as f:
        a.frombytes(f.read())
    m = n - 2
    return [(a[u >> 5] >> (u & 31)) & 1 for u in range(1 << m)]

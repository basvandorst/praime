import math
import sys


def parse(path):
    data = {}
    x = None
    for line in open(path):
        parts = line.split()
        if parts[0] == 'X':
            x = int(parts[1])
            data[x] = {'pi': int(parts[2]), 'N': {}, 'T': {}}
        elif parts[0] == 'D':
            data[x]['N'][int(parts[1])] = [int(v) for v in parts[2:]]
        elif parts[0] == 'T':
            data[x]['T'][int(parts[1])] = [float(v) for v in parts[2:]]
    return data


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s


if __name__ == '__main__':
    data = parse(sys.argv[1])
    for x in (10 ** 7, 10 ** 8):
        s = sieve(x)
        primes = [i for i in range(x + 1) if s[i]] if x <= 10 ** 7 else None
        bad = 0
        for d in range(1, 61):
            if primes is not None:
                N = [0] * d
                for p in primes:
                    N[p % d] += 1
            else:
                N = [0] * d
                for r in range(d):
                    N[r] = 0
                for r in range(d):
                    pass
                N = None
            if N is not None and N != data[x]['N'][d]:
                bad += 1
        if x == 10 ** 8:
            idx = [i for i in range(x + 1) if s[i]]
            for d in range(1, 61):
                N = [0] * d
                for p in idx:
                    N[p % d] += 1
                if N != data[x]['N'][d]:
                    bad += 1
            del idx
        th = sum(math.log(i) for i in range(2, 10 ** 6 + 1) if s[i]) if x == 10 ** 7 else None
        print(x, 'pi', sum(data[x]['N'][1]), data[x]['pi'], 'mismatched d:', bad)

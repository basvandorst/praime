import sys, random
from collections import Counter
from f2 import *
from predict import classify
from tb17 import is_tb


def main():
    d = int(sys.argv[1])
    rng = random.Random(int(sys.argv[2]))
    c = Counter()
    for low in range(0, 1 << d, 2):
        L = low | (1 << d)
        a, sq, pred = classify(L)
        if not sq and not pred:
            continue
        c[(sq, pred, is_tb(L, d, rng))] += 1
    for k in sorted(c):
        print(d, 'sqfree,pred,TB', k, c[k], flush=True)


if __name__ == '__main__':
    main()

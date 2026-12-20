"""Gedeelde basis ronde 32: alles van r31_common plus een snelle zeef en kleuren."""
import sys, os, math
sys.path.insert(0, os.path.dirname(__file__))
from r31_common import *
import r31_common as _C
def zeef(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(N) + 1):
        if s[i]: s[i*i::i] = bytearray(len(range(i*i, N+1, i)))
    return s
def priemen(N):
    s = zeef(N); return [i for i in range(N + 1) if s[i]]
def wiel(t):
    """Kleurwiel: t in [0,1) → (r,g,b)."""
    h = (t % 1.0) * 6; i = int(h); f = h - i
    q = int(255 * (1 - f)); u = int(255 * f)
    return [(255, u, 0), (q, 255, 0), (0, 255, u), (0, q, 255), (u, 0, 255), (255, 0, q)][i % 6]

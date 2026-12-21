#!/usr/bin/env python3
"""Check a LaTeX conversion against its source: same line count, same numbers per line, every word of the source still present,
even number of $ per line. usage: latex_check.py source.md first_line last_line converted.md"""
import re, sys
src = open(sys.argv[1]).read().split('\n')[int(sys.argv[2]) - 1:int(sys.argv[3])]
out = open(sys.argv[4]).read().split('\n')
if out and out[-1] == '' and len(out) == len(src) + 1: out = out[:-1]
print(f"lines: source {len(src)}, converted {len(out)}")
sup = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹', '0123456789')
def nums(s):
    s = re.sub(r'([⁰¹²³⁴⁵⁶⁷⁸⁹]+)', lambda m: ' ' + m.group(1).translate(sup), s)
    return sorted(re.findall(r'\d+', s))
def words(s): return set(w for w in re.findall(r"[A-Za-z][a-z]{2,}", s))
bad = 0
for i, (a, b) in enumerate(zip(src, out)):
    n = int(sys.argv[2]) + i; msgs = []
    if b.count('$') % 2: msgs.append('odd $')
    if nums(a) != nums(b):
        na, nb = nums(a), nums(b)
        missing = [t for t in na if t not in nb]; extra = [t for t in nb if t not in na]
        if missing or extra: msgs.append(f'numbers missing {missing[:6]} extra {extra[:6]}')
    wb = b.lower()
    lost = [w for w in words(a) if w.lower() not in wb and w not in ('mod',)]
    if lost: msgs.append(f'words lost {lost[:8]}')
    if re.search(r'[A-Za-z0-9]\$[A-Za-z0-9]', b): msgs.append('$ glued to text')
    if msgs:
        bad += 1; print(f"line {n}: " + '; '.join(msgs))
print(f"{bad} lines flagged")

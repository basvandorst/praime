def rule_parity(n, mids):
    if n % 2 == 1:
        if all(e % 4 in (0, n % 4) for e in mids):
            return 1 if n % 8 in (1, 7) else 0
        return None
    if n % 4 == 0:
        odds = [e % 4 for e in mids if e % 2]
        evens = [e % 4 for e in mids if e % 2 == 0]
        if odds and len(set(odds)) == 1 and all(x == 0 for x in evens):
            return 1 if n % 8 == 4 else 0
    return None

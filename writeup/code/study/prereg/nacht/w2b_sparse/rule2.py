def rule2_parity(n, mids):
    if n % 4 != 2:
        return None
    odds = [e for e in mids if e % 2]
    if len(odds) != 1:
        return None
    j = odds[0]
    if j % 4 != (-(n // 2)) % 4:
        return None
    for e in mids:
        if e % 2:
            continue
        if e > j and (n - e) % 8:
            return None
        if e < j and e % 8:
            return None
    return 1

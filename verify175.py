#!/usr/bin/env python3
"""Independent verifier for the Erdos #175 census package (stdlib only).

Checks, without using census175.c:
1. Brute force over ALL n in [5, 100000] (every n is visited; there is
   no sparse enumeration): f(n) via Kummer carry counts, with cap=6 --
   note f_exact does use popcount(n) = v_2 as a cap filter, returning
   7 at once when popcount(n) > 6, which is exact for the f<=6 counts
   below.  Counts match the C census at 10^5.
2. Sparse enumeration (popcount<=6) in pure Python to 10^8: counts match
   the C census at 10^8.
3. Witnesses: exact f of each reported largest n (f=2..7 at 10^15) and of
   the min-ratio n; ratio arithmetic; the f>=8 bound 8/ln(10^15) > min,
   so the reported minimum is over all n in [5,10^15], not only f<=7.
4. f_le_5.txt: sorted, 18971 rows, counts per f match, every row's f
   recomputed exactly, last row is the reported largest f=5.
5. Negative control: perturbing the min-ratio witness breaks its claim.
"""
import math, sys
from itertools import combinations

def primes_upto(lim):
    sieve = bytearray(b"\x01") * (lim + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(lim**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return [i for i in range(lim + 1) if sieve[i]]

PRIMES = primes_upto(200000)

def vp_ge(n, p, t):
    carries = c = 0
    x = n
    while x:
        x, d = divmod(x, p)
        if 2 * d + c >= p:
            carries += 1
            if carries >= t:
                return True
            c = 1
        else:
            c = 0
    return False

def f_exact(n, cap=None):
    """Exact f(n); if cap given, return cap+1 as soon as f>cap is shown.
    Bound: v_p>=t>=2 implies (p-1)*p^(t-1) <= 2n (highest carry digit)."""
    k = bin(n).count("1")          # v_2 by Kummer
    if cap is not None and k > cap:
        return cap + 1
    top = cap if cap is not None else 60
    if cap is not None:            # exclude v_p >= cap+1
        t = cap + 1
        for p in PRIMES[1:]:
            if (p - 1) * p ** (t - 1) > 2 * n:
                break
            if vp_ge(n, p, t):
                return cap + 1
    for t in range(top, k, -1):
        for p in PRIMES[1:]:
            if (p - 1) * p ** (t - 1) > 2 * n:
                break
            if vp_ge(n, p, t):
                return t
    return k

# 1. brute force all n <= 1e5
counts = [0] * 8
for n in range(5, 100001):
    f = f_exact(n, cap=6)
    if f <= 6:
        counts[f] += 1
assert counts[1:7] == [0, 31, 195, 1280, 4473, 10689], counts
print("brute all n<=100000: counts f=1..6", counts[1:7], "OK")

# 2. sparse enumeration to 1e8 (independent of the C Gosper enumeration)
counts = [0] * 8
for k in range(1, 7):
    for pos in combinations(range(27), k):
        n = sum(1 << i for i in pos)
        if 5 <= n <= 10**8:
            f = f_exact(n, cap=6)
            if f <= 6:
                counts[f] += 1
assert counts[1:7] == [0, 31, 212, 1980, 14390, 94453], counts
print("sparse Python n<=10^8: counts f=1..6", counts[1:7], "OK")

# 3. witnesses at 10^15
largest = {2: 1056, 3: 540928, 4: 1090519552, 5: 831076204544,
           6: 633868654739520, 7: 985712191094785}
for f, n in largest.items():
    got = f_exact(n, cap=7)
    assert got == f, (n, f, got)
print("largest-n witnesses f=2..7 exact OK")
best_n, best_f = 633868654739520, 6
ratio = best_f / math.log(best_n)
assert abs(ratio - 0.176041549713) < 1e-12, ratio
assert 8 / math.log(10**15) > ratio   # f>=8 cannot beat it on [5,10^15]
print(f"min ratio {best_f}/ln({best_n}) = {ratio:.12f}; 8/ln(10^15) = "
      f"{8/math.log(10**15):.6f} > min OK")

# 4. f_le_5.txt
rows = []
with open("f_le_5.txt") as fh:
    for line in fh:
        n, f = line.split()
        rows.append((int(n), int(f)))
assert len(rows) == 18971, len(rows)
assert rows == sorted(rows)
from collections import Counter
c = Counter(f for _, f in rows)
assert [c.get(f, 0) for f in range(1, 6)] == [0, 31, 212, 1996, 16732], c
assert rows[-1] == (831076204544, 5)
for n, f in rows:
    assert f_exact(n, cap=5) == f, (n, f)
print("f_le_5.txt: 18971 rows, all f recomputed exact OK")

# 5. negative control
assert f_exact(best_n + 1, cap=7) != 6 or 6 / math.log(best_n + 1) > ratio
assert f_exact(831076204544, cap=5) == 5 and f_exact(831076204545, cap=5) != 5
print("negative controls OK")
print("PASS")

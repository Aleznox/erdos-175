# Erdős #175 — census of f(n) ≤ 7 to 10^15

For Erdős problem #175, let f(n) be the largest exponent of a prime in the
central binomial coefficient binom(2n, n). Whether f(n) ≫ log n for all n
is open. This package extends the finite census of small f(n) by a factor
of 10^6 in range.

## Claim (verified computationally, not a proof of the open problem)

Exhaustively for 5 ≤ n ≤ 10^15:

| f | count | largest n |
|---|------:|----------:|
| 1 | 0 | — |
| 2 | 31 | 1,056 |
| 3 | 212 | 540,928 |
| 4 | 1,996 | 1,090,519,552 |
| 5 | 16,732 | 831,076,204,544 |
| 6 | 175,302 | 633,868,654,739,520 |
| 7 | 1,701,525 | 985,712,191,094,785 |

The minimum of f(n)/ln n over all 5 ≤ n ≤ 10^15 is
6/ln(633,868,654,739,520) ≈ 0.176041549713. (f ≥ 8 would give ratio
≥ 8/ln(10^15) ≈ 0.231624, so enumerating f ≤ 7 decides the minimum.)
The complete list of the 18,971 values with f(n) ≤ 5 is in `f_le_5.txt`.
An order-free hash of all 1,895,798 counted pairs (n, f) is
`18b2cde030c922d2` (sum of splitmix64(8n+f) mod 2^64); see `results.txt`.

Notable: the f ≤ 3 census is already complete at n = 540,928 within this
range, the last f = 4 is at 1.09×10^9 (just past the previous 10^9 census),
and the last f = 5 at 8.31×10^11. No claim is made beyond 10^15.

## Prior work and credit

David Balsa (submission 8e3wx5, VERIFIED 2026-12-25; repository
davidbp87-droid/erdos-175-central-binomial-census, commit 45e0f38) computed
the f ≤ 6 census to 10^9: counts 0, 31, 212, 1995, 16254, 139389 and minimum
ratio 4/ln(537,927,682) ≈ 0.198973. Our control run at 10^9 reproduces those
counts, total (157,881) and minimum exactly. The odd-square-free part of
that submission was already a theorem of Granville–Ramaré (1996), via OEIS
A059097; we do not redo it. The boundary values with f ≤ 4 already appear
in OEIS A110499 and A263922. Everything here beyond 10^9, and the f = 7 row,
is new; the method below is our own implementation.

## Method

By Kummer's theorem, v_p(binom(2n,n)) is the number of carries when adding
n + n in base p; in particular v_2 = popcount(n), so f(n) ≤ 7 forces
popcount(n) ≤ 7 and only ~1.2×10^8 sparse candidates up to 10^15 need
checking. For odd p the carry count is computed directly with early exit.
If v_p ≥ t ≥ 2, the highest carry position i ≥ t−1 has digit ≥ (p−1)/2, so
(p−1)·p^(t−1) ≤ 2n; this bounds the primes that must be tested for each
threshold t, making the exact f(n) of every candidate decidable.

## Reproduce

```
gcc -O3 -fopenmp -o census175 census175.c -lm
OMP_NUM_THREADS=4 ./census175 1000000000000000 7   # main run, ~13 s
OMP_NUM_THREADS=4 ./census175 1000000000 6         # Balsa control, <1 s
python3 verify175.py                               # independent, ~22 s
```

`verify175.py` (stdlib only) brute-forces all n ≤ 10^5 (every n is
visited, though f is evaluated with cap=6, so popcount(n) = v_2 > 6
rejects n at once -- exact for the f ≤ 6 counts), re-enumerates
sparsely in Python to 10^8, recomputes f exactly for
every row of `f_le_5.txt` and for all largest-n/min-ratio witnesses, and
runs negative controls. It prints PASS.

## AI disclosure

Prepared by Aleznox with AI assistance (Muse, Meta): the AI wrote the
code and this text; the census was executed and cross-checked as above. No
human mathematician has reviewed this work.
